"""M1--M4 fixed-reference mechanism multipliers, equilibria, cycles and eigenmodes.

All heterogeneity ratios and perturbations are mechanism hypotheses, not fitted
material priors and not a mapping of transverse shear moduli onto swelling.
"""

from dataclasses import asdict, dataclass

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvals
from scipy.optimize import curve_fit, least_squares, root

from cornea_model.transient import HOUR, FiniteVolume, integrate


@dataclass(frozen=True)
class Mechanism:
    gP: float = 1.0
    gk: float = 1.0
    gA: float = 1.0
    rho_A: float = 1.0
    rho_k: float = 1.0
    delta: float = 0.02
    delta_C_open: float = 8.0
    Ln_factor: float = 1.0


class MechanismModel(FiniteVolume):
    """Continuous normalized contrasts with exact reference integrals on [0,1]."""

    def __init__(self, document, mechanism=Mechanism(), n=80):
        super().__init__(document, n=n, pump_factor=mechanism.gP)
        self.mechanism = mechanism
        if min(mechanism.gk, mechanism.gA, mechanism.rho_A, mechanism.rho_k,
               mechanism.delta, mechanism.Ln_factor) <= 0:
            raise ValueError("mechanism multipliers and transition width must be positive")
        self.p["lp_endo"] *= mechanism.Ln_factor
        self.scenarios = {key: dict(value) for key, value in self.scenarios.items()}
        self.scenarios["H0-Open"]["CT_mOsm_L"] = 300 + mechanism.delta_C_open
        self.mean_a = quad(lambda x: self.raw(x, mechanism.rho_A), 0, 1,
                           points=[1/3], epsabs=1e-12)[0]
        self.inverse_mean_k = quad(lambda x: 1/self.raw(x, mechanism.rho_k), 0, 1,
                                   points=[1/3], epsabs=1e-12)[0]

    def raw(self, x, ratio):
        s = (1 + np.tanh((np.asarray(x)-1/3)/self.mechanism.delta))/2
        return ratio*(1-s)+s

    def amplitude(self, x):
        return self.p["a_ant"]*self.mechanism.gA*self.raw(x, self.mechanism.rho_A)/self.mean_a

    def mobility(self, w, x):
        return (super().mobility(w, x)*self.mechanism.gk*self.inverse_mean_k *
                self.raw(x, self.mechanism.rho_k))

    def rhs(self, w, scenario="H0-Open"):
        q, _, _ = self.flux(w, 0, scenario)
        return -np.diff(q)/(self.dx*self.capacity)


def exact_jacobian(model, w, scenario="H0-Open", relative_step=2e-5):
    """Central finite differences of the full nonlinear FVM hydration operator."""
    w = np.asarray(w)
    jac = np.empty((model.n, model.n))
    for i in range(model.n):
        h = relative_step*max(abs(w[i]), 1.)
        plus, minus = w.copy(), w.copy()
        plus[i] += h
        minus[i] -= h
        jac[:, i] = (model.rhs(plus, scenario)-model.rhs(minus, scenario))/(2*h)
    return jac


def equilibrium(model, scenario="H0-Open", guess=None):
    if guess is None:
        p = model.p
        sc = model.scenarios[scenario]
        drive = model.sigma*p["R"]*p["T"]*(sc["CT_mOsm_L"]-sc["CA_mOsm_L"])
        approximate_pi = (model.pump+p["lp_epi"]*(p["p_load"]-p["p_tear"]+drive))/(            p["lp_endo"]+p["lp_epi"])
        guess = model.inverse(np.full(model.n, approximate_pi), model.x)
    try:
        sol = root(lambda w: model.rhs(w, scenario)*3600, guess,
                   jac=lambda w: exact_jacobian(model, w, scenario)*3600,
                   tol=1e-9, options={"factor": 0.1})
        if np.max(abs(model.rhs(sol.x, scenario))) > 1e-9:
            raise ValueError("root residual too large")
    except (ValueError, FloatingPointError):
        # A bounded nonlinear solve enforces the domain; no state or prior is clipped.
        sol = least_squares(lambda w: model.rhs(w, scenario)*3600, guess,
                            jac=lambda w: exact_jacobian(model, w, scenario)*3600,
                            bounds=(1e-8, np.inf), xtol=1e-12, ftol=1e-12, gtol=1e-12)
    residual = float(np.max(abs(model.rhs(sol.x, scenario))))
    if residual > 1e-9 or np.any(sol.x <= 0):
        raise ValueError(f"equilibrium root failed: {sol.message}; rhs={residual}")
    return sol.x, residual


def eigenmodes(model, w, scenario="H0-Open", check_step=False):
    jac = exact_jacobian(model, w, scenario)
    lam = eigvals(jac)
    lam = lam[np.argsort(lam.real)[::-1]]
    result = {"eigenvalues_real_s_inverse": lam.real,
              "eigenvalues_imag_s_inverse": lam.imag,
              "slowest3_s_inverse": lam[:3].real,
              "relaxation3_s": -1/lam[:3].real,
              "all_real_parts_negative": bool(np.all(lam.real < 0)),
              "max_abs_imaginary_s_inverse": float(np.max(abs(lam.imag))),
              "linearization_rhs_max": float(np.max(abs(model.rhs(w, scenario)))),
              "linearization_scenario": scenario}
    if check_step:
        fine = exact_jacobian(model, w, scenario, relative_step=1e-5)
        result["jacobian_step_relative_difference"] = float(np.linalg.norm(fine-jac)/np.linalg.norm(fine))
        result["jacobian_tridiagonal_offband_max"] = float(np.max(abs(
            jac*(abs(np.arange(model.n)[:, None]-np.arange(model.n)[None, :]) > 1))))
    return result


def posterior_thickening_fraction(model, bedtime, morning):
    edges = np.linspace(0, 1, model.n+1)
    weights = np.maximum(0., edges[1:]-np.maximum(edges[:-1], 1/3))
    change = morning-bedtime
    total = np.mean(change)
    return float(np.dot(weights, change)/total) if abs(total) > 1e-12 else None


def m0_fit(wake):
    t, h = wake["t_s"]/HOUR, wake["H_total_m"]*1e6

    def f(t, offset, amplitude, tau):
        return offset+amplitude*np.exp(-t/tau)

    co, _ = curve_fit(f, t, h, p0=[h[-1]-1, max(h[0]-h[-1], 1), 2],
                      bounds=([-np.inf, 0, 1e-4], [np.inf, np.inf, 1e4]), maxfev=10000)
    res = h-f(t, *co)
    return {"tau_eff_h": float(co[2]), "rmse_um": float(np.sqrt(np.mean(res**2))),
            "max_abs_residual_um": float(max(abs(res))), "offset_um": float(co[0])}


def periodic(model, *, max_days=40, tolerance_m=1e-8, rtol=2e-7, atol=2e-9,
             with_eigen=False, initial=None, fit=True):
    """Converge the entire daily trajectory; distinguish finite run from instability."""
    w = equilibrium(model)[0] if initial is None else np.asarray(initial)
    history, previous = [], None
    for day in range(1, max_days+1):
        r = integrate(model, w, 24*HOUR, [(0, "H0-Open"), (16*HOUR, "H0-Closed")],
                      output_times=np.linspace(0, 24*HOUR, 49), rtol=rtol, atol=atol)
        if r["status"] != "PASS":
            return {"status": r["status"], "failure": r, "mechanism": asdict(model.mechanism)}
        err = None if previous is None else float(np.max(abs(r["H_total_m"]-previous)))
        w, previous = r["w"][-1], r["H_total_m"]
        history.append({"day": day, "same_phase_error_m": err})
        if err is not None and err < tolerance_m:
            break
    converged = err is not None and err < tolerance_m
    wake = integrate(model, w, 4*HOUR, [(0, "H0-Open")], output_times=np.linspace(0, 4*HOUR, 41),
                     rtol=rtol, atol=atol)
    if wake["status"] != "PASS":
        return {"status": wake["status"], "failure": wake, "mechanism": asdict(model.mechanism)}
    bedtime, morning = r["w"][32], w
    hmax = float(r["H_total_m"][-1])
    overnight = hmax-float(r["H_total_m"][32])
    thinning = hmax-float(wake["H_total_m"][-1])
    fraction = thinning/overnight
    prph = 100*(1-(1-fraction)**.25) if 0 <= fraction < 1 else None
    psi_m = float(model.flux(morning, 0, "H0-Closed")[1][0])
    psi_b = float(model.flux(bedtime, 0, "H0-Open")[1][0])
    result = {"status": "PERIODIC" if converged else "FINITE_NOT_YET_PERIODIC",
              "mechanism": asdict(model.mechanism), "history": history,
              "H_max_m": hmax, "overnight8h_m": overnight,
              "thinning1h_m": hmax-float(wake["H_total_m"][10]),
              "thinning4h_m": thinning, "four_hour_fraction": fraction,
              "equivalent_PRPH_percent_h": prph,
              "PRPH_definition": "100*[1-(1-thinning4/overnight8h)^(1/4)]; simulation only",
              "posterior_night_fraction": posterior_thickening_fraction(model, bedtime, morning),
              "delta_w_morning": float(r["w_surface"][-1, 1]-r["w_surface"][-1, 0]),
              "Psi_morning_Pa": psi_m, "Psi_bedtime_Pa": psi_b,
              "morning_decompensated": psi_m > model.p["p_tear"],
              "persistent_cyclic_decompensated": psi_b > model.p["p_tear"],
              "scales_morning": model.scales(morning), "scales_bedtime": model.scales(bedtime),
              "cycle": r, "wake": wake, "morning_state": morning, "bedtime_state": bedtime}
    if fit:
        result["M0_simulation_only"] = m0_fit(wake)
    if with_eigen:
        eq, _ = equilibrium(model, guess=bedtime)
        result["open_equilibrium_eigenmodes"] = eigenmodes(model, eq)
        # Instantaneous morning linearization is not an equilibrium stability proof.
        result["morning_frozen_eigenmodes"] = eigenmodes(model, morning)
    return result


def treatment(model, morning, scheme="S0", amplitude_Pa=2e5, half_life_min=1.,
              rtol=2e-7, atol=2e-9):
    times = {"S0": [], "S1": [0, 30], "S2": [0, 12, 24, 36, 48], "S3": [0]}[scheme]
    pulses = [(t*60., amplitude_Pa) for t in times]
    factor = 7.5 if scheme == "S3" else 1.
    return integrate(model, morning, 4*HOUR, [(0, "H0-Open")], pulses=pulses,
                     lambda_clear=np.log(2)/(half_life_min*60*factor),
                     output_times=np.linspace(0, 4*HOUR, 81), rtol=rtol, atol=atol)


def treatment_metrics(control, treated):
    if treated["status"] != "PASS":
        return {"status": treated["status"], "failure_message": treated["message"]}
    h0, ht = control["H_total_m"], treated["H_total_m"]
    gain = h0-ht
    return {"status": "PASS", "extra60_m": float(gain[20]), "extra120_m": float(gain[40]),
            "extra240_m": float(gain[-1]), "extra_peak_m": float(max(gain)),
            "extra_peak_time_s": float(treated["t_s"][np.argmax(gain)]),
            "rebound_60to240_m": float(gain[20]-gain[-1]),
            "overshoot_above_control": bool(np.any(gain < -1e-10)),
            "max_mass_residual_m": float(max(abs(treated["mass_residual_m"])))}
