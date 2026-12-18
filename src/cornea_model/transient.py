"""Conservative dry-coordinate FVM; fixed v0.3 physics, event-split stiff MOL."""

from time import perf_counter

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.sparse import lil_matrix

from cornea_model.constitutive import (
    blend,
    hydration_from_pressure,
    kk_flux,
    local_thickness,
    native_mobility,
    positive,
    strain_storage,
    swelling_pressure,
    tangent_modulus,
    time_scales,
)

HOUR = 3600.0


class FiniteVolume:
    """Cell-center states; membrane and half-cell resistances connected in series."""

    def __init__(self, document, n=80, pump_factor=1.0, lac=None):
        if document.get("effective_closure", {}).get("id") != "approved_v0.3":
            raise ValueError("approved v0.3 closure required")
        self.p = {k: v["value"] for k, v in document["parameters"].items()}
        self.family = document["swelling_law"]["family"]
        self.n, self.dx = int(n), 1.0 / n
        if self.n < 3 or n != self.n:
            raise ValueError("N must be integer >=3")
        self.x = (np.arange(self.n) + 0.5) / self.n
        self.sigma = document["source_membrane_coefficients"]["epi"]["Na"]["value"]
        self.scenarios = document["effective_closure"]["scenarios"]
        if not np.isfinite(pump_factor) or pump_factor < 0:
            raise ValueError("pump factor must be finite and nonnegative")
        self.pump = self.p["pump"] * float(pump_factor)
        self.lac = lac
        self.capacity = self.p["dry_mass_area"] / self.p["rho_w"]
        self.sparsity = lil_matrix((n + 1, n + 1), dtype=int)
        for i in range(n):
            self.sparsity[i, max(0, i - 1): min(n, i + 2)] = 1
        self.sparsity[n, 0] = self.sparsity[n, n - 1] = 1
        self.sparsity = self.sparsity.tocsr()

    def amplitude(self, x):
        return blend(x, self.p["a_ant"], self.p["a_post"])

    def mobility(self, w, x):
        return native_mobility(w, self.p["mobility_coefficient"])

    def pi(self, w, x):
        p = self.p
        exponent = p["b"] if self.family == "exponential" else p["n"]
        a = self.amplitude(x)
        return positive(swelling_pressure(
            w, x, a, a, exponent, p["w_ref"], family=self.family
        ), "Pi")

    def inverse(self, pi, x):
        p = self.p
        exponent = p["b"] if self.family == "exponential" else p["n"]
        a = self.amplitude(x)
        return hydration_from_pressure(pi, x, a, a, exponent, p["w_ref"], family=self.family)

    def load(self, x, t):
        out = np.zeros_like(np.asarray(x)) if self.lac is None else np.asarray(self.lac(x, t))
        if not np.all(np.isfinite(out)):
            raise ValueError("nonfinite effective osmotic load")
        return out

    def flux(self, w, t, scenario, u=0.0):
        p = self.p
        positive(w, "hydration")
        pi = self.pi(w, self.x)
        psi = p["p_load"] - pi - self.load(self.x, t)
        j = local_thickness(w, p["dry_mass_area"], p["rho_s"], p["rho_w"])
        d = self.mobility(w, self.x) / j
        harmonic = 2 * d[:-1] * d[1:] / (d[:-1] + d[1:])
        q = np.empty(self.n + 1)
        q[1:-1] = -harmonic * np.diff(psi) / self.dx
        sc = self.scenarios[scenario]
        dpi = p["R"] * p["T"] * (sc["CT_mOsm_L"] - sc["CA_mOsm_L"]) + u
        q[0] = kk_flux(p["lp_epi"], self.sigma, p["p_tear"] - psi[0], dpi) / (
            1 + p["lp_epi"] * self.dx / (2 * d[0])
        )
        q[-1] = kk_flux(p["lp_endo"], 0, psi[-1] - p["p_aqueous"], 0, self.pump) / (
            1 + p["lp_endo"] * self.dx / (2 * d[-1])
        )
        surfaces = np.array([
            psi[0] + q[0] * self.dx / (2 * d[0]),
            psi[-1] - q[-1] * self.dx / (2 * d[-1]),
        ])
        return q, surfaces, dpi

    def surface_w(self, w, t, scenario, u=0.0):
        _, psi, _ = self.flux(w, t, scenario, u)
        p = self.p
        return self.inverse(p["p_load"] - psi - self.load(np.array([0., 1.]), t),
                            np.array([0., 1.]))

    def thickness(self, w):
        p = self.p
        return np.mean(local_thickness(w, p["dry_mass_area"], p["rho_s"], p["rho_w"]), axis=-1)

    def scales(self, w):
        p = self.p
        j = local_thickness(w, p["dry_mass_area"], p["rho_s"], p["rho_w"])
        b = self.mobility(w, self.x)
        exponent = p["b"] if self.family == "exponential" else p["n"]
        c = 1 / tangent_modulus(
            w, self.x, self.amplitude(self.x), self.amplitude(self.x), exponent, p["w_ref"],
            p["rho_s"], p["rho_w"], family=self.family,
        )
        hs = float(np.mean(j))
        ceff = float(np.mean(c * j) / hs)
        eps = float(np.mean(strain_storage(c, p["rho_s"]*w/p["rho_w"]) * j) / hs)
        result = time_scales(hs, hs / np.mean(j / b), eps, p["lp_endo"], p["lp_epi"])
        result["legacy_Ctheta_scales"] = time_scales(
            hs, hs / np.mean(j / b), ceff, p["lp_endo"], p["lp_epi"])
        result["C_epsilon_eff_Pa_inverse"] = eps
        result["C_theta_eff_Pa_inverse"] = ceff
        local = hs * p["lp_endo"] / b
        result.update(D1_local_min=float(min(local)), D1_local_max=float(max(local)))
        return result


def initial_from_bvp(model, result):
    """Cell averages of independent BVP interpolant (not center samples)."""
    spline = CubicSpline(result["xi"], result["w0"])
    edges = np.linspace(0, 1, model.n + 1)
    primitive = spline.antiderivative()
    return np.diff(primitive(edges)) / model.dx


def integrate(model, initial, end, switches, *, pulses=(), lambda_clear=0.0,
              rtol=1e-7, atol=1e-9, output_times=None, independent_quadrature=False,
              max_step=600.0):
    """Seconds and Pa. Right-continuous events; retain both pulse limits in event_log.

    switches: [(time, 'H0-Open'/'H0-Closed'), ...], first timestamp must be zero.
    pulses: [(time, increment_Pa), ...]. Clearance is synthetic unless sourced separately.
    Last state integrates boundary influx independently of thickness reconstruction.
    """
    started = perf_counter()
    events, records, pieces = [], [], []
    stats = {"nfev": 0, "njev": 0, "nlu": 0, "accepted_steps": 0}
    try:
        if end <= 0 or lambda_clear < 0 or switches[0][0] != 0:
            raise ValueError("invalid protocol")
        if any(t < 0 or t >= end for t, _ in switches):
            raise ValueError("switch outside [0,end)")
        if any(t < 0 or t > end or not np.isfinite(a) for t, a in pulses):
            raise ValueError("invalid pulse")
        state = np.r_[positive(initial, "initial hydration"), 0.0]
        if len(state) != model.n + 1:
            raise ValueError("initial state shape mismatch")
        points = np.unique(np.r_[0, end, [t for t, _ in switches], [t for t, _ in pulses]])
        requested = np.unique(np.r_[points, output_times if output_times is not None else points])
        if requested[0] < 0 or requested[-1] > end:
            raise ValueError("output outside interval")
        u = 0.0
        scenario = switches[0][1]
        for k, a in enumerate(points):
            for t, name in switches:
                if t == a:
                    scenario = name
            before = u
            jump = sum(amp for t, amp in pulses if t == a)
            u += jump
            if jump or any(t == a for t, _ in switches):
                events.append({"time_s": float(a), "u_minus_Pa": float(before),
                               "u_plus_Pa": float(u), "jump_Pa": float(jump),
                               "scenario_right": scenario})
            if k == len(points) - 1:
                records.append((float(a), state.copy(), scenario, u))
                break
            b = points[k + 1]

            def tear(t, origin=a, amplitude=u):
                return amplitude * np.exp(-lambda_clear * (t - origin))

            def rhs(t, y):
                flux, _, _ = model.flux(y[:-1], t, scenario, tear(t))
                return np.r_[-np.diff(flux) / (model.dx * model.capacity), flux[0] - flux[-1]]

            sol = solve_ivp(rhs, (a, b), state, method="BDF", rtol=rtol,
                            atol=np.r_[np.full(model.n, atol), 1e-16],
                            jac_sparsity=model.sparsity, dense_output=True, max_step=max_step)
            for key in ("nfev", "njev", "nlu"):
                stats[key] += getattr(sol, key)
            stats["accepted_steps"] += len(sol.t) - 1
            if not sol.success:
                return {"status": "FAILED_SOLVER", "message": sol.message,
                        "last_time_s": float(sol.t[-1]), "last_state": sol.y[:, -1],
                        "event_log": events, "stats": stats}
            ts = requested[(requested >= a) & (requested < b)]
            for t, y in zip(ts, sol.sol(ts).T, strict=True):
                records.append((float(t), y, scenario, float(tear(t))))
            if independent_quadrature:
                pieces.append((sol, a, u, scenario))
            state = sol.y[:, -1]
            positive(state[:-1], "accepted hydration")
            u = float(tear(b))
        times = np.array([r[0] for r in records])
        y = np.array([r[1] for r in records])
        w = y[:, :-1]
        q = np.array([model.flux(r[1][:-1], r[0], r[2], r[3])[0][[0, -1]] for r in records])
        surface = np.array([model.surface_w(r[1][:-1], r[0], r[2], r[3]) for r in records])
        hs = model.thickness(w)
        mass = hs - model.thickness(initial) - y[:, -1]
        result = {"status": "PASS", "t_s": times, "xi": model.x, "w": w,
                  "H_stroma_m": hs, "H_total_m": hs + model.p["nonstromal_thickness"],
                  "q_boundary_m_s": q, "w_surface": surface,
                  "cumulative_influx_m": y[:, -1], "mass_residual_m": mass,
                  "u_Pa": np.array([r[3] for r in records]), "event_log": events,
                  "stats": stats, "wall_seconds": perf_counter() - started,
                "last_segment_start_s": float(locals().get("a", 0.0)),
                "last_accepted_state": locals().get("state")}
        if independent_quadrature:
            quad = {}
            for order in (4, 8):
                gx, gw = np.polynomial.legendre.leggauss(order)
                accum, worst = 0.0, 0.0
                for sol, origin, amplitude, mode in pieces:
                    for left, right in zip(sol.t[:-1], sol.t[1:], strict=True):
                        tnodes = (left + right) / 2 + (right - left) / 2 * gx
                        ys = sol.sol(tnodes)
                        f = []
                        for idx, t in enumerate(tnodes):
                            flux, _, _ = model.flux(
                                ys[:-1, idx], t, mode,
                                amplitude * np.exp(-lambda_clear * (t - origin)),
                            )
                            f.append(flux[0] - flux[-1])
                        accum += (right - left) / 2 * np.dot(gw, f)
                        worst = max(worst, abs(accum - sol.sol(right)[-1]))
                quad[str(order)] = {"integral_m": float(accum),
                                    "max_difference_from_integrated_state_m": float(worst)}
            quad["order4_vs8_difference_m"] = abs(quad["4"]["integral_m"] - quad["8"]["integral_m"])
            result["independent_flux_quadrature"] = quad
        result["wall_seconds_including_quadrature"] = perf_counter() - started
        return result
    except (ValueError, FloatingPointError, OverflowError) as exc:
        return {"status": "FAILED_DOMAIN", "message": str(exc), "event_log": events,
                "stats": stats, "wall_seconds": perf_counter() - started,
                "last_segment_start_s": float(locals().get("a", 0.0)),
                "last_accepted_state": locals().get("state")}
