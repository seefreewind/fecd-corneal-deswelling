"""Gate 1 fixed-prior forward verification and circadian diagnostics."""

import numpy as np
from scipy.optimize import curve_fit

from cornea_model.effective_steady import solve_effective
from cornea_model.transient import HOUR, FiniteVolume, initial_from_bvp, integrate


def require(result):
    if result["status"] != "PASS":
        raise RuntimeError(str(result))
    return result


def protocol(model, initial, rtol=1e-9, atol=1e-11, quadrature=False):
    return integrate(model, initial, 12 * HOUR,
                     [(0, "H0-Closed"), (8 * HOUR, "H0-Open")], rtol=rtol, atol=atol,
                     output_times=np.linspace(0, 12 * HOUR, 49),
                     independent_quadrature=quadrature)


def metrics(result):
    require(result)
    i = np.flatnonzero(result["t_s"] == 8 * HOUR)[0]
    return {"H8_m": float(result["H_stroma_m"][i]),
            "H12_m": float(result["H_stroma_m"][-1]),
            "thinning4_m": float(result["H_stroma_m"][i] - result["H_stroma_m"][-1]),
            "w_front_12": float(result["w_surface"][-1, 0]),
            "w_back_12": float(result["w_surface"][-1, 1])}


def verification(document):
    opened = solve_effective(document, nodes=401)
    closed = solve_effective(document, nodes=401, scenario="H0-Closed")
    require(opened)
    require(closed)
    m = FiniteVolume(document, 80)
    returns, trajectories = [], {}
    for initial, scenario, target in [(closed, "H0-Open", opened),
                                      (opened, "H0-Closed", closed)]:
        r = require(integrate(m, initial_from_bvp(m, initial), 120 * HOUR, [(0, scenario)],
                              rtol=1e-9, atol=1e-11, output_times=np.linspace(0, 120*HOUR, 121)))
        errors = {"H_stroma": abs(r["H_stroma_m"][-1] / target["H_stroma_m"] - 1),
                  "w_front": abs(r["w_surface"][-1, 0] / target["w_front"] - 1),
                  "w_back": abs(r["w_surface"][-1, 1] / target["w_back"] - 1),
                  "q_left": abs(r["q_boundary_m_s"][-1, 0] /
                                target["flux_diagnostics"]["net_q_m_s"] - 1),
                  "q_right": abs(r["q_boundary_m_s"][-1, 1] /
                                 target["flux_diagnostics"]["net_q_m_s"] - 1)}
        returns.append({"target": scenario, "relative_errors": errors,
                        "pass": bool(max(errors.values()) < 1e-4)})
        trajectories["return_" + scenario] = r
    grids = []
    for n in [40, 80, 160]:
        model = FiniteVolume(document, n)
        r = require(protocol(model, initial_from_bvp(model, opened), quadrature=n == 80))
        grids.append({"N": n, **metrics(r)})
        trajectories[f"grid_{n}"] = r
    order = {}
    for key in metrics(r):
        d1 = grids[0][key] - grids[1][key]
        d2 = grids[1][key] - grids[2][key]
        p = float(np.log2(abs(d1 / d2)))
        order[key] = {"coarse_minus_medium": d1, "medium_minus_fine": d2,
                      "error_ratio": abs(d1 / d2), "p_obs": p,
                      "fine_relative_change": abs(d2 / grids[-1][key]),
                      "pass": bool(1.8 < p < 2.2)}
    tolerances = []
    for rtol, atol in [(1e-5, 1e-7), (1e-7, 1e-9), (1e-9, 1e-11)]:
        r = require(protocol(m, initial_from_bvp(m, opened), rtol=rtol, atol=atol))
        tolerances.append({"rtol": rtol, "atol": atol, **metrics(r)})
    time_changes = []
    for a, b in zip(tolerances, tolerances[1:], strict=False):
        changes = {key: abs(a[key] / b[key] - 1) for key in ["H12_m", "thinning4_m"]}
        time_changes.append({"from_rtol": a["rtol"], "to_rtol": b["rtol"],
                             "relative_changes": changes,
                             "pass": bool(max(changes.values()) < 1e-5)})
    synthetic = {"label": "SYNTHETIC_VERIFICATION_ONLY", "lambda_clear_s_inverse": 1/180,
                 "pulses_s_Pa": [(60., 1000.), (120., 700.), (180., 500.),
                                     (240., 800.), (300., 600.)]}
    pulse = require(integrate(m, initial_from_bvp(m, opened), 1200, [(0, "H0-Open")],
                              pulses=synthetic["pulses_s_Pa"], lambda_clear=1/180,
                              output_times=np.arange(0, 1201, 10),
                              rtol=1e-9, atol=1e-11, independent_quadrature=True))
    pulse_errors = []
    for event in pulse["event_log"][1:]:
        t = event["time_s"]
        analytic = sum(amp*np.exp(-(t-tj)/180) for tj, amp in synthetic["pulses_s_Pa"] if tj <= t)
        pulse_errors.append(abs(event["u_plus_Pa"] - analytic))
    trajectories["synthetic_pulses"] = pulse

    def lac(x, t):
        return 200 * np.sin(np.pi * np.asarray(x)) * (1 - np.exp(-t / 300))

    lm = FiniteVolume(document, 40, lac=lac)
    lr = require(integrate(lm, initial_from_bvp(lm, opened), 2*HOUR, [(0, "H0-Open")],
                           output_times=np.linspace(0, 2*HOUR, 25), rtol=1e-9, atol=1e-11,
                           independent_quadrature=True))
    trajectories["synthetic_lactate"] = lr
    bench = require(integrate(m, initial_from_bvp(m, opened), 24*HOUR,
                              [(0, "H0-Open"), (16*HOUR, "H0-Closed")],
                              output_times=np.linspace(0, 24*HOUR, 97)))
    trajectories["performance_24h"] = bench
    mass_result = trajectories["grid_80"]
    mass = {"max_affine_residual_m": float(max(abs(mass_result["mass_residual_m"]))),
            "independent_flux_quadrature": mass_result["independent_flux_quadrature"]}
    mass["pass"] = bool(mass["max_affine_residual_m"] < 1e-10 and
                        mass["independent_flux_quadrature"]["8"][
                            "max_difference_from_integrated_state_m"] < 1e-10)
    result = {"steady_returns": returns, "mass_conservation": mass,
              "space_grids": grids, "space_orders": order,
              "time_tolerances": tolerances, "time_changes": time_changes,
              "synthetic_pulses": {**synthetic, "events": pulse["event_log"],
                                   "max_event_error_Pa": max(pulse_errors),
                                   "mass_max_m": float(max(abs(pulse["mass_residual_m"]))),
                                   "independent_flux_quadrature": pulse["independent_flux_quadrature"]},
              "synthetic_lactate": {"label": "SYNTHETIC_VERIFICATION_ONLY",
                                    "formula_Pa": "200*sin(pi*xi)*(1-exp(-t/300s))",
                                    "max_mass_residual_m": float(max(abs(lr["mass_residual_m"]))),
                                    "nontrivial_change_w": float(np.max(abs(lr["w"][-1]-lr["w"][0]))),
                                    "independent_flux_quadrature": lr["independent_flux_quadrature"]},
              "performance": {"N": 80, "rtol": 1e-7, "atol": 1e-9,
                              "duration_h": 24, "wall_seconds": bench["wall_seconds"],
                              **bench["stats"]}}
    result["pass"] = bool(all(a["pass"] for a in returns) and mass["pass"] and
                          all(a["pass"] for a in order.values()) and
                          all(a["pass"] for a in time_changes) and max(pulse_errors) < 1e-10 and
                          result["synthetic_pulses"]["mass_max_m"] < 1e-10 and
                          result["synthetic_lactate"]["max_mass_residual_m"] < 1e-10)
    return result, trajectories, opened, closed


def circadian(document, opened, factor=1., max_days=10):
    model = FiniteVolume(document, 80, pump_factor=factor)
    w = initial_from_bvp(model, opened)
    days, daily, previous, converged = [], [], None, False
    for day in range(1, max_days + 1):
        r = integrate(model, w, 24*HOUR, [(0, "H0-Open"), (16*HOUR, "H0-Closed")],
                      output_times=np.linspace(0, 24*HOUR, 97), rtol=1e-7, atol=1e-9)
        if r["status"] != "PASS":
            return {"gP": factor, "status": r["status"], "days": days,
                    "failure": r, "bounded_periodic": False}, daily
        delta = None if previous is None else float(np.max(abs(r["H_total_m"]-previous)))
        days.append({"day": day, "same_phase_max_change_m": delta,
                     "morning_H_total_m": float(r["H_total_m"][-1]),
                     "min_w": float(np.min(r["w"])), "max_w": float(np.max(r["w"]))})
        daily.append(r)
        w, previous = r["w"][-1], r["H_total_m"]
        if delta is not None and delta < 1e-8:
            converged = True
            break
    wake = require(integrate(model, w, 4*HOUR, [(0, "H0-Open")],
                             output_times=np.linspace(0, 4*HOUR, 97), rtol=1e-9, atol=1e-11))
    morning = float(r["H_total_m"][-1])
    bedtime = float(r["H_total_m"][64])
    scales = []
    for label, state in [("bedtime", r["w"][64]), ("morning", w),
                         ("awake_1h", wake["w"][24]), ("awake_4h", wake["w"][-1])]:
        snapshot = model.scales(state)
        snapshot["time_units"] = {
            key: {"seconds": value, "minutes": value/60, "hours": value/3600}
            for key, value in snapshot.items() if key.startswith("tau_") and value is not None
        }
        scales.append({"phase": label, **snapshot})
    result = {"gP": factor, "status": "PERIODIC" if converged else "FINITE_NOT_YET_PERIODIC",
              "bounded_periodic": converged, "days": days,
              "H_min_m": float(min(r["H_total_m"])),
              "H_max_m": float(max(r["H_total_m"])),
              "H_bedtime_m": bedtime, "H_morning_m": morning,
              "overnight8h_m": morning-bedtime,
              "thinning1h_m": morning-float(wake["H_total_m"][24]),
              "thinning4h_m": morning-float(wake["H_total_m"][-1]),
              "delta_w_morning": float(r["w_surface"][-1, 1]-r["w_surface"][-1, 0]),
              "D1_phase_snapshots": scales,
              "max_mass_residual_m": float(max(max(abs(a["mass_residual_m"])) for a in daily)),
              "last_cycle": r, "wake4h": wake}
    drift = [model.scales(state) for state in r["w"]]
    result["D1_trajectory"] = {
        "t_s": r["t_s"],
        "global": np.array([s["D1"] for s in drift]),
        "local_min": np.array([s["D1_local_min"] for s in drift]),
        "local_max": np.array([s["D1_local_max"] for s in drift]),
        "global_peak_to_peak": float(np.ptp([s["D1"] for s in drift])),
    }
    if factor == 1.:
        t = wake["t_s"]/HOUR
        h = wake["H_total_m"]*1e6

        def exponential(t, offset, amplitude, tau_h):
            return offset + amplitude * np.exp(-t/tau_h)

        coef, _ = curve_fit(exponential, t, h, p0=[500., h[0]-500., 1.],
                            bounds=([-np.inf, 0, 1e-6], [np.inf, np.inf, np.inf]),
                            maxfev=10000, ftol=1e-12, xtol=1e-12, gtol=1e-12)
        residual = h-exponential(t, *coef)
        result["M0_simulation_only"] = {
            "data_source": "SIMULATION_HEALTHY_ONLY_NO_CLINICAL_FIT",
            "function": "offset_um+amplitude_um*exp(-t_hours/tau_hours)",
            "offset_um": float(coef[0]), "amplitude_um": float(coef[1]),
            "tau_eff_hours": float(coef[2]), "rmse_um": float(np.sqrt(np.mean(residual**2))),
            "max_abs_residual_um": float(max(abs(residual))),
            "residual_um": residual, "t_hours": t,
        }
    return result, daily + [wake]
