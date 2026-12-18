"""Reproducible Gate 2 mechanism grids; no clinical observations are fit."""

from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

from cornea_model.mechanisms import (
    Mechanism,
    MechanismModel,
    eigenmodes,
    equilibrium,
    periodic,
    treatment,
    treatment_metrics,
)

# Frozen after the explicitly retained delta/N pilot; neither value is a physical prior.
RECOMMENDED_N = 160
RECOMMENDED_DELTA = .01
BASE_M3 = Mechanism(gP=.6, rho_A=2., rho_k=.5, delta=RECOMMENDED_DELTA)


def summarize(r):
    return {k: v for k, v in r.items() if k not in
            {"cycle", "wake", "morning_state", "bedtime_state"}}


def nominal(document):
    model = MechanismModel(document, n=80)
    w, residual = equilibrium(model)
    e = eigenmodes(model, w, check_step=True)
    return {"scales": model.scales(w), "eigenmodes": e, "equilibrium_residual": residual,
            "phase1_tau_eff_h": 1.127493810189645,
            "N": 80, "equilibrium_w": w}


def m1_boundary(document):
    samples, cache = [], {}

    def run(g):
        key = float(g)
        if key not in cache:
            model = MechanismModel(document, Mechanism(gP=key), n=80)
            r = periodic(model, tolerance_m=1e-10, rtol=1e-8, atol=1e-10, fit=False)
            eq, _ = equilibrium(model)
            r["Psi_all_open_equilibrium_Pa"] = float(model.flux(eq, 0, "H0-Open")[1][0])
            cache[key] = r
        return cache[key]

    for g in [0., .05, .1, .2, .3, .4, .6, .8, 1.]:
        samples.append(summarize(run(g)))
    critical = {}
    for name, field in [("morning", "Psi_morning_Pa"),
                        ("persistent_all_open", "Psi_all_open_equilibrium_Pa"),
                        ("persistent_16h_cycle", "Psi_bedtime_Pa")]:
        a, b = run(.05)[field], run(1.)[field]
        if a*b < 0:
            g = brentq(lambda x: run(x)[field], .05, 1., xtol=1e-6)
            critical[name] = {"status": "BRACKETED", "gP_star": g,
                              "residual_Pa": run(g)[field], "gP_tolerance": 1e-6}
        else:
            critical[name] = {"status": "NO_ROOT_IN_REQUESTED_INTERVAL", "gP_star": None,
                              "interval": [.05, 1.], "Psi_endpoints_Pa": [a, b],
                              "zero_pump_endpoint_Pa": run(0.)[field]}
    return {"samples": samples, "critical": critical,
            "persistent_definition": "Strict: constant-open equilibrium Psi_front>=0. "
                                     "Also report the distinct 16h cyclic bedtime criterion.",
            "zero_pump_extension": "Additional physical endpoint check; not a baseline-prior change."}


def heterogeneity(document):
    widths, ratios = [], []
    for delta in [.04, .02, .01, .005]:
        for n in [80, 160]:
            model = MechanismModel(document, replace(BASE_M3, delta=delta), n)
            r = periodic(model, rtol=1e-8, atol=1e-10, fit=False)
            widths.append({"delta": delta, "N": n, **summarize(r)})
    for ra in [1., 2., 4.]:
        for rk in [1., .5, .25]:
            r = periodic(MechanismModel(document, replace(BASE_M3, rho_A=ra, rho_k=rk),
                                        RECOMMENDED_N), fit=False)
            ratios.append(summarize(r))
    chosen = next(r for r in widths if r["N"] == 160 and r["delta"] == .01)
    finer = next(r for r in widths if r["N"] == 160 and r["delta"] == .005)
    coarse_grid = next(r for r in widths if r["N"] == 80 and r["delta"] == .01)
    changes = {}
    for field in ["H_max_m", "thinning4h_m", "delta_w_morning"]:
        changes[field] = {"width_absolute_change": abs(chosen[field]-finer[field]),
                          "grid_absolute_change": abs(chosen[field]-coarse_grid[field])}
    passed = (changes["H_max_m"]["width_absolute_change"] < .2e-6 and
              changes["thinning4h_m"]["width_absolute_change"] < .1e-6 and
              changes["delta_w_morning"]["width_absolute_change"] < 1e-4 and
              changes["H_max_m"]["grid_absolute_change"] < .02e-6)
    return {"width_grid": widths, "contrast_grid": ratios, "recommended": {
        "delta": RECOMMENDED_DELTA, "N": RECOMMENDED_N, "changes": changes, "pass": passed,
        "meaning": "Resolved smooth mechanism hypothesis; not a literature-estimated layer width."}}


def eigen_sensitivities(document, mechanism, state, n):
    result = {}
    for name, field in [("Ln", "Ln_factor"), ("B", "gk")]:
        tau = []
        for sign in [-1, 1]:
            mm = replace(mechanism, **{field: getattr(mechanism, field)*np.exp(sign*.01)})
            model = MechanismModel(document, mm, n)
            tau.append(float(eigenmodes(model, state)["relaxation3_s"][0]))
        result[name] = float((np.log(tau[1])-np.log(tau[0]))/.02)
    fraction = abs(result["B"])/(abs(result["B"])+abs(result["Ln"]))
    result["stromal_share"] = fraction
    result["regime"] = "endothelium" if fraction < 1/3 else "stroma" if fraction > 2/3 else "mixed"
    result["definition"] = "Frozen reference state, +/-1% conductance perturbation; not re-equilibrated."
    return result


def m3_grid(document, progress=None):
    rows = []
    for ga in [.6, 1., 1.5]:
        for gp in [.2, .4, .6, .8, 1.]:
            for gk in np.geomspace(.05, 2., 6):
                mechanism = replace(BASE_M3, gP=gp, gk=float(gk), gA=ga)
                model = MechanismModel(document, mechanism, RECOMMENDED_N)
                r = periodic(model, with_eigen=True)
                row = summarize(r)
                if r["status"] == "PERIODIC":
                    eq, _ = equilibrium(model, guess=r["bedtime_state"])
                    row["eigen_sensitivity"] = eigen_sensitivities(document, mechanism, eq, model.n)
                    d1 = r["scales_morning"]["D1"]
                    row["D1_regime"] = "endothelium" if d1 < .5 else "mixed" if d1 <= 2 else "stroma"
                    row["regime_agreement"] = row["D1_regime"] == row["eigen_sensitivity"]["regime"]
                rows.append(row)
                if progress:
                    progress(rows)
    contrast = []
    for dc in [2., 4., 6., 8.]:
        model = MechanismModel(document, replace(BASE_M3, delta_C_open=dc), RECOMMENDED_N)
        contrast.append(summarize(periodic(model)))
    return {"grid": rows, "open_drive_sensitivity": contrast}


def m4_map(document, progress=None):
    rows, controls = [], []
    for gk in [.05, .15, .5, 1., 2.]:
        mechanism = replace(BASE_M3, gk=gk)
        model = MechanismModel(document, mechanism, RECOMMENDED_N)
        cycle = periodic(model, fit=False)
        if cycle["status"] != "PERIODIC":
            raise RuntimeError("M4 reference not periodic")
        control = treatment(model, cycle["morning_state"], "S0")
        scales = model.scales(cycle["morning_state"])
        controls.append({"gk": gk, "H_morning_m": cycle["H_max_m"], "D1": scales["D1"],
                         "tau_epi_phys_s": scales["tau_epi_s"]})
        for amplitude in [2e5, 7e5, 1.5e6]:
            for half in [1., 2., 5., 10., 20., 40., 60.]:
                for scheme in ["S1", "S2", "S3"]:
                    treated = treatment(model, cycle["morning_state"], scheme, amplitude, half)
                    metrics = treatment_metrics(control, treated)
                    effective_half = half*(7.5 if scheme == "S3" else 1)
                    d2 = effective_half*60/np.log(2)/scales["tau_epi_s"]
                    region = None
                    if metrics["status"] == "PASS":
                        transport = "membrane_or_mixed" if scales["D1"] <= 2 else "stroma"
                        response = "detectable5um" if metrics["extra60_m"] >= 5e-6 else "below5um"
                        region = transport+"__"+response
                    rows.append({"gk": gk, "scheme": scheme, "amplitude_Pa": amplitude,
                                 "base_half_life_min": half, "effective_half_life_min": effective_half,
                                 "D1": scales["D1"], "D2": d2, "region": region, **metrics})
        if progress:
            progress(rows)
    boundaries = []
    for gk in [.05, .15, .5, 1., 2.]:
        for amplitude in [2e5, 7e5, 1.5e6]:
            for scheme in ["S1", "S2", "S3"]:
                subset = [r for r in rows if r["gk"] == gk and r["amplitude_Pa"] == amplitude
                          and r["scheme"] == scheme]
                valid = [r for r in subset if r["status"] == "PASS"]
                for threshold in [3., 5., 10.]:
                    record = {"gk": gk, "scheme": scheme, "amplitude_Pa": amplitude,
                              "threshold_um": threshold, "D2_star": None}
                    crossings = []
                    for a, b in zip(valid, valid[1:]):
                        ya, yb = a["extra60_m"]*1e6, b["extra60_m"]*1e6
                        if ya < threshold <= yb:
                            f = (threshold-ya)/(yb-ya)
                            crossings.append(float(np.exp(np.log(a["D2"])+f*np.log(b["D2"]/a["D2"]))))
                    if crossings:
                        record.update(status="INTERPOLATED_GRID_CROSSING", D2_star=crossings[0])
                    elif valid and valid[0]["extra60_m"]*1e6 >= threshold:
                        record.update(status="LEFT_CENSORED_BELOW_SCANNED_MIN", upper_bound_D2=valid[0]["D2"])
                    elif valid and all(r["status"] == "PASS" for r in subset):
                        record.update(status="NOT_REACHED_IN_SCAN", lower_bound_D2=valid[-1]["D2"])
                    else:
                        record.update(status="DOMAIN_CENSORED_NO_BOUNDARY_ESTIMATE")
                    boundaries.append(record)
    return {"rows": rows, "controls": controls, "threshold_boundaries": boundaries,
            "labels": [a+"__"+b for a in ["membrane_or_mixed", "stroma"]
                       for b in ["below5um", "detectable5um"]],
            "definition": "Four response classes: D1<=2 vs >2 crossed with extra60<5um vs >=5um. "
                          "Dose and schedule are facets: no universal two-number collapse is assumed."}
