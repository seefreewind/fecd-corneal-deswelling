"""Expected synthetic-data FIM, real-forward profile likelihood, Sobol estimators.

No clinical data are read. Observation noise and design covariance are assumptions.
All nuisance optimization is restricted to synthetic observations.
"""

import hashlib
import json
import sqlite3
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc

from cornea_model.mechanisms import MechanismModel, periodic, treatment, treatment_metrics
from cornea_model.phase2_scans import BASE_M3, RECOMMENDED_N

PARAMETERS = ("gP", "gk", "gA")
BOUNDS = np.array([[.05, 1.], [.03, 3.], [.4, 1.8]])
_CACHE = {}


def cached_observations(document, theta, cache_path=None):
    """Return noiseless expected observations in um; 6 CCT + 6 asymmetry + 1 perturbation."""
    theta = np.asarray(theta, dtype=float)
    code_hash = hashlib.sha256(b"".join(Path(__file__).with_name(n).read_bytes() for n in
                                      ["mechanisms.py", "transient.py", "constitutive.py"])).hexdigest()
    signature = json.dumps({"theta": theta.tolist(), "N": RECOMMENDED_N, "code": code_hash,
                            "prior": document, "version": "expected_observations_v0.5.1"}, sort_keys=True)
    key = hashlib.sha256(signature.encode()).hexdigest()
    if key in _CACHE:
        return _CACHE[key]
    connection = None
    if cache_path is not None:
        connection = sqlite3.connect(cache_path, timeout=60)
        connection.execute("CREATE TABLE IF NOT EXISTS forward (key TEXT PRIMARY KEY, value TEXT)")
        row = connection.execute("SELECT value FROM forward WHERE key=?", (key,)).fetchone()
        if row:
            connection.close()
            answer = json.loads(row[0])
            _CACHE[key] = answer
            return answer
    mm = replace(BASE_M3, **dict(zip(PARAMETERS, theta, strict=True)))
    model = MechanismModel(document, mm, RECOMMENDED_N)
    cyc = periodic(model, tolerance_m=1e-9, rtol=5e-8, atol=5e-10, fit=False)
    if cyc["status"] != "PERIODIC":
        raise ValueError(f"Synthetic truth/forward model not periodic: {cyc['status']}")
    wake = cyc["wake"]
    indices = np.arange(0, 41, 8)
    cct = wake["H_total_m"][indices]*1e6
    edges = np.linspace(0, 1, model.n+1)
    ant_weights = np.maximum(0., np.minimum(edges[1:], 1/3)-edges[:-1])
    j = model.p["dry_mass_area"]*(1/model.p["rho_s"]+wake["w"][indices]/model.p["rho_w"])
    ha = j @ ant_weights
    hp = wake["H_stroma_m"][indices]-ha
    asymmetry = (hp-2*ha)*1e6
    control = treatment(model, cyc["morning_state"], "S0", rtol=5e-8, atol=5e-10)
    treated = treatment(model, cyc["morning_state"], "S2", 2e5, 1., rtol=5e-8, atol=5e-10)
    extra = treatment_metrics(control, treated)
    if extra["status"] != "PASS":
        raise ValueError(f"Synthetic perturbation out of model domain: {extra}")
    obs = np.r_[cct, asymmetry, extra["extra60_m"]*1e6]
    answer = {"theta": theta.tolist(), "observations_um": obs.tolist(),
              "outputs_um": [cyc["H_max_m"]*1e6, cyc["overnight8h_m"]*1e6,
                             cyc["thinning4h_m"]*1e6, extra["extra60_m"]*1e6],
              "cycles": len(cyc["history"]), "D1_morning": cyc["scales_morning"]["D1"]}
    if connection:
        connection.execute("INSERT OR REPLACE INTO forward VALUES (?,?)", (key, json.dumps(answer)))
        connection.commit()
        connection.close()
    _CACHE[key] = answer
    return answer


def design_indices(design):
    return np.arange(6) if design == "A" else np.arange(12) if design == "B" else np.r_[np.arange(6), 12]


def noise_vector():
    # CCT measured separately from the hypothetical independent layer instrument.
    # If each layer's uncertainty is 2um, posterior-2*anterior has SD sqrt(5)*2um.
    return np.r_[np.full(6, 2.), np.full(6, 2*np.sqrt(5)), 2*np.sqrt(2)]


def fisher(document, theta, cache_path=None, step=.005):
    truth = cached_observations(document, theta, cache_path)
    theta = np.asarray(theta)
    jac = np.empty((13, 3))
    for i in range(3):
        plus, minus = theta.copy(), theta.copy()
        plus[i] *= np.exp(step)
        minus[i] *= np.exp(-step)
        yp = cached_observations(document, plus, cache_path)["observations_um"]
        ym = cached_observations(document, minus, cache_path)["observations_um"]
        jac[:, i] = (np.asarray(yp)-ym)/(2*step)
    result = {"truth": truth, "log_parameter_jacobian_um": jac, "designs": {}}
    for design in "ABC":
        idx = design_indices(design)
        whitened = jac[idx]/noise_vector()[idx, None]
        fim = whitened.T@whitened
        eig, vectors = np.linalg.eigh(fim)
        covariance = np.linalg.inv(fim)
        sd = np.sqrt(np.diag(covariance))
        corr = covariance/np.outer(sd, sd)
        invtheta = np.diag(1/theta)
        theta_cov = np.diag(theta)@covariance@np.diag(theta)
        theta_fim = invtheta@fim@invtheta
        theta_eigenvalues = np.linalg.eigvalsh(theta_fim)
        result["designs"][design] = {
            "FIM_log_parameters": fim, "FIM_theta": theta_fim,
            "eigenvalues_theta_FIM": theta_eigenvalues,
            "condition_number_theta_FIM": float(theta_eigenvalues[-1]/theta_eigenvalues[0]),
            "eigenvalues_log_FIM": eig, "condition_number_log_FIM": float(eig[-1]/eig[0]),
            "numerical_rank": int(np.linalg.matrix_rank(fim)),
            "CRLB_log_covariance": covariance, "CRLB_theta_covariance": theta_cov,
            "CRLB_theta_sd": np.sqrt(np.diag(theta_cov)), "correlation": corr,
            "weakest_eigenvector_log_parameters": vectors[:, 0],
            "D_opt_logdet": float(np.linalg.slogdet(fim)[1]),
        }
    return result


def profile_one(document, theta, parameter, fixed_values, design, cache_path=None):
    """Full-PDE profile: truth-centered continuation plus independent truth starts.

    The known Asimov truth must have chi2=0. Multiple nuisance minima are retained
    as optimizer trials; the smallest converged objective defines each profile point.
    """
    theta = np.asarray(theta)
    free = [i for i in range(3) if i != parameter]
    target = np.array(cached_observations(document, theta, cache_path)["observations_um"])
    idx = design_indices(design)
    sigma = noise_vector()[idx]
    lower, upper = np.log(BOUNDS[free, 0]), np.log(BOUNDS[free, 1])
    rows = []
    processing_order = sorted(fixed_values, key=lambda v: abs(np.log(v/theta[parameter])))
    for value in processing_order:
        def residual(nuisance):
            test = theta.copy()
            test[parameter] = value
            test[free] = np.exp(nuisance)
            obs = cached_observations(document, test, cache_path)["observations_um"]
            return (np.asarray(obs)[idx]-target[idx])/sigma

        def jacobian(nuisance):
            jac = np.empty((len(idx), len(free)))
            for j in range(len(free)):
                plus, minus = nuisance.copy(), nuisance.copy()
                plus[j] = min(plus[j]+.002, upper[j])
                minus[j] = max(minus[j]-.002, lower[j])
                jac[:, j] = (residual(plus)-residual(minus))/(plus[j]-minus[j])
            return jac

        starts = [np.log(theta[free])]
        if rows:
            nearest = min(rows, key=lambda r: abs(np.log(value/r["fixed_value"])))
            continuation = np.log(np.array(nearest["optimized_theta"])[free])
            if np.linalg.norm(continuation-starts[0]) > 1e-5:
                starts.insert(0, continuation)
        trials, solutions = [], []
        for seed in starts:
            try:
                optimum = least_squares(residual, seed, jac=jacobian,
                                        bounds=(lower, upper), x_scale="jac",
                                        xtol=2e-5, ftol=1e-7, gtol=2e-5, max_nfev=60)
                chi = float(np.dot(optimum.fun, optimum.fun))
                trials.append({"start_log_nuisance": seed.tolist(), "chi2": chi,
                               "success": bool(optimum.success), "nfev": optimum.nfev,
                               "optimality": float(optimum.optimality), "message": optimum.message})
                solutions.append((chi, optimum))
            except (ValueError, FloatingPointError) as exc:
                trials.append({"start_log_nuisance": seed.tolist(), "chi2": None,
                               "success": False, "message": str(exc)})
        if not solutions:
            raise ValueError(f"No feasible nuisance optimization: {trials}")
        feasible = [(chi, opt) for chi, opt in solutions if opt.success]
        chi, optimum = min(feasible or solutions, key=lambda pair: pair[0])
        best = theta.copy()
        best[parameter] = value
        best[free] = np.exp(optimum.x)
        rows.append({"fixed_value": value, "chi2": chi, "optimized_theta": best.tolist(),
                     "success": bool(optimum.success), "optimality": float(optimum.optimality),
                     "nfev": optimum.nfev, "message": optimum.message,
                     "optimizer_trials": trials})
    rows.sort(key=lambda r: r["fixed_value"])
    inside = [r["fixed_value"] for r in rows if r["chi2"] <= 3.841459]
    truth_rows = [r for r in rows if abs(r["fixed_value"]-theta[parameter]) < 1e-12]
    truth_recovered = all(r["chi2"] < 1e-6 for r in truth_rows)
    return {"design": design, "parameter": PARAMETERS[parameter], "rows": rows,
            "algorithm": "TRUTH_CENTERED_MULTISTART_FULL_PDE",
            "truth_theta": theta.tolist(), "truth_recovered": truth_recovered,
            "processing_order": processing_order, "LR95_cutoff": 3.841459,
            "grid_supported_CI": [min(inside), max(inside)] if inside else None,
            "lower_censored": bool(rows[0]["chi2"] <= 3.841459),
            "upper_censored": bool(rows[-1]["chi2"] <= 3.841459),
            "CI_interpretation": "Grid-supported interval; censored endpoints are not finite bounds. "
                                 "Multi-start mitigates local minima but is not a proof of global optimality."}


def sobol_design(power=6, seed=20261217):
    points = qmc.Sobol(d=6, scramble=True, seed=seed).random_base2(power)
    a, b = points[:, :3], points[:, 3:]

    def transform(x):
        y = np.empty_like(x)
        y[:, 0] = .2+.8*x[:, 0]
        y[:, 1] = np.exp(np.log(.05)+np.log(2/.05)*x[:, 1])
        y[:, 2] = .6+.9*x[:, 2]
        return y

    design = [transform(a), transform(b)]
    for i in range(3):
        ab = a.copy()
        ab[:, i] = b[:, i]
        design.append(transform(ab))
    return np.array(design)


def sobol_indices(values, bootstrap=256, seed=20261217):
    """Saltelli first-order and Jansen total-order, N shared randomized-QMC pairs.

    Finite-sample negatives or totals >1 are retained; no clipping/renormalization.
    """
    values = np.asarray(values)
    a, b = values[0], values[1]
    variance = np.var(np.r_[a, b], axis=0, ddof=1)
    center = np.mean(np.r_[a, b], axis=0)
    first = np.array([np.mean((b-center)*(ab-a), axis=0)/variance for ab in values[2:]])
    total = np.array([.5*np.mean((a-ab)**2, axis=0)/variance for ab in values[2:]])
    rng = np.random.default_rng(seed)
    samples = []
    if bootstrap:
        for _ in range(bootstrap):
            idx = rng.integers(0, len(a), len(a))
            samples.append(sobol_indices(values[:, idx], bootstrap=0))
    result = {"S_first": first, "S_total": total, "variance_um2": variance}
    if samples:
        result["S_first_bootstrap95"] = np.percentile([r["S_first"] for r in samples], [2.5, 97.5], axis=0)
        result["S_total_bootstrap95"] = np.percentile([r["S_total"] for r in samples], [2.5, 97.5], axis=0)
    return result
