"""Approved v0.3 water-only steady BVP. No parameter calibration or transient integration."""

import numpy as np
from scipy.integrate import simpson, solve_bvp

from cornea_model.constitutive import local_thickness, native_mobility, strain_storage, time_scales


def solve_effective(document, nodes=201, scenario="H0-Open", sigma_species="Na"):
    """Solve dimensionless pressure and flux states; retain failures and raw outputs."""
    if document.get("effective_closure", {}).get("id") != "approved_v0.3":
        raise ValueError("v0.3 closure not authorized")
    p = {k: v["value"] for k, v in document["parameters"].items()}
    sc = document["effective_closure"]["scenarios"][scenario]
    sigma = document["source_membrane_coefficients"]["epi"][sigma_species]["value"]
    dpi = p["R"] * p["T"] * (sc["CT_mOsm_L"] - sc["CA_mOsm_L"])
    gamma, b = p["a_ant"], p["b"]
    ps, qs = 1e4, 1e-8  # Numerical state scaling only; no physical parameter change.
    x = np.linspace(0.0, 1.0, nodes)

    def hydration(u):
        pi = p["p_load"] - ps * u
        if np.any(pi <= 0) or np.any(pi >= gamma):
            raise ValueError("iterate outside positive hydration domain")
        return np.log(gamma / pi) / b

    def ode(xi, y):
        w = hydration(y[0])
        j = local_thickness(w, p["dry_mass_area"], p["rho_s"], p["rho_w"])
        mobility = native_mobility(w, p["mobility_coefficient"])
        return np.vstack((-j * qs * y[1] / (mobility * ps), np.zeros_like(xi)))

    def terms(psi0, psi1):
        return {
            "epi_hydro_m_s": p["lp_epi"] * (p["p_tear"] - psi0),
            "epi_osmotic_m_s": -p["lp_epi"] * sigma * dpi,
            "epi_pump_m_s": 0.0,
            "endo_hydro_m_s": p["lp_endo"] * (psi1 - p["p_aqueous"]),
            "endo_osmotic_separate_m_s": 0.0,
            "endo_pump_m_s": p["pump"],
        }

    def bc(a, z):
        t = terms(ps * a[0], ps * z[0])
        return np.array(
            [
                a[1] - (t["epi_hydro_m_s"] + t["epi_osmotic_m_s"]) / qs,
                z[1] - (t["endo_hydro_m_s"] + t["endo_pump_m_s"]) / qs,
            ]
        )

    try:
        guess = np.vstack(
            (
                np.full_like(x, (p["p_load"] - gamma * np.exp(-b * p["w_ref"])) / ps),
                np.zeros_like(x),
            )
        )
        sol = solve_bvp(ode, bc, x, guess, tol=1e-9, bc_tol=1e-10, max_nodes=10000)
        if not sol.success:
            return {"status": "FAILED_SOLVER", "executed_bvp": True, "message": sol.message}
        y = sol.sol(x)
        w = hydration(y[0])
        psi = ps * y[0]
        q = qs * y[1]
        j = local_thickness(w, p["dry_mass_area"], p["rho_s"], p["rho_w"])
        hs = float(simpson(j, x=x))
        total = hs + p["nonstromal_thickness"]
        f = terms(psi[0], psi[-1])
        qe = f["epi_hydro_m_s"] + f["epi_osmotic_m_s"]
        qn = f["endo_hydro_m_s"] + f["endo_pump_m_s"]
        f.update(
            epi_net_m_s=qe,
            endo_net_m_s=qn,
            net_q_m_s=float(np.mean(q)),
            conservation_residual_m_s=abs(qe - qn),
            boundary_residual_m_s=[float(q[0] - qe), float(q[-1] - qn)],
        )
        mobility = native_mobility(w, p["mobility_coefficient"])
        c = p["rho_s"] / p["rho_w"] / (b * gamma * np.exp(-b * w))
        ceff = float(simpson(c * j, x=x) / hs)
        beff = float(hs / simpson(j / mobility, x=x))
        eps = float(simpson(strain_storage(c, p["rho_s"]*w/p["rho_w"]) * j, x=x) / hs)
        legacy = time_scales(hs, beff, ceff, p["lp_endo"], p["lp_epi"], p.get("lambda_clear"))
        scales = time_scales(hs, beff, eps, p["lp_endo"], p["lp_epi"], p.get("lambda_clear"))
        times = {
            k: {"seconds": v, "minutes": v / 60, "hours": v / 3600}
            for k, v in scales.items()
            if k.startswith("tau_") and v is not None
        }
        bounds = document["reference_cornea"]["total_thickness_range_m"]
        thickness_ok = bounds[0] <= total <= bounds[1]
        flux_ok = max(abs(qe - qn), abs(q[0] - qe), abs(q[-1] - qn)) < 1e-10
        return {
            "status": "PASS" if thickness_ok and flux_ok else "FAILED_RAW_PRIOR",
            "executed_bvp": True,
            "scenario": scenario,
            "closure": "approved_v0.3",
            "initial_nodes": nodes,
            "adaptive_nodes": len(sol.x),
            "max_scaled_ode_residual": float(np.max(sol.rms_residuals)),
            "thickness_gate_pass": thickness_ok,
            "flux_gate_pass": bool(flux_ok),
            "H_stroma_m": hs,
            "H_nonstromal_m": p["nonstromal_thickness"],
            "H_total_m": total,
            "H0_m": total,
            "w_front": float(w[0]),
            "w_back": float(w[-1]),
            "w_mean_dry_coordinate": float(simpson(w, x=x)),
            "w_mean_spatial": float(simpson(w * j, x=x) / hs),
            "delta_w": float(w[-1] - w[0]),
            "xi": x.tolist(),
            "w0": w.tolist(),
            "hydration_gradient": np.gradient(w, x).tolist(),
            "psi_Pa": psi.tolist(),
            "q_m_s": q.tolist(),
            "sigma_species": sigma_species,
            "sigma_epi_eff": sigma,
            "delta_pi_tear_Pa": dpi,
            "flux_diagnostics": f,
            "time_scales": times,
            "legacy_Ctheta_scales": legacy,
            "physical_strain_storage_Pa_inverse": eps,
            "D1": scales["D1"],
            "D2": scales["D2"],
            "effective_mobility_m2_Pa_s": beff,
            "effective_storage_Pa_inverse": eps,
            "legacy_Ctheta_storage_Pa_inverse": ceff,
        }
    except (ValueError, FloatingPointError) as exc:
        return {"status": "FAILED_DOMAIN", "executed_bvp": True, "message": str(exc)}


def grid_comparison(results):
    """Compare physical outputs, using the declared near-zero flux absolute tolerance."""
    comparisons = []
    for a, b in zip(results, results[1:]):
        fields = {}
        for name in ["H_stroma_m", "w_front", "w_back", "net_q_m_s"]:
            va = a["flux_diagnostics"][name] if name == "net_q_m_s" else a[name]
            vb = b["flux_diagnostics"][name] if name == "net_q_m_s" else b[name]
            delta = abs(vb - va)
            relative = delta / abs(vb) if vb else None
            limit = 1e-3 if name == "net_q_m_s" else 1e-4
            passed = (
                (delta < 1e-13 if abs(vb) <= 1e-12 else relative < limit)
                if name == "net_q_m_s"
                else relative < limit
            )
            fields[name] = {"absolute_change": delta, "relative_change": relative, "pass": passed}
        comparisons.append(
            {
                "from_N": a["initial_nodes"],
                "to_N": b["initial_nodes"],
                "fields": fields,
                "pass": all(v["pass"] for v in fields.values()),
            }
        )
    return comparisons
