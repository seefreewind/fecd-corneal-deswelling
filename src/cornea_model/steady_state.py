"""Direct-prior BVP audit; never fills missing priors or adjusts them to meet a target."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp

from cornea_model.constitutive import (
    hydration_from_pressure,
    tangent_modulus,
    strain_storage,
    local_thickness,
    permeability,
    swelling_pressure,
    time_scales,
)

REQUIRED = (
    "dry_mass_area",
    "rho_s",
    "rho_w",
    "mu",
    "a_ant",
    "a_post",
    "n",
    "w_ref",
    "k_ant",
    "k_post",
    "m",
    "lp_epi",
    "lp_endo",
    "sigma_epi",
    "sigma_endo",
    "pump",
    "p_load",
    "p_tear",
    "p_aqueous",
    "pi_tear",
    "pi_aqueous",
    "nonstromal_thickness",
)


def audit(document, nodes=121):
    """Return BLOCKED_MISSING_PRIORS, FAILED_*, or PASS without changing input."""
    if document.get("effective_closure", {}).get("id") == "approved_v0.3":
        from cornea_model.effective_steady import solve_effective

        return solve_effective(document, nodes=nodes)
    entries = document["parameters"]
    family = document.get("swelling_law", {}).get("family", "power_law")
    required = tuple("b" if k == "n" and family == "exponential" else k for k in REQUIRED)
    missing = [k for k in required if k not in entries or entries[k]["value"] is None]
    out = {
        "status": "BLOCKED_MISSING_PRIORS",
        "missing_parameters": missing,
        "H0_m": None,
        "w0": None,
        "hydration_gradient": None,
        "flux_diagnostics": None,
        "time_scales": None,
        "note": "null means unavailable, never zero or physiological success",
    }
    if (
        document.get("source_model_requirements", {}).get("status")
        == "BLOCKED_SOURCE_MODEL_INCOMPATIBILITY"
    ):
        return {
            **out,
            "status": "BLOCKED_SOURCE_MODEL_INCOMPATIBILITY",
            "required_physics": document["source_model_requirements"]["required"],
        }
    if missing:
        return out
    if family not in ("power_law", "exponential"):
        return {**out, "status": "BLOCKED_NATIVE_LAW"}
    if document.get("pressure_convention", {}).get("status") == "PENDING_PRESSURE_CONVENTION":
        return {**out, "status": "BLOCKED_PRESSURE_CONVENTION"}
    p = {k: entries[k]["value"] for k in required}
    p["lambda_clear"] = entries.get("lambda_clear", {}).get("value")
    p["n"] = p.get("b") if family == "exponential" else p["n"]
    x = np.linspace(0, 1, nodes)

    # Continuous pressure-potential state avoids artificial w continuity at a material jump.
    def hydration(xi, psi):
        return hydration_from_pressure(
            p["p_load"] - psi, xi, p["a_ant"], p["a_post"], p["n"], p["w_ref"], 0.02, family
        )

    def ode(xi, y):
        w = hydration(xi, y[0])
        j = local_thickness(w, p["dry_mass_area"], p["rho_s"], p["rho_w"])
        k = permeability(w, xi, p["k_ant"], p["k_post"], p["m"], p["w_ref"], 0.02)
        return np.vstack((-p["mu"] * j * y[1] / k, np.zeros_like(xi)))

    def components(psi0, psi1):
        epi_h = p["lp_epi"] * (p["p_tear"] - psi0)
        epi_o = -p["lp_epi"] * p["sigma_epi"] * p["pi_tear"]
        end_h = p["lp_endo"] * (psi1 - p["p_aqueous"])
        end_o = p["lp_endo"] * p["sigma_endo"] * p["pi_aqueous"]
        return epi_h, epi_o, end_h, end_o

    def bc(ya, yb):
        a, b, c, d = components(ya[0], yb[0])
        return np.array([ya[1] - (a + b), yb[1] - (c + d + p["pump"])])

    try:
        guess = np.vstack(
            (
                p["p_load"]
                - swelling_pressure(
                    p["w_ref"], x, p["a_ant"], p["a_post"], p["n"], p["w_ref"], 0.02, family
                ),
                np.zeros_like(x),
            )
        )
        sol = solve_bvp(ode, bc, x, guess, tol=1e-7, max_nodes=3000)
        if not sol.success:
            return {**out, "status": "FAILED_SOLVER", "solver_message": sol.message}
        w = hydration(x, sol.sol(x)[0])
        h = float(np.trapezoid(local_thickness(w, p["dry_mass_area"], p["rho_s"], p["rho_w"]), x))
        total = h + p["nonstromal_thickness"]
        a, b, c, d = components(sol.y[0, 0], sol.y[0, -1])
        residual = bc(sol.y[:, 0], sol.y[:, -1])
        flux = {
            "epi_hydro_m_s": a,
            "epi_osmotic_m_s": b,
            "endo_hydro_m_s": c,
            "endo_osmotic_m_s": d,
            "endo_pump_m_s": p["pump"],
            "epi_net_m_s": a + b,
            "endo_net_m_s": c + d + p["pump"],
            "residual_m_s": residual.tolist(),
        }
        # Homogeneous reference approximation explicitly labeled; not a fitted time constant.
        storage = 1 / tangent_modulus(
            p["w_ref"],
            0.5,
            p["a_ant"],
            p["a_post"],
            p["n"],
            p["w_ref"],
            p["rho_s"],
            p["rho_w"],
            0.02,
            family,
        )
        mobility = (
            permeability(p["w_ref"], 0.5, p["k_ant"], p["k_post"], p["m"], p["w_ref"], 0.02)
            / p["mu"]
        )
        bounds = document.get("reference_cornea", {}).get(
            "total_thickness_range_m", [500e-6, 580e-6]
        )
        status = "PASS" if bounds[0] <= total <= bounds[1] else "FAILED_THICKNESS"
        if np.max(np.abs(residual)) > 1e-10 or abs(a + b - c - d - p["pump"]) > 1e-10:
            status = "FAILED_FLUX_CLOSURE"
        return {
            **out,
            "status": status,
            "H0_m": total,
            "H_stroma_m": h,
            "nonstromal_thickness_m": p["nonstromal_thickness"],
            "w_front": float(w[0]),
            "w_back": float(w[-1]),
            "w_mean_dry_coordinate": float(np.trapezoid(w, x)),
            "initial_nodes": nodes,
            "xi": x.tolist(),
            "w0": w.tolist(),
            "hydration_gradient": np.gradient(w, x).tolist(),
            "flux_diagnostics": flux,
            "time_scales": time_scales(
                h, mobility, strain_storage(storage, p["rho_s"]*p["w_ref"]/p["rho_w"]),
                p["lp_endo"], p["lp_epi"], p["lambda_clear"]
            ),
        }
    except (ValueError, FloatingPointError) as exc:
        return {**out, "status": "FAILED_DOMAIN", "error": str(exc)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--prior", default="data/parameters_prior.json")
    parser.add_argument("--output", default="reports/steady_state_diagnostics.json")
    args = parser.parse_args()
    result = audit(json.loads(Path(args.prior).read_text()))
    Path(args.output).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(result["status"])
