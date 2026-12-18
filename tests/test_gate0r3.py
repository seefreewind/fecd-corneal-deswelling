"""Real source-backed effective H0 cases, independent dimensional checks, and mesh evidence."""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

from cornea_model.constitutive import local_thickness, native_mobility, swelling_pressure, to_si
from cornea_model.effective_steady import grid_comparison, solve_effective
from cornea_model.steady_state import audit

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def prior():
    return json.loads((ROOT / "data/parameters_prior.json").read_text())


@pytest.fixture(scope="module")
def solutions(prior):
    return {
        s: [solve_effective(prior, nodes=n, scenario=s) for n in [51, 101, 201]]
        for s in ["H0-Open", "H0-Closed"]
    }


def test_corrected_dimensions_and_obsolete_conversion_rejected():
    # Exponents of mass, length, time: L^4/(force*time) = M^-1 L^3 T.
    force = (1, 1, -2)
    b_dim = tuple(a - b - c for a, b, c in zip((0, 4, 0), force, (0, 0, 1), strict=True))
    pa_dim = (1, -1, -2)
    darcy_b = tuple(a - b - c for a, b, c in zip((0, 2, 0), pa_dim, (0, 0, 1), strict=True))
    assert b_dim == darcy_b == (-1, 3, 1)
    assert to_si(1, "cm4_per_dyn_s_to_m2_per_Pa_s") == pytest.approx(0.01**4 / 1e-5)
    with pytest.raises(ValueError):
        to_si(1, "cm2_per_dyn_s_to_m2_per_Pa_s")
    assert native_mobility(3.45) == pytest.approx(8.63e-18 * 3.45**4, rel=1e-14, abs=0.0)


def test_gamma_and_source_discrepancy_retained(prior):
    p = prior["parameters"]
    assert p["a_ant"]["value"] == p["a_post"]["value"] == 2.41e5
    assert p["a_ant"]["audit_original_leung"]["value"] == 2.41e6
    assert p["a_ant"]["audit_original_leung"]["audit_status"] == "RECORDED_UNIT_DISCREPANCY_10X"
    pi = swelling_pressure(3.45, 0.5, 2.41e5, 2.41e5, 1.0, 3.45, family="exponential")
    assert 55 < pi / 133.322387415 < 60
    assert p["sigma_epi"]["value"] == p["sigma_epi_cl"]["value"] == 0.79


def test_real_cases_closed_overnight_and_nontrivial_profiles(solutions, prior):
    before = copy.deepcopy(prior)
    for s, rows in solutions.items():
        for r in rows:
            assert r["executed_bvp"] and r["status"] == "PASS"
            assert 500e-6 <= r["H_total_m"] <= 580e-6
            assert abs(r["delta_w"]) > 1e-3
            f = r["flux_diagnostics"]
            assert f["conservation_residual_m_s"] < 1e-10
            assert max(abs(v) for v in f["boundary_residual_m_s"]) < 1e-10
            assert np.ptp(r["q_m_s"]) < 1e-13
    assert solutions["H0-Closed"][-1]["H_total_m"] > solutions["H0-Open"][-1]["H_total_m"]
    assert solutions["H0-Open"][-1]["delta_w"] > 0
    assert solutions["H0-Closed"][-1]["delta_w"] < 0
    assert prior == before


def test_real_open_grid_meets_predeclared_tolerances(solutions):
    rows = solutions["H0-Open"]
    assert [r["initial_nodes"] for r in rows] == [51, 101, 201]
    comparisons = grid_comparison(rows)
    assert len(comparisons) == 2
    assert all(c["pass"] for c in comparisons)
    for c in comparisons:
        for k, v in c["fields"].items():
            if k != "net_q_m_s":
                assert v["relative_change"] < 1e-4
            else:
                assert v["relative_change"] < 1e-3


def test_production_dispatch_and_equal_ion_boundaries(prior, solutions):
    r = audit(prior, nodes=201)
    assert r["closure"] == "approved_v0.3" and r["status"] == "PASS"
    cl = solve_effective(prior, sigma_species="Cl")
    assert cl["H_total_m"] == pytest.approx(r["H_total_m"], rel=1e-12, abs=0.0)
    assert cl["flux_diagnostics"]["net_q_m_s"] == pytest.approx(
        r["flux_diagnostics"]["net_q_m_s"], rel=1e-12, abs=1e-20
    )
    for v in solutions["H0-Open"][-1]["time_scales"].values():
        assert v["minutes"] == pytest.approx(v["seconds"] / 60)
        assert v["hours"] == pytest.approx(v["seconds"] / 3600)


def test_real_bvp_independent_homogeneous_first_integral(prior, solutions):
    from scipy.integrate import quad

    p = {k: v["value"] for k, v in prior["parameters"].items()}
    for rows in solutions.values():
        r = rows[-1]
        q = r["flux_diagnostics"]["net_q_m_s"]

        def stiffness(w):
            return p["b"] * p["a_ant"] * np.exp(-p["b"] * w)

        def jacobian(w):
            return local_thickness(w, p["dry_mass_area"], p["rho_s"], p["rho_w"])

        a, b = r["w_front"], r["w_back"]
        q_integral = -quad(
            lambda w: native_mobility(w) * stiffness(w) / jacobian(w), a, b, epsabs=1e-20
        )[0]
        h_integral = -quad(lambda w: native_mobility(w) * stiffness(w), a, b, epsabs=1e-20)[0] / q
        assert q == pytest.approx(q_integral, rel=1e-7, abs=1e-17)
        assert r["H_stroma_m"] == pytest.approx(h_integral, rel=1e-7, abs=1e-12)
