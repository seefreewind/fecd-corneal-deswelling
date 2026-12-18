"""Algebraic/synthetic checks are explicitly distinct from physiological validation."""

import json
from pathlib import Path

import numpy as np
import pytest

from cornea_model.constitutive import (
    blend,
    kk_flux,
    local_thickness,
    permeability,
    swelling_pressure,
    time_scales,
)
from cornea_model.steady_state import audit

ROOT = Path(__file__).resolve().parents[1]


def test_swelling_stability_and_depth():
    assert swelling_pressure(2, 0, 8, 4, 2, 1) == 2
    assert swelling_pressure(2, 1, 8, 4, 2, 1) == 1
    assert swelling_pressure(3, 0, 8, 4, 2, 1) < swelling_pressure(2, 0, 8, 4, 2, 1)
    assert blend(1 / 3, 2, 4, 0.02) == 3


def test_dry_mass_and_global_water_balance():
    x = np.linspace(0, 1, 101)
    w = 1 + x
    h = np.trapezoid(local_thickness(w, 2, 4, 2), x)
    assert h == pytest.approx(2)
    # Uniform increment: exact integrated water-volume gain is M/rho_w * delta_w.
    dh = np.trapezoid(local_thickness(w + 0.1, 2, 4, 2), x) - h
    assert dh == pytest.approx(0.1)


def test_permeability_and_membrane_signs():
    assert permeability(2, 1, 3, 6, 2, 1) == 24
    assert kk_flux(2, 1, 0, 3) == -6
    assert kk_flux(2, 0, 3, 100, 1) == 7
    assert kk_flux(2, 1, 3, 3) == 0


@pytest.mark.parametrize("bad", [0, -1, np.nan, np.inf])
def test_invalid_physical_values_rejected(bad):
    with pytest.raises(ValueError):
        swelling_pressure(bad, 0, 8, 4, 2, 1)


def test_scales_dimensionless_ratios():
    s = time_scales(2, 4, 3, 5, 6, 7)
    assert s["D1"] == pytest.approx(2 * 5 / 4)
    assert s["D2"] == pytest.approx((1 / 7) / (2 * 3 / 6))


def test_missing_priors_are_blocking_not_fake_steady_state():
    prior = {"parameters": {}}  # Deliberately incomplete fixture, not the evolving source registry.
    before = json.dumps(prior, sort_keys=True)
    result = audit(prior)
    assert result["status"] == "BLOCKED_MISSING_PRIORS"
    assert "dry_mass_area" in result["missing_parameters"]
    assert result["H0_m"] is None and result["flux_diagnostics"] is None
    assert json.dumps(prior, sort_keys=True) == before


def test_evidence_schema_and_no_invented_curves():
    prior = json.loads((ROOT / "data/parameters_prior.json").read_text())
    clinical = json.loads((ROOT / "data/clinical_benchmarks.json").read_text())
    records = list(prior["parameters"].values())
    for study in clinical["studies"]:
        assert study["local_csv"] is None
        assert study["curve_status"] == "PENDING_DIGITIZATION"
        records.extend(study["metrics"].values())
    for e in records:
        assert {
            "value",
            "unit",
            "range_or_uncertainty",
            "source_citation",
            "verification_status",
        } <= e.keys()
        assert e["verification_status"] in {
            "CONFIRMED_FROM_SUMMARY",
            "LITERATURE_STANDARD",
            "NEEDS_PDF_VERIFICATION",
        }


def test_manufactured_constant_state_and_preserved_thickness_failure():
    # Dimensionally consistent synthetic values, explicitly NOT literature/healthy-eye priors.
    from cornea_model.steady_state import REQUIRED

    p = dict.fromkeys(REQUIRED, 1.0)
    p.update(
        dry_mass_area=2.7e-4,
        rho_s=1.0,
        rho_w=1.0,
        a_ant=1.0,
        a_post=1.0,
        w_ref=1.0,
        n=1.0,
        m=0.0,
        pump=0.0,
        p_load=0.0,
        p_tear=-1.0,
        p_aqueous=-1.0,
        pi_tear=0.0,
        pi_aqueous=0.0,
        sigma_epi=0.0,
        sigma_endo=0.0,
        nonstromal_thickness=0.0,
    )
    document = {"parameters": {k: {"value": v} for k, v in p.items()}}
    result = audit(document)
    assert result["status"] == "PASS"
    assert result["H0_m"] == pytest.approx(540e-6)
    assert np.allclose(result["w0"], 1)
    assert np.allclose(result["flux_diagnostics"]["residual_m_s"], 0)
    document["parameters"]["dry_mass_area"]["value"] = 1e-4
    failed = audit(document)
    assert failed["status"] == "FAILED_THICKNESS"
    assert failed["H0_m"] == pytest.approx(200e-6)
    assert failed["flux_diagnostics"] is not None
    assert document["parameters"]["dry_mass_area"]["value"] == 1e-4


def test_exponential_native_law_inverse_and_tangent():
    from cornea_model.constitutive import hydration_from_pressure, tangent_modulus

    w = np.array([1.0, 2.0, 3.0])
    pi = swelling_pressure(w, 0.5, 20, 20, 0.7, 1, family="exponential")
    assert np.all(np.diff(pi) < 0)
    assert np.allclose(pi, 20 * np.exp(-0.7 * w))
    assert np.allclose(hydration_from_pressure(pi, 0.5, 20, 20, 0.7, 1, family="exponential"), w)
    assert np.allclose(
        tangent_modulus(w, 0.5, 20, 20, 0.7, 1, 2, 4, family="exponential"), 2 * 0.7 * pi
    )
    with pytest.raises(ValueError):
        hydration_from_pressure(21, 0.5, 20, 20, 0.7, 1, family="exponential")


def test_si_conversions_distinguish_mobility_and_intrinsic_permeability():
    from cornea_model.constitutive import to_si

    assert to_si(0.719, "mPa_s_to_Pa_s") == pytest.approx(0.000719)
    assert to_si(0.994, "g_cm3_to_kg_m3") == pytest.approx(994)
    assert to_si(1, "cm2_to_m2") == pytest.approx(1e-4)
    # dyn=1e-5 N: cm^4/(dyn s) = 1e-3 m^2/(Pa s).
    mobility = to_si(1, "cm4_per_dyn_s_to_m2_per_Pa_s")
    assert mobility == pytest.approx(1e-3)
    assert mobility * 0.000719 == pytest.approx(7.19e-7)  # k = mobility*mu
    assert to_si(1, "cm_per_s_mmHg_to_m_per_Pa_s") * 133.322387415 == pytest.approx(0.01)


@pytest.mark.parametrize("family", ["power_law", "exponential"])
def test_synthetic_bvp_grid_refinement(family):
    from cornea_model.steady_state import REQUIRED

    p = dict.fromkeys(REQUIRED, 1.0)
    p.update(
        dry_mass_area=2.7e-4,
        rho_s=1.0,
        rho_w=1.0,
        a_ant=np.e,
        a_post=np.e,
        w_ref=1.0,
        n=1.0,
        b=1.0,
        m=0.0,
        pump=0.0,
        p_load=0.0,
        p_tear=-1.0,
        p_aqueous=-1.0,
        pi_tear=0.0,
        pi_aqueous=0.0,
        sigma_epi=0.0,
        sigma_endo=0.0,
        nonstromal_thickness=0.0,
    )
    if family == "power_law":
        p.update(a_ant=1.0, a_post=1.0)
    doc = {
        "swelling_law": {"family": family},
        "parameters": {k: {"value": v} for k, v in p.items()},
    }
    coarse, fine = audit(doc, nodes=31), audit(doc, nodes=241)
    assert coarse["status"] == fine["status"] == "PASS"
    assert abs(coarse["H_stroma_m"] - fine["H_stroma_m"]) < 1e-12
    assert (
        abs(coarse["flux_diagnostics"]["epi_net_m_s"] - fine["flux_diagnostics"]["epi_net_m_s"])
        < 1e-12
    )


def test_clearance_not_required_for_tissue_times():
    s = time_scales(2, 4, 3, 5, 6)
    assert s["tau_endo_s"] > 0
    assert s["tau_tear_s"] is None and s["D2"] is None
