"""Real transient Gate 1 checks; synthetic tests explicitly separated."""

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from cornea_model.constitutive import local_thickness, native_mobility
from cornea_model.phase1_audit import circadian, verification
from cornea_model.transient import FiniteVolume, initial_from_bvp, integrate

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def audited():
    doc = json.loads((ROOT / "data/parameters_prior.json").read_text())
    return doc, verification(doc)


@pytest.mark.parametrize("index", [0, 1])
def test_real_long_time_return(audited, index):
    _, (v, trajectories, _, _) = audited
    assert v["steady_returns"][index]["pass"]
    r = list(trajectories.values())[index]
    assert np.max(abs(r["w"][-1] - r["w"][0])) > 0.1
    assert max(v["steady_returns"][index]["relative_errors"].values()) < 1e-4


def test_real_mass_conservation_independent_quadrature(audited):
    _, (v, tr, _, _) = audited
    assert v["mass_conservation"]["pass"]
    q = v["mass_conservation"]["independent_flux_quadrature"]
    assert q["8"]["max_difference_from_integrated_state_m"] < 1e-10
    assert q["order4_vs8_difference_m"] < 1e-12
    assert np.ptp(tr["grid_80"]["H_stroma_m"]) > 1e-5


@pytest.mark.parametrize("quantity", ["H8_m", "H12_m", "thinning4_m", "w_front_12", "w_back_12"])
def test_real_spatial_order(audited, quantity):
    _, (v, _, _, _) = audited
    assert 1.8 < v["space_orders"][quantity]["p_obs"] < 2.2
    assert v["space_orders"][quantity]["fine_relative_change"] < 1e-4


def test_real_temporal_tolerance_convergence(audited):
    _, (v, _, _, _) = audited
    assert all(row["pass"] for row in v["time_changes"])
    assert v["pass"]


def test_synthetic_five_exact_pulses(audited):
    _, (v, tr, _, _) = audited
    p = v["synthetic_pulses"]
    assert p["label"] == "SYNTHETIC_VERIFICATION_ONLY"
    assert len(p["events"]) == 6
    for e, (t, amp) in zip(p["events"][1:], p["pulses_s_Pa"], strict=True):
        assert e["time_s"] == t
        assert abs(e["u_plus_Pa"] - e["u_minus_Pa"] - amp) < 1e-10
        idx = np.flatnonzero(tr["synthetic_pulses"]["t_s"] == t)[0]
        assert tr["synthetic_pulses"]["u_Pa"][idx] == e["u_plus_Pa"]
    assert p["max_event_error_Pa"] < 1e-10
    assert p["mass_max_m"] < 1e-10
    assert p["independent_flux_quadrature"]["8"]["max_difference_from_integrated_state_m"] < 1e-10


def test_synthetic_lactate_interface_conservative(audited):
    _, (v, _, _, _) = audited
    r = v["synthetic_lactate"]
    assert r["nontrivial_change_w"] > 1e-3
    assert r["max_mass_residual_m"] < 1e-10
    assert r["independent_flux_quadrature"]["8"]["max_difference_from_integrated_state_m"] < 1e-10


def test_harmonic_faces_and_half_cell_membranes(audited):
    d, (_, _, opened, _) = audited
    m = FiniteVolume(d, 40)
    w = initial_from_bvp(m, opened)
    w[20:] += 0.2  # SYNTHETIC_VERIFICATION_ONLY, sharp hydration contrast.
    q, surfaces, dpi = m.flux(w, 0, "H0-Open")
    p = m.p
    dd = native_mobility(w, p["mobility_coefficient"]) / local_thickness(
        w, p["dry_mass_area"], p["rho_s"], p["rho_w"])
    psi = p["p_load"] - m.pi(w, m.x)
    expected = -(2*dd[19]*dd[20]/(dd[19]+dd[20]))*(psi[20]-psi[19])/m.dx
    assert q[20] == pytest.approx(expected, rel=1e-14)
    assert q[0] == pytest.approx(p["lp_epi"]*(p["p_tear"]-surfaces[0]-m.sigma*dpi))
    assert q[-1] == pytest.approx(p["lp_endo"]*(surfaces[1]-p["p_aqueous"])+m.pump)


@pytest.mark.parametrize("bad", [0., -1., float("nan"), 1000.])
def test_domain_failure_is_explicit(audited, bad):
    d, (_, _, opened, _) = audited
    m = FiniteVolume(d, 40)
    w = initial_from_bvp(m, opened)
    w[10] = bad
    r = integrate(m, w, 100, [(0, "H0-Open")])
    assert r["status"] == "FAILED_DOMAIN"
    assert r["message"]


def test_solver_failure_retains_context(audited, monkeypatch):
    d, (_, _, opened, _) = audited
    m = FiniteVolume(d, 40)
    w = initial_from_bvp(m, opened)

    def failed(*args, **kwargs):
        return SimpleNamespace(success=False, message="synthetic solver failure", nfev=1,
                               njev=1, nlu=1, t=np.array([0., 1.]),
                               y=np.column_stack([np.r_[w, 0.], np.r_[w, 0.]]))

    monkeypatch.setattr("cornea_model.transient.solve_ivp", failed)
    r = integrate(m, w, 100, [(0, "H0-Open")])
    assert r["status"] == "FAILED_SOLVER"
    assert r["last_time_s"] == 1.
    assert len(r["last_state"]) == m.n+1


def test_periodic_health_forward_only(audited):
    d, (_, _, opened, _) = audited
    r, _ = circadian(d, opened)
    assert r["bounded_periodic"]
    assert r["days"][-1]["same_phase_max_change_m"] < 1e-8
    assert r["H_max_m"] > r["H_min_m"]
    assert r["overnight8h_m"] > 0
    assert r["thinning4h_m"] > r["thinning1h_m"] > 0
    assert r["M0_simulation_only"]["data_source"].startswith("SIMULATION")


def test_synthetic_endpoint_pulses_and_right_continuity(audited):
    d, (_, _, opened, _) = audited
    m = FiniteVolume(d, 40)
    r = integrate(m, initial_from_bvp(m, opened), 10., [(0, "H0-Open")],
                  pulses=[(0., 100.), (10., 50.)], lambda_clear=0.1,
                  output_times=[0., 5., 10.])
    assert r["status"] == "PASS"
    assert r["u_Pa"][0] == 100.
    assert r["u_Pa"][-1] == pytest.approx(100*np.exp(-1)+50, abs=1e-12)
    assert r["event_log"][-1]["u_minus_Pa"] == pytest.approx(100*np.exp(-1))
    assert max(abs(r["mass_residual_m"])) < 1e-10
