"""SI units; positive flux points from tears to aqueous; synthetic tests are not priors."""

import numpy as np


def positive(value, name):
    """Reject missing, nonfinite or nonpositive physical inputs."""
    x = np.asarray(value, dtype=float)
    if np.any(~np.isfinite(x)) or np.any(x <= 0):
        raise ValueError(f"{name} must be finite and positive")
    return x


def blend(xi, anterior, posterior, width=0.0):
    """Dry-coordinate split at 1/3; optional tanh transition."""
    x = np.asarray(xi, dtype=float)
    if np.any(~np.isfinite(x)) or np.any((x < 0) | (x > 1)) or width < 0:
        raise ValueError("invalid depth or width")
    s = (x >= 1 / 3).astype(float) if width == 0 else (1 + np.tanh((x - 1 / 3) / width)) / 2
    return anterior * (1 - s) + posterior * s


def swelling_pressure(w, xi, a_ant, a_post, exponent, w_ref, width=0.0, family="power_law"):
    """Pi=A(xi)*(w/w_ref)^(-n), Pa; chosen family, not attributed coefficients."""
    a = blend(xi, positive(a_ant, "A_ant"), positive(a_post, "A_post"), width)
    if family == "exponential":
        return a * np.exp(-positive(exponent, "b") * positive(w, "w"))
    if family != "power_law":
        raise ValueError("unknown swelling family")
    return a * (positive(w, "w") / positive(w_ref, "w_ref")) ** -positive(exponent, "n")


def permeability(w, xi, k_ant, k_post, exponent, w_ref, width=0.0):
    """Intrinsic permeability in m^2; viscosity is applied only in Darcy flux."""
    k = blend(xi, positive(k_ant, "k_ant"), positive(k_post, "k_post"), width)
    if not np.isfinite(exponent):
        raise ValueError("invalid permeability exponent")
    return k * (positive(w, "w") / positive(w_ref, "w_ref")) ** exponent


def local_thickness(w, dry_mass_area, rho_s, rho_w):
    """dx/dxi in m, with uniform dry mass per normalized coordinate."""
    w = np.asarray(w, dtype=float)
    if np.any(~np.isfinite(w)) or np.any(w < 0):
        raise ValueError("invalid hydration")
    return positive(dry_mass_area, "dry mass") * (
        1 / positive(rho_s, "rho_s") + w / positive(rho_w, "rho_w")
    )


def kk_flux(lp, sigma, delta_p, delta_pi, pump=0.0):
    """m/s: Lp*(p_left-p_right - sigma*(pi_left-pi_right)) + pump."""
    if not all(np.isfinite(v) for v in (sigma, delta_p, delta_pi, pump)) or not 0 <= sigma <= 1:
        raise ValueError("invalid membrane input")
    return float(positive(lp, "Lp")) * (delta_p - sigma * delta_pi) + pump


def time_scales(h, mobility, storage, lp_endo, lp_epi, lambda_clear=None):
    """Physical strain storage C_epsilon [Pa^-1]; mobility=k/mu [m^2/(Pa s)]."""
    h, mobility, storage, le, la, lc = (
        float(positive(v, n))
        for v, n in zip(
            (h, mobility, storage, lp_endo, lp_epi, 1 if lambda_clear is None else lambda_clear),
            ("H", "mobility", "storage", "Lp_endo", "Lp_epi", "lambda_clear"),
            strict=True,
        )
    )
    ts, te, ta, tt = h * h * storage / mobility, h * storage / le, h * storage / la, 1 / lc
    return {
        "tau_stroma_s": ts,
        "tau_endo_s": te,
        "tau_epi_s": ta,
        "tau_tear_s": None if lambda_clear is None else tt,
        "D1": ts / te,
        "D2": None if lambda_clear is None else tt / ta,
    }


def hydration_from_pressure(pi, xi, a_ant, a_post, exponent, w_ref, width=0.0, family="power_law"):
    """Analytic inverse of the selected native swelling law."""
    a = blend(xi, positive(a_ant, "A_ant"), positive(a_post, "A_post"), width)
    pi = positive(pi, "Pi")
    e = positive(exponent, "n_or_b")
    if family == "power_law":
        return positive(w_ref, "w_ref") * (a / pi) ** (1 / e)
    if family == "exponential":
        w = np.log(a / pi) / e
        return positive(w, "inverse hydration")
    raise ValueError("unknown swelling family")


def tangent_modulus(
    w, xi, a_ant, a_post, exponent, w_ref, rho_s, rho_w, width=0.0, family="power_law"
):
    """dPsi/dtheta [Pa]; theta=rho_s*w/rho_w."""
    pi = swelling_pressure(w, xi, a_ant, a_post, exponent, w_ref, width, family)
    slope = exponent * pi if family == "exponential" else exponent * pi / positive(w, "w")
    return positive(rho_w, "rho_w") / positive(rho_s, "rho_s") * slope


def to_si(value, kind):
    """Explicit conversions: never infer whether a reported coefficient contains viscosity."""
    factors = {
        "cm2_to_m2": 1e-4,
        "uL_per_cm2_h_to_m_s": 1e-5 / 3600,
        "mPa_s_to_Pa_s": 1e-3,
        "g_cm3_to_kg_m3": 1e3,
        "um_to_m": 1e-6,
        "mmHg_to_Pa": 133.322387415,
        "cm4_per_dyn_s_to_m2_per_Pa_s": 1e-3,
        "cm_per_s_mmHg_to_m_per_Pa_s": 0.01 / 133.322387415,
    }
    if kind not in factors:
        raise ValueError("unsupported conversion")
    return float(value) * factors[kind]


def native_mobility(w, coefficient=8.63e-18, exponent=4.0):
    """Gate0R3 corrected Table3 B=k/mu [m^2/(Pa s)]; includes inverse viscosity."""
    return positive(coefficient, "mobility coefficient") * positive(w, "w") ** exponent


def multispecies_water_flux(
    lp, delta_p, sigma, delta_c, valence, logmean_c, delta_potential, rt, faraday
):
    """Leung Eq4 in left-minus-right convention; SI concentrations mol/m^3.

    No additive water pump: ionic activity acts through concentration/potential fields.
    """
    sigma, dc, z, cbar = (np.asarray(v, dtype=float) for v in (sigma, delta_c, valence, logmean_c))
    if not (sigma.shape == dc.shape == z.shape == cbar.shape):
        raise ValueError("species arrays must have identical shapes")
    if np.any((sigma < 0) | (sigma > 1)):
        raise ValueError("invalid reflection coefficient")
    if not all(np.all(np.isfinite(v)) for v in (sigma, dc, z, cbar)):
        raise ValueError("nonfinite species data")
    osmotic = -float(positive(lp, "Lp")) * float(np.sum(sigma * rt * dc))
    electric = -float(lp) * float(np.sum(sigma * z * cbar * faraday * delta_potential))
    hydro = float(lp) * delta_p
    return {
        "hydro_m_s": hydro,
        "osmotic_m_s": osmotic,
        "electric_m_s": electric,
        "net_m_s": hydro + osmotic + electric,
    }


def strain_storage(c_theta, theta):
    """C_epsilon=C_theta/(1+theta), theta=rho_s*w/rho_w; v0.5 correction."""
    return positive(c_theta, "C_theta") / (1 + positive(theta, "theta"))
