"""Flare bolometric energy and EEI atmospheric-erosion physics.

Implements:
- Exact Planck blackbody integration over the TESS bandpass (600-1000 nm)
  following Shibayama et al. (2013) and Gunther et al. (2020).
- Earth-Equivalent Insolation (EEI) XUV flare flux and energy-limited
  hydrodynamic atmospheric escape rate (Watson+1981; Lammer+2003; Luger+2015).
"""
from __future__ import annotations

import numpy as np

# Physical constants (CGS)
H_PLANCK = 6.62607015e-27     # erg s
C_LIGHT = 2.99792458e10       # cm / s
K_BOLTZ = 1.380649e-16        # erg / K
SIGMA_SB = 5.670374419e-5     # erg cm^-2 s^-1 K^-4
R_SUN_CM = 6.957e10           # cm
L_SUN_ERG_S = 3.828e33        # erg / s
AU_CM = 1.495978707e13        # cm
G_CGS = 6.67430e-8            # cm^3 g^-1 s^-2
M_EARTH_G = 5.9722e27         # g
R_EARTH_CM = 6.371e8          # cm
M_ATM_EARTH_G = 5.15e21       # g (5.15e18 kg)
M_OCEAN_EARTH_G = 1.4e24      # g (1.4e21 kg)
SEC_PER_DAY = 86400.0
SEC_PER_GYR = 3.15576e16      # s (1e9 Julian years)


def planck_lambda_cgs(lam_cm: np.ndarray, temp_k: float) -> np.ndarray:
    """Spectral radiance B_lambda(T) in erg s^-1 cm^-2 sr^-1 cm^-1."""
    x = (H_PLANCK * C_LIGHT) / (lam_cm * K_BOLTZ * temp_k)
    x = np.clip(x, 1e-6, 700.0)
    return (2.0 * H_PLANCK * C_LIGHT**2 / lam_cm**5) / np.expm1(x)


def tess_response(lam_nm: np.ndarray) -> np.ndarray:
    """Smooth analytic approximation to the TESS instrument bandpass (Ricker+2015).

    TESS bandpass spans ~600-1000 nm with steep cut-on near 600 nm and
    silicon-CCD roll-off toward 1000-1050 nm.
    """
    cut_on = 1.0 / (1.0 + np.exp(-(lam_nm - 600.0) / 10.0))
    cut_off = 1.0 / (1.0 + np.exp((lam_nm - 980.0) / 25.0))
    return cut_on * cut_off


def tess_to_bolometric_factor(
    teff_k: float,
    r_star_rsun: float,
    t_flare_k: float = 9000.0,
) -> float:
    """Compute E_bol / ED [erg / s] via Shibayama et al. (2013) Eq. (5)-(6).

    For a flare with equivalent duration ED [s] in the TESS bandpass:
        E_bol [erg] = ED [s] * tess_to_bolometric_factor(teff_k, r_star_rsun)

    Parameters
    ----------
    teff_k : float
        Stellar effective temperature [K].
    r_star_rsun : float
        Stellar radius [R_sun].
    t_flare_k : float
        Assumed blackbody temperature of white-light flare [K] (default 9000 K).
    """
    lam_nm = np.linspace(500.0, 1150.0, 651)
    lam_cm = lam_nm * 1e-7
    resp = tess_response(lam_nm)

    b_star = planck_lambda_cgs(lam_cm, teff_k)
    b_flare = planck_lambda_cgs(lam_cm, t_flare_k)

    # Photon-counting CCD weights response by lambda / (h c), which cancels h c
    num = np.trapezoid(resp * lam_cm * b_star, lam_cm)
    den = np.trapezoid(resp * lam_cm * b_flare, lam_cm)
    band_ratio = num / den

    r_cm = r_star_rsun * R_SUN_CM
    # L_flare_bol / (delta_F / F_star) = pi * R_star^2 * sigma_SB * T_flare^4 * band_ratio
    return float(np.pi * (r_cm**2) * SIGMA_SB * (t_flare_k**4) * band_ratio)


def ed_to_bolometric_energy(
    ed_sec: float | np.ndarray,
    teff_k: float,
    r_star_rsun: float,
    t_flare_k: float = 9000.0,
) -> float | np.ndarray:
    """Convert TESS equivalent duration [s] to bolometric flare energy [erg]."""
    factor = tess_to_bolometric_factor(teff_k, r_star_rsun, t_flare_k=t_flare_k)
    return ed_sec * factor


def eei_flare_xuv_flux(
    mean_bol_luminosity_erg_s: float,
    a_eei_au: float,
    f_xuv: float = 0.15,
) -> float:
    """Time-averaged flare XUV flux [erg cm^-2 s^-1] at the EEI orbit a_eei_au.

    Parameters
    ----------
    mean_bol_luminosity_erg_s : float
        Time-averaged bolometric flare power <L_flare,bol> [erg / s].
    a_eei_au : float
        Earth-Equivalent Insolation semi-major axis [AU].
    f_xuv : float
        Fraction of bolometric flare energy emitted in XUV (Osten & Wolk 2015).
    """
    if a_eei_au <= 0.0:
        raise ValueError("a_eei_au must be positive")
    a_cm = a_eei_au * AU_CM
    return float(f_xuv * mean_bol_luminosity_erg_s / (4.0 * np.pi * a_cm**2))


def energy_limited_escape_rate(
    f_xuv_erg_cm2_s: float,
    efficiency: float = 0.15,
    m_planet_mearth: float = 1.0,
    r_planet_rearth: float = 1.0,
) -> dict[str, float]:
    """Energy-limited hydrodynamic escape rate for a terrestrial exoplanet.

    Returns mass-loss rate in:
    - g_per_s
    - earth_atm_per_gyr (units of modern Earth atmosphere mass 5.15e21 g per Gyr)
    - earth_oceans_per_gyr (units of 1 Earth ocean 1.4e24 g per Gyr)
    """
    m_p = m_planet_mearth * M_EARTH_G
    r_p = r_planet_rearth * R_EARTH_CM
    mdot_g_s = (efficiency * np.pi * (r_p**3) * f_xuv_erg_cm2_s) / (G_CGS * m_p)
    mdot_g_gyr = mdot_g_s * SEC_PER_GYR
    return {
        "g_per_s": float(mdot_g_s),
        "earth_atm_per_gyr": float(mdot_g_gyr / M_ATM_EARTH_G),
        "earth_oceans_per_gyr": float(mdot_g_gyr / M_OCEAN_EARTH_G),
    }


def classify_erosion_risk(
    rate_e34_per_day: float,
    earth_atm_per_gyr: float,
    is_upper_limit: bool = False,
) -> str:
    """Assign an HWO atmospheric-retention risk tier based on flare XUV erosion
    and Tilley+2019 ozone-depletion flare rate at E >= 1e34 erg.

    Tiers:
    - HIGH: flare rate >= 0.1 / day at E>=1e34 erg (Tilley+2019 ozone-depletion zone)
            OR flare-driven escape >= 10 Earth atmospheres / Gyr.
    - MODERATE: flare rate >= 0.01 / day at E>=1e34 erg OR escape >= 1 Earth atm / Gyr.
    - LOW: detected flare activity below MODERATE thresholds.
    - QUIET_UPPER_LIMIT: zero confirmed flares detected; only upper limit constrained.
    """
    if is_upper_limit:
        return "QUIET_UPPER_LIMIT"
    if rate_e34_per_day >= 0.1 or earth_atm_per_gyr >= 10.0:
        return "HIGH"
    if rate_e34_per_day >= 0.01 or earth_atm_per_gyr >= 1.0:
        return "MODERATE"
    return "LOW"
