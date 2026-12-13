"""Permanent pytest regression suite for HWO Tier-1 TESS Flare Census.

Every bug caught during pre-unblinding development & null swarming is locked
here as a permanent regression test.
"""
from __future__ import annotations

import numpy as np
import pytest

from hwo_flares.catalog import deduplicate_spoc_products, extract_tic_id
from hwo_flares.physics import (
    tess_to_bolometric_factor,
    ed_to_bolometric_energy,
    eei_flare_xuv_flux,
    energy_limited_escape_rate,
    classify_erosion_risk,
)
from hwo_flares.preprocess import robust_diff_sigma, split_into_chunks, LightCurveChunk
from hwo_flares.detectors import (
    fred_profile,
    detect_flares_model_a,
    detect_flares_model_b,
)
from hwo_flares.ffd import (
    CompletenessCurve,
    fit_logistic_completeness,
    fit_bayesian_ffd,
    fit_hierarchical_population_alpha,
)


def _synth_chunk(
    n: int = 2160,
    sigma: float = 2e-4,
    seed: int = 42,
    spot_amp: float = 0.0,
) -> LightCurveChunk:
    rng = np.random.default_rng(seed)
    dt = 2.0 / 1440.0
    t = 2000.0 + np.arange(n, dtype=np.float64) * dt
    f = rng.normal(0.0, sigma, size=n)
    if spot_amp > 0:
        f += spot_amp * np.sin(2.0 * np.pi * t / 2.3)
    return LightCurveChunk(
        sector=1,
        chunk_id=0,
        time=t,
        flux=f,
        flux_err=np.full(n, sigma),
        sigma_mad=robust_diff_sigma(f),
        dt_median_days=dt,
        duration_days=float(t[-1] - t[0]),
    )


def test_extract_tic_id_html_and_plain():
    raw = '<a href=https://exoplanetarchive.ipac.caltech.edu/overview/TIC 393844873" target=_blank>TIC 393844873</a>'
    assert extract_tic_id(raw) == "393844873"
    assert extract_tic_id("441420236") == "441420236"


def test_deduplicate_spoc_products_regression():
    """Regression: MAST returned duplicate sector 55 entries for TIC 27533341 and non-_lc.fits."""
    rows = [
        {"target_name": "27533341", "sequence_number": 55, "t_exptime": 120.0, "obs_id": "a", "dataURL": "mast:TESS/product/s0055_v1_lc.fits"},
        {"target_name": "27533341", "sequence_number": 55, "t_exptime": 120.0, "obs_id": "b", "dataURL": "mast:TESS/product/s0055_v2_lc.fits"},
        {"target_name": "27533341", "sequence_number": 55, "t_exptime": 120.0, "obs_id": "c", "dataURL": "mast:TESS/product/s0055_dvt.fits"},
        {"target_name": "27533341", "sequence_number": 14, "t_exptime": 20.0, "obs_id": "d", "dataURL": "mast:TESS/product/s0014_fast_lc.fits"},
    ]
    out = deduplicate_spoc_products(rows)
    assert "27533341" in out
    assert len(out["27533341"]) == 1
    assert out["27533341"][0]["sector"] == 55
    assert out["27533341"][0]["dataURL"].endswith("v2_lc.fits")


def test_shibayama_physics_scaling():
    """Verify R_star^2 scaling, Teff monotonicity, and EEI 1/a^2 flux scaling."""
    f1 = tess_to_bolometric_factor(5778.0, 1.0)
    f2 = tess_to_bolometric_factor(5778.0, 2.0)
    assert np.isclose(f2 / f1, 4.0, rtol=1e-6)
    # Hotter star at fixed radius emits more flux in TESS band -> larger E_bol per unit ED
    f_cool = tess_to_bolometric_factor(4000.0, 1.0)
    assert f1 > f_cool * 2.0

    # EEI XUV inverse-square law
    fx1 = eei_flare_xuv_flux(1e28, 1.0)
    fx2 = eei_flare_xuv_flux(1e28, 2.0)
    assert np.isclose(fx1 / fx2, 4.0, rtol=1e-6)
    esc = energy_limited_escape_rate(fx1)
    assert esc["earth_atm_per_gyr"] > esc["earth_oceans_per_gyr"] > 0.0
    assert classify_erosion_risk(0.2, 5.0) == "HIGH"
    assert classify_erosion_risk(0.0, 0.0, is_upper_limit=True) == "QUIET_UPPER_LIMIT"


def test_preprocess_gap_chunking_and_spot_invariance():
    """First-difference MAD must be invariant to smooth starspot sinusoids."""
    ch_flat = _synth_chunk(seed=10, spot_amp=0.0)
    ch_spot = _synth_chunk(seed=10, spot_amp=0.015)
    assert np.isclose(ch_flat.sigma_mad, ch_spot.sigma_mad, rtol=0.05)

    # Gap splitting across 1-day downlink gap
    t = np.concatenate([np.linspace(0, 2.0, 1440), np.linspace(3.5, 5.5, 1440)])
    f = np.full_like(t, 1000.0)
    e = np.full_like(t, 1.0)
    chunks = split_into_chunks(t, f, e, sector=7)
    assert len(chunks) == 2


def test_regression_red_noise_no_false_positives():
    """Regression: Model A originally had 31% FPR on AR(1) red noise before MAD whitening."""
    rng = np.random.default_rng(1234)
    n = 2160
    dt = 2.0 / 1440.0
    t = 2000.0 + np.arange(n) * dt
    phi = 0.90
    eps = rng.normal(0.0, 2e-4 * np.sqrt(1 - phi**2), size=n)
    ar = np.zeros(n)
    for i in range(1, n):
        ar[i] = phi * ar[i - 1] + eps[i]
    flux = rng.normal(0.0, 2e-4, size=n) + ar
    ch = LightCurveChunk(1, 0, t, flux, np.full(n, 2e-4), robust_diff_sigma(flux), dt, float(t[-1] - t[0]))
    assert len(detect_flares_model_a(ch)) == 0
    assert len(detect_flares_model_b(ch)) == 0


def test_regression_single_and_double_cadence_glitch_rejected():
    """Regression: 1- and 2-cadence cosmic-ray glitches must be rejected by both models."""
    ch = _synth_chunk(seed=77, spot_amp=0.005)
    ch.flux[500] += 35.0 * ch.sigma_mad
    ch.flux[1200] += 30.0 * ch.sigma_mad
    ch.flux[1201] += 20.0 * ch.sigma_mad
    assert len(detect_flares_model_a(ch)) == 0
    assert len(detect_flares_model_b(ch)) == 0


def test_regression_symmetric_gaussian_bump_and_edge_ramp_rejected():
    """Regression: Symmetric Gaussian bumps & chunk-edge ramps must be rejected."""
    ch = _synth_chunk(seed=88, spot_amp=0.004)
    t0 = ch.time[1000]
    w_days = 10.0 / 1440.0
    ch.flux += 15.0 * ch.sigma_mad * np.exp(-0.5 * ((ch.time - t0) / w_days) ** 2)
    ch.flux[:5] += 20.0 * ch.sigma_mad * np.linspace(1.0, 0.2, 5)
    assert len(detect_flares_model_a(ch)) == 0
    assert len(detect_flares_model_b(ch)) == 0


def test_fred_injection_recovery_both_models():
    """Both Model A and Model B must recover a clear 15-sigma FRED flare accurately."""
    ch = _synth_chunk(seed=99, spot_amp=0.008)
    t_inj = ch.time[1100]
    amp = 15.0 * ch.sigma_mad
    tau_dec = 15.0
    tau_rise = 3.0
    ed_true = amp * (tau_rise + tau_dec) * 60.0
    ch.flux = ch.flux + fred_profile(ch.time, t_inj, amp, tau_dec, tau_rise)

    ev_a = detect_flares_model_a(ch)
    ev_b = detect_flares_model_b(ch)
    assert len(ev_a) == 1
    assert len(ev_b) == 1
    assert abs(ev_a[0].t_peak - t_inj) < 0.01
    assert abs(ev_b[0].t_peak - t_inj) < 0.01
    assert 0.55 <= ev_a[0].ed_sec / ed_true <= 1.25
    assert 0.55 <= ev_b[0].ed_sec / ed_true <= 1.25


def test_model_c_zero_flare_upper_limit_and_hierarchical_alpha():
    """Verify exact Poisson 95% upper limit for 0 flares and hierarchical alpha recovery."""
    comp = CompletenessCurve(log10_e50=33.0, slope_k=5.0, n_trials=80, n_recovered=40)
    res0 = fit_bayesian_ffd(np.array([]), obs_days=100.0, completeness=comp, a_eei_au=1.0)
    assert res0.is_upper_limit is True
    assert res0.n_flares == 0
    assert res0.rate_e34_ul95 > 0.0 and np.isfinite(res0.rate_e34_ul95)
    assert res0.risk_tier == "QUIET_UPPER_LIMIT"

    # Synthetic hierarchical recovery of alpha=2.1 across 5 stars under true C(E) thinning
    rng = np.random.default_rng(2026)
    alpha_true = 2.1
    star_list = []
    for _ in range(5):
        c_star = CompletenessCurve(log10_e50=33.0, slope_k=5.0, n_trials=100, n_recovered=50)
        u = rng.uniform(0.0, 1.0, size=1500)
        e_raw = 1e32 * (1.0 - u) ** (-1.0 / (alpha_true - 1.0))
        e_raw = e_raw[e_raw <= 1e37]
        keep = rng.random(len(e_raw)) < c_star.eval(e_raw)
        star_list.append((e_raw[keep], 50.0, c_star))
    pop = fit_hierarchical_population_alpha(star_list)
    assert pop["total_flares"] > 200
    assert abs(pop["alpha_med"] - alpha_true) < 0.15


def test_regression_zero_flare_ul95_exact_marginalization_and_energy_band():
    """R1 Referee Regression: Zero-flare UL95 must satisfy exact E_alpha[exp(-T*R*I(alpha))] == 0.05
    (no Jensen's inequality bias) and integrate power on [1e32, 1e36] erg matching detected stars.
    """
    comp = CompletenessCurve(log10_e50=32.5, slope_k=5.0, n_trials=80, n_recovered=40)
    obs_days = 100.0
    res0 = fit_bayesian_ffd(np.array([]), obs_days=obs_days, completeness=comp, a_eei_au=1.0)

    # Recompute exact marginalized survival probability at returned rate_e34_ul95
    alpha_grid = np.linspace(1.25, 3.25, 121)
    log_prior = -0.5 * ((alpha_grid - 2.0) / 0.4) ** 2
    weights = np.exp(log_prior - np.max(log_prior))
    weights /= np.sum(weights)

    log_e_grid = np.linspace(31.0, 37.0, 400)
    e_grid = 10.0**log_e_grid
    c_grid = np.asarray(comp.eval(e_grid), dtype=np.float64)
    i_alpha = np.array([
        float(np.trapezoid(((a - 1.0) / 1e34) * (e_grid / 1e34) ** (-a) * c_grid * e_grid * np.log(10.0), log_e_grid))
        for a in alpha_grid
    ])
    surv = float(np.sum(weights * np.exp(-obs_days * res0.rate_e34_ul95 * i_alpha)))
    assert abs(surv - 0.05) < 1e-6

    # Check power integration matches [1e32, 1e36] erg (4 decades: ln(1e4) * 1e34 * R34 / 86400)
    expected_lum = res0.rate_e34_ul95 * 1e34 * np.log(1e4) / 86400.0
    assert np.isclose(res0.mean_bol_lum_erg_s, expected_lum, rtol=1e-3)


def test_regression_population_alpha_uses_matching_completeness():
    """R1 Referee Regression: compute_population_alpha must use key_comp (not hardcoded completeness_a)."""
    from hwo_flares.run_hwo_census import compute_population_alpha

    rng = np.random.default_rng(777)
    comp_a = CompletenessCurve(log10_e50=32.0, slope_k=5.0, n_trials=80, n_recovered=60)
    comp_b = CompletenessCurve(log10_e50=33.5, slope_k=5.0, n_trials=80, n_recovered=30)

    # Generate flares thinned by comp_b with alpha_true = 2.1
    u = rng.uniform(0.0, 1.0, size=3000)
    e_raw = 1e32 * (1.0 - u) ** (-1.0 / (2.1 - 1.0))
    e_raw = e_raw[e_raw <= 1e37]
    e_b = e_raw[rng.random(len(e_raw)) < comp_b.eval(e_raw)]

    row = {
        "obs_days": 100.0,
        "completeness_a": comp_a.to_dict(),
        "completeness_b": comp_b.to_dict(),
        "flares_b": [{"energy_bol_erg": float(x)} for x in e_b],
    }
    pop_right = compute_population_alpha([row], "flares_b", "completeness_b")
    pop_wrong = compute_population_alpha([row], "flares_b", "completeness_a")
    assert abs(pop_right["alpha_med"] - 2.1) < 0.15
    assert abs(pop_right["alpha_med"] - pop_wrong["alpha_med"]) > 0.35
