"""Pre-unblinding 4,500-trial synthetic FRED injection & null-control benchmark.

Compares Model A (Savitzky-Golay + FRED matched filter) vs
Model B (Rolling-median + Ricker CWT + Chang+2015) across:
- 2,000 FRED flare injection trials (recovery efficiency & ED accuracy)
- 2,500 non-flaring null trials across 5 stress regimes (500 each):
    1. Pure white noise
    2. Multi-harmonic starspot rotation
    3. Correlated AR(1) red noise + thermal drift
    4. 1- and 2-cadence cosmic-ray / momentum-dump glitches
    5. Symmetric Gaussian bumps + chunk-edge downlink ramps
- Plus Model C Bayesian completeness-corrected FFD recovery test.
"""
from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

from .preprocess import LightCurveChunk, robust_diff_sigma
from .detectors import (
    fred_profile,
    detect_flares_model_a,
    detect_flares_model_b,
)
from .ffd import fit_logistic_completeness, fit_bayesian_ffd


def _make_base_chunk(
    rng: np.random.Generator,
    n_points: int = 2160,  # 3.0 days at 2-min cadence
    sigma: float = 2e-4,
    add_spots: bool = False,
    add_red_noise: bool = False,
) -> LightCurveChunk:
    dt_days = 2.0 / 1440.0
    t = 2000.0 + np.arange(n_points, dtype=np.float64) * dt_days
    flux = rng.normal(0.0, sigma, size=n_points)

    if add_spots:
        p_rot = rng.uniform(0.6, 12.0)
        amp1 = rng.uniform(5e-4, 1.5e-2)
        amp2 = amp1 * rng.uniform(0.1, 0.4)
        ph1 = rng.uniform(0.0, 2.0 * np.pi)
        ph2 = rng.uniform(0.0, 2.0 * np.pi)
        flux += amp1 * np.sin(2.0 * np.pi * t / p_rot + ph1)
        flux += amp2 * np.sin(4.0 * np.pi * t / p_rot + ph2)

    if add_red_noise:
        phi = rng.uniform(0.75, 0.94)
        red_amp = sigma * rng.uniform(0.5, 1.5)
        eps = rng.normal(0.0, red_amp * np.sqrt(1.0 - phi**2), size=n_points)
        ar = np.zeros(n_points, dtype=np.float64)
        for i in range(1, n_points):
            ar[i] = phi * ar[i - 1] + eps[i]
        # Add mild thermal ramp
        ramp = sigma * rng.uniform(-5.0, 5.0) * np.exp(-(t - t[0]) / rng.uniform(0.3, 1.0))
        flux += ar + ramp

    err = np.full(n_points, sigma, dtype=np.float64)
    return LightCurveChunk(
        sector=0,
        chunk_id=0,
        time=t,
        flux=flux,
        flux_err=err,
        sigma_mad=robust_diff_sigma(flux),
        dt_median_days=dt_days,
        duration_days=float(t[-1] - t[0]),
    )


def _run_null_batch(args: tuple[str, int, int]) -> dict:
    regime, n_trials, seed = args
    rng = np.random.default_rng(seed)
    fp_a = 0
    fp_b = 0
    events_a = 0
    events_b = 0

    for _ in range(n_trials):
        if regime == "white_noise":
            ch = _make_base_chunk(rng, add_spots=False, add_red_noise=False)
        elif regime == "starspots":
            ch = _make_base_chunk(rng, add_spots=True, add_red_noise=False)
        elif regime == "red_noise":
            ch = _make_base_chunk(rng, add_spots=True, add_red_noise=True)
        elif regime == "glitches":
            ch = _make_base_chunk(rng, add_spots=True, add_red_noise=False)
            # Inject 3 random 1- or 2-cadence cosmic-ray / instrumental glitches
            n_g = 3
            for _g in range(n_g):
                idx = int(rng.integers(20, len(ch.flux) - 20))
                amp = rng.uniform(6.0, 45.0) * ch.sigma_mad
                ch.flux[idx] += amp
                if rng.random() < 0.45:
                    ch.flux[idx + 1] += amp * rng.uniform(0.2, 0.9)
        elif regime == "sym_bumps_and_edges":
            ch = _make_base_chunk(rng, add_spots=True, add_red_noise=False)
            # Inject symmetric Gaussian bump (e.g., systematics / blend)
            t0 = float(rng.uniform(ch.time[40], ch.time[-40]))
            amp = rng.uniform(5.0, 20.0) * ch.sigma_mad
            w_days = rng.uniform(4.0, 20.0) / 1440.0
            ch.flux += amp * np.exp(-0.5 * ((ch.time - t0) / w_days) ** 2)
            # Inject sharp edge ramp at start/end of chunk
            edge_amp = rng.uniform(8.0, 25.0) * ch.sigma_mad
            ch.flux[:5] += edge_amp * np.linspace(1.0, 0.2, 5)
            ch.flux[-5:] += edge_amp * np.linspace(0.2, 1.0, 5)
        else:
            raise ValueError(f"Unknown regime: {regime}")

        ev_a = detect_flares_model_a(ch)
        ev_b = detect_flares_model_b(ch)
        if len(ev_a) > 0:
            fp_a += 1
            events_a += len(ev_a)
        if len(ev_b) > 0:
            fp_b += 1
            events_b += len(ev_b)

    return {
        "regime": regime,
        "n_trials": n_trials,
        "fp_trials_a": fp_a,
        "fp_events_a": events_a,
        "fpr_a": fp_a / n_trials,
        "fp_trials_b": fp_b,
        "fp_events_b": events_b,
        "fpr_b": fp_b / n_trials,
    }


def _run_injection_batch(args: tuple[int, int]) -> dict:
    n_trials, seed = args
    rng = np.random.default_rng(seed)

    records = []
    for _ in range(n_trials):
        ch = _make_base_chunk(rng, add_spots=True, add_red_noise=False)
        t_inj = float(rng.uniform(ch.time[60], ch.time[-60]))
        peak_snr_inj = float(10.0 ** rng.uniform(np.log10(3.5), np.log10(30.0)))
        tau_dec_min = float(10.0 ** rng.uniform(np.log10(3.0), np.log10(45.0)))
        tau_rise_min = max(0.2 * tau_dec_min, 0.5)
        amp = peak_snr_inj * ch.sigma_mad
        ed_true = amp * (tau_rise_min + tau_dec_min) * 60.0

        prof = fred_profile(ch.time, t_inj, amp, tau_dec_min, tau_rise_min)
        ch.flux = ch.flux + prof

        ev_a = detect_flares_model_a(ch)
        ev_b = detect_flares_model_b(ch)

        match_a = [e for e in ev_a if abs(e.t_peak - t_inj) < 0.02]
        match_b = [e for e in ev_b if abs(e.t_peak - t_inj) < 0.02]
        spurious_a = len(ev_a) - len(match_a)
        spurious_b = len(ev_b) - len(match_b)

        rec_a = len(match_a) > 0
        rec_b = len(match_b) > 0
        ed_ratio_a = (match_a[0].ed_sec / ed_true) if rec_a else np.nan
        ed_ratio_b = (match_b[0].ed_sec / ed_true) if rec_b else np.nan

        records.append(
            (
                peak_snr_inj,
                tau_dec_min,
                ed_true,
                int(rec_a),
                int(rec_b),
                float(ed_ratio_a),
                float(ed_ratio_b),
                spurious_a,
                spurious_b,
            )
        )
    return {"records": records}


def run_model_c_recovery_check(seed: int = 20261213) -> dict:
    """Verify Model C recovers true power-law slope alpha=2.0 & rate under completeness truncation."""
    rng = np.random.default_rng(seed)
    alpha_true = 2.0
    r34_true = 0.25  # day^-1 for E >= 1e34 erg
    obs_days = 100.0
    e_min = 1e32
    e50_true = 1e33
    k_true = 5.0

    # Expected total flares above e_min: r34_true * (e_min / 1e34)^(1 - alpha_true) * obs_days
    n_mean = r34_true * (e_min / 1e34) ** (1.0 - alpha_true) * obs_days
    n_true = int(rng.poisson(n_mean))
    u = rng.uniform(0.0, 1.0, size=n_true)
    e_true = e_min * (1.0 - u) ** (-1.0 / (alpha_true - 1.0))
    e_true = e_true[e_true <= 1e37]

    # Apply logistic completeness
    c_true = 1.0 / (1.0 + np.exp(-k_true * (np.log10(e_true) - np.log10(e50_true))))
    detected = rng.random(len(e_true)) < c_true
    e_obs = e_true[detected]

    # Simulate 200 injection trials to estimate completeness curve
    e_inj = 10.0 ** rng.uniform(32.0, 35.0, size=200)
    c_inj = 1.0 / (1.0 + np.exp(-k_true * (np.log10(e_inj) - np.log10(e50_true))))
    rec_inj = rng.random(200) < c_inj
    comp_fit = fit_logistic_completeness(e_inj, rec_inj)

    ffd = fit_bayesian_ffd(
        flare_energies_erg=e_obs,
        obs_days=obs_days,
        completeness=comp_fit,
        a_eei_au=1.0,
    )
    return {
        "alpha_true": alpha_true,
        "alpha_med": ffd.alpha_med,
        "alpha_lo16": ffd.alpha_lo16,
        "alpha_hi84": ffd.alpha_hi84,
        "r34_true": r34_true,
        "r34_med": ffd.rate_e34_med,
        "r34_lo16": ffd.rate_e34_lo16,
        "r34_hi84": ffd.rate_e34_hi84,
        "n_obs_flares": len(e_obs),
        "comp_log10_e50_true": float(np.log10(e50_true)),
        "comp_log10_e50_fit": comp_fit.log10_e50,
    }


def run_full_benchmark(
    n_null_per_regime: int = 500,
    n_injections: int = 2000,
    max_workers: int = 4,
    out_json: Path | None = None,
) -> dict:
    """Execute the full 4,500-trial pre-unblinding synthetic benchmark."""
    regimes = [
        "white_noise",
        "starspots",
        "red_noise",
        "glitches",
        "sym_bumps_and_edges",
    ]
    null_tasks = [(reg, n_null_per_regime, 1000 + i * 101) for i, reg in enumerate(regimes)]
    n_chunks = 8
    per_chunk = n_injections // n_chunks
    inj_tasks = [(per_chunk, 5000 + i * 137) for i in range(n_chunks)]

    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        null_results = list(ex.map(_run_null_batch, null_tasks))
        inj_batches = list(ex.map(_run_injection_batch, inj_tasks))

    all_rec = []
    for b in inj_batches:
        all_rec.extend(b["records"])
    arr = np.asarray(all_rec, dtype=np.float64)
    snr_inj = arr[:, 0]
    rec_a = arr[:, 3] > 0.5
    rec_b = arr[:, 4] > 0.5
    ed_rat_a = arr[:, 5]
    ed_rat_b = arr[:, 6]
    spur_a = int(np.sum(arr[:, 7]))
    spur_b = int(np.sum(arr[:, 8]))

    hi_snr = snr_inj >= 8.0
    mid_snr = (snr_inj >= 5.0) & (snr_inj < 8.0)

    total_nulls = sum(r["n_trials"] for r in null_results)
    total_fp_a = sum(r["fp_trials_a"] for r in null_results)
    total_fp_b = sum(r["fp_trials_b"] for r in null_results)

    model_c_check = run_model_c_recovery_check()

    summary = {
        "total_trials": int(total_nulls + len(arr)),
        "null_trials": int(total_nulls),
        "injection_trials": int(len(arr)),
        "null_by_regime": null_results,
        "null_overall": {
            "fpr_a": total_fp_a / total_nulls,
            "fp_trials_a": int(total_fp_a),
            "fpr_b": total_fp_b / total_nulls,
            "fp_trials_b": int(total_fp_b),
        },
        "injection_summary": {
            "overall_recall_a": float(np.mean(rec_a)),
            "overall_recall_b": float(np.mean(rec_b)),
            "mid_snr_5_8_recall_a": float(np.mean(rec_a[mid_snr])),
            "mid_snr_5_8_recall_b": float(np.mean(rec_b[mid_snr])),
            "hi_snr_ge8_recall_a": float(np.mean(rec_a[hi_snr])),
            "hi_snr_ge8_recall_b": float(np.mean(rec_b[hi_snr])),
            "median_ed_ratio_a": float(np.nanmedian(ed_rat_a)),
            "median_ed_ratio_b": float(np.nanmedian(ed_rat_b)),
            "spurious_in_inj_a": spur_a,
            "spurious_in_inj_b": spur_b,
        },
        "model_c_recovery": model_c_check,
    }

    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


if __name__ == "__main__":
    out = Path("results/pre_unblind_benchmark.json")
    res = run_full_benchmark(out_json=out)
    print(json.dumps(res, indent=2))
