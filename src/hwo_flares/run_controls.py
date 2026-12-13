"""Run pre-unblinding validation on REAL control stars:
- Positive control: AU Mic (TIC 441420236)
- Negative controls: 16 Cyg A (27533341), 16 Cyg B (27533327),
                     HD 101364 (142862936), HD 1461 (37748347)

Never touches any HWO Tier-1 target star light curve.
"""
from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np

from .catalog import (
    StarRecord,
    get_control_stars,
    query_mast_spoc_2min,
    download_spoc_fits,
)
from .preprocess import load_spoc_fits, LightCurveChunk
from .detectors import (
    fred_profile,
    detect_flares_model_a,
    detect_flares_model_b,
    FlareEvent,
)
from .physics import ed_to_bolometric_energy, tess_to_bolometric_factor
from .ffd import fit_logistic_completeness, fit_bayesian_ffd, CompletenessCurve


def measure_star_completeness(
    chunks: list[LightCurveChunk],
    star: StarRecord,
    detector_fn,
    n_injections: int = 80,
    seed: int = 42,
) -> CompletenessCurve:
    """Measure empirical per-star injection-recovery completeness C(E) directly on real chunks."""
    if not chunks:
        return CompletenessCurve(log10_e50=34.0, slope_k=5.0, n_trials=0, n_recovered=0)
    rng = np.random.default_rng(seed)
    conv = tess_to_bolometric_factor(star.teff_k, star.r_star_rsun)

    # Choose chunks weighted by duration
    durs = np.array([c.duration_days for c in chunks], dtype=np.float64)
    probs = durs / np.sum(durs)

    inj_energies = []
    recovered = []
    # Pre-estimate typical flare amplitude range for this star's sigma_mad
    med_sig = float(np.median([c.sigma_mad for c in chunks]))

    for _ in range(n_injections):
        ci = int(rng.choice(len(chunks), p=probs))
        ch = chunks[ci]
        if len(ch.time) < 120:
            continue
        t_inj = float(rng.uniform(ch.time[30], ch.time[-30]))
        peak_snr = float(10.0 ** rng.uniform(np.log10(2.5), np.log10(35.0)))
        tau_dec_min = float(10.0 ** rng.uniform(np.log10(4.0), np.log10(35.0)))
        tau_rise_min = max(0.2 * tau_dec_min, 0.5)
        amp = peak_snr * ch.sigma_mad
        ed_true = amp * (tau_rise_min + tau_dec_min) * 60.0
        e_bol = ed_true * conv

        # Clone chunk with injected flare
        prof = fred_profile(ch.time, t_inj, amp, tau_dec_min, tau_rise_min)
        ch_inj = LightCurveChunk(
            sector=ch.sector,
            chunk_id=ch.chunk_id,
            time=ch.time,
            flux=ch.flux + prof,
            flux_err=ch.flux_err,
            sigma_mad=ch.sigma_mad,
            dt_median_days=ch.dt_median_days,
            duration_days=ch.duration_days,
        )
        evs = detector_fn(ch_inj)
        hit = any(abs(e.t_peak - t_inj) < 0.02 for e in evs)
        inj_energies.append(e_bol)
        recovered.append(1 if hit else 0)

    return fit_logistic_completeness(np.array(inj_energies), np.array(recovered))


def analyze_star(
    star: StarRecord,
    fits_paths: list[tuple[int, Path]],
    n_comp_injections: int = 80,
    seed: int = 100,
) -> dict:
    """Analyze all 2-min SPOC sectors for a single star with Model A, Model B, and Model C."""
    chunks: list[LightCurveChunk] = []
    sectors_loaded: list[int] = []
    for sec, fp in sorted(fits_paths, key=lambda x: x[0]):
        ch = load_spoc_fits(fp, sector=sec)
        if ch:
            chunks.extend(ch)
            sectors_loaded.append(sec)

    obs_days = float(sum(c.duration_days for c in chunks))
    med_sigma_ppm = float(np.median([c.sigma_mad for c in chunks]) * 1e6) if chunks else float("nan")

    flares_a: list[FlareEvent] = []
    flares_b: list[FlareEvent] = []
    for ch in chunks:
        flares_a.extend(detect_flares_model_a(ch))
        flares_b.extend(detect_flares_model_b(ch))

    energies_a = np.array(
        [ed_to_bolometric_energy(e.ed_sec, star.teff_k, star.r_star_rsun) for e in flares_a],
        dtype=np.float64,
    )
    energies_b = np.array(
        [ed_to_bolometric_energy(e.ed_sec, star.teff_k, star.r_star_rsun) for e in flares_b],
        dtype=np.float64,
    )

    # Cross-matched consensus flares (detected by BOTH Model A and Model B within 0.02 d)
    consensus_a = []
    for ea in flares_a:
        if any(eb.sector == ea.sector and abs(eb.t_peak - ea.t_peak) < 0.02 for eb in flares_b):
            consensus_a.append(ea)

    comp_a = measure_star_completeness(chunks, star, detect_flares_model_a, n_injections=n_comp_injections, seed=seed)
    comp_b = measure_star_completeness(chunks, star, detect_flares_model_b, n_injections=n_comp_injections, seed=seed + 1)

    ffd_a = fit_bayesian_ffd(energies_a, obs_days, comp_a, star.a_eei_au)
    ffd_b = fit_bayesian_ffd(energies_b, obs_days, comp_b, star.a_eei_au)

    return {
        "star": star.to_dict(),
        "n_sectors": len(sectors_loaded),
        "sectors": sectors_loaded,
        "obs_days": obs_days,
        "median_sigma_ppm": med_sigma_ppm,
        "n_flares_a": len(flares_a),
        "n_flares_b": len(flares_b),
        "n_flares_consensus": len(consensus_a),
        "raw_rate_a_per_day": len(flares_a) / obs_days if obs_days > 0 else 0.0,
        "raw_rate_b_per_day": len(flares_b) / obs_days if obs_days > 0 else 0.0,
        "completeness_a": comp_a.to_dict(),
        "completeness_b": comp_b.to_dict(),
        "ffd_a": ffd_a.to_dict(),
        "ffd_b": ffd_b.to_dict(),
        "flares_a": [
            {**e.to_dict(), "energy_bol_erg": float(ed_to_bolometric_energy(e.ed_sec, star.teff_k, star.r_star_rsun))}
            for e in flares_a
        ],
        "flares_b": [
            {**e.to_dict(), "energy_bol_erg": float(ed_to_bolometric_energy(e.ed_sec, star.teff_k, star.r_star_rsun))}
            for e in flares_b
        ],
    }


def run_controls(
    cache_dir: Path = Path("data/controls_fits"),
    out_json: Path = Path("results/controls_validation.json"),
    max_sectors_per_neg_control: int = 5,
) -> dict:
    """Download and evaluate AU Mic (positive control) and 4 quiet G-dwarf negative controls."""
    controls = get_control_stars()
    by_tic = query_mast_spoc_2min([s.tic_id for s in controls])

    # Cap sectors per negative control cleanly if huge (16 Cyg A has 15 sectors -> take first 5 deterministically)
    dl_tasks: list[tuple[str, int, str]] = []
    for s in controls:
        prods = by_tic.get(s.tic_id, [])
        if s.role == "NEG_CONTROL":
            prods = prods[:max_sectors_per_neg_control]
        for p in prods:
            dl_tasks.append((s.tic_id, p["sector"], p["dataURL"]))

    def _dl(item: tuple[str, int, str]) -> tuple[str, int, Path]:
        tic, sec, url = item
        fp = download_spoc_fits(url, cache_dir / f"TIC_{tic}")
        return tic, sec, fp

    paths_by_tic: dict[str, list[tuple[int, Path]]] = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for tic, sec, fp in ex.map(_dl, dl_tasks):
            paths_by_tic.setdefault(tic, []).append((sec, fp))

    results = []
    for idx, s in enumerate(controls):
        res = analyze_star(s, paths_by_tic.get(s.tic_id, []), n_comp_injections=80, seed=200 + idx * 17)
        results.append(res)

    payload = {"controls": results}
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_controls()
    for r in res["controls"]:
        st = r["star"]
        print(
            f"{st['star_name']:10s} ({st['role']:11s}) | "
            f"T={r['obs_days']:6.1f}d | sig={r['median_sigma_ppm']:6.1f}ppm | "
            f"N_A={r['n_flares_a']:3d} ({r['raw_rate_a_per_day']:.3f}/d) | "
            f"N_B={r['n_flares_b']:3d} ({r['raw_rate_b_per_day']:.3f}/d) | "
            f"Cons={r['n_flares_consensus']:3d} | "
            f"alpha_A={r['ffd_a']['alpha_med']:.2f} | R34_A={r['ffd_a']['rate_e34_med']:.3e}"
        )
