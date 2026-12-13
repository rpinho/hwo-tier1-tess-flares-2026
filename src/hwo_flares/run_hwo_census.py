"""Unblinding pipeline: HWO Tier-1 TESS 2-minute SPOC Flare-Frequency &
Atmospheric-Retention Census.

MUST ONLY BE EXECUTED AFTER FREEZE.md IS COMMITTED TO GIT.
"""
from __future__ import annotations

import csv
import json
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
from pathlib import Path
import numpy as np

from .catalog import (
    StarRecord,
    fetch_hwo_tier1_catalog,
    query_mast_spoc_2min,
    download_spoc_fits,
)
from .detectors import detect_flares_model_a, detect_flares_model_b
from .ffd import (
    CompletenessCurve,
    fit_bayesian_ffd,
    fit_hierarchical_population_alpha,
)
from .physics import ed_to_bolometric_energy
from .run_controls import analyze_star


def _spectral_class(spectype: str) -> str:
    s = spectype.strip().upper()
    for letter in ("F", "G", "K", "M"):
        if s.startswith(letter):
            return letter
    return "OTHER"


def compute_population_alpha(
    subset: list[dict],
    key_flares: str = "flares_a",
    key_comp: str = "completeness_a",
) -> dict:
    """Compute hierarchical population FFD slope using the matching completeness curve."""
    inp = []
    for r in subset:
        en = np.array([f["energy_bol_erg"] for f in r[key_flares]], dtype=np.float64)
        comp = CompletenessCurve(**r[key_comp])
        inp.append((en, r["obs_days"], comp))
    return fit_hierarchical_population_alpha(inp)


def _analyze_worker(args: tuple[StarRecord, list[tuple[int, str]], int, int]) -> dict:
    star, path_strs, n_comp, seed = args
    paths = [(sec, Path(p)) for sec, p in path_strs]
    res = analyze_star(star, paths, n_comp_injections=n_comp, seed=seed)

    # Also compute Model C FFD on high-purity Consensus (Model A & Model B) flares
    flares_a = res["flares_a"]
    flares_b = res["flares_b"]
    cons_energies = []
    for ea in flares_a:
        if any(
            eb["sector"] == ea["sector"] and abs(eb["t_peak"] - ea["t_peak"]) < 0.02
            for eb in flares_b
        ):
            cons_energies.append(ea["energy_bol_erg"])

    comp_a = CompletenessCurve(**res["completeness_a"])
    ffd_cons = fit_bayesian_ffd(
        np.array(cons_energies, dtype=np.float64),
        res["obs_days"],
        comp_a,
        star.a_eei_au,
    )
    res["ffd_consensus"] = ffd_cons.to_dict()
    res["spectral_class"] = _spectral_class(star.spectype)
    return res


def run_hwo_census(
    data_dir: Path = Path("data"),
    out_dir: Path = Path("results"),
    n_comp_injections: int = 80,
    dl_workers: int = 4,
    cpu_workers: int = 4,
) -> dict:
    """Download and analyze all HWO Tier-1 stars with 2-minute SPOC light curves."""
    catalog_csv = data_dir / "hwo_tier1_exep.csv"
    stars = fetch_hwo_tier1_catalog(cache_csv=catalog_csv)

    by_tic = query_mast_spoc_2min([s.tic_id for s in stars])

    # Download all deduplicated 2-min SPOC _lc.fits files
    dl_tasks: list[tuple[str, int, str]] = []
    for s in stars:
        for p in by_tic.get(s.tic_id, []):
            dl_tasks.append((s.tic_id, p["sector"], p["dataURL"]))

    fits_dir = data_dir / "hwo_tier1_fits"

    def _dl(item: tuple[str, int, str]) -> tuple[str, int, str]:
        tic, sec, url = item
        fp = download_spoc_fits(url, fits_dir / f"TIC_{tic}")
        return tic, sec, str(fp)

    paths_by_tic: dict[str, list[tuple[int, str]]] = {}
    with ThreadPoolExecutor(max_workers=dl_workers) as ex:
        for tic, sec, fp_str in ex.map(_dl, dl_tasks):
            paths_by_tic.setdefault(tic, []).append((sec, fp_str))

    # Deterministic per-star analysis
    work_items = []
    for idx, s in enumerate(stars):
        p_list = sorted(paths_by_tic.get(s.tic_id, []), key=lambda x: x[0])
        if not p_list:
            continue
        work_items.append((s, p_list, n_comp_injections, 1000 + idx * 31))

    with ProcessPoolExecutor(max_workers=cpu_workers) as ex:
        star_results = list(ex.map(_analyze_worker, work_items))

    # Sort deterministically by TIC ID
    star_results.sort(key=lambda r: int(r["star"]["tic_id"]))

    # Hierarchical population FFD slopes (overall and by spectral class F, G, K, M)
    pop_alpha_all_a = compute_population_alpha(star_results, "flares_a", "completeness_a")
    pop_alpha_all_b = compute_population_alpha(star_results, "flares_b", "completeness_b")
    by_sp = {}
    for sp in ("F", "G", "K", "M"):
        sub = [r for r in star_results if r["spectral_class"] == sp]
        by_sp[sp] = {
            "n_stars": len(sub),
            "obs_days": float(sum(r["obs_days"] for r in sub)),
            "n_flares_a": int(sum(r["n_flares_a"] for r in sub)),
            "n_flares_b": int(sum(r["n_flares_b"] for r in sub)),
            "n_flares_consensus": int(sum(r["n_flares_consensus"] for r in sub)),
            "n_flaring_stars_a": int(sum(1 for r in sub if r["n_flares_a"] > 0)),
            "n_flaring_stars_consensus": int(sum(1 for r in sub if r["n_flares_consensus"] > 0)),
            "hierarchical_alpha_a": compute_population_alpha(sub, "flares_a", "completeness_a"),
        }

    # Risk ranking sorted by escape_earth_atm_per_gyr (detected stars first, then upper limits)
    ranked = sorted(
        star_results,
        key=lambda r: (
            0 if not r["ffd_a"]["is_upper_limit"] else 1,
            -r["ffd_a"]["escape_earth_atm_per_gyr"],
            int(r["star"]["tic_id"]),
        ),
    )

    summary = {
        "n_tier1_catalog": len(stars),
        "n_tier1_observed_2min": len(star_results),
        "n_tier1_missing_2min": len(stars) - len(star_results),
        "total_sectors": int(sum(r["n_sectors"] for r in star_results)),
        "total_obs_days": float(sum(r["obs_days"] for r in star_results)),
        "total_flares_a": int(sum(r["n_flares_a"] for r in star_results)),
        "total_flares_b": int(sum(r["n_flares_b"] for r in star_results)),
        "total_flares_consensus": int(sum(r["n_flares_consensus"] for r in star_results)),
        "n_flaring_stars_a": int(sum(1 for r in star_results if r["n_flares_a"] > 0)),
        "n_flaring_stars_b": int(sum(1 for r in star_results if r["n_flares_b"] > 0)),
        "n_flaring_stars_consensus": int(sum(1 for r in star_results if r["n_flares_consensus"] > 0)),
        "risk_tier_counts_a": {
            tier: int(sum(1 for r in star_results if r["ffd_a"]["risk_tier"] == tier))
            for tier in ("HIGH", "MODERATE", "LOW", "QUIET_UPPER_LIMIT")
        },
        "risk_tier_counts_consensus": {
            tier: int(sum(1 for r in star_results if r["ffd_consensus"]["risk_tier"] == tier))
            for tier in ("HIGH", "MODERATE", "LOW", "QUIET_UPPER_LIMIT")
        },
        "hierarchical_alpha_all_a": pop_alpha_all_a,
        "hierarchical_alpha_all_b": pop_alpha_all_b,
        "by_spectral_class": by_sp,
        "stars": ranked,
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "hwo_tier1_census.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Write clean CSV summary table
    csv_path = out_dir / "hwo_tier1_census.csv"
    fieldnames = [
        "star_name", "tic_id", "spectype", "spectral_class", "teff_k", "r_star_rsun",
        "a_eei_au", "log_rhk", "n_sectors", "obs_days", "median_sigma_ppm",
        "n_flares_a", "n_flares_b", "n_flares_consensus",
        "log10_e50_a", "alpha_a", "rate_e34_a", "rate_e34_ul95_a",
        "eei_xuv_flux_a", "escape_atm_gyr_a", "escape_eo_gyr_a", "risk_tier_a",
        "risk_tier_consensus",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in ranked:
            st = r["star"]
            fa = r["ffd_a"]
            fc = r["ffd_consensus"]
            writer.writerow({
                "star_name": st["star_name"],
                "tic_id": st["tic_id"],
                "spectype": st["spectype"],
                "spectral_class": r["spectral_class"],
                "teff_k": st["teff_k"],
                "r_star_rsun": st["r_star_rsun"],
                "a_eei_au": st["a_eei_au"],
                "log_rhk": st["log_rhk"],
                "n_sectors": r["n_sectors"],
                "obs_days": round(r["obs_days"], 3),
                "median_sigma_ppm": round(r["median_sigma_ppm"], 2),
                "n_flares_a": r["n_flares_a"],
                "n_flares_b": r["n_flares_b"],
                "n_flares_consensus": r["n_flares_consensus"],
                "log10_e50_a": round(r["completeness_a"]["log10_e50"], 3),
                "alpha_a": round(fa["alpha_med"], 3),
                "rate_e34_a": f"{fa['rate_e34_med']:.4e}",
                "rate_e34_ul95_a": f"{fa['rate_e34_ul95']:.4e}",
                "eei_xuv_flux_a": f"{fa['eei_xuv_flux_erg_cm2_s']:.4e}",
                "escape_atm_gyr_a": f"{fa['escape_earth_atm_per_gyr']:.4e}",
                "escape_eo_gyr_a": f"{fa['escape_earth_oceans_per_gyr']:.4e}",
                "risk_tier_a": fa["risk_tier"],
                "risk_tier_consensus": fc["risk_tier"],
            })

    return summary


if __name__ == "__main__":
    res = run_hwo_census()
    print(json.dumps({k: v for k, v in res.items() if k != "stars"}, indent=2))
