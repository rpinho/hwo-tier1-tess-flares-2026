"""TESS 2-minute SPOC light-curve preprocessing and robust noise estimation."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import numpy as np
from astropy.io import fits


@dataclass
class LightCurveChunk:
    """A continuous, gap-free normalized light curve segment."""
    sector: int
    chunk_id: int
    time: np.ndarray        # BTJD [days]
    flux: np.ndarray        # normalized relative flux (F - F0) / F0
    flux_err: np.ndarray    # normalized relative flux uncertainty
    sigma_mad: float        # robust first-difference MAD noise
    dt_median_days: float   # median cadence [days]
    duration_days: float    # chunk baseline [days]


def robust_diff_sigma(flux: np.ndarray) -> float:
    """Estimate white-noise scatter via first-difference MAD / sqrt(2).

    Completely insensitive to smooth starspot rotation, low-frequency drift,
    and isolated flares.
    """
    if len(flux) < 4:
        return float(np.nanstd(flux)) if len(flux) > 1 else 1e-4
    diffs = np.diff(flux)
    mad = float(np.median(np.abs(diffs - np.median(diffs))))
    sig = 1.4826 * mad / np.sqrt(2.0)
    if sig <= 0.0 or not np.isfinite(sig):
        sig = float(np.std(diffs) / np.sqrt(2.0))
    return max(sig, 1e-7)


def split_into_chunks(
    time: np.ndarray,
    flux_raw: np.ndarray,
    flux_err_raw: np.ndarray,
    sector: int = 0,
    max_gap_days: float = 0.25,
    min_duration_days: float = 0.5,
    min_points: int = 200,
) -> list[LightCurveChunk]:
    """Split a cleaned light curve at gaps > max_gap_days and normalize each chunk."""
    if len(time) < min_points:
        return []
    order = np.argsort(time)
    t = np.asarray(time[order], dtype=np.float64)
    f = np.asarray(flux_raw[order], dtype=np.float64)
    e = np.asarray(flux_err_raw[order], dtype=np.float64)

    # Deduplicate identical timestamps if any
    keep = np.concatenate(([True], np.diff(t) > 1e-7))
    t, f, e = t[keep], f[keep], e[keep]

    gaps = np.where(np.diff(t) > max_gap_days)[0] + 1
    bounds = np.concatenate(([0], gaps, [len(t)]))

    chunks: list[LightCurveChunk] = []
    cid = 0
    for i in range(len(bounds) - 1):
        a, b = int(bounds[i]), int(bounds[i + 1])
        if b - a < min_points:
            continue
        tc = t[a:b]
        fc = f[a:b]
        ec = e[a:b]
        dur = float(tc[-1] - tc[0])
        if dur < min_duration_days:
            continue
        f0 = float(np.median(fc))
        if not np.isfinite(f0) or f0 <= 0.0:
            continue
        fnorm = (fc - f0) / f0
        enorm = ec / f0
        sig = robust_diff_sigma(fnorm)
        dt_med = float(np.median(np.diff(tc)))
        chunks.append(
            LightCurveChunk(
                sector=sector,
                chunk_id=cid,
                time=tc,
                flux=fnorm,
                flux_err=enorm,
                sigma_mad=sig,
                dt_median_days=dt_med,
                duration_days=dur,
            )
        )
        cid += 1
    return chunks


def load_spoc_fits(
    fits_path: str | Path,
    sector: int | None = None,
    max_gap_days: float = 0.25,
    min_duration_days: float = 0.5,
) -> list[LightCurveChunk]:
    """Load a TESS 2-minute SPOC _lc.fits file with strict QUALITY==0 filtering."""
    fits_path = Path(fits_path)
    with fits.open(fits_path, memmap=False) as hdul:
        if sector is None:
            sector = int(hdul[0].header.get("SECTOR", 0))
        data = hdul[1].data
        t = np.asarray(data["TIME"], dtype=np.float64)
        f = np.asarray(data["PDCSAP_FLUX"], dtype=np.float64)
        e = np.asarray(data["PDCSAP_FLUX_ERR"], dtype=np.float64)
        q = np.asarray(data["QUALITY"], dtype=np.int64)

    mask = (
        np.isfinite(t)
        & np.isfinite(f)
        & np.isfinite(e)
        & (f > 0.0)
        & (e > 0.0)
        & (q == 0)
    )
    return split_into_chunks(
        t[mask],
        f[mask],
        e[mask],
        sector=sector,
        max_gap_days=max_gap_days,
        min_duration_days=min_duration_days,
    )
