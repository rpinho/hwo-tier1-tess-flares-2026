"""Independent TESS flare detectors (Model A and Model B) and FRED template physics.

Model A: Iterative sigma-clipped Savitzky-Golay detrending + red-noise-whitened
         multi-scale Fast-Rise Exponential-Decay (FRED) matched filter +
         FRED-vs-Gaussian morphology veto.
Model B: Smoothed rolling-median detrending + multi-scale Ricker Continuous
         Wavelet Transform (CWT) + Chang et al. (2015) consecutive-point detector
         + post-peak decay-wing & asymmetry veto.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import numpy as np
from scipy.ndimage import median_filter, gaussian_filter1d
from scipy.signal import savgol_filter, correlate

from .preprocess import LightCurveChunk, robust_diff_sigma


@dataclass
class FlareEvent:
    detector: str
    sector: int
    chunk_id: int
    t_peak: float           # BTJD [days]
    t_start: float          # BTJD [days]
    t_stop: float           # BTJD [days]
    duration_min: float     # (t_stop - t_start) * 1440
    amplitude: float        # peak relative flux dF/F
    peak_snr: float         # peak dF / sigma_mad
    score: float            # matched-filter SNR (Model A) or CWT SNR (Model B)
    n_points_above: int     # cadences >= 2 sigma in flare window
    ed_sec: float           # equivalent duration [seconds]
    asymmetry: float        # (post-peak ED - pre-peak ED) / (post + pre) in [-1, 1]

    def to_dict(self) -> dict:
        return asdict(self)


def fred_profile(
    t_days: np.ndarray,
    t_peak: float,
    amplitude: float,
    tau_decay_min: float,
    tau_rise_min: float | None = None,
) -> np.ndarray:
    """Fast-Rise Exponential-Decay (FRED) white-light flare light-curve profile.

    Analytical equivalent duration = amplitude * (tau_rise + tau_decay) * 60 [s].
    """
    if tau_rise_min is None:
        tau_rise_min = max(0.2 * tau_decay_min, 0.5)
    dt_min = (t_days - t_peak) * 1440.0
    out = np.zeros_like(dt_min, dtype=np.float64)
    rise = dt_min < 0.0
    decay = ~rise
    out[rise] = amplitude * np.exp(dt_min[rise] / tau_rise_min)
    out[decay] = amplitude * np.exp(-dt_min[decay] / tau_decay_min)
    return out


def iterative_savgol_detrend(
    flux: np.ndarray,
    window_cadences: int = 181,
    polyorder: int = 3,
    n_iter: int = 3,
    sigma_upper: float = 2.5,
    sigma_lower: float = 4.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Iterative sigma-clipped Savitzky-Golay detrending."""
    n = len(flux)
    w = min(window_cadences, n if n % 2 == 1 else n - 1)
    if w < polyorder + 2:
        base = np.full(n, np.median(flux), dtype=np.float64)
        return flux - base, base

    work = flux.astype(np.float64).copy()
    idx = np.arange(n)
    sig = robust_diff_sigma(flux)
    base = np.zeros(n, dtype=np.float64)

    for _ in range(n_iter):
        base = savgol_filter(work, window_length=w, polyorder=polyorder, mode="interp")
        resid = flux - base
        bad = (resid > sigma_upper * sig) | (resid < -sigma_lower * sig)
        if not np.any(bad) or np.sum(~bad) < polyorder + 2:
            break
        work = flux.copy()
        work[bad] = np.interp(idx[bad], idx[~bad], flux[~bad])

    base = savgol_filter(work, window_length=w, polyorder=polyorder, mode="interp")
    return flux - base, base


def _measure_flare_bounds_and_ed(
    time: np.ndarray,
    resid: np.ndarray,
    peak_idx: int,
    sigma: float,
    dt_days: float,
    stop_sigma: float = 0.0,
    max_half_window: int = 120,
) -> tuple[int, int, float, float, int]:
    """Find flare start/stop indices around peak_idx and integrate equivalent duration.

    Integrates down to the first zero-crossing (stop_sigma=0.0) so the exponential
    tail is not severely truncated. Asymmetry excludes the peak cadence itself.
    """
    n = len(resid)
    i_start = peak_idx
    limit_lo = max(0, peak_idx - max_half_window)
    while i_start > limit_lo and resid[i_start - 1] > stop_sigma * sigma:
        i_start -= 1

    i_stop = peak_idx
    limit_hi = min(n - 1, peak_idx + max_half_window)
    while i_stop < limit_hi and resid[i_stop + 1] > stop_sigma * sigma:
        i_stop += 1

    seg_t = time[i_start : i_stop + 1]
    seg_r = np.maximum(resid[i_start : i_stop + 1], 0.0)
    if len(seg_t) >= 2:
        ed_sec = float(np.trapezoid(seg_r, seg_t) * 86400.0)
    else:
        ed_sec = float(seg_r[0] * dt_days * 86400.0)

    # Pre-peak vs post-peak integrated wing flux (excluding peak_idx itself)
    pre_sum = float(np.sum(np.maximum(resid[i_start:peak_idx], 0.0)))
    post_sum = float(np.sum(np.maximum(resid[peak_idx + 1 : i_stop + 1], 0.0)))
    tot = pre_sum + post_sum
    asym = (post_sum - pre_sum) / tot if tot > 0.0 else 0.0

    n_above = int(np.sum(resid[i_start : i_stop + 1] >= 2.0 * sigma))
    return i_start, i_stop, ed_sec, asym, n_above


def _fred_vs_gaussian_prefers_fred(
    time: np.ndarray,
    resid: np.ndarray,
    peak_idx: int,
    dt_min: float,
    margin_ratio: float = 0.96,
) -> bool:
    """Compare best-fit FRED template vs free-center symmetric Gaussian on local window.

    Returns True if SSE_FRED <= margin_ratio * SSE_Gaussian (i.e. genuine fast-rise
    exponential-decay asymmetry rather than a symmetric Gaussian bump).
    """
    n = len(resid)
    lo = max(0, peak_idx - 20)
    hi = min(n, peak_idx + 35)
    t_win = (time[lo:hi] - time[peak_idx]) * 1440.0  # minutes relative to peak
    y_win = resid[lo:hi]
    if len(y_win) < 8:
        return False

    # Best-fit FRED over small grid of (t_shift, tau_dec) with optimal linear amplitude
    best_sse_fred = np.inf
    for shift in (-1.0, 0.0, 1.0):
        t_s = t_win - shift * dt_min
        for tau_dec in (3.0, 6.0, 12.0, 24.0, 48.0):
            tau_rise = max(0.2 * tau_dec, 0.5)
            m = np.where(t_s < 0.0, np.exp(t_s / tau_rise), np.exp(-t_s / tau_dec))
            denom = float(np.dot(m, m))
            if denom <= 0:
                continue
            amp = max(0.0, float(np.dot(y_win, m)) / denom)
            sse = float(np.sum((y_win - amp * m) ** 2))
            if sse < best_sse_fred:
                best_sse_fred = sse

    # Best-fit symmetric Gaussian with FREE center shift (defeats 1-cadence noise peak-shift!)
    best_sse_gauss = np.inf
    for shift in (-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0):
        t_s = t_win - shift * dt_min
        for width in (2.0, 4.0, 8.0, 14.0, 22.0, 35.0):
            m = np.exp(-0.5 * (t_s / width) ** 2)
            denom = float(np.dot(m, m))
            if denom <= 0:
                continue
            amp = max(0.0, float(np.dot(y_win, m)) / denom)
            sse = float(np.sum((y_win - amp * m) ** 2))
            if sse < best_sse_gauss:
                best_sse_gauss = sse

    return best_sse_fred <= margin_ratio * best_sse_gauss


def _merge_overlapping_events(
    events: list[FlareEvent],
    min_sep_days: float = 0.02,
) -> list[FlareEvent]:
    """Merge overlapping detections, keeping the highest-scoring peak."""
    if not events:
        return []
    events_sorted = sorted(events, key=lambda e: e.score, reverse=True)
    kept: list[FlareEvent] = []
    for ev in events_sorted:
        overlap = False
        for k in kept:
            if (
                ev.sector == k.sector
                and ev.chunk_id == k.chunk_id
                and (
                    abs(ev.t_peak - k.t_peak) < min_sep_days
                    or (ev.t_start <= k.t_stop and ev.t_stop >= k.t_start)
                )
            ):
                overlap = True
                break
        if not overlap:
            kept.append(ev)
    kept.sort(key=lambda e: e.t_peak)
    return kept


def detect_flares_model_a(
    chunk: LightCurveChunk,
    mf_snr_thresh: float = 6.5,
    peak_snr_thresh: float = 4.0,
    min_points_above_2sig: int = 3,
    min_asymmetry: float = 0.25,
    edge_buffer: int = 8,
    savgol_window: int = 181,
) -> list[FlareEvent]:
    """Model A: Iterative Savitzky-Golay + red-noise-whitened FRED matched filter."""
    resid, _ = iterative_savgol_detrend(chunk.flux, window_cadences=savgol_window)
    sig = robust_diff_sigma(resid)
    dt_min = chunk.dt_median_days * 1440.0
    n = len(resid)
    if n < 2 * edge_buffer + 12:
        return []

    taus_min = (3.0, 6.0, 12.0, 24.0, 48.0)
    z = resid / sig
    best_snr = np.full(n, -np.inf, dtype=np.float64)

    for tau_dec in taus_min:
        tau_rise = max(0.2 * tau_dec, 0.5)
        half_w = int(np.clip(np.ceil(3.5 * tau_dec / dt_min), 4, 90))
        grid_min = np.arange(-half_w, half_w + 1, dtype=np.float64) * dt_min
        tmpl = np.where(
            grid_min < 0.0,
            np.exp(grid_min / tau_rise),
            np.exp(-grid_min / tau_dec),
        )
        tmpl_norm = np.sqrt(np.sum(tmpl**2))
        if tmpl_norm <= 0:
            continue
        tmpl_unit = tmpl / tmpl_norm
        mf = correlate(z, tmpl_unit, mode="same", method="auto")
        # Red-noise whitening: under white noise MAD(mf)*1.4826 ~ 1.0;
        # under correlated red noise it exceeds 1.0 and prevents false alarms.
        mf_med = float(np.median(mf))
        mf_scale = max(1.0, 1.4826 * float(np.median(np.abs(mf - mf_med))))
        mf_white = (mf - mf_med) / mf_scale
        best_snr = np.maximum(best_snr, mf_white)

    best_snr[:edge_buffer] = -np.inf
    best_snr[n - edge_buffer :] = -np.inf

    cand_indices = np.where(best_snr >= mf_snr_thresh)[0]
    if len(cand_indices) == 0:
        return []

    splits = np.where(np.diff(cand_indices) > 3)[0] + 1
    groups = np.split(cand_indices, splits)

    events: list[FlareEvent] = []
    for grp in groups:
        mf_peak = int(grp[np.argmax(best_snr[grp])])
        lo = max(edge_buffer, mf_peak - 3)
        hi = min(n - edge_buffer, mf_peak + 4)
        peak_idx = int(lo + np.argmax(resid[lo:hi]))

        peak_snr = float(resid[peak_idx] / sig)
        if peak_snr < peak_snr_thresh:
            continue

        # Local scatter check
        loc_lo = max(0, peak_idx - 45)
        loc_hi = min(n, peak_idx + 45)
        loc_sig = robust_diff_sigma(resid[loc_lo:loc_hi])
        if resid[peak_idx] / loc_sig < peak_snr_thresh * 0.85:
            continue

        # Multi-cadence post-peak decay-wing check (defeats 1- and 2-cadence glitches!)
        if peak_idx + 2 >= n:
            continue
        post2 = resid[peak_idx + 1 : peak_idx + 3] / sig
        if not (post2[0] >= 1.8 and post2[1] >= 1.5):
            continue

        i_start, i_stop, ed_sec, asym, n_above = _measure_flare_bounds_and_ed(
            chunk.time, resid, peak_idx, sig, chunk.dt_median_days
        )
        if n_above < min_points_above_2sig:
            continue
        if asym < min_asymmetry:
            continue

        # FRED vs free-center symmetric Gaussian morphology test
        if not _fred_vs_gaussian_prefers_fred(chunk.time, resid, peak_idx, dt_min):
            continue

        events.append(
            FlareEvent(
                detector="ModelA_SavGol_FRED",
                sector=chunk.sector,
                chunk_id=chunk.chunk_id,
                t_peak=float(chunk.time[peak_idx]),
                t_start=float(chunk.time[i_start]),
                t_stop=float(chunk.time[i_stop]),
                duration_min=float((chunk.time[i_stop] - chunk.time[i_start]) * 1440.0),
                amplitude=float(resid[peak_idx]),
                peak_snr=peak_snr,
                score=float(best_snr[mf_peak]),
                n_points_above=n_above,
                ed_sec=ed_sec,
                asymmetry=float(asym),
            )
        )

    return _merge_overlapping_events(events)


def _ricker_wavelet(width: float, half_len: int) -> np.ndarray:
    """Normalized Ricker (Mexican-hat) wavelet with zero mean and unit L2 norm."""
    x = np.arange(-half_len, half_len + 1, dtype=np.float64)
    a2 = width**2
    w = (1.0 - (x**2) / a2) * np.exp(-0.5 * (x**2) / a2)
    w -= np.mean(w)
    norm = np.sqrt(np.sum(w**2))
    return w / norm if norm > 0 else w


def rolling_median_detrend(
    flux: np.ndarray,
    median_window: int = 181,
    smooth_sigma: float = 15.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Independent detrending via rolling median + Gaussian smoothing."""
    n = len(flux)
    w = min(median_window, n if n % 2 == 1 else n - 1)
    if w < 5:
        base = np.full(n, np.median(flux), dtype=np.float64)
        return flux - base, base
    med = median_filter(flux, size=w, mode="nearest")
    base = gaussian_filter1d(med, sigma=min(smooth_sigma, max(1.0, w / 6.0)), mode="nearest")
    return flux - base, base


def detect_flares_model_b(
    chunk: LightCurveChunk,
    cwt_snr_thresh: float = 5.5,
    chang_k1: float = 2.2,
    chang_k2: float = 4.0,
    min_consec: int = 3,
    min_asymmetry: float = 0.25,
    edge_buffer: int = 8,
    median_window: int = 181,
) -> list[FlareEvent]:
    """Model B: Rolling-median detrending + multi-scale Ricker CWT + Chang+2015 detector."""
    resid, _ = rolling_median_detrend(chunk.flux, median_window=median_window)
    sig = robust_diff_sigma(resid)
    dt_min = chunk.dt_median_days * 1440.0
    n = len(resid)
    if n < 2 * edge_buffer + 12:
        return []

    scales = (1.5, 3.0, 6.0, 12.0)
    cwt_max = np.full(n, -np.inf, dtype=np.float64)
    for sc in scales:
        half_len = int(np.ceil(4.0 * sc))
        wav = _ricker_wavelet(sc, half_len)
        coef = correlate(resid, wav, mode="same", method="auto")
        mad_c = 1.4826 * float(np.median(np.abs(coef - np.median(coef))))
        if mad_c <= 0:
            continue
        cwt_max = np.maximum(cwt_max, (coef - float(np.median(coef))) / mad_c)

    above = (resid / sig) >= chang_k1
    above[:edge_buffer] = False
    above[n - edge_buffer :] = False

    padded = np.concatenate(([False], above, [False]))
    starts = np.where(~padded[:-1] & padded[1:])[0]
    ends = np.where(padded[:-1] & ~padded[1:])[0]

    events: list[FlareEvent] = []
    for s_idx, e_idx in zip(starts, ends):
        run_len = int(e_idx - s_idx)
        if run_len < min_consec:
            continue
        peak_idx = int(s_idx + np.argmax(resid[s_idx:e_idx]))
        if peak_idx < edge_buffer or peak_idx >= n - edge_buffer:
            continue
        peak_snr = float(resid[peak_idx] / sig)
        if peak_snr < chang_k2:
            continue
        cwt_score = float(np.max(cwt_max[s_idx:e_idx]))
        if cwt_score < cwt_snr_thresh:
            continue

        # Post-peak decay wing check (defeats 1- and 2-cadence glitches)
        if peak_idx + 2 >= n:
            continue
        post2 = resid[peak_idx + 1 : peak_idx + 3] / sig
        if not (post2[0] >= 1.8 and post2[1] >= 1.5):
            continue

        i_start, i_stop, ed_sec, asym, n_above = _measure_flare_bounds_and_ed(
            chunk.time, resid, peak_idx, sig, chunk.dt_median_days
        )
        if asym < min_asymmetry:
            continue
        if not _fred_vs_gaussian_prefers_fred(chunk.time, resid, peak_idx, dt_min):
            continue

        events.append(
            FlareEvent(
                detector="ModelB_CWT_Chang2015",
                sector=chunk.sector,
                chunk_id=chunk.chunk_id,
                t_peak=float(chunk.time[peak_idx]),
                t_start=float(chunk.time[i_start]),
                t_stop=float(chunk.time[i_stop]),
                duration_min=float((chunk.time[i_stop] - chunk.time[i_start]) * 1440.0),
                amplitude=float(resid[peak_idx]),
                peak_snr=peak_snr,
                score=cwt_score,
                n_points_above=n_above,
                ed_sec=ed_sec,
                asymmetry=float(asym),
            )
        )

    return _merge_overlapping_events(events)
