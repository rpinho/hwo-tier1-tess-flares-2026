# FREEZE.md — Pre-Unblinding Registration (HWO Tier-1 TESS Flare Census)

**Date:** 2026-12-13 (UTC)  
**Lane:** `alien_hwo_tess_flares` (Lead #35)  
**Blinding Status:** **STRICTLY BLINDED.** Zero HWO Tier-1 TESS light curves have been downloaded, inspected, or scored prior to this commit.

## 1. Pre-Registered Target Sample
- **Source Catalog:** Official NASA Exoplanet Archive `DI_STARS_EXEP` ("HWO ExEp Precursor Science Stars", Mamajek & Stapelfeldt 2024; Harada et al. 2024, ApJS 272, 30).
- **Tier Selection:** All 47 Tier-1 (`target_group == 'A'`) stars.
- **MAST Data Selection:** All public TESS 2-minute (`100 <= t_exptime <= 150` s) SPOC `_lc.fits` light curves, deduplicated by `(tic_id, sector)` keeping the canonical latest revision. Pre-unblinding metadata query confirms **46 / 47** Tier-1 stars have 2-minute SPOC data (**255 total sectors**; only HD 149661 / TIC 58092025 lacks 2-minute SPOC coverage).

## 2. Frozen Three-Model Architecture
1. **Model A (Primary Detector):** Iterative sigma-clipped Savitzky-Golay detrending (`window=181`, `polyorder=3`, `n_iter=3`, `sigma_upper=2.5`) + red-noise-whitened multi-scale FRED matched filter (`taus=[3,6,12,24,48]` min, `mf_snr_thresh=6.5`, `peak_snr_thresh=4.0`) + 2-cadence post-peak decay-wing veto + asymmetry (`>= 0.25`) + FRED-vs-free-center-Gaussian morphology veto + 8-cadence edge buffer.
2. **Model B (Independent Secondary Detector):** Smoothed rolling-median detrending (`median_window=181`, `smooth_sigma=15`) + multi-scale Ricker Continuous Wavelet Transform (`scales=[1.5,3,6,12]`, `cwt_snr_thresh=5.5`) + Chang et al. (2015) consecutive-point detector (`k1=2.2`, `k2=4.0`, `min_consec=3`) + identical post-peak decay-wing, asymmetry, and FRED-vs-Gaussian vetoes.
3. **Model C (Bayesian Completeness-Corrected FFD & Erosion Risk):** Per-star empirical injection-recovery logistic completeness $C_i(E)$ (`n_injections=80` FRED flares directly into each star's real chunks) + exact 2D numerical quadrature Bayesian power-law FFD ($d\dot{N}/dE \propto E^{-\alpha}$, $\alpha \sim \mathcal{N}(2.0, 0.4^2)$ on $[1.25, 3.25]$) + exact Poisson 95% upper limits for zero-flare stars + analytical hierarchical population slope $\alpha$ + EEI XUV energy-limited atmospheric escape rate $\dot{M}_{\rm esc}$ (Earth atmospheres/Gyr and Earth oceans/Gyr).
4. **High-Purity Consensus Sensitivity Check:** Cross-matched flares detected independently by BOTH Model A and Model B within `0.02` days (`Model A ∩ Model B`), scored with Model C alongside Model A.

## 3. Pre-Unblinding Validation Results (Committed Before Unblinding)

### A. 4,500-Trial Synthetic Benchmark (`results/pre_unblind_benchmark.json`)
- **Null trials (2,500 total across 5 adversarial regimes, 500 each):**
  - `white_noise`: Model A = **0/500 (0.0%)**, Model B = **0/500 (0.0%)**
  - `starspots`: Model A = **0/500 (0.0%)**, Model B = **0/500 (0.0%)**
  - `red_noise` (AR(1) + thermal ramp): Model A = **0/500 (0.0%)**, Model B = **0/500 (0.0%)**
  - `glitches` (1- & 2-cadence cosmic rays, 3/trial): Model A = **15/500 (3.0%)**, Model B = **10/500 (2.0%)**
  - `sym_bumps_and_edges`: Model A = **3/500 (0.6%)**, Model B = **5/500 (1.0%)**
  - **Overall adversarial null FPR:** Model A = **0.72% (18/2500)**, Model B = **0.60% (15/2500)**
- **FRED Injection trials (2,000 total on rotating starspot baselines):**
  - High-SNR ($\ge 8\sigma$) recall: Model A = **88.8%**, Model B = **86.4%**
  - Mid-SNR ($5\text{–}8\sigma$) recall: Model A = **52.2%**, Model B = **47.6%**
  - Overall recall ($3.5\text{–}30\sigma$): Model A = **68.3%**, Model B = **66.0%**
  - Spurious extra detections across 6,000 star-days: Model A = **0**, Model B = **0**
  - Median $ED_{\rm rec}/ED_{\rm true}$: Model A = **0.790**, Model B = **0.806**
- **Model C FFD Recovery ($\alpha_{\rm true}=2.0$, $R_{34,\rm true}=0.25\,\mathrm{d}^{-1}$, $\log_{10} E_{50}=33.0$):**
  - Recovered $\alpha = 1.955\,[1.921, 1.989]$, $R_{34} = 0.290\,[0.256, 0.329]\,\mathrm{d}^{-1}$, $\log_{10} E_{50} = 33.025$.

### B. Real Control Stars Validation (`results/controls_validation.json`)
| Star | Role | Obs Days | $\sigma_{\rm MAD}$ (ppm) | Model A Flares (Rate/d) | Model B Flares (Rate/d) | Consensus ($A \cap B$) | $\alpha_A$ | $R_{34,A}$ ($\mathrm{d}^{-1}$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **AU Mic** | POS_CONTROL | 71.2 | 330.5 | **91** (1.278/d) | **103** (1.446/d) | **84** | 1.64 | $1.15 \times 10^{-1}$ |
| 16 Cyg A | NEG_CONTROL | 123.6 | 607.7 | 0 (0.000/d) | 0 (0.000/d) | **0** | 2.00* | 0 (UL) |
| 16 Cyg B | NEG_CONTROL | 123.6 | 1146.1 | 1 (0.008/d) | 0 (0.000/d) | **0** | 1.89 | $4.22 \times 10^{-3}$ |
| HD 101364 | NEG_CONTROL | 122.0 | 394.3 | 0 (0.000/d) | 0 (0.000/d) | **0** | 2.00* | 0 (UL) |
| HD 1461 | NEG_CONTROL | 54.7 | 159.2 | 0 (0.000/d) | 0 (0.000/d) | **0** | 2.00* | 0 (UL) |

- Positive control **AU Mic** passes strongly (91 Model A / 103 Model B / 84 Consensus flares, $\alpha_A = 1.64$, matching Gilbert+2022).
- Negative controls (423.9 real star-days of quiet G-dwarfs) pass strongly: **1/423.9 d** in Model A, **0/423.9 d** in Model B, and **0/423.9 d** in Consensus ($A \cap B$).

## 4. Pre-Registered Selection & Reporting Rules
- **Winner Selection:** Model A is retained as the primary detector (higher high-SNR synthetic recall `88.8%` vs `86.4%`, zero white/spot/red-noise FPR), with Model B run in parallel on all 46 stars and Consensus ($A \cap B$) reported as the zero-FP high-purity catalog.
- **No Post-Hoc Tuning:** No thresholds, detrending windows, or veto parameters may be changed after unblinding the HWO Tier-1 census. Any unexpected artifacts discovered after unblinding will be documented transparently in `GRIEF.md` (with separate post-hoc audit flags, never overwriting the frozen census).
- **Test Suite Status:** `pytest -v` passes 9/9 permanent regression tests prior to freeze.
