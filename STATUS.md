# STATUS.md — HWO Tier-1 TESS Flare-Frequency & Atmospheric-Retention Census

**Last updated (UTC):** 2026-12-13T20:51:00Z  
**Lane:** `alien_hwo_tess_flares` (Lead #35)  
**Pre-unblinding Freeze Commit:** `5d711432f11201ac4de63dc45481dc82c2c79b9b`  
**R1 Revision Status:** All 4 `REFEREE_R1.md` items fixed cleanly without modifying frozen Model A/B detectors (`src/hwo_flares/detectors.py` untouched since freeze).  
**Compute Environment:** Clean-room Linux/macOS Python 3.12 environment (low-memory execution).

## 1. Pre-Unblinding Validation Summary (4,500 Synthetic Trials + Real Controls)
- **Synthetic Benchmark (`results/pre_unblind_benchmark.json`):**
  - 2,500 adversarial null trials (500 each: white noise, starspots, AR(1) red noise, 1–2 cadence glitches, symmetric Gaussian bumps + edge ramps):
    - Model A (Savitzky-Golay + red-noise-whitened FRED matched filter): **0.0%** white/spot/red-noise FPR, **0.72%** overall adversarial FPR (18/2500), **88.8%** high-SNR ($\ge 8\sigma$) FRED recall, **0** spurious detections across 2,000 injection trials.
    - Model B (Rolling-median + Ricker CWT + Chang+2015): **0.0%** white/spot/red-noise FPR, **0.60%** overall adversarial FPR (15/2500), **86.4%** high-SNR recall, **0** spurious detections.
  - Model C Bayesian completeness-corrected FFD recovery: $\alpha_{\rm true}=2.0 \to 1.955\,[1.921, 1.989]$, $R_{34,\rm true}=0.25 \to 0.290\,[0.256, 0.329]\,\mathrm{d}^{-1}$, $\log_{10} E_{50,\rm true}=33.0 \to 33.025$.
- **Real Control Stars (`results/controls_validation.json`):**
  - **Positive Control — AU Mic (TIC 441420236, 71.2 d):** **91** Model A flares (`1.278/d`), **103** Model B flares (`1.446/d`), **84** Consensus ($A \cap B$) flares; $\alpha_A = 1.64$, $R_{34,A} = 0.115\,\mathrm{d}^{-1}$, EEI escape = **142.47 Earth-atm/Gyr (0.524 Earth-oceans/Gyr)** $\to$ **`HIGH` RISK**.
  - **Negative Controls — 4 Quiet Solar-Like G-Dwarfs (16 Cyg A, 16 Cyg B, HD 101364, HD 1461; 423.9 star-days):** **1** Model A (`0.0024/d`), **0** Model B (`0.0000/d`), **0** Consensus ($A \cap B$, `0.0000/d`).

## 2. Unblinded NASA ExEP HWO Tier-1 Census (`results/hwo_tier1_census.json`, `results/hwo_tier1_census.csv`)
- **Sample Coverage:** **46 / 47** official NASA ExEP HWO Tier-1 (`DI_STARS_EXEP`, `target_group='A'`) stars have public MAST TESS 2-minute SPOC `_lc.fits` light curves (**234 unique sectors**, **5,272.03 star-days = 14.43 star-years**; only HD 149661 lacks 2-min SPOC data). *(Note: the pre-freeze `255` metadata count in `FREEZE.md` reduced to `234` unique 2-minute `_lc.fits` sectors upon `deduplicate_spoc_products` filtering; `0` failed downloads.)*
- **Spectral Class Breakdown (46 stars total):** `14 F` (1,288.3 d), `15 G` (1,562.3 d), `16 K` (2,309.0 d), `1 M` (`HD 202560`, 112.4 d).
- **Total Flare Counts:**
  - Model A: **17** flares across **14** stars (`0.0032/d`; **16** unique after 61 Cyg AB pixel-blend deduplication).
  - Model B: **17** flares across **15** stars (`0.0032/d`).
  - **High-Purity Consensus ($A \cap B$):** **9** flares across **9** stars (`0.0017/d` — **750× quieter than AU Mic**).
- **Independent Physical Validation ($\log R'_{HK}$):**
  - Consensus flaring Tier-1 stars ($n=9$, median $\log R'_{HK} = -4.646$) vs quiet Tier-1 stars ($n=37$, median $-4.891$): **two-sided Mann-Whitney $p = 0.0432$** (one-sided `greater` $p = 0.0216$, $U = 240.0$).
  - Model A flaring ($n=14$, median $-4.819$) vs quiet ($n=32$, median $-4.859$): **two-sided Mann-Whitney $p = 0.3218$** (one-sided `greater` $p = 0.1609$, $U = 266.0$).
- **Hierarchical Population FFD Slope (matching per-model completeness):**
  - Model A (`completeness_a`): $\alpha = 1.922\,[1.779, 2.070]$ (F: $1.740$, G: $1.934$, K: $2.021$, M: $2.226$).
  - Model B (`completeness_b`): $\alpha = 1.799\,[1.659, 1.945]$.
- **Atmospheric-Retention Risk Ranking (Headline Result):**
  - **Model A:** `HIGH = 0`, `MODERATE = 0`, `LOW = 14`, `QUIET_UPPER_LIMIT = 32`.
  - **Consensus ($A \cap B$):** `HIGH = 0`, `MODERATE = 0`, `LOW = 9`, `QUIET_UPPER_LIMIT = 37`.
  - **Highest detected Tier-1 flare-only EEI escape rate:** HD 10361 (p Eri, K2V binary) at **0.298 Earth-atm/Gyr** (`0.0011 Earth-oceans/Gyr`, $R_{34} = 7.98 \times 10^{-4}\,\mathrm{d}^{-1}$) — **478× below AU Mic** and **>125× below** the Tilley+2019 ozone-depletion threshold.
  - **32 Quiet Tier-1 Stars (exact $\alpha$-marginalized 95% Poisson UL on `[1e32, 1e36]` erg):**
    - Median $\log_{10} E_{50} = 33.12\,$erg (range `32.31–33.57`).
    - Median $R_{34,\rm UL95} = 6.577 \times 10^{-3}\,\mathrm{d}^{-1}$ (range `2.440e-4 – 5.915e-2`).
    - Median flare-only escape UL = **`0.638 Earth-atm/Gyr`** (`12/32` stars have UL $\ge 1.0$; `1/32` — `HD 131977` with only `16.6 d` coverage — has UL = `13.79 Earth-atm/Gyr`).

## 3. Verification & Reproducibility
- `pytest -v`: **11 / 11 passed** (3.08s in fresh clone; permanent regression suite in `tests/test_hwo_flares.py`, including R1 regression tests for exact zero-flare UL marginalization and matching Model B completeness).
- **Fresh-clone reproducibility (`18912a9e` -> isolated clean-room clone): EXACT BITWISE SHA-256 MATCH**
  - `results/hwo_tier1_census.json`: `b16562cc44a5c8f3534390fed63b3370cdb4618e99e74128e2341d125d679b2e` (committed == fresh-clone rerun)
  - `results/hwo_tier1_census.csv`: `49442814fc366f3eab932669bae46d4825b500edafe3af0d5e6897da69a9e3aa` (committed == fresh-clone rerun)
