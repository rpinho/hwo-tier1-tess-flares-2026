# LAUNCH_FACTS.md — HWO Tier-1 TESS Flare-Frequency & Atmospheric-Retention Census (2026)

## Publication & Provenance
- **Repository:** https://github.com/rpinho/hwo-tier1-tess-flares-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25166519 (Concept DOI: `10.5281/zenodo.25166518`; Record: https://zenodo.org/records/25166519)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; pipeline implementation, calibration, statistical analysis, and independent blind `CLEAN_ROOM` refereeing (R1 & R2) were performed with AI assistance; all numbers are bitwise-reproduced from public NASA ExEP and MAST TESS 2-minute SPOC data. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R2 **`VERDICT: ACCEPT`** (`11/11` pytest passed; fresh-clone exact bitwise SHA-256 reproducibility verified — see `REFEREE_R2.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration & Audit Commits:** Pre-unblinding freeze commit `5d711432f11201ac4de63dc45481dc82c2c79b9b` (`src/hwo_flares/detectors.py` verified unaltered through R2); R2 audited commit `e1470efd911a33daddbcf12cb59ab00d244542c2` (Lead #35).

## Verified R2 Headline Numbers

### 1. Sample Coverage (NASA ExEP `DI_STARS_EXEP`, `target_group='A'`)
- **46 / 47** official HWO Tier-1 stars observed by TESS in 2-minute SPOC `_lc.fits` cadence (**234 unique sectors**, **5,272.033 star-days = 14.43 star-years**; only `HD 149661` lacks 2-minute SPOC data).
- **Spectral Class Breakdown (46 stars):** `14 F` (`1,288.3 d`), `15 G` (`1,562.3 d`), `16 K` (`2,309.0 d`), `1 M` (`HD 202560`, `112.4 d`).

### 2. Controls & Pre-Unblinding Validation (`results/pre_unblind_benchmark.json`, `results/controls_validation.json`)
- **4,500 Synthetic Trials (2,500 adversarial nulls + 2,000 FRED injections):**
  - Model A: `0.0%` white/spot/red-noise FPR, `0.72%` overall adversarial FPR, `88.8%` high-SNR ($\ge 8\sigma$) recall, `0` spurious detections.
  - Model B: `0.0%` white/spot/red-noise FPR, `0.60%` overall adversarial FPR, `86.4%` high-SNR recall, `0` spurious detections.
- **Positive Control — AU Mic (TIC `441420236`, `71.209 d`):** `91` Model A (`1.278/d`), `103` Model B (`1.446/d`), `84` Consensus ($A \cap B$, `1.180/d`); $\alpha_A = 1.636$, $R_{34,A} = 0.115\,\mathrm{d}^{-1}$, EEI escape = **`142.472 Earth-atm/Gyr`** (`0.5241 Earth-oceans/Gyr`) $\to$ **`HIGH` RISK**.
- **Negative Controls — 4 Quiet Solar-Like G-Dwarfs (`423.916 d`):** `1` Model A (`0.0024/d`), `0` Model B (`0.0000/d`), `0` Consensus ($A \cap B$, `0.0000/d`).

### 3. Unblinded HWO Tier-1 Results (`results/hwo_tier1_census.json`, `results/hwo_tier1_census.csv`)
- **Atmospheric-Retention Risk Tiers:** **0 / 46** detected Tier-1 stars in `HIGH` or `MODERATE` flare-erosion risk!
  - Model A: `0 HIGH`, `0 MODERATE`, `14 LOW`, `32 QUIET_UPPER_LIMIT`.
  - Consensus ($A \cap B$): `0 HIGH`, `0 MODERATE`, `9 LOW`, `37 QUIET_UPPER_LIMIT`.
- **Flare Counts:** Model A `17` flares (`16` unique after 61 Cyg AB pixel-blend deduplication), Model B `17` flares, Consensus ($A \cap B$) `9` flares (`0.0017/d`, 750× quieter than AU Mic).
- **Highest Detected Tier-1 Star:** `HD 10361` (p Eri, K2V binary) at **`0.298 Earth-atm/Gyr`** (`0.0011 Earth-oceans/Gyr`, $R_{34} = 7.98 \times 10^{-4}\,\mathrm{d}^{-1}$) — **478× below AU Mic** (`142.472 Earth-atm/Gyr`) and **>125× below** the Tilley+2019 ozone-depletion threshold.
- **32 Quiet Tier-1 Stars (`n_flares_a == 0`, exact $\alpha$-marginalized 95% Poisson UL on `[1e32, 1e36]` erg):**
  - Median $\log_{10} E_{50} = 33.12\,$erg (range `32.31–33.57`), median $R_{34,\rm UL95} = 6.577 \times 10^{-3}\,\mathrm{d}^{-1}$.
  - Median flare-only escape UL = **`0.638 Earth-atm/Gyr`** (`12/32 >= 1.0`, `1/32 >= 10.0` on short-baseline `HD 131977` [`16.6 d`, `13.79 Earth-atm/Gyr`]).
- **Hierarchical Population FFD Slopes:** $\alpha_A = \mathbf{1.922\,[1.779, 2.070]}$, $\alpha_B = \mathbf{1.799\,[1.659, 1.945]}$.
- **Independent Ca II H&K ($\log R'_{HK}$) Validation:** Consensus flaring ($n=9$, median `-4.646`) vs quiet ($n=37$, median `-4.891`) yields **two-sided Mann-Whitney U `p = 0.0432`** (one-sided `greater` `p = 0.0216`, $U = 240.0$); Model A ($n=14$ vs `32`) yields two-sided `p = 0.3218` (one-sided `p = 0.1609`).

### 4. Bitwise SHA-256 Checksums
- `results/hwo_tier1_census.json`: `b16562cc44a5c8f3534390fed63b3370cdb4618e99e74128e2341d125d679b2e`
- `results/hwo_tier1_census.csv`: `49442814fc366f3eab932669bae46d4825b500edafe3af0d5e6897da69a9e3aa`
