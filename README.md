# HWO Tier-1 TESS Flare-Frequency & Atmospheric-Retention Census (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25166519.svg)](https://doi.org/10.5281/zenodo.25166519)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Pre-registered, bitwise-reproducible census of white-light superflares and flare-driven Earth-Equivalent Insolation (EEI) XUV atmospheric erosion across the official NASA ExEP Habitable Worlds Observatory (HWO) Tier-1 (`DI_STARS_EXEP`, `target_group='A'`) target star sample using public MAST TESS 2-minute SPOC light curves.

## Headline Finding

Across **46 / 47** official NASA ExEP HWO Tier-1 (`DI_STARS_EXEP`, `target_group='A'`) stars observed by TESS in 2-minute SPOC cadence (**234 unique sectors**, **5,272.033 star-days = 14.43 star-years**; only `HD 149661` lacks 2-minute SPOC coverage), **0 / 46 detected stars** fall in the `HIGH` or `MODERATE` flare-driven atmospheric-erosion risk tiers under either the primary detector (Model A) or the high-purity Consensus ($A \cap B$) catalog:

- **Highest detected Tier-1 flare-only EEI escape:** `HD 10361` (p Eri, K2V binary) at **`0.298 Earth-atm/Gyr`** (`0.0011 Earth-oceans/Gyr`, $R_{34} = 7.98 \times 10^{-4}\,\mathrm{d}^{-1}$) — **478× below** the positive control **AU Mic** (`142.472 Earth-atm/Gyr`, `0.5241 Earth-oceans/Gyr`) and **>125× below** the Tilley et al. (2019) ozone-depletion threshold.
- **32 Quiet Tier-1 Stars (`n_flares_a == 0`, exact $\alpha$-marginalized 95% Poisson UL on `[1e32, 1e36]` erg):**
  - Median $\log_{10} E_{50} = 33.12\,$erg (range `32.31–33.57`), median $R_{34,\rm UL95} = 6.577 \times 10^{-3}\,\mathrm{d}^{-1}$, median flare-only escape UL = **`0.638 Earth-atm/Gyr`** (`12/32 >= 1.0`, `1/32 >= 10.0` due to the short `16.6 d` baseline on `HD 131977` at `13.79 Earth-atm/Gyr`).
- **Hierarchical Population FFD Slopes (matching per-model completeness):**
  - Model A: $\alpha_A = \mathbf{1.922\,[1.779, 2.070]}$ (`14 F`: `1.740`, `15 G`: `1.934`, `16 K`: `2.021`, `1 M` [`HD 202560`]: `2.226`).
  - Model B: $\alpha_B = \mathbf{1.799\,[1.659, 1.945]}$.
- **Independent Physical Validation (Ca II H&K $\log R'_{HK}$):**
  - Consensus ($A \cap B$) flaring stars ($n=9$, median `-4.646`) vs quiet Tier-1 stars ($n=37$, median `-4.891`) yield **two-sided Mann-Whitney U `p = 0.0432`** (one-sided `greater` `p = 0.0216`, $U = 240.0$); Model A alone ($n=14$ vs `32`) yields two-sided `p = 0.3218` (one-sided `p = 0.1609`).

## Summary Table (Controls vs. HWO Tier-1 Census)

| Sample / Cohort | Stars | Obs Days | Model A Flares | Model B Flares | Consensus ($A \cap B$) | $\alpha_{\rm pop}$ (A / B) | Risk Tiers (`H / M / L / UL`) |
|---|---:|---:|---:|---:|---:|---:|---|
| **AU Mic** (`POS_CONTROL`, M1Ve) | 1 | 71.209 | 91 (`1.278/d`) | 103 (`1.446/d`) | 84 (`1.180/d`) | `1.64` | **1 / 0 / 0 / 0** (`142.472 atm/Gyr`) |
| **Quiet G-Dwarfs** (`NEG_CONTROL`) | 4 | 423.916 | 1 (`0.0024/d`) | 0 (`0.0000/d`) | 0 (`0.0000/d`) | — | 0 / 0 / 1 / 3 (Cons: `0/0/0/4`) |
| **HWO Tier-1 All** (`DI_STARS_EXEP` A) | **46** | **5,272.033** | **17** (`16` uniq) | **17** | **9** (`0.0017/d`) | `1.922 / 1.799` | **0 / 0 / 14 / 32** (Cons: `0/0/9/37`) |
| — Tier-1 F dwarfs | 14 | 1,288.3 | 4 | 5 | 2 | `1.740` (A) | — |
| — Tier-1 G dwarfs | 15 | 1,562.3 | 4 | 6 | 3 | `1.934` (A) | — |
| — Tier-1 K dwarfs | 16 | 2,309.0 | 8 | 5 | 3 | `2.021` (A) | — |
| — Tier-1 M dwarf (`HD 202560`) | 1 | 112.4 | 1 | 1 | 1 | `2.226` (A) | — |

## Method Summary

- **Model A (Primary):** Iterative sigma-clipped Savitzky-Golay detrending + red-noise-whitened multi-scale Fast-Rise Exponential-Decay (FRED) matched filter + post-peak decay-wing & FRED-vs-Gaussian morphology vetoes.
- **Model B (Independent Secondary):** Smoothed rolling-median detrending + multi-scale Ricker Continuous Wavelet Transform (CWT) + Chang et al. (2015) consecutive-point detector.
- **Model C (Bayesian FFD & Erosion):** Empirical per-star injection-recovery logistic completeness $C_i(E)$ + exact 2D quadrature inhomogeneous Poisson power-law FFD ($d\dot{N}/dE \propto E^{-\alpha}$) + exact $\alpha$-marginalized 95% Poisson upper limits on `[1e32, 1e36]` erg + Shibayama et al. (2013) bolometric energy & Watson et al. (1981) / Luger et al. (2015) energy-limited escape at $a_{\rm EEI}$.
- **Pre-Unblinding Validation:** Frozen at commit `5d711432` prior to touching HWO Tier-1 light curves; calibrated on 4,500 synthetic trials (2,500 adversarial nulls + 2,000 FRED injections) and real positive/negative controls.

## Reproducing the Census

Raw TESS 2-minute SPOC `.fits` light curves are downloaded automatically from public MAST archives when running the census scripts (excluded from this repository to keep the release compact). All derived catalogs and the official ExEP target table (`data/hwo_tier1_exep.csv`) are included.

```bash
pip install -e ".[dev]"
pytest -v
python -m hwo_flares.sim_benchmark
python -m hwo_flares.run_controls
python -m hwo_flares.run_hwo_census
```

## Key Documents

- [`FREEZE.md`](FREEZE.md) — Pre-unblinding registration (committed at `5d711432` before touching HWO Tier-1 data).
- [`RESULTS.md`](RESULTS.md) & [`STATUS.md`](STATUS.md) — Exact headline numbers, controls, and SHA-256 verification.
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Explicit audit of every physical, statistical, and instrumental assumption.
- [`GRIEF.md`](GRIEF.md) — Adversarial referee audit (61 Cyg AB pixel blend, DY Eri proximity, p Eri AB, TESS sensitivity floor).
- [`REFEREE_R1.md`](REFEREE_R1.md) & [`REFEREE_R2.md`](REFEREE_R2.md) — Independent blind `CLEAN_ROOM` referee audits (`VERDICT: ACCEPT` in Round 2 at commit `e1470efd911a33daddbcf12cb59ab00d244542c2`).
- [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Consolidated verified release facts.

## Citation

If you use this code, protocol, or catalog, please cite:

> Pinho, R. (2026). *HWO Tier-1 TESS Flare-Frequency & Atmospheric-Retention Census (2026)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25166519 (Concept DOI: `10.5281/zenodo.25166518`)

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; pipeline implementation, synthetic calibration, statistical analysis, and independent blind `CLEAN_ROOM` refereeing (R1 & R2) were performed with AI assistance. All numbers are independently reproduced from public NASA ExEP and MAST TESS SPOC data and locked by 11 automated `pytest` tests. This work has not undergone external journal peer review.
- **License:** [CC-BY-4.0](LICENSE)
