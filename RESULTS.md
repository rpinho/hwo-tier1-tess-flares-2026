# RESULTS.md — HWO Tier-1 TESS Flare-Frequency & Atmospheric-Retention Census

## Headline Finding
Across **46 / 47** official NASA ExEP Habitable Worlds Observatory (HWO) Tier-1 (`DI_STARS_EXEP`, `target_group='A'`) stars observed by TESS in 2-minute SPOC cadence (**234 unique sectors**, **5,272.03 star-days = 14.43 star-years**), **0 / 46 stars** fall in the `HIGH` or `MODERATE` detected flare-driven atmospheric-erosion risk tiers under either the primary detector (Model A) or the high-purity Consensus ($A \cap B$) catalog.

## Comparison Against Controls & Population Summary
| Sample / Cohort | Stars | Obs Days | Model A Flares | Model B Flares | Consensus ($A \cap B$) | $\alpha_{\rm pop}$ (Model A / B) | Risk Tiers (`H / M / L / UL`) |
|---|---:|---:|---:|---:|---:|---:|---|
| **AU Mic** (`POS_CONTROL`, M1Ve) | 1 | 71.2 | 91 (`1.278/d`) | 103 (`1.446/d`) | 84 (`1.180/d`) | `1.64` | **1 / 0 / 0 / 0** (`142.5 atm/Gyr`) |
| **Quiet G-Dwarfs** (`NEG_CONTROL`) | 4 | 423.9 | 1 (`0.0024/d`) | 0 (`0.0000/d`) | 0 (`0.0000/d`) | — | 0 / 0 / 1 / 3 (Cons: `0/0/0/4`) |
| **HWO Tier-1 All** (`DI_STARS_EXEP` A) | **46** | **5,272.0** | **17** (`16` uniq) | **17** | **9** (`0.0017/d`) | `1.922 / 1.799` | **0 / 0 / 14 / 32** (Cons: `0/0/9/37`) |
| — Tier-1 F dwarfs | 14 | 1,288.3 | 4 | 5 | 2 | `1.740` (A) | — |
| — Tier-1 G dwarfs | 15 | 1,562.3 | 4 | 6 | 3 | `1.934` (A) | — |
| — Tier-1 K dwarfs | 16 | 2,309.0 | 8 | 5 | 3 | `2.021` (A) | — |
| — Tier-1 M dwarf (`HD 202560`) | 1 | 112.4 | 1 | 1 | 1 | `2.226` (A) | — |

## Key Quantitative Metrics
- **Highest detected Tier-1 flare-only EEI escape:** `HD 10361` (p Eri, K2V binary) at **`0.298 Earth-atm/Gyr`** (`0.0011 Earth-oceans/Gyr`, $R_{34} = 7.98 \times 10^{-4}\,\mathrm{d}^{-1}$) — **478× below AU Mic** and **>125× below** the Tilley+2019 ozone-depletion threshold.
- **32 Quiet Tier-1 Stars (`n_flares_a == 0`, exact $\alpha$-marginalized 95% Poisson UL on `[1e32, 1e36]` erg):**
  - Median $\log_{10} E_{50} = 33.12\,$erg (range `32.31–33.57`), median $R_{34,\rm UL95} = 6.577 \times 10^{-3}\,\mathrm{d}^{-1}$, median flare-only escape UL = **`0.638 Earth-atm/Gyr`** (`12/32` $\ge 1.0$, `1/32` $\ge 10.0$ due to short `16.6 d` baseline on `HD 131977`).
- **Independent Ca II H&K Validation ($\log R'_{HK}$):** Consensus flaring stars ($n=9$, median `-4.646`) vs quiet ($n=37$, median `-4.891`) yield **two-sided Mann-Whitney $p = 0.0432$** (one-sided `greater` $p = 0.0216$, $U = 240.0$); Model A alone ($n=14$ vs `32`) yields two-sided $p = 0.3218$ (one-sided $p = 0.1609$).

Full per-star catalog: [`results/hwo_tier1_census.csv`](results/hwo_tier1_census.csv) and [`results/hwo_tier1_census.json`](results/hwo_tier1_census.json). Referee-grade limitations and binary-blend disclosures: [`GRIEF.md`](GRIEF.md).
