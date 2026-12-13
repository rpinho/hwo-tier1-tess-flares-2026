# REFEREE_R2.md — Final Blind CLEAN_ROOM Referee Audit (Lead #35)

**Target Repository:** `hwo-tier1-tess-flares-2026` (`alien_hwo_tess_flares`)  
**Audited Commit (`HEAD`):** `e1470efd911a33daddbcf12cb59ab00d244542c2` (code & results at `18912a9e5984e6ddea085cf653f96185435e4b3e`)  
**Audit Standard:** Independent blind `CLEAN_ROOM` referee protocol  
**Verification Environment:** Isolated fresh clone from `git bundle` of `e1470efd`  
**VERDICT: ACCEPT**

---

## Executive Summary

All four findings raised in `REFEREE_R1.md` have been cleanly resolved, locked with permanent `pytest` regression tests, and independently verified from a fresh clone without touching the frozen Model A / Model B flare detectors (`git diff 5d711432..e1470efd -- src/hwo_flares/detectors.py` is empty). All numerical results in `results/hwo_tier1_census.{json,csv}`, `results/controls_validation.json`, `STATUS.md`, `RESULTS.md`, and `GRIEF.md` are internally consistent, mathematically sound, and bitwise reproducible.

---

## R2 Verification Checklist

### 1. Frozen Detectors Untouched Since Pre-Unblinding Freeze — PASS
- `git diff 5d711432..e1470efd -- src/hwo_flares/detectors.py`: **empty (0 bytes)**.
- Pre-unblinding ordering (`5d711432` freeze -> `1355605a` unblinding -> `18912a9e` / `e1470efd` R1 post-detection Model C bugfixes) is clean and fully auditable.

### 2. Exact $\alpha$-Marginalized Zero-Flare UL95 & Harmonized `[1e32, 1e36]` erg Band — PASS
- **Code (`src/hwo_flares/ffd.py:161-189`):** Replaces `2.9957 / (T * E[I])` with `scipy.optimize.brentq` solving $\sum_\alpha w_\alpha \exp(-T R_{34} I(\alpha)) = 0.05$, and harmonizes upper-limit power integration to `[1e32, 1e36]` erg (`ffd.py:180-185`) matching detected stars (`ffd.py:264-269`).
- **Independent Machine-Precision Check across all 32 quiet Tier-1 stars:**
  - $\max |\mathbb{E}_\alpha[\exp(-T R_{34,\rm UL95} I(\alpha))] - 0.05| = \mathbf{1.922 \times 10^{-14}}$.
  - Maximum relative error of `mean_bol_lum_erg_s` vs analytical 4-decade integral $R_{34,\rm UL95} \cdot 10^{34} \ln(10^4) / 86400$: **$\mathbf{7.009 \times 10^{-16}}$**.
  - Verified quiet-star medians match `STATUS.md:36-39` and `RESULTS.md:19-20`: median $R_{34,\rm UL95} = 6.5772 \times 10^{-3}\,\mathrm{d}^{-1}$ (range `2.440e-4 – 5.915e-2`), median flare escape UL = **`0.638 Earth-atm/Gyr`** (`12/32` $\ge 1.0$, `1/32` $\ge 10.0$ on short-baseline `HD 131977`, `16.6 d`).
  - Verified `results/controls_validation.json` was also consistently updated for the 3 zero-flare negative controls (`16 Cyg A`: `0.758`, `HD 101364`: `0.605`, `HD 1461`: `0.714 Earth-atm/Gyr`).
- **Regression Test (`tests/test_hwo_flares.py:194-220`):** `test_regression_zero_flare_ul95_exact_marginalization_and_energy_band` permanently locks both fixes.

### 3. Model B `completeness_b`, M-Class Inclusion, Two-Sided MWU p-Values, & Disclosures — PASS
- **`src/hwo_flares/run_hwo_census.py:126-127`:** `compute_population_alpha` now passes `"completeness_b"` for `"flares_b"`, yielding $\alpha_B = \mathbf{1.799\,[1.659, 1.945]}$ (Model A: $\alpha_A = 1.922\,[1.779, 2.070]$), locked by `test_regression_population_alpha_uses_matching_completeness` (`tests/test_hwo_flares.py:223-246`).
- **`src/hwo_flares/run_hwo_census.py:129`:** `by_spectral_class` now includes `("F", "G", "K", "M")` summing to **46 / 46** observed Tier-1 stars (`14 F + 15 G + 16 K + 1 M [HD 202560]`).
- **`STATUS.md:27-28`, `GRIEF.md:17-18`, `RESULTS.md:21`:** Explicitly report two-sided Mann-Whitney **`p = 0.0432`** (one-sided `0.0216`, $U = 240.0$) for Consensus $\log R'_{HK}$ and two-sided **`p = 0.3218`** (one-sided `0.1609`, $U = 266.0$) for Model A.
- **`GRIEF.md:12, 19-23` & `STATUS.md:20`:** Disclose `HD 10360` (`93.542 d`, `0` detections) alongside `HD 10361`, `completeness_a` approximation in `ffd_consensus`, short-baseline quiet K-dwarf upper limits (`HD 131977`), and the `255` $\to$ `234` unique SPOC `_lc.fits` sector count.

### 4. `pytest` & Independent Fresh-Clone Bitwise SHA-256 Rerun — PASS
Cloned `e1470efd` via `git bundle` into an isolated clean-room directory (Python 3.12.13):
- **`pytest -v`:** **11 / 11 PASSED** in `3.35s`.
- **`python -m hwo_flares.run_hwo_census`:** Completed in `62s` with **EXACT BITWISE SHA-256 MATCH** against committed `e1470efd`:
  - `results/hwo_tier1_census.json`: `b16562cc44a5c8f3534390fed63b3370cdb4618e99e74128e2341d125d679b2e`
  - `results/hwo_tier1_census.csv`: `49442814fc366f3eab932669bae46d4825b500edafe3af0d5e6897da69a9e3aa`

---

## Final Determination

**VERDICT: ACCEPT** — All `SWARM_IT_RULES.md` requirements (multi-model architecture, 4,500-trial null/injection pre-unblinding validation, real positive/negative controls, explicit assumptions & adversarial grief audit, permanent regression tests for every bug found, and bitwise fresh-clone reproducibility) are fully satisfied.
