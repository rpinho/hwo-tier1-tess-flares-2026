# REFEREE_R1.md — Independent Blind CLEAN_ROOM Referee Audit (Lead #35)

**Target Repository:** `hwo-tier1-tess-flares-2026` (`alien_hwo_tess_flares`)  
**Audited Commit (`HEAD`):** `83d8b62a7acc9d8ceeb5e8c4f8cceb0721aa58c4`  
**Audit Standard:** Independent blind `CLEAN_ROOM` referee protocol  
**Verification Environment:** Isolated fresh clone from `git bundle` of `83d8b62a`  
**VERDICT: MINOR REVISION**

---

## Executive Summary

The HWO Tier-1 TESS 2-minute SPOC flare census is well-engineered, strictly pre-registered prior to unblinding, and bitwise reproducible from a fresh clone. The core physics (`Shibayama+2013` bolometric conversion and `Watson+1981`/`Luger+2015` energy-limited escape), the inhomogeneous Poisson FFD likelihood for detected stars, the positive/negative control validations, and the headline scientific result (**0/46** observed HWO Tier-1 stars in `HIGH` or `MODERATE` detected flare-erosion risk; highest detected star `HD 10361` at `0.298 Earth-atm/Gyr`, `478x` below AU Mic) are all independently verified.

However, adversarial code and statistical auditing uncovered **two concrete numerical bugs** in the post-detection Model C aggregation/upper-limit code and **one undisclosed one-sided test** that must be corrected before acceptance:

1. **Major Statistical Bug (`src/hwo_flares/ffd.py:164-168`, `175-178`):** Zero-flare 95% upper limits (`rate_e34_ul95` and `escape_earth_atm_per_gyr`) for all 32 `QUIET_UPPER_LIMIT` stars apply Jensen's inequality in the anti-conservative direction (`2.9957 / (T * E_alpha[I(alpha)])` instead of solving `E_alpha[exp(-T * R_34 * I(alpha))] = 0.05`), biasing `rate_e34_ul95` low by a **median factor of `7.45x` (range `1.48x–113.25x`)** relative to exact Bayesian marginalization (and `3.37x` median, range `1.24x–18.79x`, relative to fixed $\alpha = 2.0$). In addition, upper-limit flare power is integrated over 6 decades (`[1e31, 1e37]` erg, `ffd.py:175-178`) whereas detected-star flare power is integrated over 4 decades (`[1e32, 1e36]` erg, `ffd.py:257-262`).
2. **Moderate Code Bug (`src/hwo_flares/run_hwo_census.py:112-121`):** `hierarchical_alpha_all_b` (`1.741`) was computed using Model A's completeness curve (`r["completeness_a"]` hardcoded at `run_hwo_census.py:116`) instead of `r["completeness_b"]`. Fixing this shifts Model B's population slope to **`1.799 [1.659, 1.945]`**.
3. **Minor Statistical Reporting Omission (`STATUS.md:24`, `GRIEF.md:17-18`):** The reported Ca II H&K `log R'_HK` Mann-Whitney `p = 0.0216` (Consensus) and `p = 0.1609` (Model A) are **one-sided** (`alternative='greater'`); the two-sided p-values are **`p = 0.0432`** (still `< 0.05`) and **`p = 0.3218`**.

Because Model A and Model B flare detections are completely unaffected and the headline detected-star finding stands, this warrants **MINOR REVISION** rather than a full rework.

---

## 1. Audit Checklist Verification

### 1.1 Git Pre-Registration Ordering — PASS
Verified via `git log --format=... --name-status`:
- **`5d711432`** (`2026-12-13 15:35:47 -0500`): Committed `FREEZE.md`, `ASSUMPTIONS.md`, all 9 `src/hwo_flares/*.py` modules, `tests/test_hwo_flares.py`, `results/pre_unblind_benchmark.json` (4,500 trials), and `results/controls_validation.json`.
- **`1355605a`** (`2026-12-13 15:40:38 -0500`): Added only `GRIEF.md`, `STATUS.md`, `data/hwo_tier1_exep.csv`, `results/hwo_tier1_census.csv`, and `results/hwo_tier1_census.json`. Zero source code or test modifications after freeze.
- **`83d8b62a`** (`2026-12-13 15:41:58 -0500`): Updated `STATUS.md` with fresh-clone SHA-256 hashes.

### 1.2 `pytest` & Fresh-Clone Bitwise Reproducibility — PASS
Cloned `83d8b62a` via `git bundle` to an isolated clean-room directory, symlinked the read-only raw MAST FITS cache, and executed:
- **`pytest -v`:** **9 / 9 PASSED** in `3.21s`.
- **`python -m hwo_flares.run_hwo_census`:** Completed in `38s` with **EXACT BITWISE SHA-256 MATCH** against committed `83d8b62a`:
  - `results/hwo_tier1_census.json`: `6a4afbfe86630def51ac388c7e685e46f6dc7ebab688662fb01bb481ff39beb7`
  - `results/hwo_tier1_census.csv`: `54d2493bc03c3b5fb78c27b7473710f5dc29eec883461c50acbc40a423b0af73`

### 1.3 NASA ExEP `DI_STARS_EXEP` Coverage — PASS (with minor doc discrepancy)
- `data/hwo_tier1_exep.csv` contains **47** official `target_group='A'` stars.
- Independent live MAST CAOM query for all 47 TIC IDs returned **414** raw rows, **234** 2-minute SPOC `_lc.fits` rows across **46 / 47** stars (only `HD 149661` / TIC `58092025` lacks 2-min SPOC coverage), matching the **234** FITS files on disk, `0` empty FITS files, and **`5,272.033`** star-days in `results/hwo_tier1_census.json`.
- **Minor doc discrepancy:** `FREEZE.md:10` states `255 total sectors`, whereas live MAST and `STATUS.md:19` have `234 unique sectors`. No data were dropped; `FREEZE.md:10` appears to reflect a pre-filter metadata count.

### 1.4 Control Stars (`results/controls_validation.json`) — PASS
All reported control numbers verified identically against `results/controls_validation.json`:
- **AU Mic (`POS_CONTROL`, TIC `441420236`):** `3` sectors, `71.209 d`, `sigma = 330.5 ppm`, `91` Model A / `103` Model B / `84` Consensus flares, $\alpha_A = 1.636$, $R_{34,A} = 1.150 \times 10^{-1}\,\mathrm{d}^{-1}$, escape = **`142.472 Earth-atm/Gyr`** (`0.5241 Earth-oceans/Gyr`) $\to$ **`HIGH`**.
- **4 Quiet G-Dwarf Negative Controls (`16 Cyg A`, `16 Cyg B`, `HD 101364`, `HD 1461`):** `423.916` total star-days; `1` Model A detection (`16 Cyg B`, sector 54, `BTJD = 2783.6150`, `peak_snr = 5.90`, `dur = 90.0 min`, `E = 3.88e34 erg`), `0` Model B detections, **`0` Consensus detections**.

### 1.5 Physics, FFD, Ca II H&K, and Disclosures — PASS WITH REVISIONS REQUIRED
- `physics.py:48-81` (`tess_to_bolometric_factor`) and `physics.py:117-138` (`energy_limited_escape_rate`) verified from first principles against Shibayama et al. (2013) Eq. (5)–(6) and Watson+1981/Luger+2015. Exact.
- `ffd.py:219-224` (2D inhomogeneous Poisson likelihood) and `ffd.py:335-339` (analytical Gamma marginalization of per-star rates $R_{34,i}$) verified exact.
- Detected-star headline verified: **0 / 46** in `HIGH` or `MODERATE` for both Model A (`14 LOW`, `32 QUIET_UPPER_LIMIT`) and Consensus (`9 LOW`, `37 QUIET_UPPER_LIMIT`). Highest detected star is `HD 10361` (`0.2979 Earth-atm/Gyr`, `R_34 = 7.976e-4/d`).
- Cross-star timestamp scan of all 17 Model A flares confirmed **exactly one** blend coincidence (`< 0.05 d`): `HD 201091` (61 Cyg A) and `HD 201092` (61 Cyg B) at `sector 56, BTJD = 2826.4361` (`sep = 19.60"`), properly disclosed in `GRIEF.md:5-8`.
- Superflare sensitivity floor verified: median $\log_{10} E_{50} = 33.119\,$erg (range `32.314–33.572`) for the 32 quiet stars (`33.084` across all 46), properly disclosed in `GRIEF.md:21-23`.

---

## 2. Concrete Findings Requiring Revision

### Finding 1 (MAJOR): Anti-Conservative Jensen's Inequality Bug & Energy-Range Mismatch in Zero-Flare Upper Limits
- **Locations:** `src/hwo_flares/ffd.py:161-180` vs `src/hwo_flares/ffd.py:255-263`; reported in `STATUS.md:31` and `results/hwo_tier1_census.{json,csv}`.
- **Defect A (Jensen's Inequality):** For `n_flares == 0`, `ffd.py:164-168` computes:
  ```python
  eff_i = float(np.sum(weights_a * i_alpha))
  r34_ul95 = 2.995732273553991 / (obs_days * eff_i)
  ```
  Because $I(\alpha) \propto (E_{50}/10^{34})^{1-\alpha}$ grows exponentially with $\alpha$ whenever $E_{50} < 10^{34}\,$erg, averaging $I(\alpha)$ over $\alpha \sim \mathcal{N}(2.0, 0.4^2)$ on $[1.25, 3.25]$ is dominated by the $\alpha \sim 3$ tail. Since $\exp(-T R I(\alpha))$ is strictly convex, $\mathbb{E}_\alpha[\exp(-T R I(\alpha))] > \exp(-T R \mathbb{E}_\alpha[I(\alpha)])$, making the committed `r34_ul95` strongly **anti-conservative**:
  - Compared to the exact Bayesian marginalized 95% upper limit solving $\sum w_\alpha \exp(-T R_{34} I(\alpha)) = 0.05$: `r34_exact / r34_code` has **median `7.453x` (range `1.477x` to `113.249x`)** across the 32 quiet Tier-1 stars.
  - Compared to evaluating $I(\alpha)$ at fixed $\alpha = 2.0$: `r34_alpha2 / r34_code` has **median `3.373x` (range `1.237x` to `18.788x`)**.
- **Defect B (Energy Integration Range Mismatch):** `ffd.py:175-178` integrates upper-limit flare power over `log_e_grid` = `[1e31, 1e37]` erg (6 decades, $\ln 10^6 = 13.816$), whereas `ffd.py:257-262` integrates detected-star flare power over `[1e32, 1e36]` erg (4 decades, $\ln 10^4 = 9.210$) — a `1.50x` internal inconsistency at $\alpha = 2.0$.
- **Quantitative Impact on Quiet Tier-1 Stars (`n = 32`):**
  - Committed (`STATUS.md:31`): median `escape_earth_atm_per_gyr` UL = `0.155`, with `2/32` stars (`HD 141004`, `HD 131977`) having UL $\ge 1.0\,$Earth-atm/Gyr.
  - Fixed $\alpha = 2.0$ on consistent `[1e32, 1e36]` erg: median escape UL = **`0.274 Earth-atm/Gyr`**, with **`6/32`** stars having UL $\ge 1.0$ (`0/32` $\ge 10.0$).
  - Exact $\alpha$-marginalized on `[1e32, 1e36]` erg: median escape UL = **`0.638 Earth-atm/Gyr`**, with **`12/32`** stars having UL $\ge 1.0$ and **`1/32`** $\ge 10.0$.
- **Required Fix:** Replace `ffd.py:164-178` with exact marginalization solving $\sum_\alpha w_\alpha \exp(-T R_{34} I(\alpha)) = 0.05$ (or explicitly adopt fixed $\alpha = 2.0$ and document it), use the identical `[1e32, 1e36]` erg power-integration band for both `n_flares == 0` and `n_flares > 0`, update `STATUS.md:31`, and add a permanent `pytest` regression test in `tests/test_hwo_flares.py` verifying `P(N=0 | R_34_ul95) <= 0.05` (Rule 4 of `SWARM_IT_RULES.md`).

### Finding 2 (MODERATE): Hardcoded `completeness_a` in Model B Hierarchical Population Slope
- **Location:** `src/hwo_flares/run_hwo_census.py:112-121` (specifically line `116`), reported in `STATUS.md:26`.
- **Defect:** `_pop_alpha` hardcodes `comp = CompletenessCurve(**r["completeness_a"])` even when invoked as `_pop_alpha(star_results, "flares_b")`.
- **Quantitative Impact:**
  - Committed (using `completeness_a`): $\alpha_B = 1.741\,[1.612, 1.877]$.
  - Corrected (using `completeness_b`): $\alpha_B = \mathbf{1.799\,[1.659, 1.945]}$ (`+0.057`, closer to Model A's `1.922 [1.779, 2.070]`).
  - For completeness, deduplicating `HD 201092` (61 Cyg B) shifts Model A's population slope slightly from `1.922` to `1.894 [1.749, 2.045]`, and the 9 Consensus flares alone yield `1.911 [1.726, 2.104]`.
- **Required Fix:** Pass the matching completeness key (`completeness_b` for `flares_b`) in `run_hwo_census.py:112-121`, add a regression test, and update `STATUS.md:26`.

### Finding 3 (MINOR): Undisclosed One-Sided Mann-Whitney Test on `log R'_HK`
- **Locations:** `STATUS.md:24`, `GRIEF.md:17-18`.
- **Defect:** Independent recomputation confirms `0` missing `log_rhk` values and exact medians (`-4.646` vs `-4.891` for Consensus `n=9` vs `37`; `-4.819` vs `-4.859` for Model A `n=14` vs `32`), but:
  - Consensus Mann-Whitney U (`U = 240.0`): one-sided (`greater`) **`p = 0.0216`**, two-sided **`p = 0.0432`**.
  - Model A Mann-Whitney U (`U = 266.0`): one-sided (`greater`) **`p = 0.1609`**, two-sided **`p = 0.3218`**.
- **Required Fix:** Explicitly label `p = 0.0216` as one-sided and report the two-sided `p = 0.0432` alongside it in `STATUS.md` and `GRIEF.md`.

### Finding 4 (MINOR): Additional Methodological & Documentation Items
1. **`run_hwo_census.py:123`:** `by_spectral_class` loops only over `("F", "G", "K")`, omitting the single M0V Tier-1 star (`HD 202560`, TIC `159746875`, `1` Consensus flare) so the spectral-class counts sum to `45` instead of `46`. Include `"M"` in the loop or note it explicitly.
2. **`run_hwo_census.py:54-60`:** `ffd_consensus` passes `completeness_a` rather than joint $A \cap B$ completeness; disclose this slight approximation in `ASSUMPTIONS.md` or `GRIEF.md`.
3. **`GRIEF.md:12`:** Discloses `HD 10361` (p Eri, `11.30"` K2V+K2V binary) but should also note that its companion `HD 10360` (TIC `231005905`) is likewise in the Tier-1 census (`93.542 d`, `0` detections).
4. **`FREEZE.md:10` vs `STATUS.md:19`:** Add a one-line note in `STATUS.md` explaining that the `255` pre-freeze metadata count reduced to `234` unique 2-minute SPOC `_lc.fits` sectors upon deduplication/filtering (0 failed downloads).

---

## 3. Conditions for `VERDICT: ACCEPT`

1. Fix `src/hwo_flares/ffd.py:164-180` (eliminate Jensen's inequality bias in zero-flare upper limits and harmonize energy integration bounds to `[1e32, 1e36]` erg).
2. Fix `src/hwo_flares/run_hwo_census.py:112-121` (use `completeness_b` for `hierarchical_alpha_all_b`) and include `"M"` in `by_spectral_class` (`run_hwo_census.py:123`).
3. Add permanent `pytest` regression tests in `tests/test_hwo_flares.py` covering both fixes (Rule 4).
4. Re-run `run_hwo_census` cleanly (without altering frozen Model A/B detectors), update `STATUS.md` and `GRIEF.md` (including explicit one-sided/two-sided Mann-Whitney p-values and `HD 10360` note), commit, and verify fresh-clone bitwise SHA-256 reproducibility.
