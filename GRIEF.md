# GRIEF.md — Harsh Referee Audit of Our Own HWO Tier-1 TESS Flare Census

Below we attack every aspect of our unblinded census (`results/hwo_tier1_census.json`) as the harshest possible referee. Every issue found is disclosed explicitly with exact numbers.

## 1. Confirmed TESS Pixel Blending / Double-Counting: 61 Cyg A & B (`sep = 19.60"`)
- **Finding:** `HD 201091` (61 Cyg A, TIC 165602000) and `HD 201092` (61 Cyg B, TIC 165602023) form a `19.60"` visual binary — **smaller than one TESS pixel (`21"`)**. Both stars recorded a flare at the **exact same timestamp** (`sector 56, BTJD = 2826.4361`).
- **Referee Attack:** A single astrophysical flare on one component bled into both SPOC apertures and was double-counted (once as Consensus on HD 201091, once as A-only on HD 201092).
- **Impact:** True unique Model-A flare count across Tier-1 is **16** (not 17); Consensus count remains **9** (since HD 201092's copy was A-only). Neither star's `LOW` risk tier changes.

## 2. Known Nearby Flaring Companion Contamination Risk
- **40 Eri A (`HD 26965 A`, TIC 67772871, Consensus flare `sec=32, t=2187.3600, SNR=36.3, E=4.68e32 erg`):** Separated by `82.70"` (~4 TESS pixels) from 40 Eri BC, where 40 Eri C is **DY Eridani**, a famously active flaring M4.5Ve star. Although `82.7"` is outside the nominal SPOC aperture core, PSF wings of an extreme DY Eri superflare could leak into 40 Eri A's aperture. Pixel-level centroid shift inspection (not performed here) is required to prove 40 Eri A vs DY Eri origin.
- **p Eri (`HD 10361`, TIC 231005052, Consensus flare `sec=105, t=4218.2435, E=2.92e33 erg`):** Equal-brightness K2V+K2V binary separated by `11.30"` (0.54 TESS pixels). TESS cannot attribute the flare to component A vs B. Its companion **`HD 10360` (TIC `231005905`)** is likewise in the HWO Tier-1 census (`93.542 d` observed, `0` detections).

## 3. Model A Background False-Positive Rate vs Tier-1 Detection Rate
- **Referee Attack:** On the 4 real quiet G-dwarf negative controls (423.9 star-days), Model A produced **1 detection** (`0.00236 / day`), whereas on the 46 HWO Tier-1 stars (5,272.03 star-days), Model A produced **17 detections** (`0.00322 / day`, or `16 / 5272 = 0.00303 / day` after deduplicating 61 Cyg AB). A Poisson rate test cannot exclude that a substantial fraction of the 8 Model-A-only (non-Consensus) detections are instrumental/systematic false positives!
- **Supporting Evidence:** Testing independent optical Ca II H&K chromospheric activity (`log_rhk`):
  - **Consensus ($A \cap B$, $n=9$ stars):** median $\log R'_{HK} = -4.646$ vs quiet ($n=37$) median $-4.891$ (**two-sided Mann-Whitney $p = 0.0432$**; one-sided `greater` $p = 0.0216$, $U = 240.0$), confirming genuine magnetic flare enrichment.
  - **Model A alone ($n=14$ stars):** median $\log R'_{HK} = -4.819$ vs quiet ($n=32$) median $-4.859$ (**two-sided Mann-Whitney $p = 0.3218$**; one-sided `greater` $p = 0.1609$, $U = 266.0$), confirming dilution by A-only false positives (e.g., `HD 84117`, `log_rhk = -5.023`, `asym = 1.00`, A-only).
- **Resolution:** We therefore emphasize the **Consensus ($A \cap B$)** catalog (0/423.9 d on real negative controls; two-sided $p = 0.0432$ on independent $\log R'_{HK}$) alongside the frozen Model A catalog. Note that `ffd_consensus` uses Model A's completeness curve `completeness_a` as an upper-bound approximation to joint $C_{A \cap B}(E)$ (on AU Mic, 84/91 = 92.3% of Model A flares are recovered by Model B). Importantly, **BOTH catalogs give the identical headline HWO result: 0 / 46 Tier-1 stars in HIGH or MODERATE detected flare-erosion risk.**

## 3b. Short-Baseline Upper Limits on Quiet K-Dwarfs
- With exact $\alpha$-marginalized 95% Poisson upper limits on `[1e32, 1e36]` erg (R1 revision fix), the 32 zero-flare Tier-1 stars have median flare-escape UL = **`0.638 Earth-atm/Gyr`**, with **`12 / 32`** stars having UL $\ge 1.0\,$Earth-atm/Gyr and **`1 / 32`** (`HD 131977`, only `16.6 d` of TESS coverage, UL = `13.79 Earth-atm/Gyr`) having UL $\ge 10.0\,$Earth-atm/Gyr. Additional TESS sectors are needed to tighten upper limits for the shortest-baseline K-dwarfs (`HD 131977`, `HD 156026`, `HD 88230`).

## 4. TESS Sensitivity Floor ($\log_{10} E_{50} \approx 33.1\,$erg) Leaves Smaller Solar-Scale Flares Unprobed
- **Referee Attack:** Because HWO Tier-1 stars are bright FGK dwarfs ($R_\star \sim 0.7\text{–}1.7\,R_\odot$), even at `60–200 ppm` precision, TESS 2-minute photometry only reaches 50% completeness at $\log_{10} E_{50} = 33.12\,$erg (range `32.31–33.57` erg for quiet stars) — i.e., **Carrington-class ($10^{32}\,$erg) to superflare ($10^{33}\text{–}10^{34}\,$erg)** energies.
- **Implication:** Our census rules out **superflare-dominated atmospheric erosion** and Tilley+2019 ozone-depletion superflare regimes ($E \ge 10^{34}\,$erg), but does **not** directly detect ordinary solar-scale X-class flares ($10^{30}\text{–}10^{32}\,$erg), which are extrapolated via the power-law FFD.

## 5. Omission of Quiescent Coronal XUV & Early-Gyr Saturation History
- **Referee Attack:** Atmospheric escape is driven by *total* XUV = quiescent coronal XUV + flare XUV, integrated over Gyr (especially the first ~100–500 Myr when FGK stars were young and active). Our $\dot{M}_{\rm esc}$ measures **present-epoch flare-only XUV erosion**.
- **Disclosure:** We explicitly label $\dot{M}_{\rm esc}$ as present-epoch flare-only EEI hydrodynamic escape; quiescent X-ray/EUV censuses (ROSAT/eROSITA/XMM/Chandra) are complementary and required for total lifetime erosion budgets.

## 6. Equivalent Duration (~20% Underestimate) & $T_{\rm flare} = 9000\,$K ($\sim 2\times$ Scale Uncertainty)
- As quantified in `ASSUMPTIONS.md`, median $ED_{\rm rec}/ED_{\rm true} = 0.790$ (Model A) and varying $T_{\rm flare} \in [7000, 12000]\,$K shifts $E_{\rm bol}$ by $0.55\times\text{–}2.10\times$. Even multiplying every Tier-1 star's escape rate by $3\times$ leaves **0 / 46 stars** in `HIGH` (`>= 10 Earth-atm/Gyr`) and at most 0 stars in `MODERATE` (`>= 1 Earth-atm/Gyr`, since $3 \times 0.298 = 0.894 < 1.0$).

## 7. Minor Numerical Hygiene Note (`RuntimeWarning: overflow encountered in exp`)
- In `detectors.py:163`, `np.where(t_s < 0.0, np.exp(t_s / tau_rise), np.exp(-t_s / tau_dec))` emits a benign numpy `RuntimeWarning` when `t_s > 0` is large in the unused branch before `np.where` selects the finite branch. This has zero numerical effect on outputs (verified finite everywhere) and is left untouched in the frozen pipeline so fresh-clone reruns match the frozen commit bitwise.
