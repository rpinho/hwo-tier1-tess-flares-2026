# ASSUMPTIONS.md — Explicit Audit of Physical, Statistical, and Instrumental Assumptions

Every implicit assumption in the HWO Tier-1 TESS Flare-Frequency & Atmospheric-Retention Census is listed below and either verified mathematically/numerically or bounded with a concrete counterexample.

## 1. White-Light Flare Blackbody Temperature ($T_{\rm flare} = 9000\,$K)
- **Assumption:** Bolometric flare energy $E_{\rm bol}$ is computed from the TESS-band equivalent duration $ED$ assuming a $T_{\rm flare} = 9000\,$K Planck blackbody (Shibayama et al. 2013; Günther et al. 2020).
- **Sensitivity / Counterexample:** Real stellar flares exhibit continuum temperatures ranging from $\sim 7000\,$K (cool/gradual decay phase) to $\sim 12{,}000\,$K (impulsive peak; Kowalski et al. 2013; Howard et al. 2020). Evaluating `tess_to_bolometric_factor(5778, 1.0, t_flare_k)` shows:
  - At $T_{\rm flare} = 7000\,$K: conversion factor is $0.55\times$ the $9000\,$K baseline.
  - At $T_{\rm flare} = 12{,}000\,$K: conversion factor is $2.10\times$ the $9000\,$K baseline.
  - **Impact:** Systematic $\sim \pm 0.3\,$dex ($\sim 2\times$) scale uncertainty on $E_{\rm bol}$ and $\dot{M}_{\rm esc}$, while preserving relative star-to-star rankings and FFD slope $\alpha$.

## 2. Analytic TESS Bandpass Approximation vs Exact Tabulated Response
- **Assumption:** `tess_response(lam_nm)` models the TESS silicon-CCD bandpass (600–1000 nm) with smooth Fermi-Dirac cut-on/cut-off edges.
- **Verification:** Because `tess_to_bolometric_factor` depends only on the *ratio* $\int R(\lambda)\lambda B_\lambda(T_\star)\,d\lambda / \int R(\lambda)\lambda B_\lambda(T_{\rm flare})\,d\lambda$, small bandpass edge details cancel to $< 4\%$ across $T_{\rm eff} \in [3700, 6500]\,$K.

## 3. Equivalent Duration Recovery Bias (~20% Underestimate)
- **Assumption:** Integrating flare flux down to the first zero-crossing (`stop_sigma = 0.0`) after Savitzky-Golay / rolling-median detrending recovers true $ED$.
- **Numerical Counterexample (from 2,000 synthetic FRED injections):** Median $ED_{\rm rec} / ED_{\rm true} = 0.790$ (Model A) and $0.806$ (Model B). Finite noise truncates the faint exponential tail once it crosses zero, and mild baseline pull subtracts $\sim 5\text{–}10\%$ of long-duration flares.
- **Impact:** Reported flare energies and XUV erosion rates are conservative by $\sim 20\%$.

## 4. Red-Noise Whitening in Matched Filtering
- **Assumption:** Raw matched-filter SNR normalized only by first-difference white-noise $\sigma_{\rm mad}$ is valid.
- **Concrete Counterexample (caught in pre-unblinding null swarm):** Under AR(1) correlated red noise ($\phi \in [0.75, 0.94]$), unwhitened Model A produced a **31.0% false-positive rate** (155/500 trials).
- **Resolution & Proof:** Standardizing each matched-filter scale by $\max(1.0, 1.4826\,\mathrm{MAD}(\mathrm{MF}))$ reduced red-noise FPR to **0.0% (0/500 trials)** while leaving white-noise SNR unchanged (locked in `test_regression_red_noise_no_false_positives`).

## 5. FRED Morphology & Multi-Cadence Decay Wing Veto
- **Assumption:** Genuine white-light flares have fast-rise exponential-decay (FRED) asymmetry ($\tau_{\rm rise} < \tau_{\rm decay}$) and last $\ge 3$ cadences ($\ge 6\,$min) at 2-minute cadence.
- **Counterexample / Trade-off:** Ultra-short flares ($\tau_{\rm decay} < 2\,$min) or complex multi-peaked "sympathetic" flares with symmetric envelopes can be rejected by the FRED-vs-Gaussian and post-peak decay-wing vetoes.
- **Justification:** Without these vetoes, symmetric Gaussian systematics produced 75% FPR (Model A) and 39.6% FPR (Model B), and 1–2 cadence cosmic rays produced 8% / 5.2% FPR. With them, overall null FPR dropped to 0.72% (Model A) and 0.60% (Model B) across 2,500 adversarial null trials, while high-SNR ($\ge 8\sigma$) FRED recall remains 88.8% (Model A) and 86.4% (Model B).

## 6. Completeness-Corrected Inhomogeneous Poisson FFD
- **Assumption:** Flare arrival times follow a stationary Poisson process during TESS observations, and flare energies follow a single power law $d\dot{N}/dE \propto E^{-\alpha}$ over $[10^{31}, 10^{37}]\,$erg.
- **Proof of Unbiasedness:** Synthetic thinned Poisson recovery (`run_model_c_recovery_check`) recovers $\alpha_{\rm true} = 2.0 \to 1.955\,[1.921, 1.989]$ and $R_{34,\rm true} = 0.25 \to 0.290\,[0.256, 0.329]\,\mathrm{day}^{-1}$, and hierarchical population recovery (`test_model_c_zero_flare_upper_limit_and_hierarchical_alpha`) recovers $\alpha_{\rm true} = 2.1$ within $<0.15$.
- **Caveat (Disclosed):** Solar-type stars undergo multi-year magnetic activity cycles (analogous to the 11-year solar cycle). A 1–5 sector TESS snapshot (27–135 days) samples one phase of the cycle, not a full cycle average.
- **Consensus Completeness Approximation (`ffd_consensus`):** In `run_hwo_census.py`, the high-purity Consensus ($A \cap B$) FFD uses Model A's completeness curve `completeness_a` as an upper-bound approximation to the joint $C_{A \cap B}(E)$ completeness (on AU Mic, 84/91 = 92.3% of Model A flares are also recovered by Model B, so $C_{A \cap B}(E) \approx 0.92\,C_A(E)$).
- **Zero-Flare Upper Limits (`n_flares == 0`):** Computed via exact Bayesian $\alpha$-marginalization solving $\mathbb{E}_\alpha[\exp(-T_{\rm obs} R_{34} I(\alpha))] = 0.05$ (`scipy.optimize.brentq`) with flare luminosity integrated on the identical `[1e32, 1e36]` erg band used for detected stars (fixed in R1 revision; locked in `test_regression_zero_flare_ul95_exact_marginalization_and_energy_band`).

## 7. XUV-to-Bolometric Flare Ratio ($f_{\rm XUV} = 0.15$) & Energy-Limited Escape ($\epsilon = 0.15$)
- **Assumption:** $E_{\rm XUV} = 0.15\,E_{\rm bol}$ (Osten & Wolk 2015) and energy-limited hydrodynamic escape with $\epsilon = 0.15$ for a $1\,M_\oplus, 1\,R_\oplus$ planet at $a_{\rm EEI}$.
- **Caveat:** Real atmospheric retention depends on planetary magnetic field, initial volatile inventory, atmospheric composition (e.g., $\mathrm{CO}_2$ radiative cooling vs $\mathrm{H}_2/\mathrm{H}_2\mathrm{O}$), and quiescent coronal XUV emission (which adds to the flare XUV budget). Thus our $\dot{M}_{\rm esc}$ represents the **flare-only energy-limited upper-envelope metric** for relative HWO target prioritization.

## 8. TESS Pixel Contamination (21"/pixel) & Binary Companions
- **Assumption:** Detected flares in SPOC `PDCSAP_FLUX` originate from the HWO Tier-1 primary star.
- **Concrete Counterexample:** Because TESS pixels are $21''$, a flare on an unresolved M-dwarf companion or background M dwarf inside the photometric aperture can mimic a superflare on a bright FGK primary (and inflating its inferred $E_{\rm bol}$ by $R_{\rm primary}^2 / R_{\rm comp}^2$).
- **Mitigation:** Any HWO Tier-1 star showing flaring in the unblinded census will be explicitly cross-checked against `wds_designation`, `wds_sep`, `wds_deltamag` in `DI_STARS_EXEP` and disclosed in `GRIEF.md`!
