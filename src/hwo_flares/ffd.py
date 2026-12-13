"""Model C: Bayesian hierarchical power-law FFD with injection-recovery completeness
correction and UV/XUV atmospheric-erosion risk ranking.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import numpy as np
from scipy.optimize import minimize, brentq

from .physics import (
    SEC_PER_DAY,
    eei_flare_xuv_flux,
    energy_limited_escape_rate,
    classify_erosion_risk,
)


@dataclass
class CompletenessCurve:
    """Logistic completeness function C(E) = 1 / (1 + exp(-k * (log10(E) - log10(E50))))."""
    log10_e50: float
    slope_k: float
    n_trials: int
    n_recovered: int

    def eval(self, energy_erg: np.ndarray | float) -> np.ndarray | float:
        log_e = np.log10(np.maximum(energy_erg, 1e20))
        x = np.clip(self.slope_k * (log_e - self.log10_e50), -40.0, 40.0)
        return 1.0 / (1.0 + np.exp(-x))

    def to_dict(self) -> dict:
        return asdict(self)


def fit_logistic_completeness(
    inj_energies_erg: np.ndarray,
    recovered_mask: np.ndarray,
) -> CompletenessCurve:
    """Fit logistic completeness C(E) by regularized Bernoulli maximum likelihood."""
    log_e = np.log10(np.asarray(inj_energies_erg, dtype=np.float64))
    y = np.asarray(recovered_mask, dtype=np.float64)
    n_trials = int(len(y))
    n_rec = int(np.sum(y > 0.5))

    if n_trials == 0:
        return CompletenessCurve(log10_e50=33.0, slope_k=5.0, n_trials=0, n_recovered=0)
    if n_rec == 0:
        return CompletenessCurve(
            log10_e50=float(np.max(log_e) + 0.5),
            slope_k=5.0,
            n_trials=n_trials,
            n_recovered=0,
        )
    if n_rec == n_trials:
        return CompletenessCurve(
            log10_e50=float(np.min(log_e) - 0.5),
            slope_k=5.0,
            n_trials=n_trials,
            n_recovered=n_rec,
        )

    # Initial guess near median transition
    rec_lo = float(np.percentile(log_e[y > 0.5], 15))
    miss_hi = float(np.percentile(log_e[y <= 0.5], 85))
    e50_init = 0.5 * (rec_lo + miss_hi)

    def neg_log_lik(params: np.ndarray) -> float:
        e50, log_k = params
        k = np.exp(np.clip(log_k, -1.0, 3.5))
        z = np.clip(k * (log_e - e50), -35.0, 35.0)
        # log(1 + exp(-z)) stably
        nll = np.sum(np.logaddexp(0.0, -z) + (1.0 - y) * z)
        # Mild regularizer on log_k around log(6.0) to avoid step-function degeneracy
        reg = 0.15 * (log_k - np.log(6.0)) ** 2
        return float(nll + reg)

    res = minimize(
        neg_log_lik,
        x0=np.array([e50_init, np.log(6.0)]),
        method="Nelder-Mead",
        options={"maxiter": 1000},
    )
    e50_hat = float(res.x[0])
    k_hat = float(np.exp(np.clip(res.x[1], -1.0, 3.5)))
    return CompletenessCurve(
        log10_e50=e50_hat,
        slope_k=k_hat,
        n_trials=n_trials,
        n_recovered=n_rec,
    )


@dataclass
class FFDResult:
    n_flares: int
    obs_days: float
    alpha_med: float
    alpha_lo16: float
    alpha_hi84: float
    rate_e33_med: float          # cumulative flare rate >= 1e33 erg [day^-1]
    rate_e33_lo16: float
    rate_e33_hi84: float
    rate_e34_med: float          # cumulative flare rate >= 1e34 erg [day^-1]
    rate_e34_lo16: float
    rate_e34_hi84: float
    rate_e34_ul95: float         # 95% upper limit [day^-1] (useful when n_flares==0)
    is_upper_limit: bool
    mean_bol_lum_erg_s: float    # completeness-corrected <L_flare,bol> [erg/s]
    eei_xuv_flux_erg_cm2_s: float
    escape_earth_atm_per_gyr: float
    escape_earth_oceans_per_gyr: float
    risk_tier: str

    def to_dict(self) -> dict:
        return asdict(self)


def fit_bayesian_ffd(
    flare_energies_erg: np.ndarray,
    obs_days: float,
    completeness: CompletenessCurve,
    a_eei_au: float,
    e_min_erg: float = 1e31,
    e_max_erg: float = 1e37,
    alpha_prior_mean: float = 2.0,
    alpha_prior_std: float = 0.4,
    f_xuv: float = 0.15,
) -> FFDResult:
    """Exact 2D numerical quadrature Bayesian power-law FFD with completeness correction.

    Model:
        d(rate)/dE = R_34 * (alpha - 1) / E_34 * (E / E_34)^(-alpha)
    where R_34 = rate(E >= 1e34 erg) [day^-1], so integrating from E_34 to inf gives R_34.
    (Note: truncated upper cutoff E_max = 1e37 erg prevents unphysical infinite energy.)
    """
    energies = np.asarray(flare_energies_erg, dtype=np.float64)
    energies = energies[np.isfinite(energies) & (energies > 0.0)]
    n_flares = int(len(energies))
    e_ref = 1e34

    # Integration grid in log10(E)
    log_e_grid = np.linspace(np.log10(e_min_erg), np.log10(e_max_erg), 400)
    e_grid = 10.0**log_e_grid
    c_grid = np.asarray(completeness.eval(e_grid), dtype=np.float64)

    # Alpha grid
    alpha_grid = np.linspace(1.25, 3.25, 121)
    # Prior on alpha: truncated Gaussian N(alpha_prior_mean, alpha_prior_std^2)
    log_prior_alpha = -0.5 * ((alpha_grid - alpha_prior_mean) / alpha_prior_std) ** 2

    # For each alpha, compute completeness-weighted effective integral:
    # I(alpha) = int_{e_min}^{e_max} [(alpha - 1) / E_ref * (E / E_ref)^(-alpha)] * C(E) dE
    # so expected N_obs(R_34, alpha) = obs_days * R_34 * I(alpha)
    i_alpha = np.zeros_like(alpha_grid)
    for idx, a in enumerate(alpha_grid):
        pdf_e = ((a - 1.0) / e_ref) * (e_grid / e_ref) ** (-a)
        # Integrate in dE = E * ln(10) * d(log10 E)
        integrand = pdf_e * c_grid * e_grid * np.log(10.0)
        i_alpha[idx] = float(np.trapezoid(integrand, log_e_grid))

    if n_flares == 0:
        # Exact Bayesian marginalized Poisson 95% upper limit for 0 events:
        # solve E_alpha[exp(-obs_days * R_34 * I(alpha))] = 0.05 via brentq.
        # (Avoids anti-conservative Jensen's inequality bias from 2.9957 / (T * E[I]).)
        weights_a = np.exp(log_prior_alpha - np.max(log_prior_alpha))
        weights_a /= np.sum(weights_a)
        pos_i = i_alpha[i_alpha > 0.0]
        if obs_days > 0.0 and len(pos_i) > 0:
            def _surv_minus_05(r_val: float) -> float:
                return float(np.sum(weights_a * np.exp(-obs_days * r_val * i_alpha))) - 0.05

            r_hi = 2.995732273553991 / (obs_days * float(np.min(pos_i)))
            while _surv_minus_05(r_hi) > 0.0 and r_hi < 1e12:
                r_hi *= 2.0
            r34_ul95 = float(brentq(_surv_minus_05, 0.0, r_hi, xtol=1e-15, rtol=1e-12))
        else:
            r34_ul95 = float("nan")

        # Upper-limit flare power integrated on the SAME [1e32, 1e36] erg band as detected stars
        log_e_pow = np.linspace(32.0, 36.0, 200)
        e_pow = 10.0**log_e_pow
        a0 = alpha_prior_mean
        pdf_0 = ((a0 - 1.0) / e_ref) * (e_pow / e_ref) ** (-a0)
        e_per_day = r34_ul95 * float(np.trapezoid(e_pow * pdf_0 * e_pow * np.log(10.0), log_e_pow))
        lum_ul = e_per_day / SEC_PER_DAY
        fxuv_ul = eei_flare_xuv_flux(lum_ul, a_eei_au, f_xuv=f_xuv)
        esc_ul = energy_limited_escape_rate(fxuv_ul)
        r33_ul = r34_ul95 * (1e33 / e_ref) ** (1.0 - a0)

        return FFDResult(
            n_flares=0,
            obs_days=float(obs_days),
            alpha_med=float(a0),
            alpha_lo16=float(a0 - alpha_prior_std),
            alpha_hi84=float(a0 + alpha_prior_std),
            rate_e33_med=0.0,
            rate_e33_lo16=0.0,
            rate_e33_hi84=float(r33_ul),
            rate_e34_med=0.0,
            rate_e34_lo16=0.0,
            rate_e34_hi84=float(r34_ul95),
            rate_e34_ul95=float(r34_ul95),
            is_upper_limit=True,
            mean_bol_lum_erg_s=float(lum_ul),
            eei_xuv_flux_erg_cm2_s=float(fxuv_ul),
            escape_earth_atm_per_gyr=float(esc_ul["earth_atm_per_gyr"]),
            escape_earth_oceans_per_gyr=float(esc_ul["earth_oceans_per_gyr"]),
            risk_tier="QUIET_UPPER_LIMIT",
        )

    # Exact 2D grid over (alpha, log10 R_34)
    # Estimate rough center for log10 R_34
    eff_i_mid = float(np.interp(alpha_prior_mean, alpha_grid, i_alpha))
    r34_est = max(n_flares / max(obs_days * max(eff_i_mid, 1e-12), 1e-12), 1e-8)
    log_r_grid = np.linspace(np.log10(r34_est) - 4.0, np.log10(r34_est) + 4.0, 161)
    r_grid = 10.0**log_r_grid

    sum_log_e_ratio = float(np.sum(np.log(energies / e_ref)))
    # Log-likelihood on 2D grid: shape (n_alpha, n_r)
    # ln L = sum_j [ ln(R_34) + ln(alpha - 1) - alpha * ln(E_j / E_ref) + const ] - obs_days * R_34 * I(alpha)
    # Note: completeness C(E_j) does not depend on (alpha, R_34), so it's an additive constant.
    a_col = alpha_grid[:, None]
    i_col = i_alpha[:, None]
    r_row = r_grid[None, :]

    log_lik = (
        n_flares * np.log(r_row)
        + n_flares * np.log(a_col - 1.0)
        - a_col * sum_log_e_ratio
        - obs_days * r_row * i_col
    )
    # Jeffreys/log-uniform prior on R_34 is uniform in log10(R_34), plus Gaussian prior on alpha
    log_post = log_lik + log_prior_alpha[:, None]
    log_post -= np.max(log_post)
    post = np.exp(log_post)
    post /= np.sum(post)

    # Marginalize for alpha
    p_alpha = np.sum(post, axis=1)
    cdf_a = np.cumsum(p_alpha)
    a_lo, a_med, a_hi = np.interp([0.16, 0.50, 0.84], cdf_a, alpha_grid)

    # Marginalize for R_34
    p_r34 = np.sum(post, axis=0)
    cdf_r34 = np.cumsum(p_r34)
    lr34_lo, lr34_med, lr34_hi, lr34_95 = np.interp([0.16, 0.50, 0.84, 0.95], cdf_r34, log_r_grid)
    r34_lo, r34_med, r34_hi, r34_95 = (
        float(10.0**lr34_lo),
        float(10.0**lr34_med),
        float(10.0**lr34_hi),
        float(10.0**lr34_95),
    )

    # Posterior distribution of R_33 = R_34 * (1e33 / 1e34)^(1 - alpha)
    r33_2d = r_row * (0.1 ** (1.0 - a_col))
    flat_r33 = r33_2d.ravel()
    flat_p = post.ravel()
    ord33 = np.argsort(flat_r33)
    cdf33 = np.cumsum(flat_p[ord33])
    r33_lo, r33_med, r33_hi = np.interp([0.16, 0.50, 0.84], cdf33, flat_r33[ord33])

    # Posterior median of time-averaged bolometric flare luminosity [erg/s]
    # Integrated over [1e32, 1e36] erg (physical white-light flare range for FGK/M stars)
    log_e_pow = np.linspace(32.0, 36.0, 200)
    e_pow = 10.0**log_e_pow
    e_int_alpha = np.zeros_like(alpha_grid)
    for idx, a in enumerate(alpha_grid):
        pdf_e = ((a - 1.0) / e_ref) * (e_pow / e_ref) ** (-a)
        e_int_alpha[idx] = float(np.trapezoid(e_pow * pdf_e * e_pow * np.log(10.0), log_e_pow))
    lum_2d = (r_row * e_int_alpha[:, None]) / SEC_PER_DAY
    flat_lum = lum_2d.ravel()
    ord_l = np.argsort(flat_lum)
    cdf_l = np.cumsum(flat_p[ord_l])
    lum_med = float(np.interp(0.50, cdf_l, flat_lum[ord_l]))

    fxuv = eei_flare_xuv_flux(lum_med, a_eei_au, f_xuv=f_xuv)
    esc = energy_limited_escape_rate(fxuv)
    tier = classify_erosion_risk(r34_med, esc["earth_atm_per_gyr"], is_upper_limit=False)

    return FFDResult(
        n_flares=n_flares,
        obs_days=float(obs_days),
        alpha_med=float(a_med),
        alpha_lo16=float(a_lo),
        alpha_hi84=float(a_hi),
        rate_e33_med=float(r33_med),
        rate_e33_lo16=float(r33_lo),
        rate_e33_hi84=float(r33_hi),
        rate_e34_med=r34_med,
        rate_e34_lo16=r34_lo,
        rate_e34_hi84=r34_hi,
        rate_e34_ul95=r34_95,
        is_upper_limit=False,
        mean_bol_lum_erg_s=lum_med,
        eei_xuv_flux_erg_cm2_s=fxuv,
        escape_earth_atm_per_gyr=float(esc["earth_atm_per_gyr"]),
        escape_earth_oceans_per_gyr=float(esc["earth_oceans_per_gyr"]),
        risk_tier=tier,
    )


def fit_hierarchical_population_alpha(
    star_flares_list: list[tuple[np.ndarray, float, CompletenessCurve]],
    alpha_prior_mean: float = 2.0,
    alpha_prior_std: float = 0.5,
    e_min_erg: float = 1e31,
    e_max_erg: float = 1e37,
) -> dict[str, float]:
    """Hierarchical Bayesian shared-slope FFD across a population of stars.

    Each star i has its own nuisance rate R_{34,i} (analytically marginalized out
    under a scale-invariant Gamma/log-uniform prior via Gamma(N_i) / (T_i * I_i(alpha))^N_i),
    yielding an exact 1D posterior for the population FFD slope alpha!
    """
    alpha_grid = np.linspace(1.25, 3.25, 201)
    log_e_grid = np.linspace(np.log10(e_min_erg), np.log10(e_max_erg), 300)
    e_grid = 10.0**log_e_grid
    e_ref = 1e34

    log_post = -0.5 * ((alpha_grid - alpha_prior_mean) / alpha_prior_std) ** 2
    total_flares = 0
    n_active_stars = 0

    for energies, obs_days, comp in star_flares_list:
        en = np.asarray(energies, dtype=np.float64)
        en = en[np.isfinite(en) & (en > 0.0)]
        n_i = len(en)
        if n_i == 0 or obs_days <= 0.0:
            continue
        total_flares += n_i
        n_active_stars += 1
        c_grid = np.asarray(comp.eval(e_grid), dtype=np.float64)
        sum_log_er = float(np.sum(np.log(en / e_ref)))

        i_alpha = np.zeros_like(alpha_grid)
        for idx, a in enumerate(alpha_grid):
            pdf_e = ((a - 1.0) / e_ref) * (e_grid / e_ref) ** (-a)
            i_alpha[idx] = float(np.trapezoid(pdf_e * c_grid * e_grid * np.log(10.0), log_e_grid))
        i_alpha = np.maximum(i_alpha, 1e-30)
        # Marginalizing R_{34,i} with prior dR/R gives:
        # int_0^inf R^(n_i - 1) exp(-T_i I_i(a) R) dR = Gamma(n_i) / (T_i I_i(a))^n_i
        log_post += (
            n_i * np.log(alpha_grid - 1.0)
            - alpha_grid * sum_log_er
            - n_i * np.log(obs_days * i_alpha)
        )

    log_post -= np.max(log_post)
    post = np.exp(log_post)
    post /= np.sum(post)
    cdf = np.cumsum(post)
    lo, med, hi = np.interp([0.16, 0.50, 0.84], cdf, alpha_grid)
    return {
        "n_active_stars": int(n_active_stars),
        "total_flares": int(total_flares),
        "alpha_med": float(med),
        "alpha_lo16": float(lo),
        "alpha_hi84": float(hi),
    }
