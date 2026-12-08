"""Complex survey statistics using NCHS Taylor-series linearization and Rao-Wu bootstrap.

All estimators retain the complete sample strata (``SDMVSTRA``) and primary
sampling units (``SDMVPSU``) via a zero-one domain indicator so that variance
estimation matches R ``survey::svydesign(..., nest=TRUE)`` with ``subset()``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import stats


@dataclass(frozen=True)
class SurveyGLMResult:
    """Result container for domain Taylor-linearized weighted least squares."""

    names: tuple[str, ...]
    coef: np.ndarray
    se: np.ndarray
    cov: np.ndarray
    t_stat: np.ndarray
    p_value: np.ndarray
    ci_low: np.ndarray
    ci_high: np.ndarray
    df: int
    n_domain: int
    n_strata_active: int
    n_psu_active: int
    r2_weighted: float
    aic_approx: float

    def as_dict(self) -> dict[str, dict[str, float]]:
        out: dict[str, dict[str, float]] = {}
        for i, nm in enumerate(self.names):
            out[nm] = {
                "beta": float(self.coef[i]),
                "se": float(self.se[i]),
                "t": float(self.t_stat[i]),
                "p": float(self.p_value[i]),
                "ci_low": float(self.ci_low[i]),
                "ci_high": float(self.ci_high[i]),
            }
        return out


def _clean_design_arrays(
    strata: np.ndarray,
    psu: np.ndarray,
    weights: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    st = np.asarray(strata, dtype=float)
    ps = np.asarray(psu, dtype=float)
    wt = np.asarray(weights, dtype=float)
    if not (st.shape == ps.shape == wt.shape):
        raise ValueError("strata, psu, and weights must share the same 1D shape.")
    wt = np.where(np.isfinite(wt) & (wt > 0.0), wt, 0.0)
    return st, ps, wt


def _stratum_psu_total_variance(
    scores: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    lonely_psu: str = "average",
) -> tuple[np.ndarray, int, int]:
    """Compute stratified multistage PSU variance matrix of row score matrix (N x k).

    Implements the standard ultimate-cluster estimator:
        V = sum_h (n_h / (n_h - 1)) * sum_i (z_{hi} - zbar_h)(z_{hi} - zbar_h)^T
    where ``z_{hi}`` is the sum of row scores in stratum ``h``, PSU ``i``.
    Lonely strata (``n_h == 1``) are handled conservatively via average variance
    contribution (matching ``options(survey.lonely.psu = "average")``) or centering.
    """
    n, k = scores.shape
    valid_design = np.isfinite(strata) & np.isfinite(psu)
    uniq_strata = np.unique(strata[valid_design])

    v_mat = np.zeros((k, k), dtype=float)
    n_strata_multi = 0
    lonely_strata: list[np.ndarray] = []
    total_psus = 0
    grand_sum = np.sum(scores[valid_design], axis=0)
    n_strata_total = len(uniq_strata)

    for h in uniq_strata:
        mh = valid_design & (strata == h)
        psus_h = np.unique(psu[mh])
        nh = len(psus_h)
        total_psus += nh
        if nh >= 2:
            z_hi = np.zeros((nh, k), dtype=float)
            for idx_p, p_val in enumerate(psus_h):
                z_hi[idx_p] = np.sum(scores[mh & (psu == p_val)], axis=0)
            z_bar = np.mean(z_hi, axis=0, keepdims=True)
            diff = z_hi - z_bar
            v_mat += (nh / (nh - 1.0)) * (diff.T @ diff)
            n_strata_multi += 1
        elif nh == 1:
            lonely_strata.append(np.sum(scores[mh], axis=0))

    if lonely_strata:
        if lonely_psu == "average" and n_strata_multi > 0:
            v_mat += (len(lonely_strata) / n_strata_multi) * v_mat
        else:
            zbar_global = grand_sum / max(total_psus, 1)
            for z1 in lonely_strata:
                d = (z1 - zbar_global)[:, None]
                v_mat += d @ d.T

    return v_mat, n_strata_total, total_psus


def survey_wls(
    y: np.ndarray,
    x: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray | None = None,
    names: tuple[str, ...] | list[str] | None = None,
    ridge_fallback: float = 1e-10,
) -> SurveyGLMResult:
    """Fit domain WLS with exact NCHS Taylor-series linearized sandwich covariance.

    All rows (including out-of-domain rows with ``domain == False``) must be
    supplied so that all strata and PSUs contribute to degrees of freedom and
    lonely-PSU checks.
    """
    y_arr = np.asarray(y, dtype=float)
    x_arr = np.asarray(x, dtype=float)
    if x_arr.ndim == 1:
        x_arr = x_arr[:, None]
    st, ps, wt = _clean_design_arrays(strata, psu, weights)
    n, k = x_arr.shape
    if domain is None:
        dom = np.ones(n, dtype=bool)
    else:
        dom = np.asarray(domain, dtype=bool)

    in_dom = (
        dom
        & (wt > 0.0)
        & np.isfinite(st)
        & np.isfinite(ps)
        & np.isfinite(y_arr)
        & np.all(np.isfinite(x_arr), axis=1)
    )
    n_dom = int(np.sum(in_dom))
    if n_dom <= k + 1:
        raise ValueError(f"Insufficient domain observations ({n_dom}) for {k} predictors.")

    xd = x_arr[in_dom]
    yd = y_arr[in_dom]
    wd = wt[in_dom]
    # Scale weights internally for numerical stability (invariant for beta and sandwich cov)
    w_scale = float(np.mean(wd))
    ws = wd / w_scale

    xtw = xd.T * ws[None, :]
    xtwx = xtw @ xd
    xtwy = xtw @ yd

    # Solve with pseudoinverse / tiny ridge only if rank-deficient
    cond = float(np.linalg.cond(xtwx))
    if not np.isfinite(cond) or cond > 1e12:
        eye = np.eye(k)
        eye[0, 0] = 0.0
        bread = np.linalg.pinv(xtwx + ridge_fallback * np.trace(xtwx) / max(k, 1) * eye)
        beta = bread @ xtwy
    else:
        bread = np.linalg.inv(xtwx)
        beta = bread @ xtwy

    resid_d = yd - xd @ beta
    scores = np.zeros((n, k), dtype=float)
    scores[in_dom] = (ws * resid_d)[:, None] * xd

    # Design rows are those with positive weight in the survey file
    design_mask = (wt > 0.0) & np.isfinite(st) & np.isfinite(ps)
    meat, n_st, n_ps = _stratum_psu_total_variance(
        scores[design_mask], st[design_mask], ps[design_mask]
    )
    cov = bread @ meat @ bread
    cov = 0.5 * (cov + cov.T)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-30))

    df = max(int(n_ps - n_st), 1)
    t_stat = beta / se
    p_val = 2.0 * stats.t.sf(np.abs(t_stat), df=df)
    t_crit = float(stats.t.ppf(0.975, df=df))
    ci_low = beta - t_crit * se
    ci_high = beta + t_crit * se

    ybar = float(np.sum(ws * yd) / np.sum(ws))
    ss_tot = float(np.sum(ws * (yd - ybar) ** 2))
    ss_res = float(np.sum(ws * resid_d ** 2))
    r2_w = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else 0.0
    sigma2 = max(ss_res / n_dom, 1e-30)
    aic_approx = float(n_dom * np.log(sigma2) + 2.0 * k)

    col_names = tuple(names) if names is not None else tuple(f"x{i}" for i in range(k))
    return SurveyGLMResult(
        names=col_names,
        coef=beta,
        se=se,
        cov=cov,
        t_stat=t_stat,
        p_value=p_val,
        ci_low=ci_low,
        ci_high=ci_high,
        df=df,
        n_domain=n_dom,
        n_strata_active=n_st,
        n_psu_active=n_ps,
        r2_weighted=float(r2_w),
        aic_approx=aic_approx,
    )


def weighted_quantile(values: np.ndarray, weights: np.ndarray, probs: list[float] | np.ndarray) -> np.ndarray:
    """Compute survey-weighted quantiles via sorted cumulative weight interpolation."""
    v = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    m = np.isfinite(v) & np.isfinite(w) & (w > 0.0)
    if not np.any(m):
        return np.full(len(probs), np.nan, dtype=float)
    v, w = v[m], w[m]
    order = np.argsort(v, kind="mergesort")
    v, w = v[order], w[order]
    cw = np.cumsum(w)
    cdf = (cw - 0.5 * w) / cw[-1]
    return np.interp(np.asarray(probs, dtype=float), cdf, v)


def survey_mean_and_se(
    values: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray | None = None,
) -> dict[str, float]:
    """Compute domain survey-weighted mean, Taylor SE, and 95% CI."""
    v = np.asarray(values, dtype=float)
    st, ps, wt = _clean_design_arrays(strata, psu, weights)
    n = len(v)
    dom = np.ones(n, dtype=bool) if domain is None else np.asarray(domain, dtype=bool)
    in_dom = dom & (wt > 0.0) & np.isfinite(v) & np.isfinite(st) & np.isfinite(ps)
    n_dom = int(np.sum(in_dom))
    if n_dom == 0:
        return {"mean": 0.0, "se": 0.0, "ci_low": 0.0, "ci_high": 0.0, "n": 0}
    w_sum = float(np.sum(wt[in_dom]))
    mu = float(np.sum(wt[in_dom] * v[in_dom]) / w_sum)
    scores = np.zeros((n, 1), dtype=float)
    scores[in_dom, 0] = wt[in_dom] * (v[in_dom] - mu) / w_sum
    dm = (wt > 0.0) & np.isfinite(st) & np.isfinite(ps)
    var_m, n_st, n_ps = _stratum_psu_total_variance(scores[dm], st[dm], ps[dm])
    se = float(np.sqrt(max(var_m[0, 0], 0.0)))
    df = max(int(n_ps - n_st), 1)
    t_c = float(stats.t.ppf(0.975, df=df))
    return {
        "mean": mu,
        "se": se,
        "ci_low": mu - t_c * se,
        "ci_high": mu + t_c * se,
        "n": n_dom,
        "df": df,
    }


def rao_wu_bootstrap_weights(
    strata: np.ndarray,
    psu: np.ndarray,
    weights: np.ndarray,
    n_boot: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Generate Rao-Wu (1988) rescaled bootstrap replicate weights (n_boot x N).

    Within each stratum ``h`` with ``n_h >= 2`` PSUs, draws ``m_h = n_h - 1``
    PSUs with replacement and rescales weights by ``(n_h / (n_h - 1)) * r_{hi}``.
    For NHANES (typically ``n_h = 2`` PSUs per stratum), this yields strictly
    non-negative exact variance-matching weights (0 or 2x original weight).
    """
    st, ps, wt = _clean_design_arrays(strata, psu, weights)
    n = len(wt)
    rep_w = np.zeros((n_boot, n), dtype=float)
    valid = (wt > 0.0) & np.isfinite(st) & np.isfinite(ps)
    for h in np.unique(st[valid]):
        mh = valid & (st == h)
        psus_h = np.unique(ps[mh])
        nh = len(psus_h)
        if nh == 1:
            rep_w[:, mh] = wt[mh]
            continue
        mh_draw = nh - 1
        scale = nh / float(mh_draw)
        psu_idx_map = [np.flatnonzero(mh & (ps == pv)) for pv in psus_h]
        draws = rng.integers(0, nh, size=(n_boot, mh_draw))
        for b in range(n_boot):
            counts = np.bincount(draws[b], minlength=nh)
            for j, c_j in enumerate(counts):
                if c_j > 0:
                    idx = psu_idx_map[j]
                    rep_w[b, idx] = wt[idx] * (scale * c_j)
    return rep_w


def benjamini_hochberg(p_values: list[float] | np.ndarray) -> list[float]:
    """Return Benjamini-Hochberg FDR-adjusted q-values preserving input order."""
    p = np.asarray(p_values, dtype=float)
    m = len(p)
    if m == 0:
        return []
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q_ranked = ranked * (m / np.arange(1, m + 1, dtype=float))
    q_ranked = np.minimum.accumulate(q_ranked[::-1])[::-1]
    q_ranked = np.clip(q_ranked, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = q_ranked
    return [float(x) for x in out]


def rubin_pool(estimates: list[float], ses: list[float], df_complete: int) -> dict[str, Any]:
    """Pool M multiply-imputed estimates using Rubin's rules with Barnard-Rubin df."""
    q = np.asarray(estimates, dtype=float)
    u = np.asarray(ses, dtype=float) ** 2
    m = len(q)
    q_bar = float(np.mean(q))
    u_bar = float(np.mean(u))
    b_var = float(np.var(q, ddof=1)) if m > 1 else 0.0
    t_var = u_bar + (1.0 + 1.0 / max(m, 1)) * b_var
    se_pool = float(np.sqrt(max(t_var, 1e-30)))
    if b_var > 0 and m > 1:
        r_ratio = (1.0 + 1.0 / m) * b_var / max(u_bar, 1e-30)
        df_old = (m - 1.0) * (1.0 + 1.0 / max(r_ratio, 1e-12)) ** 2
        lam = (1.0 + 1.0 / m) * b_var / t_var
        df_obs = ((df_complete + 1.0) / (df_complete + 3.0)) * df_complete * (1.0 - lam)
        df_br = float((df_old * df_obs) / (df_old + df_obs)) if (df_old + df_obs) > 0 else float(df_complete)
        fmi = float((r_ratio + 2.0 / (df_br + 3.0)) / (r_ratio + 1.0))
    else:
        df_br = float(df_complete)
        fmi = 0.0
    df_br = max(df_br, 1.0)
    t_stat = q_bar / se_pool
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df=df_br))
    t_crit = float(stats.t.ppf(0.975, df=df_br))
    return {
        "beta": q_bar,
        "se": se_pool,
        "ci_low": q_bar - t_crit * se_pool,
        "ci_high": q_bar + t_crit * se_pool,
        "t": float(t_stat),
        "p": p_val,
        "df": df_br,
        "fmi": fmi,
        "m": m,
    }


def sanitize_finite(obj: Any) -> Any:
    """Recursively replace numpy scalars and verify all floats are finite (for strict JSON)."""
    if isinstance(obj, dict):
        return {str(k): sanitize_finite(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_finite(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        f = float(obj)
        if not np.isfinite(f):
            return None
        return f
    return obj
