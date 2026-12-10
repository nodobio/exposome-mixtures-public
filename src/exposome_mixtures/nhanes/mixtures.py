"""Environmental mixture estimators, O'Brien (2016) creatinine standardization, and MI.

Methods implemented (all deterministic given ``seed``):
1. O'Brien et al. (2016, EHP) covariate-adjusted urinary creatinine standardization
   and Barr et al. (2005, EHP) direct ``log(creatinine)`` covariate adjustment.
2. Exact quantile g-computation (Keil et al. 2020, EHP) on weighted quartile cuts
   with both NCHS Taylor-series variance and Rao-Wu PSU/stratum bootstrap (B = 500).
3. Repeated-holdout Weighted Quantile Sum (WQS) regression (Tanner et al. 2019,
   MethodsX) using SLSQP constrained optimization (w_j >= 0, sum w_j = 1).
4. ARD Gaussian-Process Kernel Machine Regression (``ARD GP-KMR``) — explicitly
   labeled as an empirical-Bayes Python analog of Bayesian Kernel Machine
   Regression (BKMR; Bobb et al. 2015, Biostatistics).
5. Survey-weighted ElasticNetCV (l1_ratio in {0.1, 0.5, 0.9}) and single-chemical
   log2-exposure Taylor-linearized WLS (``svyglm``).
6. Left-censored truncated log-normal multiple imputation (m = 20) pooled via
   Rubin's rules.
"""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats
from sklearn.exceptions import ConvergenceWarning
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
from sklearn.linear_model import ElasticNetCV
from sklearn.model_selection import KFold

from exposome_mixtures.nhanes.survey_stats import (
    benjamini_hochberg,
    rao_wu_bootstrap_weights,
    rubin_pool,
    survey_wls,
    weighted_quantile,
)


def build_covariate_matrix(
    df: pd.DataFrame,
    *,
    mode: str = "full",
    include_bmi: bool = True,
    include_egfr: bool = True,
    include_log_ucr: bool = False,
    include_cycle: bool = False,
    age_knots: tuple[float, float, float] = (30.0, 50.0, 70.0),
    race_levels: tuple[int, ...] = (1, 2, 4, 6, 7),
    cycle_levels: tuple[str, ...] = (),
    impute_medians: dict[str, float] | None = None,
) -> tuple[np.ndarray, list[str], dict[str, float]]:
    """Build covariate design matrix (excluding intercept) with optional frozen medians.

    Modes:
      - ``"full"`` (default): 18-covariate prespecified specification (when BMI and eGFR
        are included, excluding ``log_ucr`` and cycle dummies).
      - ``"parsimonious"``: 9-covariate reduced-df specification (``age_z``, ``age_rcs``,
        ``sex_female``, collapsed race/ethnicity [Hispanic, Non-Hispanic Black, Other/Asian
        vs. Non-Hispanic White], ``pir_z``, ``log2_cot_z``, and optional ``bmi_z``).
      - ``"categorical"``: replaces linear ``educ_c`` with 4 indicator dummies (ref=3,
        high-school/GED), adds ``smoke_former`` / ``smoke_current`` (ref=0, never), and
        replaces binary ``alcohol_any`` with 3-level ``alcohol_mod`` / ``alcohol_heavy``
        (ref=0, none).

    Reference categories: Non-Hispanic White (RIDRETH3 == 3), male (sex_female == 0).
    Age uses a linear + restricted-style truncated cubic spline basis (k=3 knots).
    """
    if mode not in {"full", "parsimonious", "categorical"}:
        raise ValueError(f"Unsupported covariate mode: {mode!r}")

    n = len(df)
    used_medians: dict[str, float] = {} if impute_medians is None else dict(impute_medians)

    def _get_num(col: str, default: float = 0.0) -> np.ndarray:
        arr = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float) if col in df.columns else np.full(n, np.nan)
        if col not in used_medians:
            fin = arr[np.isfinite(arr)]
            used_medians[col] = float(np.median(fin)) if len(fin) > 0 else default
        med = used_medians[col]
        return np.where(np.isfinite(arr), arr, med)

    age = _get_num("age", 48.0)
    k1, k2, k3 = age_knots
    denom = max((k3 - k1) ** 2, 1.0)
    t1 = np.maximum(age - k1, 0.0) ** 3
    t2 = np.maximum(age - k2, 0.0) ** 3
    t3 = np.maximum(age - k3, 0.0) ** 3
    age_rcs = (t1 - t2 * ((k3 - k1) / (k3 - k2)) + t3 * ((k2 - k1) / (k3 - k2))) / denom

    cols: list[np.ndarray] = [
        (age - 50.0) / 15.0,
        age_rcs / 100.0,
        _get_num("sex_female", 0.5),
    ]
    names: list[str] = ["age_z", "age_rcs", "sex_female"]

    race_raw = pd.to_numeric(df["race_eth"], errors="coerce").to_numpy(dtype=float) if "race_eth" in df.columns else np.full(n, 3.0)
    if mode == "parsimonious":
        cols.extend(
            [
                np.isin(race_raw, [1.0, 2.0]).astype(float),
                (race_raw == 4.0).astype(float),
                np.isin(race_raw, [6.0, 7.0]).astype(float),
                (_get_num("pir", 2.5) - 2.5) / 1.5,
                (_get_num("log2_cotinine", -4.0) + 3.0) / 4.0,
            ]
        )
        names.extend(
            [
                "race_hispanic",
                "race_black",
                "race_other_asian",
                "pir_z",
                "log2_cot_z",
            ]
        )
        if include_bmi:
            cols.append((_get_num("bmi", 28.0) - 28.0) / 6.0)
            names.append("bmi_z")
    else:
        for rl in race_levels:
            cols.append((race_raw == rl).astype(float))
            names.append(f"race_{rl}")

        cols.append((_get_num("pir", 2.5) - 2.5) / 1.5)
        names.append("pir_z")

        if mode == "full":
            cols.extend(
                [
                    (_get_num("educ_cat", 4.0) - 3.0),
                    (_get_num("log2_cotinine", -4.0) + 3.0) / 4.0,
                    _get_num("alcohol_any_12m", 1.0),
                ]
            )
            names.extend(["educ_c", "log2_cot_z", "alcohol_any"])
        else:
            educ_raw = np.rint(_get_num("educ_cat", 3.0))
            for el in (1, 2, 4, 5):
                cols.append((educ_raw == el).astype(float))
                names.append(f"educ_{el}")
            cols.append((_get_num("log2_cotinine", -4.0) + 3.0) / 4.0)
            names.append("log2_cot_z")
            smoke_raw = np.rint(_get_num("smoking_status", 0.0))
            cols.extend(
                [
                    (smoke_raw == 1.0).astype(float),
                    (smoke_raw == 2.0).astype(float),
                ]
            )
            names.extend(["smoke_former", "smoke_current"])
            alc3_raw = np.rint(_get_num("alcohol_cat_3", 1.0))
            cols.extend(
                [
                    (alc3_raw == 1.0).astype(float),
                    (alc3_raw == 2.0).astype(float),
                ]
            )
            names.extend(["alcohol_mod", "alcohol_heavy"])

        cols.extend(
            [
                (_get_num("log1p_met_min_wk", 6.0) - 6.0) / 3.0,
                (_get_num("kcal_day", 2000.0) - 2000.0) / 800.0,
                (_get_num("fasting_hr", 8.0) - 8.0) / 6.0,
                (_get_num("exam_season", 1.0) == 2.0).astype(float),
            ]
        )
        names.extend(["met_z", "kcal_z", "fast_hr_z", "season_may_oct"])

        if include_bmi:
            cols.append((_get_num("bmi", 28.0) - 28.0) / 6.0)
            names.append("bmi_z")
        if include_egfr:
            cols.append((_get_num("egfr", 95.0) - 95.0) / 20.0)
            names.append("egfr_z")

    if include_log_ucr:
        cols.append(_get_num("log_ucr", 4.5) - 4.5)
        names.append("log_ucr_c")
    if include_cycle and cycle_levels:
        cyc = df["cycle_code"].astype(str).to_numpy()
        for cl in cycle_levels:
            cols.append((cyc == cl).astype(float))
            names.append(f"cycle_{cl}")

    return np.column_stack(cols), names, used_medians


DEFAULT_AUDIT_COVARIATES: tuple[str, ...] = (
    "age",
    "sex_female",
    "race_eth",
    "pir",
    "educ_cat",
    "log2_cotinine",
    "smoking_status",
    "alcohol_any_12m",
    "alcohol_cat_3",
    "log1p_met_min_wk",
    "kcal_day",
    "fasting_hr",
    "exam_season",
    "bmi",
    "height_cm",
    "weight_kg",
    "egfr",
    "ucr_mg_dl",
)


def summarize_covariate_missingness(
    df: pd.DataFrame,
    domain: np.ndarray,
    cols: tuple[str, ...] | list[str] = DEFAULT_AUDIT_COVARIATES,
) -> dict[str, dict[str, float | int]]:
    """Return unweighted missing counts and percentages for covariates inside ``domain``."""
    dom = np.asarray(domain, dtype=bool)
    n_dom = int(np.sum(dom))
    summary: dict[str, dict[str, float | int]] = {}
    for col in cols:
        if col in df.columns:
            arr = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)[dom]
            n_miss = int(np.sum(~np.isfinite(arr)))
        else:
            n_miss = n_dom
        summary[col] = {
            "n_domain": n_dom,
            "n_missing": n_miss,
            "pct_missing": round(100.0 * n_miss / max(n_dom, 1), 3),
        }
    return summary


def summarize_quartile_bins(
    qmat: np.ndarray,
    chem_names: list[str],
    domain: np.ndarray,
    *,
    q: int = 4,
) -> dict[str, dict[str, int]]:
    """Count integer quantile bin occupancy ``Q0..Q{q-1}`` per chemical inside ``domain``."""
    dom = np.asarray(domain, dtype=bool)
    out: dict[str, dict[str, int]] = {}
    for j, nm in enumerate(chem_names):
        vals = qmat[dom, j]
        fin = vals[np.isfinite(vals)]
        entry = {f"Q{k}": int(np.sum(fin == float(k))) for k in range(q)}
        entry["n"] = int(len(fin))
        out[nm] = entry
    return out


def _drop_constant_columns(
    cov_x: np.ndarray,
    in_dom: np.ndarray,
    cov_names: list[str] | None = None,
) -> tuple[np.ndarray, list[str], list[str]]:
    """Drop zero-variance covariate columns inside ``in_dom`` to avoid collinearity."""
    k_cov = cov_x.shape[1]
    all_names = list(cov_names) if (cov_names is not None and len(cov_names) == k_cov) else [f"cov_{i}" for i in range(k_cov)]
    if not np.any(in_dom) or k_cov == 0:
        return cov_x, all_names, []
    keep_idx: list[int] = []
    dropped: list[str] = []
    sub = cov_x[in_dom]
    for j in range(k_cov):
        if float(np.ptp(sub[:, j])) > 1e-12:
            keep_idx.append(j)
        else:
            dropped.append(all_names[j])
    active_x = cov_x[:, keep_idx] if keep_idx else np.empty((cov_x.shape[0], 0), dtype=float)
    active_names = [all_names[j] for j in keep_idx]
    return active_x, active_names, dropped


def fit_obrien_creatinine_model(
    df: pd.DataFrame,
    domain: np.ndarray,
    weights: np.ndarray,
    *,
    include_bmi: bool = True,
) -> dict[str, Any]:
    """Fit O'Brien et al. (2016, EHP) WLS model for log(urinary creatinine).

    Predictors: age, sex, race/ethnicity indicators, optional BMI, height, and eGFR.
    """
    y = pd.to_numeric(df["log_ucr"], errors="coerce").to_numpy(dtype=float)
    age = pd.to_numeric(df["age"], errors="coerce").to_numpy(dtype=float)
    sex = pd.to_numeric(df["sex_female"], errors="coerce").to_numpy(dtype=float)
    race = pd.to_numeric(df["race_eth"], errors="coerce").to_numpy(dtype=float)
    bmi = pd.to_numeric(df["bmi"], errors="coerce").to_numpy(dtype=float)
    ht = pd.to_numeric(df["height_cm"], errors="coerce").to_numpy(dtype=float)
    egfr = pd.to_numeric(df["egfr"], errors="coerce").to_numpy(dtype=float)
    wt = np.asarray(weights, dtype=float)

    race_levels = (1, 2, 4, 6, 7)
    x_cols = [
        np.ones(len(df)),
        (age - 50.0) / 15.0,
        sex,
    ]
    names = ["intercept", "age_z", "sex_female"]
    if include_bmi:
        x_cols.append((bmi - 28.0) / 6.0)
        names.append("bmi_z")
    x_cols.extend(
        [
            (ht - 168.0) / 10.0,
            (egfr - 95.0) / 20.0,
        ]
        + [(race == rl).astype(float) for rl in race_levels]
    )
    names.extend(["height_z", "egfr_z"] + [f"race_{rl}" for rl in race_levels])
    x = np.column_stack(x_cols)
    ok = domain & (wt > 0) & np.isfinite(y) & np.all(np.isfinite(x), axis=1)
    ws = wt[ok] / float(np.mean(wt[ok]))
    xtw = x[ok].T * ws[None, :]
    beta = np.linalg.pinv(xtw @ x[ok]) @ (xtw @ y[ok])
    yhat = x[ok] @ beta
    ybar = float(np.sum(ws * y[ok]) / np.sum(ws))
    r2 = 1.0 - float(np.sum(ws * (y[ok] - yhat) ** 2)) / max(float(np.sum(ws * (y[ok] - ybar) ** 2)), 1e-12)
    return {
        "names": names,
        "coef": [float(c) for c in beta],
        "include_bmi": bool(include_bmi),
        "r2_weighted": float(r2),
        "n_fit": int(np.sum(ok)),
        "race_levels": list(race_levels),
        "reference_log_ucr_median": float(np.median(y[ok])),
    }


def apply_obrien_standardization(
    df: pd.DataFrame,
    urine_cols: list[str],
    model: dict[str, Any],
    *,
    suffix: str = "__obrien",
) -> pd.DataFrame:
    """Apply C_adj = C_i * exp(log_Cr_hat_i) / Cr_i (O'Brien et al. 2016)."""
    out = df.copy()
    age = pd.to_numeric(df["age"], errors="coerce").to_numpy(dtype=float)
    sex = pd.to_numeric(df["sex_female"], errors="coerce").to_numpy(dtype=float)
    race = pd.to_numeric(df["race_eth"], errors="coerce").to_numpy(dtype=float)
    bmi = pd.to_numeric(df["bmi"], errors="coerce").to_numpy(dtype=float)
    ht = pd.to_numeric(df["height_cm"], errors="coerce").to_numpy(dtype=float)
    egfr = pd.to_numeric(df["egfr"], errors="coerce").to_numpy(dtype=float)
    ucr = pd.to_numeric(df["ucr_mg_dl"], errors="coerce").to_numpy(dtype=float)

    include_bmi = bool(model.get("include_bmi", "bmi_z" in model.get("names", ())))
    race_levels = model["race_levels"]
    x_cols = [
        np.ones(len(df)),
        (np.where(np.isfinite(age), age, 50.0) - 50.0) / 15.0,
        np.where(np.isfinite(sex), sex, 0.5),
    ]
    if include_bmi:
        x_cols.append((np.where(np.isfinite(bmi), bmi, 28.0) - 28.0) / 6.0)
    x_cols.extend(
        [
            (np.where(np.isfinite(ht), ht, 168.0) - 168.0) / 10.0,
            (np.where(np.isfinite(egfr), egfr, 95.0) - 95.0) / 20.0,
        ]
        + [(race == rl).astype(float) for rl in race_levels]
    )
    x = np.column_stack(x_cols)
    beta = np.asarray(model["coef"], dtype=float)
    cr_hat = np.exp(np.clip(x @ beta, 2.0, 6.5))
    ratio = np.where(np.isfinite(ucr) & (ucr > 0), cr_hat / ucr, np.nan)
    if suffix == "__obrien":
        out["obrien_cr_hat"] = cr_hat
        out["obrien_ratio"] = ratio
    else:
        out[f"obrien_cr_hat{suffix}"] = cr_hat
        out[f"obrien_ratio{suffix}"] = ratio
    for col in urine_cols:
        if col in out.columns:
            vals = pd.to_numeric(out[col], errors="coerce").to_numpy(dtype=float)
            out[f"{col}{suffix}"] = np.where(np.isfinite(vals) & (vals > 0) & np.isfinite(ratio), vals * ratio, np.nan)
    return out


def compute_quartile_cutpoints(
    df: pd.DataFrame,
    chem_cols: list[str],
    domain: np.ndarray,
    weights: np.ndarray,
    q: int = 4,
) -> dict[str, list[float]]:
    """Compute survey-weighted internal quantile cutpoints (q - 1 edges) per analyte."""
    probs = [k / float(q) for k in range(1, q)]
    cuts: dict[str, list[float]] = {}
    wt = np.asarray(weights, dtype=float)
    for col in chem_cols:
        vals = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)
        ok = domain & (wt > 0) & np.isfinite(vals)
        edges = weighted_quantile(vals[ok], wt[ok], probs)
        cuts[col] = [float(e) for e in edges]
    return cuts


def digitize_quantiles(
    df: pd.DataFrame,
    chem_cols: list[str],
    cutpoints: dict[str, list[float]],
) -> np.ndarray:
    """Assign integer quantile codes 0..(q-1) using right-closed intervals (-inf, e_k].

    Uses ``side="left"`` (equivalent to R ``cut(..., right=TRUE, include.lowest=TRUE)``)
    so lower-tail ``<LOD`` point masses equal to the first quartile edge remain in ``Q0``.
    """
    n = len(df)
    p = len(chem_cols)
    qmat = np.full((n, p), np.nan, dtype=float)
    for j, col in enumerate(chem_cols):
        vals = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)
        edges = np.asarray(cutpoints[col], dtype=float)
        ok = np.isfinite(vals)
        qmat[ok, j] = np.searchsorted(edges, vals[ok], side="left").astype(float)
    return qmat


def fit_qgcomp(
    y: np.ndarray,
    qmat: np.ndarray,
    cov_x: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray,
    chem_names: list[str],
    *,
    cov_names: list[str] | None = None,
    n_boot: int = 500,
    seed: int = 20261208,
) -> dict[str, Any]:
    """Fit exact quantile g-computation (Keil et al. 2020) with Taylor + Rao-Wu SE."""
    n, p = qmat.shape
    in_dom = (
        domain
        & (weights > 0)
        & np.isfinite(strata)
        & np.isfinite(psu)
        & np.isfinite(y)
        & np.all(np.isfinite(qmat), axis=1)
        & np.all(np.isfinite(cov_x), axis=1)
    )
    active_cov, active_cov_names, dropped_cov = _drop_constant_columns(cov_x, in_dom, cov_names=cov_names)
    design = np.column_stack([np.ones(n), qmat, active_cov])
    names = ["intercept"] + list(chem_names) + active_cov_names
    res = survey_wls(y, design, weights, strata, psu, domain=domain, names=names)
    b_chem = res.coef[1 : 1 + p]
    cov_chem = res.cov[1 : 1 + p, 1 : 1 + p]

    ones = np.ones(p)
    psi = float(np.sum(b_chem))
    se_taylor = float(np.sqrt(max(float(ones @ cov_chem @ ones), 1e-30)))
    t_tay = psi / se_taylor
    p_tay = float(2.0 * stats.t.sf(abs(t_tay), df=res.df))
    tc = float(stats.t.ppf(0.975, df=res.df))

    pos_mask = b_chem >= 0.0
    neg_mask = b_chem < 0.0
    pos_psi = float(np.sum(b_chem[pos_mask]))
    neg_psi = float(np.sum(b_chem[neg_mask]))
    pos_w = {
        nm: float(b_chem[i] / pos_psi) if (pos_mask[i] and pos_psi > 0) else 0.0
        for i, nm in enumerate(chem_names)
    }
    neg_w = {
        nm: float(b_chem[i] / neg_psi) if (neg_mask[i] and neg_psi < 0) else 0.0
        for i, nm in enumerate(chem_names)
    }

    # Rao-Wu stratified PSU bootstrap
    se_boot = se_taylor
    boot_ci = [psi - tc * se_taylor, psi + tc * se_taylor]
    boot_ci_t_df = [psi - tc * se_taylor, psi + tc * se_taylor]
    p_boot = p_tay
    p_boot_percentile = p_tay
    if n_boot > 0:
        rng = np.random.default_rng(seed)
        rep_w = rao_wu_bootstrap_weights(strata, psu, weights, n_boot, rng)
        xd = design[in_dom]
        yd = y[in_dom]
        rwd = rep_w[:, in_dom]
        psis = np.empty(n_boot, dtype=float)
        k_tot = xd.shape[1]
        eye = np.eye(k_tot)
        eye[0, 0] = 0.0
        for b in range(n_boot):
            wb = rwd[b]
            w_mean = float(np.mean(wb))
            if w_mean <= 0:
                psis[b] = np.nan
                continue
            ws = wb / w_mean
            xtw = xd.T * ws[None, :]
            xtwx = xtw @ xd
            try:
                bb = np.linalg.solve(xtwx + 1e-10 * eye, xtw @ yd)
            except np.linalg.LinAlgError:
                bb = np.linalg.pinv(xtwx) @ (xtw @ yd)
            psis[b] = float(np.sum(bb[1 : 1 + p]))
        fin = psis[np.isfinite(psis)]
        if len(fin) >= 20:
            se_boot = float(np.std(fin, ddof=1))
            boot_ci = [float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))]
            boot_ci_t_df = [psi - tc * se_boot, psi + tc * se_boot]
            p_boot = float(2.0 * stats.t.sf(abs(psi / max(se_boot, 1e-30)), df=res.df))
            tail_min = min(int(np.sum(fin <= 0.0)), int(np.sum(fin >= 0.0)))
            p_boot_percentile = float(min(1.0, 2.0 * (1 + tail_min) / (len(fin) + 1)))

    k_params_total = int(design.shape[1])
    return {
        "psi": psi,
        "se_taylor": se_taylor,
        "ci95_taylor": [psi - tc * se_taylor, psi + tc * se_taylor],
        "t_taylor": float(t_tay),
        "p_taylor": p_tay,
        "se_boot": se_boot,
        "ci95_boot": boot_ci,
        "ci95_boot_t_df": boot_ci_t_df,
        "p_boot": p_boot,
        "p_boot_percentile": p_boot_percentile,
        "boot_ci_note": "ci95_boot and p_boot_percentile use empirical Rao-Wu bootstrap percentiles; ci95_boot_t_df and p_boot pair se_boot with a design-df t distribution.",
        "n_boot": int(n_boot),
        "df": int(res.df),
        "k_params_total": k_params_total,
        "n_exposures": int(p),
        "n_covariates_active": int(active_cov.shape[1]),
        "dropped_constant_covariates": dropped_cov,
        "k_over_df_ratio": round(float(k_params_total) / max(float(res.df), 1.0), 4),
        "n_domain": int(res.n_domain),
        "pos_psi": pos_psi,
        "neg_psi": neg_psi,
        "pos_weights": pos_w,
        "neg_weights": neg_w,
        "chem_betas": {nm: float(b_chem[i]) for i, nm in enumerate(chem_names)},
        "r2_weighted": float(res.r2_weighted),
    }


def eval_frozen_index(
    y: np.ndarray,
    qmat: np.ndarray,
    frozen_betas: dict[str, float],
    chem_names: list[str],
    cov_x: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray,
    *,
    normalize_to_quartile_unit: bool = True,
) -> dict[str, Any]:
    """Evaluate a frozen discovery linear mixture index on an independent dataset."""
    b_vec = np.array([frozen_betas[nm] for nm in chem_names], dtype=float)
    raw_idx = qmat @ b_vec
    scale = float(np.sum(np.abs(b_vec))) if normalize_to_quartile_unit else 1.0
    if scale <= 1e-12:
        scale = 1.0
    idx = raw_idx / scale
    n = len(y)
    in_dom = (
        domain
        & (weights > 0)
        & np.isfinite(strata)
        & np.isfinite(psu)
        & np.isfinite(y)
        & np.isfinite(idx)
        & np.all(np.isfinite(cov_x), axis=1)
    )
    active_cov, active_cov_names, dropped_cov = _drop_constant_columns(cov_x, in_dom)
    design = np.column_stack([np.ones(n), idx, active_cov])
    res = survey_wls(y, design, weights, strata, psu, domain=domain, names=["intercept", "frozen_index"] + active_cov_names)
    # Also compute incremental delta-R2 over covariates-only model
    design_null = np.column_stack([np.ones(n), active_cov])
    res_null = survey_wls(y, design_null, weights, strata, psu, domain=in_dom)
    # Out-of-sample raw calibration slope (y on raw_idx + covariates)
    design_cal = np.column_stack([np.ones(n), raw_idx, active_cov])
    res_cal = survey_wls(y, design_cal, weights, strata, psu, domain=domain)
    return {
        "beta_per_unit": float(res.coef[1]),
        "se": float(res.se[1]),
        "ci95": [float(res.ci_low[1]), float(res.ci_high[1])],
        "t": float(res.t_stat[1]),
        "p": float(res.p_value[1]),
        "calibration_slope": float(res_cal.coef[1]),
        "calibration_se": float(res_cal.se[1]),
        "r2_full": float(res.r2_weighted),
        "r2_cov_only": float(res_null.r2_weighted),
        "delta_r2": float(res.r2_weighted - res_null.r2_weighted),
        "dropped_constant_covariates": dropped_cov,
        "n_domain": int(res.n_domain),
        "df": int(res.df),
    }


def _solve_wqs_weights_profiled(
    y_res: np.ndarray,
    q_res: np.ndarray,
    w_norm: np.ndarray,
    direction: int,
) -> tuple[np.ndarray, float]:
    """Solve WQS constrained WLS min ||sqrt(w)*(y_res - beta*(q_res @ v))||^2, v>=0, sum(v)=1."""
    p = q_res.shape[1]
    sw = np.sqrt(w_norm)
    yw = sw * y_res
    qw = q_res * sw[:, None]
    qtq = qw.T @ qw + 1e-10 * np.eye(p)
    qty = qw.T @ yw
    yty = float(yw @ yw)

    def _obj(v: np.ndarray) -> float:
        denom = float(v @ qtq @ v)
        if denom <= 1e-18:
            return yty
        num = float(v @ qty)
        beta = num / denom
        if direction > 0 and beta < 0.0:
            return yty
        if direction < 0 and beta > 0.0:
            return yty
        return yty - (num * num) / denom

    v0 = np.full(p, 1.0 / p)
    bounds = [(0.0, 1.0)] * p
    cons = {"type": "eq", "fun": lambda v: float(np.sum(v) - 1.0)}
    opt = optimize.minimize(_obj, v0, method="SLSQP", bounds=bounds, constraints=cons, options={"ftol": 1e-9, "maxiter": 100})
    v_hat = np.clip(opt.x, 0.0, 1.0)
    s = float(np.sum(v_hat))
    v_hat = v_hat / s if s > 0 else v0
    denom = max(float(v_hat @ qtq @ v_hat), 1e-18)
    beta_hat = float((v_hat @ qty) / denom)
    if direction > 0:
        beta_hat = max(beta_hat, 0.0)
    else:
        beta_hat = min(beta_hat, 0.0)
    return v_hat, beta_hat


def fit_wqs_repeated_holdout(
    y: np.ndarray,
    qmat: np.ndarray,
    cov_x: np.ndarray,
    weights: np.ndarray,
    domain: np.ndarray,
    chem_names: list[str],
    *,
    direction: int = 1,
    n_holdouts: int = 50,
    n_boot: int = 50,
    train_frac: float = 0.40,
    seed: int = 20261208,
) -> dict[str, Any]:
    """Repeated-holdout WQS regression (Tanner et al. 2019, MethodsX)."""
    ok = domain & (weights > 0) & np.isfinite(y) & np.all(np.isfinite(qmat), axis=1) & np.all(np.isfinite(cov_x), axis=1)
    yd = y[ok]
    qd = qmat[ok]
    cd = np.column_stack([np.ones(int(np.sum(ok))), cov_x[ok]])
    wd = weights[ok] / float(np.mean(weights[ok]))
    n_d, p = qd.shape
    n_tr = max(int(round(train_frac * n_d)), p + cd.shape[1] + 5)

    rng = np.random.default_rng(seed + (101 if direction > 0 else 202))
    rh_weights = np.zeros((n_holdouts, p), dtype=float)
    rh_betas = np.zeros(n_holdouts, dtype=float)
    rh_ses = np.zeros(n_holdouts, dtype=float)

    for h in range(n_holdouts):
        perm = rng.permutation(n_d)
        tr_idx = perm[:n_tr]
        va_idx = perm[n_tr:]

        # Residualize covariates in training set via WLS
        c_tr, y_tr, q_tr, w_tr = cd[tr_idx], yd[tr_idx], qd[tr_idx], wd[tr_idx]
        ctw = c_tr.T * w_tr[None, :]
        pinv_c = np.linalg.pinv(ctw @ c_tr)
        y_res_tr = y_tr - c_tr @ (pinv_c @ (ctw @ y_tr))
        q_res_tr = q_tr - c_tr @ (pinv_c @ (ctw @ q_tr))

        # Bootstrap inside training split
        bw = np.zeros((n_boot, p), dtype=float)
        sig_w = np.zeros(n_boot, dtype=float)
        for b in range(n_boot):
            bi = rng.integers(0, n_tr, size=n_tr)
            wb = w_tr[bi]
            wb = wb / max(float(np.mean(wb)), 1e-12)
            vb, betab = _solve_wqs_weights_profiled(y_res_tr[bi], q_res_tr[bi], wb, direction)
            bw[b] = vb
            sig_w[b] = abs(betab)
        if float(np.sum(sig_w)) > 1e-12:
            w_h = (sig_w[:, None] * bw).sum(axis=0) / float(np.sum(sig_w))
        else:
            w_h = np.mean(bw, axis=0)
        w_h = w_h / max(float(np.sum(w_h)), 1e-12)
        rh_weights[h] = w_h

        # Evaluate WQS index on held-out 60% validation split (HC0 robust sandwich SE; unscaled White, ignores strata/PSUs)
        wqs_va = qd[va_idx] @ w_h
        x_va = np.column_stack([cd[va_idx], wqs_va])
        y_va = yd[va_idx]
        wv = wd[va_idx] / max(float(np.mean(wd[va_idx])), 1e-12)
        xtw = x_va.T * wv[None, :]
        bread = np.linalg.pinv(xtw @ x_va)
        beta_va = bread @ (xtw @ y_va)
        resid_va = y_va - x_va @ beta_va
        meat = (x_va.T * ((wv * resid_va) ** 2)[None, :]) @ x_va
        cov_va = bread @ meat @ bread
        rh_betas[h] = float(beta_va[-1])
        rh_ses[h] = float(np.sqrt(max(cov_va[-1, -1], 1e-30)))

    mean_w = np.mean(rh_weights, axis=0)
    mean_w = mean_w / max(float(np.sum(mean_w)), 1e-12)
    b_mean = float(np.mean(rh_betas))
    b_sd = float(np.std(rh_betas, ddof=1)) if n_holdouts > 1 else float(rh_ses[0])
    # Combine within- and across-holdout uncertainty conservatively
    se_comb = float(np.sqrt(float(np.mean(rh_ses ** 2)) + b_sd ** 2))
    p_val = float(2.0 * stats.norm.sf(abs(b_mean / max(se_comb, 1e-30))))
    tau_cut = 1.0 / float(p)
    weights_summary = {
        nm: {
            "mean": float(mean_w[j]),
            "ci_low": float(np.percentile(rh_weights[:, j], 2.5)),
            "ci_high": float(np.percentile(rh_weights[:, j], 97.5)),
            "above_cutoff": bool(mean_w[j] >= tau_cut),
        }
        for j, nm in enumerate(chem_names)
    }
    return {
        "direction": "positive" if direction > 0 else "negative",
        "beta_mean": b_mean,
        "beta_median": float(np.median(rh_betas)),
        "beta_emp_ci95": [float(np.percentile(rh_betas, 2.5)), float(np.percentile(rh_betas, 97.5))],
        "se_combined": se_comb,
        "p_combined": p_val,
        "n_holdouts": int(n_holdouts),
        "n_boot_per_holdout": int(n_boot),
        "n_domain": int(n_d),
        "weight_cutoff_1_over_p": float(tau_cut),
        "weights": weights_summary,
    }


def fit_ard_gp_kmr(
    y: np.ndarray,
    log_chem: np.ndarray,
    cov_x: np.ndarray,
    weights: np.ndarray,
    domain: np.ndarray,
    chem_names: list[str],
    family_map: dict[str, str],
    *,
    max_n: int = 800,
    n_restarts_optimizer: int = 5,
    seed: int = 20261208,
) -> dict[str, Any]:
    """Empirical-Bayes Python analog of BKMR using ARD Matern-2.5 Gaussian Process.

    Covariates are first residualized via survey-weighted WLS. To preserve tractable
    O(N^3) hyperparameter optimization, subsamples up to ``max_n`` deterministically
    with survey-weight probabilities when ``n_domain > max_n``.
    """
    ok = domain & (weights > 0) & np.isfinite(y) & np.all(np.isfinite(log_chem), axis=1) & np.all(np.isfinite(cov_x), axis=1)
    yd = y[ok]
    xd_raw = log_chem[ok]
    cd = np.column_stack([np.ones(int(np.sum(ok))), cov_x[ok]])
    wd = weights[ok] / float(np.mean(weights[ok]))
    n_d, p = xd_raw.shape

    ctw = cd.T * wd[None, :]
    pinv_c = np.linalg.pinv(ctw @ cd)
    y_res = yd - cd @ (pinv_c @ (ctw @ yd))
    y_sd = max(float(np.std(y_res)), 1e-8)
    y_std = y_res / y_sd

    x_mu = np.mean(xd_raw, axis=0)
    x_sd = np.maximum(np.std(xd_raw, axis=0), 1e-8)
    x_std = (xd_raw - x_mu) / x_sd

    rng = np.random.default_rng(seed + 707)
    if n_d > max_n:
        probs = wd / float(np.sum(wd))
        sel = rng.choice(n_d, size=max_n, replace=False, p=probs)
        sel.sort()
        x_fit, y_fit = x_std[sel], y_std[sel]
    else:
        x_fit, y_fit = x_std, y_std

    noise_lower = 0.15
    kernel = (
        ConstantKernel(0.25, (1e-3, 10.0))
        * Matern(length_scale=np.full(p, 5.0), length_scale_bounds=(0.5, 1e3), nu=2.5)
        + WhiteKernel(noise_level=0.85, noise_level_bounds=(noise_lower, 5.0))
    )
    gp = GaussianProcessRegressor(
        kernel=kernel,
        random_state=seed,
        n_restarts_optimizer=n_restarts_optimizer,
        normalize_y=False,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        gp.fit(x_fit, y_fit)

    # Extract ARD length scales
    matern_k = gp.kernel_.k1.k2
    ls = np.asarray(matern_k.length_scale, dtype=float)
    inv_ls = 1.0 / np.maximum(ls, 1e-6)
    rel_sum = max(float(np.sum(inv_ls)), 1e-12)
    rel = inv_ls / rel_sum

    group_rel: dict[str, float] = {}
    for j, nm in enumerate(chem_names):
        fam = family_map.get(nm, "Other")
        group_rel[fam] = group_rel.get(fam, 0.0) + float(rel[j])

    # Overall mixture quantile profile (P10..P90 vs P50) on standardized scale back to y units
    pcts = [10, 25, 50, 75, 90]
    grid = np.column_stack([np.percentile(x_std[:, j], pcts) for j in range(p)])
    mu_g, cov_g = gp.predict(grid, return_cov=True)
    ref_idx = pcts.index(50)
    overall_curve: list[dict[str, float]] = []
    for k_i, pct in enumerate(pcts):
        diff = float((mu_g[k_i] - mu_g[ref_idx]) * y_sd)
        var_d = float(max(cov_g[k_i, k_i] + cov_g[ref_idx, ref_idx] - 2.0 * cov_g[k_i, ref_idx], 0.0))
        sd_d = float(np.sqrt(var_d) * y_sd)
        overall_curve.append({"percentile": float(pct), "est_vs_p50": diff, "sd": sd_d})

    # Top-2 cross-class interaction check (diff-in-diff between P25 and P75)
    top_order = np.argsort(rel)[::-1]
    j1 = int(top_order[0])
    j2 = next((int(j) for j in top_order[1:] if family_map.get(chem_names[j]) != family_map.get(chem_names[j1])), int(top_order[1]))
    med_pt = np.median(x_std, axis=0)
    corners = np.tile(med_pt, (4, 1))
    p25_1, p75_1 = np.percentile(x_std[:, j1], [25, 75])
    p25_2, p75_2 = np.percentile(x_std[:, j2], [25, 75])
    corners[0, [j1, j2]] = [p25_1, p25_2]
    corners[1, [j1, j2]] = [p75_1, p25_2]
    corners[2, [j1, j2]] = [p25_1, p75_2]
    corners[3, [j1, j2]] = [p75_1, p75_2]
    mc, cc = gp.predict(corners, return_cov=True)
    c_vec = np.array([1.0, -1.0, -1.0, 1.0])
    int_est = float((c_vec @ mc) * y_sd)
    int_sd = float(np.sqrt(max(float(c_vec @ cc @ c_vec), 0.0)) * y_sd)

    return {
        "method_note": "ARD Matern-2.5 Gaussian Process KMR (empirical-Bayes Python analog of BKMR)",
        "n_domain": int(n_d),
        "n_gp_fit": int(len(x_fit)),
        "log_marginal_likelihood": float(gp.log_marginal_likelihood_value_),
        "signal_variance": float(gp.kernel_.k1.k1.constant_value),
        "noise_variance": float(gp.kernel_.k2.noise_level),
        "n_restarts_optimizer": int(n_restarts_optimizer),
        "hit_noise_lower_bound": bool(float(gp.kernel_.k2.noise_level) <= noise_lower + 0.005),
        "length_scales": {nm: float(ls[j]) for j, nm in enumerate(chem_names)},
        "normalized_relevance": {nm: float(rel[j]) for j, nm in enumerate(chem_names)},
        "family_relevance": {k: float(v) for k, v in sorted(group_rel.items())},
        "overall_curve_vs_p50": overall_curve,
        "top_cross_class_interaction": {
            "chem_1": chem_names[j1],
            "chem_2": chem_names[j2],
            "diff_in_diff_p75_p25": int_est,
            "sd": int_sd,
        },
    }


def fit_weighted_elastic_net(
    y: np.ndarray,
    log_chem: np.ndarray,
    cov_x: np.ndarray,
    weights: np.ndarray,
    domain: np.ndarray,
    chem_names: list[str],
    *,
    seed: int = 20261208,
) -> dict[str, Any]:
    """Fit survey-weighted ElasticNetCV on covariate-residualized log2 exposures."""
    ok = domain & (weights > 0) & np.isfinite(y) & np.all(np.isfinite(log_chem), axis=1) & np.all(np.isfinite(cov_x), axis=1)
    yd = y[ok]
    xd = log_chem[ok]
    cd = np.column_stack([np.ones(int(np.sum(ok))), cov_x[ok]])
    wd = weights[ok] / float(np.mean(weights[ok]))

    ctw = cd.T * wd[None, :]
    pinv_c = np.linalg.pinv(ctw @ cd)
    y_res = yd - cd @ (pinv_c @ (ctw @ yd))
    x_res = xd - cd @ (pinv_c @ (ctw @ xd))

    w_mu = np.sum(wd[:, None] * x_res, axis=0) / float(np.sum(wd))
    w_sd = np.sqrt(np.maximum(np.sum(wd[:, None] * (x_res - w_mu) ** 2, axis=0) / float(np.sum(wd)), 1e-12))
    x_std = (x_res - w_mu) / w_sd

    cv = KFold(n_splits=5, shuffle=True, random_state=seed)
    enet = ElasticNetCV(
        l1_ratio=[0.1, 0.5, 0.9],
        alphas=np.logspace(-4, 0.5, 40),
        cv=cv,
        fit_intercept=False,
        max_iter=5000,
        random_state=seed,
    )
    enet.fit(x_std, y_res, sample_weight=wd)
    coef_unstd = enet.coef_ / w_sd
    selected = [nm for nm, c in zip(chem_names, enet.coef_) if abs(c) > 1e-8]
    return {
        "l1_ratio_chosen": float(enet.l1_ratio_),
        "alpha_chosen": float(enet.alpha_),
        "n_selected": int(len(selected)),
        "selected_chemicals": selected,
        "coef_std": {nm: float(enet.coef_[j]) for j, nm in enumerate(chem_names)},
        "coef_per_log2": {nm: float(coef_unstd[j]) for j, nm in enumerate(chem_names)},
        "n_domain": int(np.sum(ok)),
    }


def fit_single_chemical_svyglm(
    y: np.ndarray,
    log2_chem: np.ndarray,
    cov_x: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray,
    chem_names: list[str],
) -> list[dict[str, Any]]:
    """Run single-chemical survey-weighted GLM (per doubling, log2 exposure) + BH-FDR."""
    rows: list[dict[str, Any]] = []
    n = len(y)
    for j, nm in enumerate(chem_names):
        in_j = domain & (weights > 0) & np.isfinite(strata) & np.isfinite(psu) & np.isfinite(y) & np.isfinite(log2_chem[:, j]) & np.all(np.isfinite(cov_x), axis=1)
        active_cov, _, _ = _drop_constant_columns(cov_x, in_j)
        design = np.column_stack([np.ones(n), log2_chem[:, j], active_cov])
        res = survey_wls(y, design, weights, strata, psu, domain=domain)
        rows.append(
            {
                "chemical": nm,
                "beta_log2": float(res.coef[1]),
                "se": float(res.se[1]),
                "ci_low": float(res.ci_low[1]),
                "ci_high": float(res.ci_high[1]),
                "t": float(res.t_stat[1]),
                "p": float(res.p_value[1]),
                "n_domain": int(res.n_domain),
                "df": int(res.df),
            }
        )
    q_vals = benjamini_hochberg([r["p"] for r in rows])
    for r, qv in zip(rows, q_vals):
        r["q_bh"] = float(qv)
    return rows


def _fit_censored_normal_mle(log_vals: np.ndarray, is_cens: np.ndarray, lod_log: np.ndarray) -> tuple[float, float]:
    """MLE of (mu, sigma) for left-censored normal data."""
    obs = log_vals[~is_cens]
    cens_u = lod_log[is_cens]
    mu0 = float(np.median(log_vals))
    sd0 = max(float(np.std(log_vals)), 0.15)
    if len(cens_u) == 0 or len(obs) < 10:
        return float(np.mean(log_vals)), max(float(np.std(log_vals, ddof=1)), 0.1)

    def _nll(params: np.ndarray) -> float:
        mu, log_sd = params[0], params[1]
        sd = float(np.exp(np.clip(log_sd, -5.0, 3.0)))
        ll_obs = float(np.sum(stats.norm.logpdf(obs, loc=mu, scale=sd)))
        ll_cens = float(np.sum(stats.norm.logcdf(cens_u, loc=mu, scale=sd)))
        return -(ll_obs + ll_cens)

    opt = optimize.minimize(_nll, np.array([mu0, np.log(sd0)]), method="BFGS")
    mu_hat = float(opt.x[0]) if np.isfinite(opt.x[0]) else mu0
    sd_hat = float(np.exp(np.clip(opt.x[1], -4.0, 2.5))) if np.isfinite(opt.x[1]) else sd0
    return mu_hat, sd_hat


def run_censored_mi_qgcomp(
    df: pd.DataFrame,
    chem_ids: list[str],
    urine_set: set[str],
    obrien_model: dict[str, Any],
    y: np.ndarray,
    cov_x: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray,
    *,
    m: int = 20,
    seed: int = 20261208,
) -> dict[str, Any]:
    """Left-censored truncated log-normal multiple imputation (m=20) + Rubin pooling for qgcomp."""
    rng = np.random.default_rng(seed + 909)
    n = len(df)
    p = len(chem_ids)
    # Pre-fit MLE params per analyte on domain
    mle_params: list[tuple[np.ndarray, np.ndarray, np.ndarray, float, float]] = []
    for aid in chem_ids:
        raw = pd.to_numeric(df[aid], errors="coerce").to_numpy(dtype=float)
        bl_col = f"{aid}__below_lod"
        bl = (pd.to_numeric(df[bl_col], errors="coerce").to_numpy(dtype=float) == 1.0) if bl_col in df.columns else np.zeros(n, dtype=bool)
        ok = domain & np.isfinite(raw) & (raw > 0)
        log_r = np.where(np.isfinite(raw) & (raw > 0), np.log(raw), np.nan)
        # CDC stores LOD/sqrt(2) when below LOD -> upper bound LOD = val * sqrt(2)
        lod_log = np.where(bl & np.isfinite(raw), np.log(raw * np.sqrt(2.0)), log_r)
        mu_h, sd_h = _fit_censored_normal_mle(log_r[ok], bl[ok], lod_log[ok])
        mle_params.append((raw, bl, lod_log, mu_h, sd_h))

    ratio = pd.to_numeric(df["obrien_ratio"], errors="coerce").to_numpy(dtype=float) if "obrien_ratio" in df.columns else np.ones(n)
    ests: list[float] = []
    ses: list[float] = []
    df_comp = 15
    for imp in range(m):
        qmat = np.full((n, p), np.nan, dtype=float)
        for j, aid in enumerate(chem_ids):
            raw, bl, lod_log, mu_h, sd_h = mle_params[j]
            filled = raw.copy()
            c_idx = np.flatnonzero(bl & np.isfinite(lod_log))
            if len(c_idx) > 0:
                cdf_hi = np.clip(stats.norm.cdf(lod_log[c_idx], loc=mu_h, scale=sd_h), 1e-8, 0.999999)
                u_draw = rng.uniform(1e-9, cdf_hi)
                filled[c_idx] = np.exp(stats.norm.ppf(u_draw, loc=mu_h, scale=sd_h))
            if aid in urine_set:
                filled = np.where(np.isfinite(filled) & np.isfinite(ratio), filled * ratio, np.nan)
            ok_j = domain & (weights > 0) & np.isfinite(filled)
            edges = weighted_quantile(filled[ok_j], weights[ok_j], [0.25, 0.50, 0.75])
            fin_j = np.isfinite(filled)
            qmat[fin_j, j] = np.searchsorted(edges, filled[fin_j], side="left").astype(float)
        fit_m = fit_qgcomp(y, qmat, cov_x, weights, strata, psu, domain, chem_ids, n_boot=0, seed=seed + imp)
        ests.append(fit_m["psi"])
        ses.append(fit_m["se_taylor"])
        df_comp = fit_m["df"]

    return rubin_pool(ests, ses, df_complete=df_comp)


def run_binary_analyte_models(
    df: pd.DataFrame,
    binary_ids: list[str],
    qmat_core: np.ndarray,
    core_names: list[str],
    y: np.ndarray,
    cov_x: np.ndarray,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray,
) -> dict[str, Any]:
    """Evaluate 30-60% detected analytes as binary detect indicators (above vs. below LOD).

    Returns individual survey-weighted adjusted regressions (with BH-FDR) and a joint
    core + binary linear mixture index model decomposing ``psi_core27_adj_bin5``,
    ``psi_bin5``, and ``psi_total32``.
    """
    n = len(df)
    indiv_rows: list[dict[str, Any]] = []
    bin_cols: list[np.ndarray] = []
    valid_ids: list[str] = []

    for aid in binary_ids:
        if aid not in df.columns:
            continue
        raw = pd.to_numeric(df[aid], errors="coerce").to_numpy(dtype=float)
        bl_col = f"{aid}__below_lod"
        if bl_col in df.columns:
            bl = pd.to_numeric(df[bl_col], errors="coerce").to_numpy(dtype=float)
            det = np.where(np.isfinite(raw) & (raw > 0) & np.isfinite(bl), (bl == 0.0).astype(float), np.nan)
        else:
            continue
        ok = (
            domain
            & (weights > 0)
            & np.isfinite(strata)
            & np.isfinite(psu)
            & np.isfinite(y)
            & np.isfinite(det)
            & np.all(np.isfinite(cov_x), axis=1)
        )
        n_ok = int(np.sum(ok))
        n_det = int(np.sum(det[ok] == 1.0))
        if n_ok < 30 or n_det == 0 or n_det == n_ok:
            continue
        w_ok = weights[ok]
        active_cov, _, _ = _drop_constant_columns(cov_x, ok)
        design = np.column_stack([np.ones(n), det, active_cov])
        res = survey_wls(y, design, weights, strata, psu, domain=domain)
        indiv_rows.append(
            {
                "chemical": aid,
                "n_domain": int(res.n_domain),
                "n_detected": n_det,
                "detection_rate_unweighted": round(float(n_det) / float(n_ok), 4),
                "detection_rate_weighted": round(float(np.sum(w_ok * det[ok]) / np.sum(w_ok)), 4),
                "beta_detected_vs_below_lod": float(res.coef[1]),
                "se": float(res.se[1]),
                "ci_low": float(res.ci_low[1]),
                "ci_high": float(res.ci_high[1]),
                "t": float(res.t_stat[1]),
                "p": float(res.p_value[1]),
                "df": int(res.df),
            }
        )
        bin_cols.append(det)
        valid_ids.append(aid)

    if indiv_rows:
        q_vals = benjamini_hochberg([r["p"] for r in indiv_rows])
        for r, qv in zip(indiv_rows, q_vals):
            r["q_bh"] = float(qv)

    joint_summary: dict[str, Any] = {"available": False}
    if bin_cols:
        bin_mat = np.column_stack(bin_cols)
        p1 = qmat_core.shape[1]
        p2 = bin_mat.shape[1]
        ok_j = (
            domain
            & (weights > 0)
            & np.isfinite(strata)
            & np.isfinite(psu)
            & np.isfinite(y)
            & np.all(np.isfinite(qmat_core), axis=1)
            & np.all(np.isfinite(bin_mat), axis=1)
            & np.all(np.isfinite(cov_x), axis=1)
        )
        active_cov, active_names, dropped = _drop_constant_columns(cov_x, ok_j)
        design_j = np.column_stack([np.ones(n), qmat_core, bin_mat, active_cov])
        res_j = survey_wls(
            y,
            design_j,
            weights,
            strata,
            psu,
            domain=domain,
            names=["intercept"] + list(core_names) + valid_ids + active_names,
        )
        tc = float(stats.t.ppf(0.975, df=res_j.df))

        def _contrast(start: int, end: int) -> tuple[float, float, list[float], float]:
            ones = np.ones(end - start)
            est = float(np.sum(res_j.coef[start:end]))
            se = float(np.sqrt(max(float(ones @ res_j.cov[start:end, start:end] @ ones), 1e-30)))
            pv = float(2.0 * stats.t.sf(abs(est / se), df=res_j.df))
            return est, se, [est - tc * se, est + tc * se], pv

        psi_c, se_c, ci_c, p_c = _contrast(1, 1 + p1)
        psi_b, se_b, ci_b, p_b = _contrast(1 + p1, 1 + p1 + p2)
        psi_t, se_t, ci_t, p_t = _contrast(1, 1 + p1 + p2)
        k_tot = int(design_j.shape[1])
        joint_summary = {
            "available": True,
            "n_core": int(p1),
            "n_binary": int(p2),
            "binary_analytes": valid_ids,
            "n_domain": int(res_j.n_domain),
            "df": int(res_j.df),
            "k_params_total": k_tot,
            "k_over_df_ratio": round(float(k_tot) / max(float(res_j.df), 1.0), 4),
            "dropped_constant_covariates": dropped,
            "psi_core27_adj_bin5": psi_c,
            "se_core27": se_c,
            "ci95_core27": ci_c,
            "p_core27": p_c,
            "psi_bin5": psi_b,
            "se_bin5": se_b,
            "ci95_bin5": ci_b,
            "p_bin5": p_b,
            "psi_total32": psi_t,
            "se_total32": se_t,
            "ci95_total32": ci_t,
            "p_total32": p_t,
            "binary_betas": {nm: float(res_j.coef[1 + p1 + i]) for i, nm in enumerate(valid_ids)},
        }

    return {
        "individual_binary_svyglm": indiv_rows,
        "joint_core_plus_binary": joint_summary,
    }


def run_medication_sensitivities(
    y: np.ndarray,
    qmat: np.ndarray,
    cov_x: np.ndarray,
    med_flag: np.ndarray,
    med_name: str,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray,
    chem_names: list[str],
) -> dict[str, Any]:
    """Run medication-excluded and medication-adjusted qgcomp sensitivity analyses."""
    flag = np.asarray(med_flag, dtype=float)
    base_ok = (
        domain
        & (weights > 0)
        & np.isfinite(y)
        & np.all(np.isfinite(qmat), axis=1)
        & np.all(np.isfinite(cov_x), axis=1)
    )
    known = base_ok & np.isfinite(flag)
    n_known = int(np.sum(known))
    if n_known == 0:
        return {
            "available": False,
            "medication_flag": med_name,
            "note": "Medication indicator unavailable in this NHANES cycle (e.g., drug-name file discontinued).",
        }
    n_flagged = int(np.sum(known & (flag == 1.0)))
    n_unflagged = int(np.sum(known & (flag == 0.0)))
    w_k = weights[known]
    prev_w = float(np.sum(w_k * (flag[known] == 1.0)) / max(float(np.sum(w_k)), 1e-12))

    def _compact(fit: dict[str, Any]) -> dict[str, Any]:
        return {
            k: fit[k]
            for k in (
                "psi",
                "se_taylor",
                "ci95_taylor",
                "t_taylor",
                "p_taylor",
                "df",
                "k_params_total",
                "k_over_df_ratio",
                "n_domain",
                "pos_psi",
                "neg_psi",
            )
        }

    excl = (
        _compact(fit_qgcomp(y, qmat, cov_x, weights, strata, psu, domain & (flag == 0.0), chem_names, n_boot=0))
        if n_unflagged >= qmat.shape[1] + 10
        else {"available": False, "n_unflagged": n_unflagged}
    )
    flag_filled = np.where(np.isfinite(flag), flag, 0.0)
    cov_adj = np.column_stack([cov_x, flag_filled])
    adj = _compact(fit_qgcomp(y, qmat, cov_adj, weights, strata, psu, known, chem_names, n_boot=0))
    return {
        "available": True,
        "medication_flag": med_name,
        "n_known": n_known,
        "n_flagged": n_flagged,
        "n_unflagged": n_unflagged,
        "prevalence_unweighted": round(float(n_flagged) / float(n_known), 4),
        "prevalence_weighted": round(prev_w, 4),
        "excluded": excl,
        "adjusted": adj,
    }
