#!/usr/bin/env python3
"""Step UTC-1: Fit and freeze EXP-1 Discovery models on NHANES 2015-2016 [I].

Strictly enforces blind separation: aborts if data/raw_nhanes_validation/ is
non-empty. Outputs results/exp1_discovery_2015_2016_frozen.json containing
``discovery_frozen_utc`` and all locked cutpoints, O'Brien (2016) creatinine
parameters, covariate medians, and mixture weights prior to preregistration.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]

from exposome_mixtures import SEED  # noqa: E402
from exposome_mixtures.io_provenance import read_json_strict, utc_now_iso, write_json_strict  # noqa: E402
from exposome_mixtures.nhanes.ingest import (  # noqa: E402
    apply_deming_bridging,
    compute_analytes,
    derive_covariates_and_outcomes,
    download_ancillary_cycles,
    download_cycle_group,
    load_cycles_config,
    merge_cycle_xpts,
)
from exposome_mixtures.nhanes.mixtures import (  # noqa: E402
    apply_obrien_standardization,
    build_covariate_matrix,
    compute_quartile_cutpoints,
    digitize_quantiles,
    fit_ard_gp_kmr,
    fit_obrien_creatinine_model,
    fit_qgcomp,
    fit_single_chemical_svyglm,
    fit_weighted_elastic_net,
    fit_wqs_repeated_holdout,
    run_binary_analyte_models,
    run_censored_mi_qgcomp,
    run_medication_sensitivities,
    summarize_covariate_missingness,
    summarize_quartile_bins,
)
from exposome_mixtures.nhanes.survey_stats import (  # noqa: E402
    benjamini_hochberg,
    sanitize_finite,
    survey_mean_and_se,
    weighted_quantile,
)


def _describe_exposures(
    df: pd.DataFrame,
    chem_ids: list[str],
    use_cols: list[str],
    weights: np.ndarray,
    domain: np.ndarray,
    det_map: dict[str, dict[str, Any]],
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for aid, col in zip(chem_ids, use_cols):
        vals = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)
        ok = domain & (weights > 0) & np.isfinite(vals) & (vals > 0)
        v = vals[ok]
        w = weights[ok]
        w_sum = float(np.sum(w))
        lv = np.log(v)
        mu_l = float(np.sum(w * lv) / w_sum)
        sd_l = float(np.sqrt(max(float(np.sum(w * (lv - mu_l) ** 2) / w_sum), 0.0)))
        qs = weighted_quantile(v, w, [0.25, 0.50, 0.75, 0.95])
        dm = det_map[aid]
        rows.append(
            {
                "id": aid,
                "column": col,
                "label": dm.get("label", aid),
                "family": dm["family"],
                "matrix": dm["matrix"],
                "dtxsid": dm.get("dtxsid", ""),
                "n_valid": int(np.sum(ok)),
                "detection_rate": float(dm["detection_rate"]),
                "gm": float(np.exp(mu_l)),
                "gsd": float(np.exp(sd_l)),
                "p25": float(qs[0]),
                "p50": float(qs[1]),
                "p75": float(qs[2]),
                "p95": float(qs[3]),
            }
        )
    return rows


MED_FLAGS_BY_OUTCOME: dict[str, str] = {
    "log_homair": "antidiabetic_or_insulin_rx",
    "log_hscrp": "systemic_steroid_rx",
    "log_alt": "statin_or_lipid_rx",
    "log_ggt": "statin_or_lipid_rx",
    "non_hdl": "statin_or_lipid_rx",
}


def _needs_manifest_refresh(manifest_path: Path, expected_file_count: int) -> bool:
    if not manifest_path.is_file():
        return True
    try:
        data = read_json_strict(manifest_path)
    except Exception:
        return True
    files_obj = data.get("files", [])
    return len(files_obj) != expected_file_count


def _summarize_medications(
    df: pd.DataFrame,
    weights: np.ndarray,
    domain: np.ndarray,
    cols: tuple[str, ...] = (
        "rx_has_drug_names",
        "rx_any_use",
        "antidiabetic_or_insulin_rx",
        "statin_or_lipid_rx",
        "systemic_steroid_rx",
        "levothyroxine_or_thyroid_rx",
        "rx_thyroid_drug_only",
        "thyroid_ever_mcq160m",
    ),
) -> dict[str, dict[str, Any]]:
    dom = np.asarray(domain, dtype=bool) & (weights > 0)
    n_dom = int(np.sum(dom))
    out: dict[str, dict[str, Any]] = {}
    for col in cols:
        if col not in df.columns:
            out[col] = {"available": False, "n_domain": n_dom}
            continue
        arr = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)
        ok = dom & np.isfinite(arr)
        n_ok = int(np.sum(ok))
        if n_ok == 0:
            out[col] = {"available": False, "n_domain": n_dom, "n_known": 0}
            continue
        n_pos = int(np.sum(arr[ok] == 1.0))
        wk = weights[ok]
        out[col] = {
            "available": True,
            "n_domain": n_dom,
            "n_known": n_ok,
            "n_flagged": n_pos,
            "prevalence_unweighted": round(float(n_pos) / float(n_ok), 4),
            "prevalence_weighted": round(float(np.sum(wk * (arr[ok] == 1.0)) / max(float(np.sum(wk)), 1e-12)), 4),
        }
    return out


def _describe_demographics(
    df: pd.DataFrame,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray,
    *,
    domain_fast: np.ndarray | None = None,
    weights_fast: np.ndarray | None = None,
) -> dict[str, Any]:
    out: dict[str, Any] = {"n_unweighted": int(np.sum(domain & (weights > 0)))}
    out["weighted_population_est"] = float(np.sum(weights[domain & (weights > 0)]))
    for col in ("age", "sex_female", "pir", "bmi", "egfr", "height_cm", "ucr_mg_dl", "hscrp", "homair", "non_hdl", "log_alt", "log_ggt"):
        if col in df.columns:
            arr = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)
            if col == "homair" and domain_fast is not None:
                out[col] = survey_mean_and_se(arr, weights, strata, psu, domain=domain_fast)
                out["homair_domain_note"] = "Restricted to 8-24 h fasting subcohort (WTSAF2YR > 0) weighted by primary subsample weight."
                out["homair_all_available_unfiltered_n"] = int(np.sum(domain & (weights > 0) & np.isfinite(arr)))
                if weights_fast is not None:
                    out["homair_wtsaf2yr"] = survey_mean_and_se(arr, weights_fast, strata, psu, domain=domain_fast)
            else:
                out[col] = survey_mean_and_se(arr, weights, strata, psu, domain=domain)
    race = pd.to_numeric(df["race_eth"], errors="coerce").to_numpy(dtype=float)
    out["race_eth_weighted_prop"] = {
        str(rc): survey_mean_and_se((race == rc).astype(float), weights, strata, psu, domain=domain)["mean"]
        for rc in (1, 2, 3, 4, 6, 7)
    }
    return out


def main() -> int:
    val_dir = REPO_ROOT / "data" / "raw_nhanes_validation"
    val_entries = [p.name for p in val_dir.glob("*") if not p.name.startswith(".")] if val_dir.is_dir() else []
    if val_entries:
        raise RuntimeError(
            f"Blinding violation: data/raw_nhanes_validation/ must be empty during discovery fit; found {val_entries}"
        )

    cfg = load_cycles_config(REPO_ROOT)
    disc_spec = cfg["cycles"]["discovery_2015_2016"]
    raw_dir = REPO_ROOT / disc_spec["raw_dir"]

    expected_anc_files = sum(
        len(spec["files"]) for k, spec in cfg["cycles"].items() if k.startswith("ancillary_")
    )
    if _needs_manifest_refresh(REPO_ROOT / disc_spec["manifest_path"], len(disc_spec["files"])):
        download_cycle_group(REPO_ROOT, "discovery_2015_2016", max_workers=6)
    if _needs_manifest_refresh(REPO_ROOT / cfg["ancillary_manifest_path"], expected_anc_files):
        download_ancillary_cycles(REPO_ROOT, max_workers=6)

    merged = merge_cycle_xpts(raw_dir, disc_spec["files"])
    phafsthr_audit = dict(merged.attrs.get("phafsthr_merge_audit", {}))
    merged_bridged = apply_deming_bridging(merged, cfg, cycle_code="I")
    df = derive_covariates_and_outcomes(merged_bridged, cycle_code="I")

    # Core 5-panel Subsample B membership check (WTSB2YR > 0 in all 5 files)
    w_pfas = pd.to_numeric(df["WTSB2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    in_5panel = w_pfas > 0.0
    for stem in ("EPHPP_I", "PHTHTE_I", "UPHOPM_I", "OPD_I"):
        wc = f"WTSB2YR__{stem}"
        if wc in df.columns:
            in_5panel &= pd.to_numeric(df[wc], errors="coerce").fillna(0.0).to_numpy(dtype=float) > 0.0

    strata = pd.to_numeric(df["SDMVSTRA"], errors="coerce").to_numpy(dtype=float)
    psu = pd.to_numeric(df["SDMVPSU"], errors="coerce").to_numpy(dtype=float)
    age = df["age"].to_numpy(dtype=float)
    preg = df["pregnant"].to_numpy(dtype=float) == 1.0
    ucr_ok = np.isfinite(df["ucr_mg_dl"].to_numpy(dtype=float))

    dom_age20 = in_5panel & np.isfinite(age) & (age >= 20.0)
    dom_nonpreg = dom_age20 & (~preg)
    dom_base = dom_nonpreg & ucr_ok

    # Compute candidate analytes & detection frequencies on adult non-pregnant Subsample B
    all_specs = cfg["core_candidates"]
    ext_specs = cfg["extension_candidates"]
    df, core_det = compute_analytes(df, all_specs, domain_mask=dom_base)
    df, ext_det = compute_analytes(df, ext_specs, domain_mask=dom_base)
    det_map = {r["id"]: r for r in core_det}
    ext_det_map = {r["id"]: r for r in ext_det}

    thresh_cont = float(cfg["detection_threshold_continuous"])
    thresh_bin = float(cfg["detection_threshold_binary"])
    selected_core = [r["id"] for r in core_det if r["present"] and r["detection_rate"] >= thresh_cont]
    binary_sens_core = [
        r["id"] for r in core_det if r["present"] and thresh_bin <= r["detection_rate"] < thresh_cont
    ]
    excluded_low_det = [r["id"] for r in core_det if (not r["present"]) or r["detection_rate"] < thresh_bin]
    selected_ext = [r["id"] for r in ext_det if r["present"] and r["detection_rate"] >= thresh_cont]

    family_map = {r["id"]: r["family"] for r in core_det + ext_det}
    urine_core = [aid for aid in selected_core if det_map[aid]["matrix"] == "urine"]
    urine_ext = [aid for aid in selected_ext if ext_det_map[aid]["matrix"] == "urine"]

    # Complete-case core exposure indicator inside adult non-pregnant domain
    core_mat_raw = np.column_stack([df[aid].to_numpy(dtype=float) for aid in selected_core])
    has_all_core = np.all(np.isfinite(core_mat_raw) & (core_mat_raw > 0), axis=1)
    dom_1a = dom_base & has_all_core

    attrition = {
        "total_demo_rows": int(len(df)),
        "subsample_b_5panel_wt_pos_12plus": int(np.sum(in_5panel)),
        "adults_age_ge_20": int(np.sum(dom_age20)),
        "adults_age_ge_18": int(np.sum(in_5panel & np.isfinite(age) & (age >= 18.0))),
        "excluded_pregnant": int(np.sum(dom_age20 & preg)),
        "adults_nonpregnant": int(np.sum(dom_nonpreg)),
        "adults_nonpreg_with_ucr": int(np.sum(dom_base)),
        "adults_complete_core_panel": int(np.sum(dom_1a)),
    }

    # Fit and freeze O'Brien (2016) creatinine model on dom_1a (full and BMI-free for no_bmi sensitivity)
    obrien_model = fit_obrien_creatinine_model(df, dom_1a, w_pfas, include_bmi=True)
    df = apply_obrien_standardization(df, urine_core + urine_ext, obrien_model, suffix="__obrien")
    obrien_model_nobmi = fit_obrien_creatinine_model(df, dom_1a, w_pfas, include_bmi=False)
    df = apply_obrien_standardization(df, urine_core, obrien_model_nobmi, suffix="__obrien_nobmi")

    use_cols = [f"{aid}__obrien" if aid in urine_core else aid for aid in selected_core]
    use_cols_nobmi = [f"{aid}__obrien_nobmi" if aid in urine_core else aid for aid in selected_core]
    cutpoints_obrien = compute_quartile_cutpoints(df, use_cols, dom_1a, w_pfas, q=4)
    cutpoints_obrien_nobmi = compute_quartile_cutpoints(df, use_cols_nobmi, dom_1a, w_pfas, q=4)
    cutpoints_raw = compute_quartile_cutpoints(df, selected_core, dom_1a, w_pfas, q=4)

    qmat_obrien = digitize_quantiles(df, use_cols, cutpoints_obrien)
    qmat_obrien_nobmi = digitize_quantiles(df, use_cols_nobmi, cutpoints_obrien_nobmi)
    qmat_raw = digitize_quantiles(df, selected_core, cutpoints_raw)
    qbins_obrien = summarize_quartile_bins(qmat_obrien, selected_core, dom_1a, q=4)
    qbins_raw = summarize_quartile_bins(qmat_raw, selected_core, dom_1a, q=4)
    log2_obrien = np.column_stack(
        [np.where(df[c] > 0, np.log2(df[c].to_numpy(dtype=float)), np.nan) for c in use_cols]
    )

    # Fit covariate medians on dom_1a and freeze
    _, cov_names_full, cov_medians = build_covariate_matrix(
        df.loc[dom_1a], mode="full", include_bmi=True, include_egfr=True, include_log_ucr=False
    )
    cov_full_all, _, _ = build_covariate_matrix(
        df, mode="full", include_bmi=True, include_egfr=True, include_log_ucr=False, impute_medians=cov_medians
    )
    cov_barr_all, cov_names_barr, _ = build_covariate_matrix(
        df, mode="full", include_bmi=True, include_egfr=True, include_log_ucr=True, impute_medians=cov_medians
    )
    cov_nobmi_all, cov_names_nobmi, _ = build_covariate_matrix(
        df, mode="full", include_bmi=False, include_egfr=True, include_log_ucr=False, impute_medians=cov_medians
    )
    cov_noegfr_all, cov_names_noegfr, _ = build_covariate_matrix(
        df, mode="full", include_bmi=True, include_egfr=False, include_log_ucr=False, impute_medians=cov_medians
    )
    _, cov_names_pars, cov_medians_pars = build_covariate_matrix(
        df.loc[dom_1a], mode="parsimonious", include_bmi=True
    )
    cov_pars_all, _, _ = build_covariate_matrix(
        df, mode="parsimonious", include_bmi=True, impute_medians=cov_medians_pars
    )
    _, cov_names_cat, cov_medians_cat = build_covariate_matrix(
        df.loc[dom_1a], mode="categorical", include_bmi=True, include_egfr=True
    )
    cov_cat_all, _, _ = build_covariate_matrix(
        df, mode="categorical", include_bmi=True, include_egfr=True, impute_medians=cov_medians_cat
    )
    cov_missingness = summarize_covariate_missingness(df, dom_1a)

    # Pairwise Spearman correlation matrix among frozen core exposures (O'Brien adjusted)
    corr_vals = log2_obrien[dom_1a]
    sp_r, _ = stats.spearmanr(corr_vals, axis=0)
    spearman_matrix = [[float(sp_r[i, j]) for j in range(len(selected_core))] for i in range(len(selected_core))]

    # Fasting domain for HOMA-IR
    w_fast = pd.to_numeric(df["WTSAF2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    fhr = df["fasting_hr"].to_numpy(dtype=float)
    dom_fast = dom_1a & (w_fast > 0.0) & np.isfinite(fhr) & (fhr >= 8.0) & (fhr <= 24.0)
    attrition["fasting_subcohort_wt_pos_8_24h"] = int(np.sum(dom_fast))
    n_fhr_miss = int(np.sum(dom_1a & (~np.isfinite(fhr))))
    phafsthr_audit.update(
        {
            "dom_1a_n": int(np.sum(dom_1a)),
            "dom_1a_fasting_hr_missing": n_fhr_miss,
            "dom_1a_fasting_hr_pct_missing": round(100.0 * n_fhr_miss / max(int(np.sum(dom_1a)), 1), 3),
        }
    )
    med_prev = {
        "dom_1a": _summarize_medications(df, w_pfas, dom_1a),
        "dom_fast": _summarize_medications(df, w_pfas, dom_fast),
    }

    # Fit all 5 primary outcomes
    primary_results: dict[str, Any] = {}
    qg_pvals: list[float] = []
    wqs_pos_pvals: list[float] = []
    wqs_neg_pvals: list[float] = []
    outcome_order = [o["id"] for o in cfg["primary_outcomes"]]

    for idx_o, ospec in enumerate(cfg["primary_outcomes"]):
        oid = ospec["id"]
        is_fast = bool(ospec["fasting"])
        y = df[oid].to_numpy(dtype=float)
        dom_o = dom_fast if is_fast else dom_1a
        s_o = SEED + idx_o * 1000

        print(f"[EXP-1 Discovery I] Fitting primary outcome: {oid} (n_dom={int(np.sum(dom_o & np.isfinite(y)))})...", flush=True)
        qg = fit_qgcomp(y, qmat_obrien, cov_full_all, w_pfas, strata, psu, dom_o, selected_core, cov_names=cov_names_full, n_boot=500, seed=s_o)
        wqs_pos = fit_wqs_repeated_holdout(
            y, qmat_obrien, cov_full_all, w_pfas, dom_o, selected_core,
            direction=1, n_holdouts=50, n_boot=50, seed=s_o,
        )
        wqs_neg = fit_wqs_repeated_holdout(
            y, qmat_obrien, cov_full_all, w_pfas, dom_o, selected_core,
            direction=-1, n_holdouts=50, n_boot=50, seed=s_o,
        )
        gp_kmr = fit_ard_gp_kmr(
            y, log2_obrien, cov_full_all, w_pfas, dom_o, selected_core, family_map, max_n=750, n_restarts_optimizer=5, seed=s_o
        )
        enet = fit_weighted_elastic_net(
            y, log2_obrien, cov_full_all, w_pfas, dom_o, selected_core, seed=s_o
        )
        single = fit_single_chemical_svyglm(
            y, log2_obrien, cov_full_all, w_pfas, strata, psu, dom_o, selected_core
        )

        # Discovery sensitivity analyses for qgcomp
        sens: dict[str, Any] = {
            "barr_2005_log_ucr": fit_qgcomp(y, qmat_raw, cov_barr_all, w_pfas, strata, psu, dom_o, selected_core, cov_names=cov_names_barr, n_boot=0),
            "no_bmi": fit_qgcomp(y, qmat_obrien_nobmi, cov_nobmi_all, w_pfas, strata, psu, dom_o, selected_core, cov_names=cov_names_nobmi, n_boot=0),
            "no_egfr": fit_qgcomp(y, qmat_obrien, cov_noegfr_all, w_pfas, strata, psu, dom_o, selected_core, cov_names=cov_names_noegfr, n_boot=0),
            "parsimonious_covariates": fit_qgcomp(y, qmat_obrien, cov_pars_all, w_pfas, strata, psu, dom_o, selected_core, cov_names=cov_names_pars, n_boot=0),
            "categorical_covariates": fit_qgcomp(y, qmat_obrien, cov_cat_all, w_pfas, strata, psu, dom_o, selected_core, cov_names=cov_names_cat, n_boot=0),
            "egfr_ge_60": fit_qgcomp(y, qmat_obrien, cov_full_all, w_pfas, strata, psu, dom_o & (df["egfr"].to_numpy() >= 60.0), selected_core, cov_names=cov_names_full, n_boot=0),
            "female_only": fit_qgcomp(y, qmat_obrien, cov_full_all, w_pfas, strata, psu, dom_o & (df["sex_female"].to_numpy() == 1.0), selected_core, cov_names=cov_names_full, n_boot=0),
            "male_only": fit_qgcomp(y, qmat_obrien, cov_full_all, w_pfas, strata, psu, dom_o & (df["sex_female"].to_numpy() == 0.0), selected_core, cov_names=cov_names_full, n_boot=0),
            "censored_mi_m20": run_censored_mi_qgcomp(
                df, selected_core, set(urine_core), obrien_model, y, cov_full_all, w_pfas, strata, psu, dom_o, m=20, seed=s_o
            ),
        }
        if oid == "log_hscrp":
            sens["hscrp_le_10_excl_acute"] = fit_qgcomp(
                y, qmat_obrien, cov_full_all, w_pfas, strata, psu, dom_o & (df["hscrp"].to_numpy() <= 10.0), selected_core, cov_names=cov_names_full, n_boot=0
            )
            raw_crp = np.where(df["LBXHSCRP_raw_dxc"] > 0, np.log(df["LBXHSCRP_raw_dxc"].to_numpy(dtype=float)), np.nan)
            sens["unbridged_dxc_scale"] = fit_qgcomp(
                raw_crp, qmat_obrien, cov_full_all, w_pfas, strata, psu, dom_o, selected_core, cov_names=cov_names_full, n_boot=0
            )
        if is_fast:
            sens["fasting_weight_WTSAF2YR"] = fit_qgcomp(
                y, qmat_obrien, cov_full_all, w_fast, strata, psu, dom_o, selected_core, cov_names=cov_names_full, n_boot=0
            )

        # Strip verbose nested dicts in lightweight sensitivities to keep JSON compact
        for sk in list(sens.keys()):
            if sk != "censored_mi_m20":
                sv = sens[sk]
                sens[sk] = {
                    k: sv[k]
                    for k in (
                        "psi", "se_taylor", "ci95_taylor", "t_taylor", "p_taylor",
                        "df", "k_params_total", "k_over_df_ratio", "dropped_constant_covariates",
                        "n_domain", "pos_psi", "neg_psi",
                    )
                }

        med_col = MED_FLAGS_BY_OUTCOME.get(oid)
        if med_col is not None:
            med_arr = pd.to_numeric(df.get(med_col), errors="coerce").to_numpy(dtype=float) if med_col in df.columns else np.full(len(df), np.nan)
            sens[f"med_{med_col}"] = run_medication_sensitivities(
                y, qmat_obrien, cov_full_all, med_arr, med_col, w_pfas, strata, psu, dom_o, selected_core
            )

        bin_models_disc = run_binary_analyte_models(
            df, binary_sens_core, qmat_obrien, selected_core, y, cov_full_all, w_pfas, strata, psu, dom_o
        )

        qg_pvals.append(qg["p_taylor"])
        wqs_pos_pvals.append(wqs_pos["p_combined"])
        wqs_neg_pvals.append(wqs_neg["p_combined"])

        primary_results[oid] = {
            "label": ospec["label"],
            "family": ospec["family"],
            "fasting_subcohort": is_fast,
            "qgcomp": qg,
            "wqs_positive": wqs_pos,
            "wqs_negative": wqs_neg,
            "ard_gp_kmr": gp_kmr,
            "elastic_net": enet,
            "single_chemical_svyglm": single,
            "sensitivities": sens,
            "binary_30_60pct_models": bin_models_disc,
        }

    # Benjamini-Hochberg FDR across m=5 primary outcomes
    qg_q = benjamini_hochberg(qg_pvals)
    wp_q = benjamini_hochberg(wqs_pos_pvals)
    wn_q = benjamini_hochberg(wqs_neg_pvals)
    for oid, q1, q2, q3 in zip(outcome_order, qg_q, wp_q, wn_q):
        primary_results[oid]["qgcomp"]["q_bh_primary5"] = q1
        primary_results[oid]["wqs_positive"]["q_bh_primary5"] = q2
        primary_results[oid]["wqs_negative"]["q_bh_primary5"] = q3
        primary_results[oid]["fdr_significant_discovery"] = bool(q1 < 0.05)

    # Secondary outcomes & negative control (adult height BMXHT)
    secondary_outcomes: dict[str, Any] = {}
    for sec_id in ("tc_hdl_ratio", "log_ast", "log_tg", "height_cm"):
        y_s = df[sec_id].to_numpy(dtype=float)
        dom_s = dom_fast if sec_id == "log_tg" else dom_1a
        cov_s = cov_full_all
        qgs = fit_qgcomp(y_s, qmat_obrien, cov_s, w_pfas, strata, psu, dom_s, selected_core, n_boot=0)
        secondary_outcomes[sec_id] = {
            "role": "negative_control" if sec_id == "height_cm" else "secondary",
            "psi": qgs["psi"],
            "se_taylor": qgs["se_taylor"],
            "ci95_taylor": qgs["ci95_taylor"],
            "p_taylor": qgs["p_taylor"],
            "n_domain": qgs["n_domain"],
            "df": qgs["df"],
        }

    # Within-class qgcomp sub-mixtures (PFAS vs Phenols vs Phthalates vs Pesticides)
    by_class_qgcomp: dict[str, dict[str, Any]] = {}
    for fam in ("PFAS", "Phenols", "Phthalates", "Pesticides"):
        idx_f = [j for j, aid in enumerate(selected_core) if family_map[aid] == fam]
        if not idx_f:
            continue
        names_f = [selected_core[j] for j in idx_f]
        qf = qmat_obrien[:, idx_f]
        by_class_qgcomp[fam] = {}
        for ospec in cfg["primary_outcomes"]:
            oid = ospec["id"]
            y = df[oid].to_numpy(dtype=float)
            dom_o = dom_fast if ospec["fasting"] else dom_1a
            fit_f = fit_qgcomp(y, qf, cov_full_all, w_pfas, strata, psu, dom_o, names_f, n_boot=0)
            by_class_qgcomp[fam][oid] = {
                "psi": fit_f["psi"],
                "se_taylor": fit_f["se_taylor"],
                "ci95_taylor": fit_f["ci95_taylor"],
                "p_taylor": fit_f["p_taylor"],
                "n_domain": fit_f["n_domain"],
                "chemicals": names_f,
            }

    # 1A-ext discovery snapshot (+Glyphosate >= 60% det; do not unnecessarily intersect WTSSBI2Y when 0 neonics pass)
    ext_summary: dict[str, Any] = {
        "extension_detection": ext_det,
        "selected_extension_analytes_ge_60pct": selected_ext,
    }
    w_glyp = pd.to_numeric(df.get("WTSSGL2Y"), errors="coerce").fillna(0.0).to_numpy(dtype=float)
    w_neon = pd.to_numeric(df.get("WTSSBI2Y"), errors="coerce").fillna(0.0).to_numpy(dtype=float)
    dom_ext = dom_1a & (w_glyp > 0)
    ext_summary["n_adults_7panel_overlap"] = int(np.sum(dom_ext))
    ext_summary["n_adults_glyphosate_overlap"] = int(np.sum(dom_ext))
    ext_summary["n_adults_legacy_7panel_with_neon_overlap"] = int(np.sum(dom_1a & (w_glyp > 0) & (w_neon > 0)))
    ext_summary["overlap_note"] = (
        "Defined on dom_1a & (WTSSGL2Y > 0) because only Glyphosate met >=60% detection; "
        "n_adults_legacy_7panel_with_neon_overlap reports the stricter WTSSGL2Y > 0 & WTSSBI2Y > 0 intersection."
    )
    if selected_ext:
        ext_use_all = selected_core + selected_ext
        ext_cols_all = use_cols + [f"{aid}__obrien" if aid in urine_ext else aid for aid in selected_ext]
        ext_cuts = compute_quartile_cutpoints(df, ext_cols_all, dom_ext, w_glyp, q=4)
        qmat_ext = digitize_quantiles(df, ext_cols_all, ext_cuts)
        ext_summary["cutpoints_obrien"] = ext_cuts
        ext_summary["qgcomp_by_outcome"] = {}
        for ospec in cfg["primary_outcomes"]:
            oid = ospec["id"]
            y = df[oid].to_numpy(dtype=float)
            dom_eo = (dom_ext & (w_fast > 0) & np.isfinite(fhr) & (fhr >= 8) & (fhr <= 24)) if ospec["fasting"] else dom_ext
            fe = fit_qgcomp(y, qmat_ext, cov_full_all, w_glyp, strata, psu, dom_eo, ext_use_all, n_boot=0)
            ext_summary["qgcomp_by_outcome"][oid] = {
                "psi": fe["psi"],
                "se_taylor": fe["se_taylor"],
                "ci95_taylor": fe["ci95_taylor"],
                "p_taylor": fe["p_taylor"],
                "n_domain": fe["n_domain"],
                "chem_betas": fe["chem_betas"],
            }

    payload = sanitize_finite(
        {
            "schema_version": "1.0.0",
            "stage": "EXP-1 Discovery (Frozen Pre-Validation)",
            "cycle": "2015-2016 (I)",
            "seed": SEED,
            "discovery_frozen_utc": utc_now_iso(),
            "validation_dir_verified_empty": True,
            "deming_bridging_applied": cfg["deming_bridging_to_cobas"],
            "attrition": attrition,
            "phafsthr_merge_audit": phafsthr_audit,
            "covariate_missingness": cov_missingness,
            "medication_prevalence": med_prev,
            "demographics": _describe_demographics(df, w_pfas, strata, psu, dom_1a, domain_fast=dom_fast, weights_fast=w_fast),
            "detection_screening_core": core_det,
            "frozen_core_analytes": selected_core,
            "frozen_core_columns_obrien": use_cols,
            "frozen_urine_core_analytes": urine_core,
            "binary_sensitivity_analytes_30_60pct": binary_sens_core,
            "excluded_below_30pct": excluded_low_det,
            "family_map": family_map,
            "quartile_bin_counts_obrien": qbins_obrien,
            "quartile_bin_counts_raw": qbins_raw,
            "exposure_descriptives_obrien": _describe_exposures(df, selected_core, use_cols, w_pfas, dom_1a, det_map),
            "exposure_descriptives_unadjusted": _describe_exposures(df, selected_core, selected_core, w_pfas, dom_1a, det_map),
            "spearman_correlation_core": {"analytes": selected_core, "matrix": spearman_matrix},
            "frozen_obrien_creatinine_model": obrien_model,
            "frozen_obrien_creatinine_model_no_bmi": obrien_model_nobmi,
            "frozen_quartile_cutpoints_obrien": cutpoints_obrien,
            "frozen_quartile_cutpoints_obrien_no_bmi": cutpoints_obrien_nobmi,
            "frozen_quartile_cutpoints_raw": cutpoints_raw,
            "frozen_covariate_names": cov_names_full,
            "frozen_covariate_medians": cov_medians,
            "frozen_covariate_names_parsimonious": cov_names_pars,
            "frozen_covariate_medians_parsimonious": cov_medians_pars,
            "frozen_covariate_names_categorical": cov_names_cat,
            "frozen_covariate_medians_categorical": cov_medians_cat,
            "primary_outcomes": primary_results,
            "binary_30_60pct_models": {oid: primary_results[oid]["binary_30_60pct_models"] for oid in outcome_order},
            "by_class_qgcomp": by_class_qgcomp,
            "secondary_and_negative_control": secondary_outcomes,
            "extension_7panel_1A_ext": ext_summary,
        }
    )

    out_path = REPO_ROOT / "results" / "exp1_discovery_2015_2016_frozen.json"
    digest = write_json_strict(out_path, payload)
    print(f"[EXP-1 Discovery I] FROZEN -> {out_path.name} (sha256={digest[:16]}..., utc={payload['discovery_frozen_utc']})")
    print(f"  Core analytes >=60% LOD: {len(selected_core)} -> {selected_core}")
    print(f"  Binary 30-60%: {binary_sens_core} | Excluded <30%: {excluded_low_det}")
    print(f"  Cohort 1A complete core adults: {attrition['adults_complete_core_panel']} | Fasting: {attrition['fasting_subcohort_wt_pos_8_24h']}")
    for oid in outcome_order:
        q = primary_results[oid]["qgcomp"]
        wp = primary_results[oid]["wqs_positive"]
        wn = primary_results[oid]["wqs_negative"]
        print(
            f"  {oid:12s} | qgcomp psi={q['psi']:+.4f} (SE={q['se_taylor']:.4f}, p={q['p_taylor']:.4g}, q={q['q_bh_primary5']:.4g}) "
            f"| WQS+ b={wp['beta_mean']:+.4f} (p={wp['p_combined']:.3g}) | WQS- b={wn['beta_mean']:+.4f} (p={wn['p_combined']:.3g})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
