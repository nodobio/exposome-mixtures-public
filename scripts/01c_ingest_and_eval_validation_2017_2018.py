#!/usr/bin/env python3
"""Step UTC-3A: Blind ingestion and ONE-SHOT validation on NHANES 2017-2018 [J].

Also computes secondary pooled 2015-2018 (4-year, WTSB4YR = WTSB2YR / 2) and
ancillary cohorts:
  - Cohort 1B: 2013-2018 extended EDCs (PFAS + EPHPP + PHTHTE, WTSB6YR, no hs-CRP)
  - Cohort 1C: 2011-2012 historical thyroid (Subsample A, WTSA2YR, THYROD_G)
  - Cohort 1D: 2021-2023 contemporary single-class PFAS (WTSPF2YR, PFAS_L)

Strict immutability: verifies preregistration/PREREGISTRATION_LOCK.sha256 BEFORE
initiating any download of 2017-2018 [J] files. Records exact monotonic UTC
timestamps:
    validation_ingest_start_utc <= validation_raw_manifest_utc < validation_oneshot_eval_utc
"""

from __future__ import annotations

import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]

from exposome_mixtures import SEED  # noqa: E402
from exposome_mixtures.io_provenance import (  # noqa: E402
    parse_utc_iso,
    read_json_strict,
    sha256_file,
    utc_now_iso,
    write_json_strict,
)
from exposome_mixtures.nhanes.ingest import (  # noqa: E402
    apply_deming_bridging,
    compute_analytes,
    derive_covariates_and_outcomes,
    download_cycle_group,
    load_cycles_config,
    merge_cycle_xpts,
    verify_preregistration_lock,
)
from exposome_mixtures.nhanes.mixtures import (  # noqa: E402
    apply_obrien_standardization,
    build_covariate_matrix,
    compute_quartile_cutpoints,
    digitize_quantiles,
    eval_frozen_index,
    fit_ard_gp_kmr,
    fit_obrien_creatinine_model,
    fit_qgcomp,
    fit_single_chemical_svyglm,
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
        v, w = vals[ok], weights[ok]
        w_sum = max(float(np.sum(w)), 1e-12)
        lv = np.log(v)
        mu_l = float(np.sum(w * lv) / w_sum)
        sd_l = float(np.sqrt(max(float(np.sum(w * (lv - mu_l) ** 2) / w_sum), 0.0)))
        qs = weighted_quantile(v, w, [0.25, 0.50, 0.75, 0.95])
        dm = det_map[aid]
        rows.append(
            {
                "id": aid,
                "column": col,
                "family": dm["family"],
                "matrix": dm["matrix"],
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
    "tc": "statin_or_lipid_rx",
    "hdl": "statin_or_lipid_rx",
}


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
    out: dict[str, Any] = {
        "n_unweighted": int(np.sum(domain & (weights > 0))),
        "weighted_population_est": float(np.sum(weights[domain & (weights > 0)])),
    }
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


def _rake_fasting_weights(
    df: pd.DataFrame,
    base_w: np.ndarray,
    dom_target: np.ndarray,
    dom_sub: np.ndarray,
    n_iter: int = 15,
) -> np.ndarray:
    """Iterative proportional fitting (raking) recalibrating fasting x Subsample B weights."""
    w = np.where(dom_sub & (base_w > 0), base_w, 0.0).copy()
    age = df["age"].to_numpy(dtype=float)
    age_grp = np.where(age < 40, 0, np.where(age < 60, 1, 2))
    sex = np.where(df["sex_female"].to_numpy(dtype=float) == 1.0, 1, 0)
    race = np.nan_to_num(df["race_eth"].to_numpy(dtype=float), nan=3.0).astype(int)
    margins = [age_grp, sex, race]
    for _ in range(n_iter):
        for marg in margins:
            for lvl in np.unique(marg[dom_target]):
                tgt = float(np.sum(base_w[dom_target & (marg == lvl)]))
                cur = float(np.sum(w[dom_sub & (marg == lvl)]))
                if cur > 0 and tgt > 0:
                    w[dom_sub & (marg == lvl)] *= tgt / cur
    return w


def _prepare_cycle_5panel(
    cfg: dict[str, Any],
    cycle_key: str,
    *,
    bridge_to_cobas: bool,
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[dict[str, Any]], list[dict[str, Any]]]:
    spec = cfg["cycles"][cycle_key]
    cc = spec["code"]
    raw_dir = REPO_ROOT / spec["raw_dir"]
    merged = merge_cycle_xpts(raw_dir, spec["files"])
    phafsthr_audit = dict(merged.attrs.get("phafsthr_merge_audit", {}))
    if bridge_to_cobas:
        merged = apply_deming_bridging(merged, cfg, cycle_code=cc)
    df = derive_covariates_and_outcomes(merged, cycle_code=cc)
    df.attrs["phafsthr_merge_audit"] = phafsthr_audit
    w_pfas = pd.to_numeric(df["WTSB2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    in_5 = w_pfas > 0.0
    for stem_prefix in ("EPHPP", "PHTHTE", "UPHOPM", "OPD"):
        wc = f"WTSB2YR__{stem_prefix}_{cc}"
        if wc in df.columns:
            in_5 &= pd.to_numeric(df[wc], errors="coerce").fillna(0.0).to_numpy(dtype=float) > 0.0
    strata = pd.to_numeric(df["SDMVSTRA"], errors="coerce").to_numpy(dtype=float)
    psu = pd.to_numeric(df["SDMVPSU"], errors="coerce").to_numpy(dtype=float)
    dom_base = (
        in_5
        & np.isfinite(df["age"].to_numpy(dtype=float))
        & (df["age"].to_numpy(dtype=float) >= 20.0)
        & (df["pregnant"].to_numpy(dtype=float) != 1.0)
        & np.isfinite(df["ucr_mg_dl"].to_numpy(dtype=float))
    )
    df, core_det = compute_analytes(df, cfg["core_candidates"], domain_mask=dom_base)
    df, ext_det = compute_analytes(df, cfg["extension_candidates"], domain_mask=dom_base)
    df.attrs["phafsthr_merge_audit"] = phafsthr_audit
    return df, w_pfas, strata, psu, in_5, core_det, ext_det


def _run_cohort_1b_2013_2018(
    cfg: dict[str, Any],
    df_i: pd.DataFrame,
    df_j: pd.DataFrame,
    frozen_edc: list[str],
    urine_edc: list[str],
) -> dict[str, Any]:
    """Cohort 1B: 6-year extended EDCs (PFAS + EPHPP + PHTHTE, 2013-2018, WTSB6YR, NO hs-CRP)."""
    spec_h = cfg["cycles"]["ancillary_2013_2014_edc"]
    raw_h = REPO_ROOT / spec_h["raw_dir"]
    mh = merge_cycle_xpts(raw_h, spec_h["files"])
    phafsthr_audit_h = dict(mh.attrs.get("phafsthr_merge_audit", {}))
    # Harmonize 2013-2014 SSPFAS_H isomer names to match PFAS_I/J
    alias_cols = {
        dst: mh[src]
        for src, dst in (
            ("SSNPFOA", "LBXNFOA"),
            ("SDNPFOAL", "LBDNFOAL"),
            ("SSBPFOA", "LBXBFOA"),
            ("SDBPFOAL", "LBDBFOAL"),
            ("SSNPFOS", "LBXNFOS"),
            ("SDNPFOSL", "LBDNFOSL"),
            ("SSMPFOS", "LBXMFOS"),
            ("SDMPFOSL", "LBDMFOSL"),
        )
        if src in mh.columns and dst not in mh.columns
    }
    if alias_cols:
        mh = pd.concat([mh, pd.DataFrame(alias_cols, index=mh.index)], axis=1)
    mh = apply_deming_bridging(mh, cfg, cycle_code="H")
    df_h = derive_covariates_and_outcomes(mh, cycle_code="H")
    edc_specs = [s for s in cfg["core_candidates"] if s["family"] in {"PFAS", "Phenols", "Phthalates"}]
    df_h, _ = compute_analytes(df_h, edc_specs)

    keep_cols = list(
        dict.fromkeys(
            [
                "SEQN", "cycle_code", "SDMVSTRA", "SDMVPSU", "WTSB2YR", "WTSAF2YR",
                "age", "sex_female", "race_eth", "pir", "educ_cat", "log2_cotinine",
                "alcohol_any_12m", "log1p_met_min_wk", "kcal_day", "fasting_hr",
                "exam_season", "bmi", "height_cm", "egfr", "pregnant", "ucr_mg_dl",
                "log_ucr", "log_homair", "log_alt", "log_ggt", "non_hdl", "tc_hdl_ratio",
            ]
            + frozen_edc
        )
    )
    parts = []
    for code, dsub in (("H", df_h), ("I", df_i), ("J", df_j)):
        tmp = pd.DataFrame(index=dsub.index)
        for c in keep_cols:
            tmp[c] = dsub[c] if c in dsub.columns else np.nan
        # For H, if SSPFAS_H weight exists and sum_PFOA/PFOS used, keep positive overlap
        if code == "H" and "WTSSBH2Y" in dsub.columns:
            tmp["w_sub"] = pd.to_numeric(dsub["WTSSBH2Y"], errors="coerce").fillna(0.0)
        else:
            tmp["w_sub"] = pd.to_numeric(dsub["WTSB2YR"], errors="coerce").fillna(0.0)
        tmp["WTSB6YR"] = tmp["w_sub"] / 3.0
        parts.append(tmp)

    pool = pd.concat(parts, ignore_index=True)
    # Ensure strata remain globally unique across cycles
    cyc_offset = pool["cycle_code"].map({"H": 0, "I": 1000, "J": 2000}).to_numpy(dtype=float)
    strata = pd.to_numeric(pool["SDMVSTRA"], errors="coerce").to_numpy(dtype=float) + cyc_offset
    psu = pd.to_numeric(pool["SDMVPSU"], errors="coerce").to_numpy(dtype=float)
    wt = pool["WTSB6YR"].to_numpy(dtype=float)
    mat = np.column_stack([pd.to_numeric(pool[c], errors="coerce").to_numpy(dtype=float) for c in frozen_edc])
    dom = (
        (wt > 0)
        & (pool["age"].to_numpy(dtype=float) >= 20.0)
        & (pool["pregnant"].to_numpy(dtype=float) != 1.0)
        & np.isfinite(pool["ucr_mg_dl"].to_numpy(dtype=float))
        & np.all(np.isfinite(mat) & (mat > 0), axis=1)
    )
    ob = fit_obrien_creatinine_model(pool, dom, wt)
    pool = apply_obrien_standardization(pool, urine_edc, ob, suffix="__obrien")
    ucols = [f"{a}__obrien" if a in urine_edc else a for a in frozen_edc]
    cuts = compute_quartile_cutpoints(pool, ucols, dom, wt, q=4)
    qmat = digitize_quantiles(pool, ucols, cuts)
    cov_x, _, _ = build_covariate_matrix(pool, include_bmi=True, include_egfr=True, include_cycle=True, cycle_levels=("I", "J"))

    w_fast = pd.to_numeric(pool["WTSAF2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    fhr = pool["fasting_hr"].to_numpy(dtype=float)
    dom_fast = dom & (w_fast > 0) & np.isfinite(fhr) & (fhr >= 8.0) & (fhr <= 24.0)

    outcomes_out: dict[str, Any] = {}
    pvals = []
    oids = ["log_homair", "log_alt", "log_ggt", "non_hdl"]
    for oid in oids:
        do = dom_fast if oid == "log_homair" else dom
        fit = fit_qgcomp(pool[oid].to_numpy(dtype=float), qmat, cov_x, wt, strata, psu, do, frozen_edc, n_boot=0)
        outcomes_out[oid] = {
            k: fit[k]
            for k in ("psi", "se_taylor", "ci95_taylor", "t_taylor", "p_taylor", "df", "n_domain", "pos_psi", "neg_psi")
        }
        pvals.append(fit["p_taylor"])
    for oid, qv in zip(oids, benjamini_hochberg(pvals)):
        outcomes_out[oid]["q_bh"] = qv

    return {
        "description": "Cohort 1B: 6-year extended EDCs (PFAS+EPHPP+PHTHTE, 2013-2018; NO hs-CRP; NO pesticides)",
        "weight_note": "WTSB6YR = cycle subsample weight / 3 (WTSSBH2Y used in H for linear/branched PFOA/PFOS isomers)",
        "analytes": frozen_edc,
        "n_complete_adults_by_cycle": {
            cc: int(np.sum(dom & (pool["cycle_code"].to_numpy() == cc))) for cc in ("H", "I", "J")
        },
        "n_complete_adults_total": int(np.sum(dom)),
        "phafsthr_merge_audit_H": phafsthr_audit_h,
        "outcomes_qgcomp": outcomes_out,
    }


def _run_cohort_1c_thyroid_2011_2012(cfg: dict[str, Any]) -> dict[str, Any]:
    """Cohort 1C: 2011-2012 [G] Subsample A (WTSA2YR) PFAS+Phenols+Phthalates + THYROD_G."""
    spec_g = cfg["cycles"]["ancillary_2011_2012_thyroid"]
    raw_g = REPO_ROOT / spec_g["raw_dir"]
    mg = merge_cycle_xpts(raw_g, spec_g["files"])
    phafsthr_audit_g = dict(mg.attrs.get("phafsthr_merge_audit", {}))
    df_g = derive_covariates_and_outcomes(mg, cycle_code="G")
    # Build harmonized thyroid-cycle chemical specs (G has total LBXPFOA/LBXPFOS, no BPS/BPF)
    g_specs = [
        {"id": "PFOA", "family": "PFAS", "matrix": "serum", "type": "single", "var": "LBXPFOA", "lc_var": "LBDPFOAL"},
        {"id": "PFOS", "family": "PFAS", "matrix": "serum", "type": "single", "var": "LBXPFOS", "lc_var": "LBDPFOSL"},
        {"id": "PFHxS", "family": "PFAS", "matrix": "serum", "type": "single", "var": "LBXPFHS", "lc_var": "LBDPFHSL"},
        {"id": "PFNA", "family": "PFAS", "matrix": "serum", "type": "single", "var": "LBXPFNA", "lc_var": "LBDPFNAL"},
        {"id": "PFDA", "family": "PFAS", "matrix": "serum", "type": "single", "var": "LBXPFDE", "lc_var": "LBDPFDEL"},
        {"id": "BPA", "family": "Phenols", "matrix": "urine", "type": "single", "var": "URXBPH", "lc_var": "URDBPHLC"},
        {"id": "BP3", "family": "Phenols", "matrix": "urine", "type": "single", "var": "URXBP3", "lc_var": "URDBP3LC"},
        {"id": "TCS", "family": "Phenols", "matrix": "urine", "type": "single", "var": "URXTRS", "lc_var": "URDTRSLC"},
        {"id": "MPB", "family": "Phenols", "matrix": "urine", "type": "single", "var": "URXMPB", "lc_var": "URDMPBLC"},
        {"id": "PPB", "family": "Phenols", "matrix": "urine", "type": "single", "var": "URXPPB", "lc_var": "URDPPBLC"},
        {"id": "DCP25", "family": "Phenols", "matrix": "urine", "type": "single", "var": "URX14D", "lc_var": "URD14DLC"},
        {"id": "DCP24", "family": "Phenols", "matrix": "urine", "type": "single", "var": "URXDCB", "lc_var": "URDDCBLC"},
        {"id": "sum_DEHP", "family": "Phthalates", "matrix": "urine", "type": "molar_sum_nmol_L", "vars": ["URXMHP", "URXMHH", "URXMOH", "URXECP"], "lc_vars": ["URDMHPLC", "URDMHHLC", "URDMOHLC", "URDECPLC"], "mws": [278.34, 294.34, 292.33, 308.33]},
        {"id": "MBP", "family": "Phthalates", "matrix": "urine", "type": "single", "var": "URXMBP", "lc_var": "URDMBPLC"},
        {"id": "MiBP", "family": "Phthalates", "matrix": "urine", "type": "single", "var": "URXMIB", "lc_var": "URDMIBLC"},
        {"id": "MBzP", "family": "Phthalates", "matrix": "urine", "type": "single", "var": "URXMZP", "lc_var": "URDMZPLC"},
        {"id": "MEP", "family": "Phthalates", "matrix": "urine", "type": "single", "var": "URXMEP", "lc_var": "URDMEPLC"},
        {"id": "MCOP", "family": "Phthalates", "matrix": "urine", "type": "single", "var": "URXCOP", "lc_var": "URDCOPLC"},
        {"id": "MCNP", "family": "Phthalates", "matrix": "urine", "type": "single", "var": "URXCNP", "lc_var": "URDCNPLC"},
        {"id": "MCPP", "family": "Phthalates", "matrix": "urine", "type": "single", "var": "URXMC1", "lc_var": "URDMC1LC"},
    ]
    wt = pd.to_numeric(df_g["WTSA2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    strata = pd.to_numeric(df_g["SDMVSTRA"], errors="coerce").to_numpy(dtype=float)
    psu = pd.to_numeric(df_g["SDMVPSU"], errors="coerce").to_numpy(dtype=float)
    dom_base = (
        (wt > 0)
        & (df_g["age"].to_numpy(dtype=float) >= 20.0)
        & (df_g["pregnant"].to_numpy(dtype=float) != 1.0)
        & np.isfinite(df_g["ucr_mg_dl"].to_numpy(dtype=float))
    )
    df_g, g_det = compute_analytes(df_g, g_specs, domain_mask=dom_base)
    sel = [r["id"] for r in g_det if r["present"] and r["detection_rate"] >= 0.60]
    u_sel = [r["id"] for r in g_det if r["id"] in sel and r["matrix"] == "urine"]
    mat = np.column_stack([df_g[c].to_numpy(dtype=float) for c in sel])
    dom = dom_base & np.all(np.isfinite(mat) & (mat > 0), axis=1)

    ob = fit_obrien_creatinine_model(df_g, dom, wt)
    df_g = apply_obrien_standardization(df_g, u_sel, ob, suffix="__obrien")
    ucols = [f"{a}__obrien" if a in u_sel else a for a in sel]
    cuts = compute_quartile_cutpoints(df_g, ucols, dom, wt, q=4)
    qmat = digitize_quantiles(df_g, ucols, cuts)
    log2_m = np.column_stack([np.where(df_g[c] > 0, np.log2(df_g[c].to_numpy(dtype=float)), np.nan) for c in ucols])
    cov_x, _, _ = build_covariate_matrix(df_g, include_bmi=True, include_egfr=True)

    outcomes_out: dict[str, Any] = {}
    pvals5: list[float] = []
    oids = ["log_tsh", "ft4", "ft3", "ft3_ft4_ratio", "tt4"]
    orig3 = ["log_tsh", "ft4", "ft3_ft4_ratio"]
    thy_med_flags = ("levothyroxine_or_thyroid_rx", "rx_thyroid_drug_only", "thyroid_ever_mcq160m")
    for idx_t, oid in enumerate(oids):
        y = df_g[oid].to_numpy(dtype=float)
        qg = fit_qgcomp(y, qmat, cov_x, wt, strata, psu, dom, sel, n_boot=500, seed=SEED + 555 + idx_t)
        sg = fit_single_chemical_svyglm(y, log2_m, cov_x, wt, strata, psu, dom, sel)
        sens_t: dict[str, Any] = {}
        for mf in thy_med_flags:
            marr = pd.to_numeric(df_g.get(mf), errors="coerce").to_numpy(dtype=float) if mf in df_g.columns else np.full(len(df_g), np.nan)
            sens_t[f"med_{mf}"] = run_medication_sensitivities(y, qmat, cov_x, marr, mf, wt, strata, psu, dom, sel)
        outcomes_out[oid] = {"qgcomp": qg, "single_chemical_svyglm": sg, "sensitivities": sens_t}
        pvals5.append(qg["p_taylor"])
    for oid, qv in zip(oids, benjamini_hochberg(pvals5)):
        outcomes_out[oid]["qgcomp"]["q_bh_thyroid5"] = qv
    pvals3 = [outcomes_out[oid]["qgcomp"]["p_taylor"] for oid in orig3]
    for oid, qv in zip(orig3, benjamini_hochberg(pvals3)):
        outcomes_out[oid]["qgcomp"]["q_bh_thyroid3"] = qv

    return {
        "description": "Cohort 1C: Historical thyroid axis (NHANES 2011-2012 [G], Subsample A WTSA2YR, no CRP, no pesticides)",
        "endpoint_units": {
            "log_tsh": "ln(mIU/L)",
            "ft4": "ng/dL",
            "ft3": "pg/mL",
            "ft3_ft4_ratio": "(pg/mL)/(ng/dL); multiply by 0.1193 for molar ratio",
            "tt4": "ug/dL",
        },
        "n_subsample_a_adults_20plus": int(np.sum((wt > 0) & (df_g["age"].to_numpy(dtype=float) >= 20.0))),
        "n_complete_adults": int(np.sum(dom)),
        "phafsthr_merge_audit": phafsthr_audit_g,
        "medication_prevalence": _summarize_medications(df_g, wt, dom, cols=("rx_has_drug_names", "rx_any_use", "levothyroxine_or_thyroid_rx", "rx_thyroid_drug_only", "thyroid_ever_mcq160m")),
        "selected_analytes": sel,
        "outcomes": outcomes_out,
    }


def _run_cohort_1d_pfas_2021_2023(cfg: dict[str, Any]) -> dict[str, Any]:
    """Cohort 1D: 2021-2023 [L] contemporary single-class serum PFAS replication (WTSPF2YR)."""
    spec_l = cfg["cycles"]["ancillary_2021_2023_pfas"]
    raw_l = REPO_ROOT / spec_l["raw_dir"]
    ml = merge_cycle_xpts(raw_l, spec_l["files"])
    phafsthr_audit_l = dict(ml.attrs.get("phafsthr_merge_audit", {}))
    df_l = derive_covariates_and_outcomes(ml, cycle_code="L")
    pfas_specs = [s for s in cfg["core_candidates"] if s["family"] == "PFAS"]
    wt = pd.to_numeric(df_l["WTSPF2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    strata = pd.to_numeric(df_l["SDMVSTRA"], errors="coerce").to_numpy(dtype=float)
    psu = pd.to_numeric(df_l["SDMVPSU"], errors="coerce").to_numpy(dtype=float)
    dom_base = (wt > 0) & (df_l["age"].to_numpy(dtype=float) >= 20.0) & (df_l["pregnant"].to_numpy(dtype=float) != 1.0)
    df_l, p_det = compute_analytes(df_l, pfas_specs, domain_mask=dom_base)
    sel = [r["id"] for r in p_det if r["present"] and r["detection_rate"] >= 0.60]
    mat = np.column_stack([df_l[c].to_numpy(dtype=float) for c in sel])
    dom = dom_base & np.all(np.isfinite(mat) & (mat > 0), axis=1)

    cuts = compute_quartile_cutpoints(df_l, sel, dom, wt, q=4)
    qmat = digitize_quantiles(df_l, sel, cuts)
    log2_m = np.column_stack([np.where(df_l[c] > 0, np.log2(df_l[c].to_numpy(dtype=float)), np.nan) for c in sel])
    cov_x, cov_names_l, _ = build_covariate_matrix(df_l, include_bmi=True, include_egfr=True)

    met_l = pd.to_numeric(df_l["log1p_met_min_wk"], errors="coerce").to_numpy(dtype=float)[dom]
    met_fin = met_l[np.isfinite(met_l)]
    paq_l_summary = {
        "n_domain": int(np.sum(dom)),
        "n_non_missing": int(len(met_fin)),
        "mean": float(np.mean(met_fin)) if len(met_fin) else 0.0,
        "sd": float(np.std(met_fin, ddof=1)) if len(met_fin) > 1 else 0.0,
        "variance": float(np.var(met_fin, ddof=1)) if len(met_fin) > 1 else 0.0,
        "min": float(np.min(met_fin)) if len(met_fin) else 0.0,
        "max": float(np.max(met_fin)) if len(met_fin) else 0.0,
        "pct_nonzero": round(100.0 * float(np.mean(met_fin > 0.0)), 3) if len(met_fin) else 0.0,
    }

    w_fast = pd.to_numeric(df_l.get("WTSAF2YR"), errors="coerce").fillna(0.0).to_numpy(dtype=float)
    fhr = df_l["fasting_hr"].to_numpy(dtype=float)
    dom_fast = dom & (w_fast > 0) & np.isfinite(fhr) & (fhr >= 8.0) & (fhr <= 24.0)

    outcomes_out: dict[str, Any] = {}
    pvals5: list[float] = []
    oids_primary = [o["id"] for o in cfg["primary_outcomes"]]
    oids_all = oids_primary + ["tc", "hdl"]
    fast_set = {o["id"] for o in cfg["primary_outcomes"] if o["fasting"]}
    for idx_l, oid in enumerate(oids_all):
        do = dom_fast if oid in fast_set else dom
        y = df_l[oid].to_numpy(dtype=float)
        qg = fit_qgcomp(y, qmat, cov_x, wt, strata, psu, do, sel, cov_names=cov_names_l, n_boot=500, seed=SEED + 888 + idx_l)
        sg = fit_single_chemical_svyglm(y, log2_m, cov_x, wt, strata, psu, do, sel)
        sens_l: dict[str, Any] = {}
        med_col = MED_FLAGS_BY_OUTCOME.get(oid)
        if med_col is not None:
            marr = pd.to_numeric(df_l.get(med_col), errors="coerce").to_numpy(dtype=float) if med_col in df_l.columns else np.full(len(df_l), np.nan)
            sens_l[f"med_{med_col}"] = run_medication_sensitivities(y, qmat, cov_x, marr, med_col, wt, strata, psu, do, sel)
        if oid in fast_set:
            fw = fit_qgcomp(y, qmat, cov_x, w_fast, strata, psu, do, sel, cov_names=cov_names_l, n_boot=0)
            sens_l["fasting_weight_WTSAF2YR"] = {
                k: fw[k]
                for k in ("psi", "se_taylor", "ci95_taylor", "t_taylor", "p_taylor", "df", "n_domain", "pos_psi", "neg_psi")
            }
        outcomes_out[oid] = {"qgcomp": qg, "single_chemical_svyglm": sg, "sensitivities": sens_l}
        if oid in oids_primary:
            pvals5.append(qg["p_taylor"])
    for oid, qv in zip(oids_primary, benjamini_hochberg(pvals5)):
        outcomes_out[oid]["qgcomp"]["q_bh_primary5"] = qv
    for oid, qv in zip(oids_all, benjamini_hochberg([outcomes_out[o]["qgcomp"]["p_taylor"] for o in oids_all])):
        outcomes_out[oid]["qgcomp"]["q_bh_all7"] = qv

    return {
        "description": "Cohort 1D: Contemporary post-pandemic single-class PFAS replication (NHANES 2021-2023 [L], WTSPF2YR)",
        "rxq_rx_l_redesign_note": (
            "NHANES 2021-2023 RXQ_RX_L is a redesigned 3-column person-level file (SEQN, RXQ033, RXQ050) "
            "without generic drug names (RXDDRUG). Lipid-lowering status uses BPQ101D and diabetes medication "
            "uses DIQ050/DIQ070; systemic corticosteroid status is unavailable and reported as unavailable."
        ),
        "n_pfas_12plus_wt_pos": int(np.sum(wt > 0)),
        "n_adults_20plus_wt_pos": int(np.sum((wt > 0) & (df_l["age"].to_numpy(dtype=float) >= 20.0))),
        "n_complete_adults": int(np.sum(dom)),
        "n_fasting_complete_adults": int(np.sum(dom_fast)),
        "phafsthr_merge_audit": phafsthr_audit_l,
        "paq_l_summary": paq_l_summary,
        "medication_prevalence": _summarize_medications(df_l, wt, dom),
        "selected_pfas_analytes": sel,
        "lipid_comparator_outcomes": ["tc", "hdl"],
        "detection_screening": p_det,
        "outcomes": outcomes_out,
    }


def main() -> int:
    # 1. HARD GATE: Verify cryptographic preregistration lock before ANY download
    verified_lock = verify_preregistration_lock(REPO_ROOT)
    proto = read_json_strict(REPO_ROOT / "preregistration" / "preregistration_protocol_v1.json")
    disc = read_json_strict(REPO_ROOT / "results" / "exp1_discovery_2015_2016_frozen.json")
    prereg_utc = proto["preregistration_locked_utc"]

    time.sleep(0.05)
    ingest_start_utc = utc_now_iso()
    if parse_utc_iso(ingest_start_utc) <= parse_utc_iso(prereg_utc):
        raise RuntimeError(f"UTC violation: ingest_start {ingest_start_utc} <= prereg_lock {prereg_utc}")

    # 2. Download NHANES 2017-2018 [J] and seal validation raw manifest
    cfg = load_cycles_config(REPO_ROOT)
    print(f"[EXP-1 Validation J] Lock verified ({len(verified_lock)} files). Starting blind download at {ingest_start_utc}...", flush=True)
    fs_j, _, miss_j = download_cycle_group(
        REPO_ROOT,
        "validation_2017_2018",
        max_workers=6,
        timestamp_key="validation_raw_manifest_utc",
        write_manifest=True,
    )
    val_manifest = read_json_strict(REPO_ROOT / cfg["cycles"]["validation_2017_2018"]["manifest_path"])
    val_manifest_utc = val_manifest["validation_raw_manifest_utc"]
    print(f"[EXP-1 Validation J] Downloaded {len(fs_j)} files (missing={miss_j}); manifest_utc={val_manifest_utc}", flush=True)

    # 3. Load validation 2017-2018 [J] (already on Cobas 6000 scale -> bridge_to_cobas=False)
    df_j, w_j, strata_j, psu_j, in5_j, core_det_j, ext_det_j = _prepare_cycle_5panel(
        cfg, "validation_2017_2018", bridge_to_cobas=False
    )
    det_map_j = {r["id"]: r for r in core_det_j}

    # Frozen definitions from discovery 2015-2016 [I]
    selected_core: list[str] = disc["frozen_core_analytes"]
    binary_sens_core: list[str] = disc.get("binary_sensitivity_analytes_30_60pct", [])
    urine_core: list[str] = disc["frozen_urine_core_analytes"]
    use_cols: list[str] = disc["frozen_core_columns_obrien"]
    use_cols_nobmi: list[str] = [f"{a}__obrien_nobmi" if a in urine_core else a for a in selected_core]
    family_map: dict[str, str] = disc["family_map"]
    obrien_frozen = disc["frozen_obrien_creatinine_model"]
    obrien_frozen_nobmi = disc["frozen_obrien_creatinine_model_no_bmi"]
    cuts_frozen_ob = disc["frozen_quartile_cutpoints_obrien"]
    cuts_frozen_ob_nobmi = disc["frozen_quartile_cutpoints_obrien_no_bmi"]
    cuts_frozen_raw = disc["frozen_quartile_cutpoints_raw"]
    cov_medians_frozen = disc["frozen_covariate_medians"]
    cov_medians_pars_frozen = disc.get("frozen_covariate_medians_parsimonious", cov_medians_frozen)
    cov_medians_cat_frozen = disc.get("frozen_covariate_medians_categorical", cov_medians_frozen)
    selected_ext: list[str] = disc["extension_7panel_1A_ext"]["selected_extension_analytes_ge_60pct"]

    age_j = df_j["age"].to_numpy(dtype=float)
    preg_j = df_j["pregnant"].to_numpy(dtype=float) == 1.0
    ucr_ok_j = np.isfinite(df_j["ucr_mg_dl"].to_numpy(dtype=float))
    dom_age20_j = in5_j & np.isfinite(age_j) & (age_j >= 20.0)
    dom_nonpreg_j = dom_age20_j & (~preg_j)
    dom_base_j = dom_nonpreg_j & ucr_ok_j
    cmat_j = np.column_stack([df_j[a].to_numpy(dtype=float) for a in selected_core])
    dom_1a_j = dom_base_j & np.all(np.isfinite(cmat_j) & (cmat_j > 0), axis=1)

    w_fast_j = pd.to_numeric(df_j["WTSAF2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    fhr_j = df_j["fasting_hr"].to_numpy(dtype=float)
    dom_fast_j = dom_1a_j & (w_fast_j > 0) & np.isfinite(fhr_j) & (fhr_j >= 8.0) & (fhr_j <= 24.0)

    attrition_j = {
        "total_demo_rows": int(len(df_j)),
        "subsample_b_5panel_wt_pos_12plus": int(np.sum(in5_j)),
        "adults_age_ge_20": int(np.sum(dom_age20_j)),
        "adults_age_ge_18": int(np.sum(in5_j & np.isfinite(age_j) & (age_j >= 18.0))),
        "excluded_pregnant": int(np.sum(dom_age20_j & preg_j)),
        "adults_nonpregnant": int(np.sum(dom_nonpreg_j)),
        "adults_nonpreg_with_ucr": int(np.sum(dom_base_j)),
        "adults_complete_core_panel": int(np.sum(dom_1a_j)),
        "fasting_subcohort_wt_pos_8_24h": int(np.sum(dom_fast_j)),
    }

    # Apply FROZEN O'Brien model (primary & BMI-free) + cycle-specific J O'Brien (sensitivity)
    phafsthr_audit_j = dict(df_j.attrs.get("phafsthr_merge_audit", {}))
    n_fhr_miss_j = int(np.sum(dom_1a_j & (~np.isfinite(fhr_j))))
    phafsthr_audit_j.update(
        {
            "dom_1a_n": int(np.sum(dom_1a_j)),
            "dom_1a_fasting_hr_missing": n_fhr_miss_j,
            "dom_1a_fasting_hr_pct_missing": round(100.0 * n_fhr_miss_j / max(int(np.sum(dom_1a_j)), 1), 3),
        }
    )
    cov_missingness_j = summarize_covariate_missingness(df_j, dom_1a_j)
    med_prev_j = {
        "dom_1a": _summarize_medications(df_j, w_j, dom_1a_j),
        "dom_fast": _summarize_medications(df_j, w_j, dom_fast_j),
    }

    df_j = apply_obrien_standardization(df_j, urine_core + selected_ext, obrien_frozen, suffix="__obrien")
    df_j = apply_obrien_standardization(df_j, urine_core, obrien_frozen_nobmi, suffix="__obrien_nobmi")
    obrien_j_own = fit_obrien_creatinine_model(df_j, dom_1a_j, w_j, include_bmi=True)
    df_j = apply_obrien_standardization(df_j, urine_core, obrien_j_own, suffix="__obrien_j")

    qmat_frozen_j = digitize_quantiles(df_j, use_cols, cuts_frozen_ob)
    qmat_nobmi_j = digitize_quantiles(df_j, use_cols_nobmi, cuts_frozen_ob_nobmi)
    qmat_raw_j = digitize_quantiles(df_j, selected_core, cuts_frozen_raw)
    qbins_obrien_j = summarize_quartile_bins(qmat_frozen_j, selected_core, dom_1a_j, q=4)
    qbins_raw_j = summarize_quartile_bins(qmat_raw_j, selected_core, dom_1a_j, q=4)
    own_cols_j = [f"{a}__obrien_j" if a in urine_core else a for a in selected_core]
    cuts_own_j = compute_quartile_cutpoints(df_j, own_cols_j, dom_1a_j, w_j, q=4)
    qmat_own_j = digitize_quantiles(df_j, own_cols_j, cuts_own_j)
    log2_j = np.column_stack([np.where(df_j[c] > 0, np.log2(df_j[c].to_numpy(dtype=float)), np.nan) for c in use_cols])

    keep_notcs = [j for j, a in enumerate(selected_core) if a != "TCS"]
    core_notcs = [selected_core[j] for j in keep_notcs]
    qmat_notcs_j = qmat_frozen_j[:, keep_notcs]
    tcs_det_info_j = det_map_j.get("TCS", {})

    cov_full_j, cov_names_full_j, _ = build_covariate_matrix(df_j, mode="full", include_bmi=True, include_egfr=True, impute_medians=cov_medians_frozen)
    cov_barr_j, cov_names_barr_j, _ = build_covariate_matrix(df_j, mode="full", include_bmi=True, include_egfr=True, include_log_ucr=True, impute_medians=cov_medians_frozen)
    cov_nobmi_j, cov_names_nobmi_j, _ = build_covariate_matrix(df_j, mode="full", include_bmi=False, include_egfr=True, impute_medians=cov_medians_frozen)
    cov_noegfr_j, cov_names_noegfr_j, _ = build_covariate_matrix(df_j, mode="full", include_bmi=True, include_egfr=False, impute_medians=cov_medians_frozen)
    cov_pars_j, cov_names_pars_j, _ = build_covariate_matrix(df_j, mode="parsimonious", include_bmi=True, impute_medians=cov_medians_pars_frozen)
    cov_cat_j, cov_names_cat_j, _ = build_covariate_matrix(df_j, mode="categorical", include_bmi=True, include_egfr=True, impute_medians=cov_medians_cat_frozen)

    w_rake_fast_j = _rake_fasting_weights(df_j, w_j, dom_1a_j, dom_fast_j)

    # 4. ONE-SHOT EVALUATION OF 5 PRIMARY OUTCOMES ON 2017-2018 [J]
    val_primary: dict[str, Any] = {}
    outcome_order = [o["id"] for o in cfg["primary_outcomes"]]
    refit_pvals, frozen_qg_pvals, frozen_wp_pvals, frozen_wn_pvals = [], [], [], []

    for idx_o, ospec in enumerate(cfg["primary_outcomes"]):
        oid = ospec["id"]
        is_fast = bool(ospec["fasting"])
        y_j = df_j[oid].to_numpy(dtype=float)
        dom_o = dom_fast_j if is_fast else dom_1a_j
        s_o = SEED + 50000 + idx_o * 1000
        d_o = disc["primary_outcomes"][oid]

        print(f"[EXP-1 Validation J] One-shot evaluating {oid} (n_dom={int(np.sum(dom_o & np.isfinite(y_j)))})...", flush=True)
        # (a) Frozen indices transferred from 2015-2016 [I] without refitting weights
        fr_qg = eval_frozen_index(y_j, qmat_frozen_j, d_o["qgcomp"]["chem_betas"], selected_core, cov_full_j, w_j, strata_j, psu_j, dom_o)
        wp_weights = {nm: d_o["wqs_positive"]["weights"][nm]["mean"] for nm in selected_core}
        wn_weights = {nm: d_o["wqs_negative"]["weights"][nm]["mean"] for nm in selected_core}
        fr_wp = eval_frozen_index(y_j, qmat_frozen_j, wp_weights, selected_core, cov_full_j, w_j, strata_j, psu_j, dom_o)
        fr_wn = eval_frozen_index(y_j, qmat_frozen_j, wn_weights, selected_core, cov_full_j, w_j, strata_j, psu_j, dom_o)
        enet_betas = d_o["elastic_net"]["coef_per_log2"]
        if sum(abs(v) for v in enet_betas.values()) > 1e-10:
            fr_enet = eval_frozen_index(y_j, log2_j, enet_betas, selected_core, cov_full_j, w_j, strata_j, psu_j, dom_o, normalize_to_quartile_unit=False)
        else:
            fr_enet = {"beta_per_unit": 0.0, "se": 0.0, "p": 1.0, "delta_r2": 0.0, "note": "zero_selected_in_discovery"}

        # (b) Independent refit in 2017-2018 [J] using identical specification
        qg_j = fit_qgcomp(y_j, qmat_frozen_j, cov_full_j, w_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_full_j, n_boot=500, seed=s_o)
        wp_j = fit_wqs_repeated_holdout(y_j, qmat_frozen_j, cov_full_j, w_j, dom_o, selected_core, direction=1, n_holdouts=50, n_boot=50, seed=s_o)
        wn_j = fit_wqs_repeated_holdout(y_j, qmat_frozen_j, cov_full_j, w_j, dom_o, selected_core, direction=-1, n_holdouts=50, n_boot=50, seed=s_o)
        gp_j = fit_ard_gp_kmr(y_j, log2_j, cov_full_j, w_j, dom_o, selected_core, family_map, max_n=750, n_restarts_optimizer=5, seed=s_o)
        sg_j = fit_single_chemical_svyglm(y_j, log2_j, cov_full_j, w_j, strata_j, psu_j, dom_o, selected_core)

        # Single-chemical slope concordance I vs J
        b_i = np.array([r["beta_log2"] for r in d_o["single_chemical_svyglm"]], dtype=float)
        b_jv = np.array([r["beta_log2"] for r in sg_j], dtype=float)
        conc_r = float(stats.pearsonr(b_i, b_jv).statistic) if len(b_i) > 2 else 0.0
        conc_rho = float(stats.spearmanr(b_i, b_jv).statistic) if len(b_i) > 2 else 0.0
        sign_agree = float(np.mean(np.sign(b_i) == np.sign(b_jv)))

        # Sensitivities
        sens_j: dict[str, Any] = {
            "cycle_specific_obrien_quartiles": fit_qgcomp(y_j, qmat_own_j, cov_full_j, w_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_full_j, n_boot=0),
            "barr_2005_log_ucr": fit_qgcomp(y_j, qmat_raw_j, cov_barr_j, w_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_barr_j, n_boot=0),
            "no_bmi": fit_qgcomp(y_j, qmat_nobmi_j, cov_nobmi_j, w_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_nobmi_j, n_boot=0),
            "no_egfr": fit_qgcomp(y_j, qmat_frozen_j, cov_noegfr_j, w_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_noegfr_j, n_boot=0),
            "parsimonious_covariates": fit_qgcomp(y_j, qmat_frozen_j, cov_pars_j, w_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_pars_j, n_boot=0),
            "categorical_covariates": fit_qgcomp(y_j, qmat_frozen_j, cov_cat_j, w_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_cat_j, n_boot=0),
            "excl_tcs_26_analytes": fit_qgcomp(y_j, qmat_notcs_j, cov_full_j, w_j, strata_j, psu_j, dom_o, core_notcs, cov_names=cov_names_full_j, n_boot=0),
            "egfr_ge_60": fit_qgcomp(y_j, qmat_frozen_j, cov_full_j, w_j, strata_j, psu_j, dom_o & (df_j["egfr"].to_numpy() >= 60.0), selected_core, cov_names=cov_names_full_j, n_boot=0),
            "female_only": fit_qgcomp(y_j, qmat_frozen_j, cov_full_j, w_j, strata_j, psu_j, dom_o & (df_j["sex_female"].to_numpy() == 1.0), selected_core, cov_names=cov_names_full_j, n_boot=0),
            "male_only": fit_qgcomp(y_j, qmat_frozen_j, cov_full_j, w_j, strata_j, psu_j, dom_o & (df_j["sex_female"].to_numpy() == 0.0), selected_core, cov_names=cov_names_full_j, n_boot=0),
            "censored_mi_m20": run_censored_mi_qgcomp(df_j, selected_core, set(urine_core), obrien_frozen, y_j, cov_full_j, w_j, strata_j, psu_j, dom_o, m=20, seed=s_o),
        }
        if oid == "log_hscrp":
            sens_j["hscrp_le_10_excl_acute"] = fit_qgcomp(y_j, qmat_frozen_j, cov_full_j, w_j, strata_j, psu_j, dom_o & (df_j["hscrp"].to_numpy() <= 10.0), selected_core, cov_names=cov_names_full_j, n_boot=0)
        if is_fast:
            sens_j["fasting_weight_WTSAF2YR"] = fit_qgcomp(y_j, qmat_frozen_j, cov_full_j, w_fast_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_full_j, n_boot=0)
            sens_j["fasting_weight_raked"] = fit_qgcomp(y_j, qmat_frozen_j, cov_full_j, w_rake_fast_j, strata_j, psu_j, dom_o, selected_core, cov_names=cov_names_full_j, n_boot=0)

        for sk in list(sens_j.keys()):
            if sk != "censored_mi_m20":
                sv = sens_j[sk]
                sens_j[sk] = {
                    k: sv[k]
                    for k in (
                        "psi", "se_taylor", "ci95_taylor", "t_taylor", "p_taylor",
                        "df", "k_params_total", "k_over_df_ratio", "dropped_constant_covariates",
                        "n_domain", "pos_psi", "neg_psi",
                    )
                }

        med_col = MED_FLAGS_BY_OUTCOME.get(oid)
        if med_col is not None:
            med_arr_j = pd.to_numeric(df_j.get(med_col), errors="coerce").to_numpy(dtype=float) if med_col in df_j.columns else np.full(len(df_j), np.nan)
            sens_j[f"med_{med_col}"] = run_medication_sensitivities(
                y_j, qmat_frozen_j, cov_full_j, med_arr_j, med_col, w_j, strata_j, psu_j, dom_o, selected_core
            )

        bin_models_j = run_binary_analyte_models(
            df_j, binary_sens_core, qmat_frozen_j, selected_core, y_j, cov_full_j, w_j, strata_j, psu_j, dom_o
        )

        same_sign_psi = bool(np.sign(d_o["qgcomp"]["psi"]) == np.sign(qg_j["psi"]))
        replicated_qg = bool(same_sign_psi and qg_j["p_taylor"] < 0.05)
        replicated_frozen_idx = bool(fr_qg["beta_per_unit"] > 0 and fr_qg["p"] < 0.05)

        refit_pvals.append(qg_j["p_taylor"])
        frozen_qg_pvals.append(fr_qg["p"])
        frozen_wp_pvals.append(fr_wp["p"])
        frozen_wn_pvals.append(fr_wn["p"])

        val_primary[oid] = {
            "label": ospec["label"],
            "discovery_psi": d_o["qgcomp"]["psi"],
            "discovery_p": d_o["qgcomp"]["p_taylor"],
            "discovery_q_bh": d_o["qgcomp"]["q_bh_primary5"],
            "same_sign_psi": same_sign_psi,
            "replicated_qgcomp_p05": replicated_qg,
            "replicated_frozen_index_p05": replicated_frozen_idx,
            "frozen_qgcomp_index": fr_qg,
            "frozen_wqs_pos_index": fr_wp,
            "frozen_wqs_neg_index": fr_wn,
            "frozen_elastic_net": fr_enet,
            "qgcomp_refit": qg_j,
            "wqs_positive_refit": wp_j,
            "wqs_negative_refit": wn_j,
            "ard_gp_kmr_refit": gp_j,
            "single_chemical_svyglm": sg_j,
            "single_chemical_concordance_I_vs_J": {
                "pearson_r": conc_r,
                "spearman_rho": conc_rho,
                "sign_agreement_frac": sign_agree,
            },
            "sensitivities": sens_j,
            "binary_30_60pct_models": bin_models_j,
        }

    for oid, q1, q2, q3, q4 in zip(
        outcome_order,
        benjamini_hochberg(refit_pvals),
        benjamini_hochberg(frozen_qg_pvals),
        benjamini_hochberg(frozen_wp_pvals),
        benjamini_hochberg(frozen_wn_pvals),
    ):
        val_primary[oid]["qgcomp_refit"]["q_bh_primary5"] = q1
        val_primary[oid]["frozen_qgcomp_index"]["q_bh_primary5"] = q2
        val_primary[oid]["frozen_wqs_pos_index"]["q_bh_primary5"] = q3
        val_primary[oid]["frozen_wqs_neg_index"]["q_bh_primary5"] = q4

    # Negative control & secondary outcomes in J
    sec_j: dict[str, Any] = {}
    for sid in ("tc_hdl_ratio", "log_ast", "log_tg", "height_cm"):
        do = dom_fast_j if sid == "log_tg" else dom_1a_j
        qgs = fit_qgcomp(df_j[sid].to_numpy(dtype=float), qmat_frozen_j, cov_full_j, w_j, strata_j, psu_j, do, selected_core, n_boot=0)
        sec_j[sid] = {
            "role": "negative_control" if sid == "height_cm" else "secondary",
            "psi": qgs["psi"],
            "se_taylor": qgs["se_taylor"],
            "ci95_taylor": qgs["ci95_taylor"],
            "p_taylor": qgs["p_taylor"],
            "n_domain": qgs["n_domain"],
            "df": qgs["df"],
        }

    # By-class qgcomp in J
    by_class_j: dict[str, dict[str, Any]] = {}
    for fam in ("PFAS", "Phenols", "Phthalates", "Pesticides"):
        idx_f = [j for j, a in enumerate(selected_core) if family_map[a] == fam]
        if not idx_f:
            continue
        names_f = [selected_core[j] for j in idx_f]
        by_class_j[fam] = {}
        for ospec in cfg["primary_outcomes"]:
            oid = ospec["id"]
            do = dom_fast_j if ospec["fasting"] else dom_1a_j
            ff = fit_qgcomp(df_j[oid].to_numpy(dtype=float), qmat_frozen_j[:, idx_f], cov_full_j, w_j, strata_j, psu_j, do, names_f, n_boot=0)
            by_class_j[fam][oid] = {
                "psi": ff["psi"],
                "se_taylor": ff["se_taylor"],
                "ci95_taylor": ff["ci95_taylor"],
                "p_taylor": ff["p_taylor"],
                "n_domain": ff["n_domain"],
            }

    # 1A-ext (7-panel +Glyphosate + shared neonicotinoids) in J
    w_ss_j = pd.to_numeric(df_j.get("WTSSBJ2Y"), errors="coerce").fillna(0.0).to_numpy(dtype=float)
    dom_ext_j = dom_1a_j & (w_ss_j > 0)
    ext_out_j: dict[str, Any] = {
        "extension_detection_J": ext_det_j,
        "selected_extension_from_discovery": selected_ext,
        "n_adults_7panel_overlap": int(np.sum(dom_ext_j)),
        "qgcomp_by_outcome": {},
    }
    if selected_ext and "cutpoints_obrien" in disc["extension_7panel_1A_ext"]:
        ext_names = selected_core + selected_ext
        ext_cols = use_cols + [f"{a}__obrien" for a in selected_ext]
        q_ext_j = digitize_quantiles(df_j, ext_cols, disc["extension_7panel_1A_ext"]["cutpoints_obrien"])
        for ospec in cfg["primary_outcomes"]:
            oid = ospec["id"]
            do = (dom_ext_j & (w_fast_j > 0) & np.isfinite(fhr_j) & (fhr_j >= 8) & (fhr_j <= 24)) if ospec["fasting"] else dom_ext_j
            fe = fit_qgcomp(df_j[oid].to_numpy(dtype=float), q_ext_j, cov_full_j, w_ss_j, strata_j, psu_j, do, ext_names, n_boot=0)
            ext_out_j["qgcomp_by_outcome"][oid] = {
                "psi": fe["psi"],
                "se_taylor": fe["se_taylor"],
                "ci95_taylor": fe["ci95_taylor"],
                "p_taylor": fe["p_taylor"],
                "n_domain": fe["n_domain"],
            }

    time.sleep(0.05)
    oneshot_eval_utc = utc_now_iso()
    if parse_utc_iso(oneshot_eval_utc) <= parse_utc_iso(val_manifest_utc):
        raise RuntimeError(f"UTC violation: eval {oneshot_eval_utc} <= manifest {val_manifest_utc}")

    val_payload = sanitize_finite(
        {
            "schema_version": "1.0.0",
            "stage": "EXP-1 External Temporal Validation (One-Shot)",
            "cycle": "2017-2018 (J)",
            "seed": SEED,
            "validation_ingest_start_utc": ingest_start_utc,
            "validation_raw_manifest_utc": val_manifest_utc,
            "validation_oneshot_eval_utc": oneshot_eval_utc,
            "preregistration_locked_utc": prereg_utc,
            "preregistration_lock_sha256": sha256_file(REPO_ROOT / "preregistration" / "PREREGISTRATION_LOCK.sha256"),
            "preregistration_lock_verified": True,
            "attrition": attrition_j,
            "phafsthr_merge_audit": phafsthr_audit_j,
            "covariate_missingness": cov_missingness_j,
            "medication_prevalence": med_prev_j,
            "tcs_detection_rate_validation_J": {
                "detection_rate": float(tcs_det_info_j.get("detection_rate", np.nan)),
                "n_valid": int(tcs_det_info_j.get("n_valid", 0)),
                "below_60pct_in_validation": bool(tcs_det_info_j.get("detection_rate", 1.0) < 0.60),
            },
            "quartile_bin_counts_obrien": qbins_obrien_j,
            "quartile_bin_counts_raw": qbins_raw_j,
            "demographics": _describe_demographics(df_j, w_j, strata_j, psu_j, dom_1a_j, domain_fast=dom_fast_j, weights_fast=w_fast_j),
            "detection_screening_core": core_det_j,
            "exposure_descriptives_obrien": _describe_exposures(df_j, selected_core, use_cols, w_j, dom_1a_j, det_map_j),
            "primary_outcomes": val_primary,
            "binary_30_60pct_models": {oid: val_primary[oid]["binary_30_60pct_models"] for oid in outcome_order},
            "by_class_qgcomp": by_class_j,
            "secondary_and_negative_control": sec_j,
            "extension_7panel_1A_ext": ext_out_j,
        }
    )
    out_val = REPO_ROOT / "results" / "exp1_validation_2017_2018_oneshot.json"
    write_json_strict(out_val, val_payload)
    print(f"[EXP-1 Validation J] Saved -> {out_val.name} (eval_utc={oneshot_eval_utc})", flush=True)

    # 5. SECONDARY POOLED 2015-2018 (4-year, WTSB4YR = WTSB2YR / 2) + ANCILLARY 1B/1C/1D
    df_i, w_i, strata_i, psu_i, in5_i, _, _ = _prepare_cycle_5panel(cfg, "discovery_2015_2016", bridge_to_cobas=True)
    common_cols = list(
        dict.fromkeys(
            [
                "SEQN", "cycle_code", "SDMVSTRA", "SDMVPSU", "WTSB2YR", "WTSAF2YR",
                "age", "sex_female", "race_eth", "pir", "educ_cat", "log2_cotinine",
                "smoking_status", "alcohol_any_12m", "alcohol_cat_3", "log1p_met_min_wk",
                "kcal_day", "fasting_hr", "exam_season", "bmi", "height_cm", "weight_kg",
                "egfr", "pregnant", "ucr_mg_dl", "log_ucr", "hscrp", "log_hscrp",
                "homair", "log_homair", "log_alt", "log_ast", "log_ggt", "non_hdl",
                "tc", "hdl", "tc_hdl_ratio", "log_tg", "rx_any_use",
                "antidiabetic_or_insulin_rx", "statin_or_lipid_rx", "systemic_steroid_rx",
                "levothyroxine_or_thyroid_rx", "rx_thyroid_drug_only", "thyroid_ever_mcq160m",
            ]
            + selected_core
            + selected_ext
        )
    )
    p_i = df_i[[c for c in common_cols if c in df_i.columns]].copy()
    p_i["in_5panel"] = in5_i.astype(float)
    p_i["w_ext_2yr"] = pd.to_numeric(df_i.get("WTSSGL2Y"), errors="coerce").fillna(0.0)
    p_j = df_j[[c for c in common_cols if c in df_j.columns]].copy()
    p_j["in_5panel"] = in5_j.astype(float)
    p_j["w_ext_2yr"] = pd.to_numeric(df_j.get("WTSSBJ2Y"), errors="coerce").fillna(0.0)
    pooled = pd.concat([p_i, p_j], ignore_index=True)

    wt4 = pd.to_numeric(pooled["WTSB2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float) / 2.0
    w_fast4 = pd.to_numeric(pooled["WTSAF2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float) / 2.0
    # NHANES strata 119-133 (I) vs 134-148 (J) are disjoint; assert uniqueness via prefix
    st4 = pd.to_numeric(pooled["SDMVSTRA"], errors="coerce").to_numpy(dtype=float) + np.where(pooled["cycle_code"] == "J", 1000.0, 0.0)
    ps4 = pd.to_numeric(pooled["SDMVPSU"], errors="coerce").to_numpy(dtype=float)
    pm = np.column_stack([pd.to_numeric(pooled[a], errors="coerce").to_numpy(dtype=float) for a in selected_core])
    dom4 = (
        (pooled["in_5panel"].to_numpy() == 1.0)
        & (wt4 > 0)
        & (pooled["age"].to_numpy(dtype=float) >= 20.0)
        & (pooled["pregnant"].to_numpy(dtype=float) != 1.0)
        & np.isfinite(pooled["ucr_mg_dl"].to_numpy(dtype=float))
        & np.all(np.isfinite(pm) & (pm > 0), axis=1)
    )
    fhr4 = pooled["fasting_hr"].to_numpy(dtype=float)
    dom4_fast = dom4 & (w_fast4 > 0) & np.isfinite(fhr4) & (fhr4 >= 8.0) & (fhr4 <= 24.0)
    ob4 = fit_obrien_creatinine_model(pooled, dom4, wt4)
    pooled = apply_obrien_standardization(pooled, urine_core + selected_ext, ob4, suffix="__obrien")
    cuts4 = compute_quartile_cutpoints(pooled, use_cols, dom4, wt4, q=4)
    qmat4 = digitize_quantiles(pooled, use_cols, cuts4)
    log2_4 = np.column_stack([np.where(pooled[c] > 0, np.log2(pooled[c].to_numpy(dtype=float)), np.nan) for c in use_cols])
    cov4, _, _ = build_covariate_matrix(pooled, include_bmi=True, include_egfr=True, include_cycle=True, cycle_levels=("J",))
    w_rake4 = _rake_fasting_weights(pooled, wt4, dom4, dom4_fast)

    pooled_primary: dict[str, Any] = {}
    pp_vals = []
    for idx_o, ospec in enumerate(cfg["primary_outcomes"]):
        oid = ospec["id"]
        is_f = bool(ospec["fasting"])
        do = dom4_fast if is_f else dom4
        y4 = pooled[oid].to_numpy(dtype=float)
        qg4 = fit_qgcomp(y4, qmat4, cov4, wt4, st4, ps4, do, selected_core, n_boot=500, seed=SEED + 90000 + idx_o)
        sg4 = fit_single_chemical_svyglm(y4, log2_4, cov4, wt4, st4, ps4, do, selected_core)
        extra_f = {}
        if is_f:
            rf = fit_qgcomp(y4, qmat4, cov4, w_rake4, st4, ps4, do, selected_core, n_boot=0)
            af = fit_qgcomp(y4, qmat4, cov4, w_fast4, st4, ps4, do, selected_core, n_boot=0)
            extra_f = {
                "raked_weight_psi": rf["psi"], "raked_weight_se": rf["se_taylor"], "raked_weight_p": rf["p_taylor"],
                "wtsaf4yr_psi": af["psi"], "wtsaf4yr_se": af["se_taylor"], "wtsaf4yr_p": af["p_taylor"],
            }
        pooled_primary[oid] = {"qgcomp": qg4, "single_chemical_svyglm": sg4, **extra_f}
        pp_vals.append(qg4["p_taylor"])
    for oid, qv in zip(outcome_order, benjamini_hochberg(pp_vals)):
        pooled_primary[oid]["qgcomp"]["q_bh_primary5"] = qv

    pooled_by_class: dict[str, dict[str, Any]] = {}
    for fam in ("PFAS", "Phenols", "Phthalates", "Pesticides"):
        idx_f = [j for j, a in enumerate(selected_core) if family_map[a] == fam]
        names_f = [selected_core[j] for j in idx_f]
        pooled_by_class[fam] = {}
        for ospec in cfg["primary_outcomes"]:
            oid = ospec["id"]
            do = dom4_fast if ospec["fasting"] else dom4
            ff = fit_qgcomp(pooled[oid].to_numpy(dtype=float), qmat4[:, idx_f], cov4, wt4, st4, ps4, do, names_f, n_boot=0)
            pooled_by_class[fam][oid] = {
                "psi": ff["psi"], "se_taylor": ff["se_taylor"], "ci95_taylor": ff["ci95_taylor"], "p_taylor": ff["p_taylor"], "n_domain": ff["n_domain"],
            }

    # Ancillary Cohorts 1B, 1C, 1D
    print("[EXP-1 Ancillary] Running Cohort 1B (2013-2018), 1C (2011-2012 thyroid), 1D (2021-2023 PFAS)...", flush=True)
    frozen_edc = [a for a in selected_core if family_map[a] in {"PFAS", "Phenols", "Phthalates"}]
    urine_edc = [a for a in urine_core if a in frozen_edc]
    c1b = _run_cohort_1b_2013_2018(cfg, df_i, df_j, frozen_edc, urine_edc)
    c1c = _run_cohort_1c_thyroid_2011_2012(cfg)
    c1d = _run_cohort_1d_pfas_2021_2023(cfg)

    def _build_fdr_family(entries: list[tuple[str, str, str, dict[str, Any]]]) -> dict[str, Any]:
        qs = benjamini_hochberg([float(e[3]["p_taylor"]) for e in entries])
        rows = [
            {
                "id": eid,
                "cohort": coh,
                "outcome": out_nm,
                "psi": float(fit_d["psi"]),
                "se_taylor": float(fit_d["se_taylor"]),
                "p_taylor": float(fit_d["p_taylor"]),
                "q_bh": float(qv),
                "fdr_lt_005": bool(qv < 0.05),
                "n_domain": int(fit_d["n_domain"]),
            }
            for (eid, coh, out_nm, fit_d), qv in zip(entries, qs)
        ]
        return {
            "m": len(rows),
            "n_fdr_lt_005": int(sum(1 for r in rows if r["fdr_lt_005"])),
            "tests": rows,
        }

    fdr_base_17: list[tuple[str, str, str, dict[str, Any]]] = (
        [(f"1A_val_primary:{oid}", "1A_validation_J", oid, val_primary[oid]["qgcomp_refit"]) for oid in outcome_order]
        + [(f"1A_val_secondary:{sid}", "1A_validation_J", sid, sec_j[sid]) for sid in ("tc_hdl_ratio", "log_ast", "log_tg")]
        + [(f"1C_thyroid:{tid}", "1C_2011_2012_G", tid, c1c["outcomes"][tid]["qgcomp"]) for tid in ("log_tsh", "ft4", "ft3", "ft3_ft4_ratio", "tt4")]
        + [(f"1D_pfas:{oid}", "1D_2021_2023_L", oid, c1d["outcomes"][oid]["qgcomp"]) for oid in ("log_hscrp", "log_alt", "log_ggt", "non_hdl")]
    )
    fdr_18 = fdr_base_17 + [("1D_pfas:log_homair", "1D_2021_2023_L", "log_homair", c1d["outcomes"]["log_homair"]["qgcomp"])]
    fdr_20 = fdr_18 + [
        ("1D_pfas:tc", "1D_2021_2023_L", "tc", c1d["outcomes"]["tc"]["qgcomp"]),
        ("1D_pfas:hdl", "1D_2021_2023_L", "hdl", c1d["outcomes"]["hdl"]["qgcomp"]),
    ]

    anc_payload = sanitize_finite(
        {
            "schema_version": "1.0.0",
            "stage": "EXP-1 Pooled Secondary (2015-2018) and Ancillary Cohorts (1B, 1C, 1D)",
            "seed": SEED,
            "generated_utc": utc_now_iso(),
            "pooled_2015_2018_1A": {
                "weight_rule": "WTSB4YR = WTSB2YR / 2 (cycle-indicator adjusted)",
                "n_5panel_adults_pre_excl": int(np.sum((pooled["in_5panel"] == 1.0) & (pooled["age"] >= 20.0))),
                "n_complete_adults": int(np.sum(dom4)),
                "n_fasting_complete_adults": int(np.sum(dom4_fast)),
                "medication_prevalence": _summarize_medications(pooled, wt4, dom4),
                "demographics": _describe_demographics(pooled, wt4, st4, ps4, dom4, domain_fast=dom4_fast, weights_fast=w_fast4),
                "primary_outcomes": pooled_primary,
                "by_class_qgcomp": pooled_by_class,
                "negative_control_height_cm": {
                    k: fit_qgcomp(pooled["height_cm"].to_numpy(dtype=float), qmat4, cov4, wt4, st4, ps4, dom4, selected_core, n_boot=0)[k]
                    for k in ("psi", "se_taylor", "ci95_taylor", "p_taylor", "n_domain", "df")
                },
            },
            "cohort_1B_2013_2018_edc": c1b,
            "cohort_1C_2011_2012_thyroid": c1c,
            "cohort_1D_2021_2023_pfas": c1d,
            "global_multiplicity_bh_fdr": {
                "family_m17": _build_fdr_family(fdr_base_17),
                "family_m18_incl_1d_homair": _build_fdr_family(fdr_18),
                "family_m20_incl_1d_homair_tc_hdl": _build_fdr_family(fdr_20),
            },
        }
    )
    out_anc = REPO_ROOT / "results" / "exp1_pooled_and_ancillary.json"
    write_json_strict(out_anc, anc_payload)
    print(f"[EXP-1 Pooled & Ancillary] Saved -> {out_anc.name}", flush=True)

    for oid in outcome_order:
        v = val_primary[oid]
        qr = v["qgcomp_refit"]
        fr = v["frozen_qgcomp_index"]
        print(
            f"  VAL [J] {oid:11s} | disc_psi={v['discovery_psi']:+.4f} -> val_psi={qr['psi']:+.4f} (p={qr['p_taylor']:.4g}, q={qr['q_bh_primary5']:.4g}) "
            f"| frozen_idx b={fr['beta_per_unit']:+.4f} (p={fr['p']:.4g}, dR2={fr['delta_r2']:.4f}) | rep={v['replicated_qgcomp_p05']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
