#!/usr/bin/env python3
"""Step UTC-3B: Clean-room EXP-3 PBPK/TK reverse dosimetry, BER, CA vs IA, Sobol/PRCC, and 4 ablations.

Executes AFTER EXP-1 one-shot validation (enforcing ``exp3_eval_utc > validation_oneshot_eval_utc``).
Computes for every real adult participant in NHANES 2015-2016 [I] and 2017-2018 [J]
(plus pooled 2015-2018 with WTSB4YR = WTSB2YR / 2):
  1. Steady-state reverse dosimetry EDI (mg/kg/day) from urinary & serum biomarkers
     using individualized 24-h creatinine excretion (CE_24h) and published F_ue / PFAS CL.
  2. US EPA ``httk`` v3.0.0 3-compartment steady-state plasma concentrations (total &
     unbound ``C_plasma,free`` in uM) + 6-compartment ODE PBTK (with adipose depot,
     OAT4/URAT1 renal & ASBT ileal PFAS reabsorption, Radau mass-balance < 1e-10).
  3. Regulatory risk: HQ_i, HI_reg, target-organ modified HI (mHI), survey-weighted
     hidden mixture exceedance prevalence (max HQ_i < 1 & HI_reg >= 1), and MCR.
  4. Bioactivity-based risk: Bioactivity-to-Exposure Ratio (BER = AC50_free / C_free),
     Concentration Addition (HI_internal,CA), Hill/Schild competitive occupancy (theta),
     and Independent Action (E_IA), both nominal and Armitage (2014) free-media adjusted.
  5. Global sensitivity analysis: Sobol indices (SALib, N = 2,048) + LHS-PRCC (2,000).
  6. Four mandatory structural ablations:
       A1: ARNT nuclear pool competition ON vs OFF
       A2: Plasma protein binding f_up measured vs f_up = 1.0 (total nominal serum)
       A3: ToxCast cytotoxicity burst filter (Z >= 3 selective) vs raw active hits
       A4: Regulatory HBGVs current (2023-2025 EPA/EFSA) vs legacy (IRIS/ATSDR)
  7. Comparative explanatory value in NHANES 2017-2018 [J] (weighted AIC, delta-R2,
     and ROC-AUC for hs-CRP > 3 mg/L and HOMA-IR >= 2.5).
"""

from __future__ import annotations

import sys
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from SALib.analyze import sobol as salib_sobol
from SALib.sample import sobol as salib_sample
from scipy import stats
from scipy.stats import qmc
from sklearn.metrics import roc_auc_score

sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]

from exposome_mixtures import SEED  # noqa: E402
from exposome_mixtures.io_provenance import (  # noqa: E402
    parse_utc_iso,
    read_json_strict,
    utc_now_iso,
    write_json_strict,
)
from exposome_mixtures.nhanes.ingest import (  # noqa: E402
    apply_deming_bridging,
    compute_analytes,
    derive_covariates_and_outcomes,
    load_cycles_config,
    merge_cycle_xpts,
)
from exposome_mixtures.nhanes.mixtures import build_covariate_matrix  # noqa: E402
from exposome_mixtures.nhanes.survey_stats import (  # noqa: E402
    sanitize_finite,
    survey_mean_and_se,
    survey_wls,
    weighted_quantile,
)
from exposome_mixtures.pbpk.models import (  # noqa: E402
    FUP_LOQ_FLOOR,
    PBTKParams,
    armitage_free_fraction_invitro,
    calibrate_pfas_reabsorption,
    compute_ca_ia_receptor_metrics,
    estimate_ce_24h_g_day,
    httk_3compartmentss_css,
    reverse_dosimetry_dehp_molar_edi_mg_kg_d,
    reverse_dosimetry_pfas_serum_edi_mg_kg_d,
    reverse_dosimetry_urine_edi_mg_kg_d,
    simulate_pbtk_ode,
)

# Map primary EXP-3 benchmark chemical IDs (excluding composite PFAS_SUM4 & duplicate pyrethroid)
SINGLE_CHEM_BENCH_IDS = [
    "PFOA",
    "PFOS",
    "PFHxS",
    "PFDA",
    "PFNA",
    "BPA",
    "BPS",
    "BP3",
    "TCS",
    "MPB",
    "PPB",
    "DEHP",
    "DBP",
    "DiBP",
    "BBzP",
    "DEP",
    "DiNP",
    "Chlorpyrifos",
    "D24",
    "Pyrethroids_Delta",  # conservative 3-PBA parent; Permethrin tracked separately as sensitivity
]

RECEPTOR_AXES = ("AHR", "ESR1", "ESR2", "AR", "PPARG", "PPARA", "THR", "PXR_CAR", "NRF2")

GENE_TO_AXIS = {
    "AHR": "AHR",
    "ESR1": "ESR1",
    "ESR2": "ESR2",
    "AR": "AR",
    "PPARG": "PPARG",
    "PPARA": "PPARA",
    "THRA": "THR",
    "THRB": "THR",
    "THR": "THR",
    "TR": "THR",
    "NR1I2": "PXR_CAR",
    "NR1I3": "PXR_CAR",
    "PXR": "PXR_CAR",
    "CAR": "PXR_CAR",
    "PXR_CAR": "PXR_CAR",
    "NFE2L2": "NRF2",
    "NRF2": "NRF2",
    "ARE": "NRF2",
}


def _weighted_summary(vals: np.ndarray, weights: np.ndarray, mask: np.ndarray) -> dict[str, float]:
    ok = mask & (weights > 0) & np.isfinite(vals)
    if not np.any(ok):
        return {"n": 0, "p05": 0.0, "p25": 0.0, "p50": 0.0, "p75": 0.0, "p95": 0.0, "mean": 0.0}
    v, w = vals[ok], weights[ok]
    qs = weighted_quantile(v, w, [0.05, 0.25, 0.50, 0.75, 0.95])
    return {
        "n": int(np.sum(ok)),
        "mean": float(np.sum(w * v) / np.sum(w)),
        "p05": float(qs[0]),
        "p25": float(qs[1]),
        "p50": float(qs[2]),
        "p75": float(qs[3]),
        "p95": float(qs[4]),
    }


def _load_toxcast_table(path: Path) -> pd.DataFrame:
    """Load data/curated/toxcast_v43_selective_ac50.csv with resilient column mapping."""
    df = pd.read_csv(path)
    cols_low = {c.lower(): c for c in df.columns}

    def _pick(*candidates: str) -> str | None:
        for cand in candidates:
            if cand.lower() in cols_low:
                return cols_low[cand.lower()]
        return None

    dtx_c = _pick("dtxsid", "dsstox_substance_id")
    axis_c = _pick("receptor_axis", "axis", "target_axis", "gene_symbol", "intended_target_gene_symbol", "target_gene", "gene")
    ac50_c = _pick("ac50_uM", "ac50_um", "modl_ga_uM", "ac50", "best_ac50_uM", "min_ac50_uM")
    log_ac50_c = _pick("log10_ac50_uM", "log_ac50_uM", "modl_ga")
    sel_c = _pick("is_selective_z3", "selective_z3", "pass_burst_filter")
    raw_c = _pick("is_active_raw", "active_raw", "hitcall_active", "is_active")
    z_c = _pick("z_score", "cytotox_z_score", "zscore")
    eff_c = _pick("ice_v42_top_of_curve", "efficacy_norm", "normalized_efficacy", "top_over_cutoff", "modl_tp", "top")

    if dtx_c is None:
        raise KeyError(f"Could not locate DTXSID column in {path.name}; cols={list(df.columns)}")

    out = pd.DataFrame()
    out["dtxsid"] = df[dtx_c].astype(str).str.strip()

    if axis_c is not None:
        raw_ax = df[axis_c].astype(str).str.strip().str.upper()
        # Handle multi-gene symbols separated by | or ;
        mapped = []
        for s in raw_ax:
            hit_ax = None
            for tok in s.replace(";", "|").replace(",", "|").replace("/", "|").split("|"):
                t = tok.strip()
                if t in GENE_TO_AXIS:
                    hit_ax = GENE_TO_AXIS[t]
                    break
            if hit_ax is None:
                for k, v in GENE_TO_AXIS.items():
                    if k in s:
                        hit_ax = v
                        break
            mapped.append(hit_ax or "OTHER")
        out["axis"] = mapped
    else:
        out["axis"] = "OTHER"

    if ac50_c is not None:
        out["ac50_uM"] = pd.to_numeric(df[ac50_c], errors="coerce")
    elif log_ac50_c is not None:
        out["ac50_uM"] = 10.0 ** pd.to_numeric(df[log_ac50_c], errors="coerce")
    else:
        raise KeyError(f"Could not locate AC50 column in {path.name}; cols={list(df.columns)}")

    if sel_c is not None:
        out["is_selective_z3"] = df[sel_c].astype(str).str.lower().isin({"true", "1", "1.0", "yes"})
    elif z_c is not None:
        out["is_selective_z3"] = pd.to_numeric(df[z_c], errors="coerce") >= 3.0
    else:
        out["is_selective_z3"] = False

    if raw_c is not None:
        out["is_active_raw"] = df[raw_c].astype(str).str.lower().isin({"true", "1", "1.0", "yes"})
    else:
        out["is_active_raw"] = out["ac50_uM"].notna() & (out["ac50_uM"] > 0)

    if eff_c is not None:
        ev = pd.to_numeric(df[eff_c], errors="coerce").abs()
        # Normalize percentage-like responses (e.g. 0-100) to (0, 1]
        out["efficacy"] = np.where(ev > 2.0, np.clip(ev / 100.0, 0.1, 1.0), np.clip(ev, 0.1, 1.0))
        out["efficacy"] = out["efficacy"].fillna(1.0)
    else:
        out["efficacy"] = 1.0

    # Filter to valid positive AC50
    out = out[np.isfinite(out["ac50_uM"]) & (out["ac50_uM"] > 0) & (out["axis"].isin(RECEPTOR_AXES))].copy()
    return out


def _aggregate_potency(
    tc_df: pd.DataFrame,
    *,
    selective_only: bool,
) -> dict[tuple[str, str], tuple[float, float]]:
    """Return conservative (minimum/p10 median) AC50_uM and efficacy per (dtxsid, axis)."""
    sub = tc_df[tc_df["is_selective_z3"]] if selective_only else tc_df[tc_df["is_active_raw"]]
    pot: dict[tuple[str, str], tuple[float, float]] = {}
    if sub.empty:
        return pot
    for (dtx, ax), grp in sub.groupby(["dtxsid", "axis"]):
        vals = np.sort(grp["ac50_uM"].to_numpy(dtype=float))
        # Geometric median/lower potency across concordant assays (25th percentile if >=3)
        ac50_rep = float(np.percentile(vals, 25)) if len(vals) >= 3 else float(np.min(vals))
        eff_rep = float(np.median(grp["efficacy"].to_numpy(dtype=float)))
        pot[(str(dtx), str(ax))] = (max(ac50_rep, 1e-6), float(np.clip(eff_rep, 0.1, 1.0)))
    return pot


def _compute_partial_rank_corr(x_mat: np.ndarray, y_vec: np.ndarray, param_names: list[str]) -> dict[str, dict[str, float]]:
    """Partial Rank Correlation Coefficients (PRCC; Marino et al. 2008 JTB)."""
    n, k = x_mat.shape
    rx = np.column_stack([stats.rankdata(x_mat[:, j]) for j in range(k)])
    ry = stats.rankdata(y_vec)
    out: dict[str, dict[str, float]] = {}
    for j in range(k):
        others = [i for i in range(k) if i != j]
        z = np.column_stack([np.ones(n), rx[:, others]])
        pinv_z = np.linalg.pinv(z.T @ z) @ z.T
        res_x = rx[:, j] - z @ (pinv_z @ rx[:, j])
        res_y = ry - z @ (pinv_z @ ry)
        if np.std(res_x) < 1e-12 or np.std(res_y) < 1e-12:
            r_val, p_val = 0.0, 1.0
        else:
            r_val = float(np.corrcoef(res_x, res_y)[0, 1])
            df_t = max(n - k - 1, 1)
            t_s = r_val * np.sqrt(df_t / max(1.0 - r_val * r_val, 1e-12))
            p_val = float(2.0 * stats.t.sf(abs(t_s), df=df_t))
        out[param_names[j]] = {"prcc": r_val, "p": p_val}
    return out


def _run_global_sensitivity(
    median_obs: dict[str, float],
    httk_map: dict[str, dict[str, Any]],
    bench_map: dict[str, dict[str, Any]],
    pfoa_ac50_um: float,
    bpa_ac50_um: float,
    mehp_ac50_um: float,
    cpf_ac50_um: float,
    *,
    sobol_n: int = 2048,
    prcc_n: int = 2000,
    seed: int = SEED,
) -> dict[str, Any]:
    """Run Sobol (SALib, N=2048) and LHS-PRCC (2000) on log10(HI_reg) and log10(HI_internal,CA)."""
    param_names = [
        "f_up_pfoa",
        "t_half_pfoa_yr",
        "vd_pfoa_mL_kg",
        "f_up_bpa",
        "clint_bpa",
        "fue_bpa",
        "fue_dehp",
        "ce_24h_g_day",
        "ac50_mult",
        "armitage_f_free_mult",
        "endo_ratio",
    ]
    # Realistic physiological / experimental uncertainty bounds (all positive)
    pfoa_fup = max(float(httk_map.get("PFOA", {}).get("Human.Funbound.plasma") or 0.00224), 1e-4)
    bpa_fup = max(float(httk_map.get("BPA", {}).get("Human.Funbound.plasma") or 0.0385), 1e-3)
    bpa_clint = max(float(httk_map.get("BPA", {}).get("Human.Clint") or 19.9), 1.0)
    bounds = [
        [pfoa_fup * 0.3, min(pfoa_fup * 3.0, 0.05)],
        [1.7, 3.8],
        [120.0, 240.0],
        [bpa_fup * 0.4, min(bpa_fup * 2.5, 0.25)],
        [bpa_clint * 0.35, bpa_clint * 2.5],
        [0.75, 1.00],
        [0.35, 0.78],
        [0.85, 1.95],
        [0.25, 4.0],
        [0.20, 1.0],
        [0.0, 2.0],
    ]
    c_pfoa = max(median_obs.get("sum_PFOA", 1.5), 0.05)
    c_bpa = max(median_obs.get("BPA", 1.0), 0.05)
    c_dehp_nmol = max(median_obs.get("sum_DEHP", 80.0), 1.0)
    c_tcpy = max(median_obs.get("TCPy", 0.9), 0.05)
    ucr = max(median_obs.get("ucr_mg_dl", 100.0), 20.0)
    bw = max(median_obs.get("weight_kg", 78.0), 40.0)

    rfd_pfoa = float(bench_map["PFOA"]["hbgv_current_mg_kg_d"])
    rfd_bpa = float(bench_map["BPA"]["hbgv_current_mg_kg_d"])
    rfd_dehp = float(bench_map["DEHP"]["hbgv_current_mg_kg_d"])
    rfd_cpf = float(bench_map["Chlorpyrifos"]["hbgv_current_mg_kg_d"])
    mehp_fup = max(float(httk_map.get("MEHP", {}).get("Human.Funbound.plasma") or 0.352), 0.01)
    cpf_fup = max(float(httk_map.get("Chlorpyrifos", {}).get("Human.Funbound.plasma") or 0.0079), 1e-4)
    cpf_clint = max(float(httk_map.get("Chlorpyrifos", {}).get("Human.Clint") or 2.6), 0.1)

    def _eval_batch(mat: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        fp, th, vd, fb, cb, fue_b, fue_d, ce, ac_m, arm_m, endo = mat.T
        edi_pfoa = c_pfoa * (vd * np.log(2.0) / (th * 365.25)) * 1e-6 / 0.95
        edi_bpa = ((c_bpa / (ucr * 0.01)) * ce / (fue_b * bw)) * 1e-3
        edi_dehp = ((c_dehp_nmol / (ucr * 0.01)) * ce * 390.56 * 1e-6 / fue_d) / bw
        edi_cpf = ((c_tcpy / (ucr * 0.01)) * ce / (0.70 * bw)) * (350.59 / 198.43) * 1e-3

        hi_reg = edi_pfoa / rfd_pfoa + edi_bpa / rfd_bpa + edi_dehp / rfd_dehp + edi_cpf / rfd_cpf

        # Unbound internal plasma concentrations (uM)
        cf_pfoa = (fp * c_pfoa / 414.07)  # ng/mL / (g/mol) = uM! Wait: (ng/mL)=(ug/L) -> ug/L / (g/mol) = nmol/L = 1e-3 uM!
        cf_pfoa *= 1e-3
        # Vectorized httk 3compartmentss for BPA
        scale = bw / 70.0
        ql = 54.0 * (scale ** 0.75)
        gfr = 7.2 * (scale ** 0.75)
        liv_g = 0.0245 * bw * 1000.0
        clint_b = cb * 1e-6 * 60.0 * 110.0 * liv_g
        clh_b = (ql * fb * clint_b) / (ql + fb * clint_b)
        fh_b = ql / (ql + fb * clint_b)
        css_b_mg_l = ((edi_bpa * bw / 24.0) * fh_b) / np.maximum(clh_b + gfr * fb, 1e-12)
        cf_bpa = fb * (css_b_mg_l / 228.29) * 1000.0

        # Active metabolite MEHP proxy (~30% molar conversion from DEHP)
        cl_mehp = gfr * mehp_fup + 5.0
        css_m_mg_l = ((edi_dehp * 0.30 * (278.34 / 390.56) * bw / 24.0)) / cl_mehp
        cf_mehp = mehp_fup * (css_m_mg_l / 278.34) * 1000.0

        # Chlorpyrifos
        clint_c = cpf_clint * 1e-6 * 60.0 * 110.0 * liv_g
        clh_c = (ql * cpf_fup * clint_c) / (ql + cpf_fup * clint_c)
        fh_c = ql / (ql + cpf_fup * clint_c)
        css_c_mg_l = ((edi_cpf * bw / 24.0) * fh_c) / np.maximum(clh_c + gfr * cpf_fup, 1e-12)
        cf_cpf = cpf_fup * (css_c_mg_l / 350.59) * 1000.0

        hi_int = (
            cf_pfoa / (pfoa_ac50_um * ac_m * arm_m)
            + cf_bpa / (bpa_ac50_um * ac_m * arm_m)
            + cf_mehp / (mehp_ac50_um * ac_m * arm_m)
            + cf_cpf / (cpf_ac50_um * ac_m * arm_m)
        )
        theta = hi_int / (1.0 + endo + hi_int)
        return np.log10(np.maximum(hi_reg, 1e-15)), np.log10(np.maximum(hi_int, 1e-15)), np.log10(np.maximum(theta, 1e-15))

    problem = {"num_vars": len(param_names), "names": param_names, "bounds": bounds}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        x_sob = salib_sample.sample(problem, sobol_n, calc_second_order=False, seed=seed)
    y_reg, y_int, y_theta = _eval_batch(x_sob)
    sobol_out: dict[str, Any] = {}
    for label, yv in (("log10_HI_reg", y_reg), ("log10_HI_internal_CA", y_int), ("log10_theta_occ", y_theta)):
        si = salib_sobol.analyze(problem, yv, calc_second_order=False, print_to_console=False, seed=seed)
        sobol_out[label] = {
            nm: {
                "S1": float(si["S1"][i]),
                "S1_conf": float(si["S1_conf"][i]),
                "ST": float(si["ST"][i]),
                "ST_conf": float(si["ST_conf"][i]),
            }
            for i, nm in enumerate(param_names)
        }

    # LHS-PRCC (2,000 draws)
    sampler = qmc.LatinHypercube(d=len(param_names), seed=seed)
    u_lhs = sampler.random(n=prcc_n)
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    x_lhs = qmc.scale(u_lhs, lo, hi)
    yr_l, yi_l, yt_l = _eval_batch(x_lhs)
    prcc_out = {
        "log10_HI_reg": _compute_partial_rank_corr(x_lhs, yr_l, param_names),
        "log10_HI_internal_CA": _compute_partial_rank_corr(x_lhs, yi_l, param_names),
        "log10_theta_occ": _compute_partial_rank_corr(x_lhs, yt_l, param_names),
    }

    return {
        "sobol_base_N": int(sobol_n),
        "sobol_total_evaluations": int(len(x_sob)),
        "lhs_prcc_N": int(prcc_n),
        "parameter_bounds": {nm: bounds[i] for i, nm in enumerate(param_names)},
        "sobol": sobol_out,
        "lhs_prcc": prcc_out,
    }


def _evaluate_cohort_exp3(
    df: pd.DataFrame,
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    domain: np.ndarray,
    bench_map: dict[str, dict[str, Any]],
    httk_map: dict[str, dict[str, Any]],
    pot_selective: dict[tuple[str, str], tuple[float, float]],
    pot_raw: dict[tuple[str, str], tuple[float, float]],
) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    """Compute per-individual EDI, HQ, HI_reg, mHI, MCR, C_free, BER, CA, IA, and 4 ablations."""
    n = len(df)
    age = df["age"].to_numpy(dtype=float)
    sex = df["sex_female"].to_numpy(dtype=float)
    bw = np.where(np.isfinite(df["weight_kg"].to_numpy(dtype=float)) & (df["weight_kg"].to_numpy(dtype=float) > 25), df["weight_kg"].to_numpy(dtype=float), 78.0)
    ht = df["height_cm"].to_numpy(dtype=float)
    ucr = df["ucr_mg_dl"].to_numpy(dtype=float)
    egfr = df["egfr"].to_numpy(dtype=float)
    ce24 = estimate_ce_24h_g_day(age, sex, bw, ht)

    edi_by_chem: dict[str, np.ndarray] = {}
    hq_cur: dict[str, np.ndarray] = {}
    hq_leg: dict[str, np.ndarray] = {}
    c_tot_um: dict[str, np.ndarray] = {}
    c_free_um: dict[str, np.ndarray] = {}
    fup_used: dict[str, float] = {}
    logp_used: dict[str, float] = {}
    dtx_by_chem: dict[str, str] = {}

    for cid in SINGLE_CHEM_BENCH_IDS:
        bm = bench_map[cid]
        col = bm["nhanes_biomarker"]
        dtx = str(bm["dtxsid"]).strip()
        dtx_by_chem[cid] = dtx
        hk_key = "Permethrin" if cid == "Pyrethroids_Perm" else ("Deltamethrin" if cid == "Pyrethroids_Delta" else cid)
        hk = httk_map.get(hk_key, {})
        mw_p = float(bm["mw_parent"])
        mw_m = float(bm["mw_biomarker"])
        lp = float(hk["logP"]) if pd.notna(hk.get("logP")) else 3.0
        logp_used[cid] = lp

        if col not in df.columns:
            continue
        raw = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)

        if bm["matrix"] == "serum":
            # Prefer httk v3.0.0 sex-specific human pfas.clearance half-life when available
            hl_m = hk.get("pfas_hl_male_hr")
            hl_f = hk.get("pfas_hl_female_hr")
            vd_l = hk.get("pfas_vd_L_kg")
            vd_ml_kg = float(vd_l) * 1000.0 if pd.notna(vd_l) else float(bm["pfas_vd_mL_kg"])
            if pd.notna(hl_m) and pd.notna(hl_f):
                t_half_yr_arr = np.where(sex == 1.0, float(hl_f), float(hl_m)) / (365.25 * 24.0)
                t_half_eff = float(np.median(t_half_yr_arr[domain])) if np.any(domain) else float(bm["pfas_t_half_yr"])
                edi = np.where(
                    np.isfinite(raw) & (raw > 0),
                    raw * (vd_ml_kg * np.log(2.0) / (t_half_yr_arr * 365.25)) * 1e-6 / 0.95,
                    np.nan,
                )
            else:
                t_half_eff = float(bm["pfas_t_half_yr"])
                edi = reverse_dosimetry_pfas_serum_edi_mg_kg_d(raw, t_half_eff, vd_ml_kg)
            fup = float(hk["Human.Funbound.plasma"]) if pd.notna(hk.get("Human.Funbound.plasma")) and float(hk["Human.Funbound.plasma"]) > 0 else 0.002
            # Serum ng/mL == ug/L; dividing by MW (g/mol) gives nmol/L -> * 1e-3 = uM
            ct = np.where(np.isfinite(raw) & (raw > 0), (raw / mw_p) * 1e-3, np.nan)
            cf = ct * fup
        else:
            fue = float(bm["fue_mean"])
            if col == "sum_DEHP":
                edi = reverse_dosimetry_dehp_molar_edi_mg_kg_d(raw, ucr, ce24, bw, fue_sum4=fue, mw_dehp=mw_p)
            else:
                edi = reverse_dosimetry_urine_edi_mg_kg_d(raw, ucr, ce24, bw, mw_p, mw_m, fue)
            fup_raw = hk.get("Human.Funbound.plasma")
            clint_raw = hk.get("Human.Clint")
            fup_val = float(fup_raw) if pd.notna(fup_raw) else FUP_LOQ_FLOOR
            clint_val = float(clint_raw) if pd.notna(clint_raw) else 10.0
            tk = httk_3compartmentss_css(edi, mw_p, fup_val, clint_val, bw_kg=bw, egfr_ml_min=egfr, apply_fup_floor=True)
            ct = tk["css_total_uM"]
            cf = tk["css_free_uM"]
            fup = float(tk["f_up_eff"][0])

        edi_by_chem[cid] = edi
        hq_cur[cid] = edi / float(bm["hbgv_current_mg_kg_d"])
        hq_leg[cid] = edi / float(bm["hbgv_legacy_mg_kg_d"])
        c_tot_um[cid] = ct
        c_free_um[cid] = cf
        fup_used[cid] = fup

    # Add optional active metabolite MEHP internal plasma proxy (for ToxCast MEHP bioactivity)
    if "DEHP" in edi_by_chem and "MEHP" in httk_map:
        hk_m = httk_map["MEHP"]
        edi_mehp = edi_by_chem["DEHP"] * 0.30 * (278.34 / 390.56)
        tk_m = httk_3compartmentss_css(
            edi_mehp, 278.34, float(hk_m["Human.Funbound.plasma"] or 0.352), float(hk_m["Human.Clint"] or 0.0),
            bw_kg=bw, egfr_ml_min=egfr,
        )
        c_tot_um["MEHP"] = tk_m["css_total_uM"]
        c_free_um["MEHP"] = tk_m["css_free_uM"]
        fup_used["MEHP"] = float(tk_m["f_up_eff"][0])
        logp_used["MEHP"] = float(hk_m["logP"] or 4.25)
        dtx_by_chem["MEHP"] = "DTXSID2025680"

    # Optional permethrin comparator for 3-PBA + glyphosate extension
    perm_hq_summary = None
    if "PBA3" in df.columns:
        bm_p = bench_map["Pyrethroids_Perm"]
        edi_p = reverse_dosimetry_urine_edi_mg_kg_d(df["PBA3"].to_numpy(dtype=float), ucr, ce24, bw, float(bm_p["mw_parent"]), float(bm_p["mw_biomarker"]), float(bm_p["fue_mean"]))
        perm_hq_summary = _weighted_summary(edi_p / float(bm_p["hbgv_current_mg_kg_d"]), weights, domain)

    glyp_hq_summary = None
    if "Glyphosate" in df.columns:
        bm_g = bench_map["Glyphosate"]
        edi_g = reverse_dosimetry_urine_edi_mg_kg_d(df["Glyphosate"].to_numpy(dtype=float), ucr, ce24, bw, float(bm_g["mw_parent"]), float(bm_g["mw_biomarker"]), float(bm_g["fue_mean"]))
        glyp_hq_summary = {
            "edi_mg_kg_d": _weighted_summary(edi_g, weights, domain),
            "hq_efsa_0_5": _weighted_summary(edi_g / float(bm_g["hbgv_current_mg_kg_d"]), weights, domain),
            "hq_epa_2_0": _weighted_summary(edi_g / float(bm_g["hbgv_legacy_mg_kg_d"]), weights, domain),
        }

    # EFSA 2020 Sum-4 PFAS group TWI (4.4 ng/kg/week = 6.286e-7 mg/kg/day)
    pfas4_edi = sum(np.nan_to_num(edi_by_chem[c], nan=0.0) for c in ("PFOA", "PFOS", "PFNA", "PFHxS") if c in edi_by_chem)
    pfas4_ok = domain.copy()
    for c in ("PFOA", "PFOS", "PFNA", "PFHxS"):
        if c in edi_by_chem:
            pfas4_ok &= np.isfinite(edi_by_chem[c])
    hq_pfas4_efsa = np.where(pfas4_ok, pfas4_edi / float(bench_map["PFAS_SUM4"]["hbgv_current_mg_kg_d"]), np.nan)

    # EFSA 2019 Phthalates group TDI (50 ug/kg/d DEHP eq; RPF: DEHP=1, DBP=5, BBzP=0.1, DiNP=0.3)
    phth_eq = (
        1.0 * np.nan_to_num(edi_by_chem.get("DEHP", 0.0), nan=0.0)
        + 5.0 * np.nan_to_num(edi_by_chem.get("DBP", 0.0), nan=0.0)
        + 0.1 * np.nan_to_num(edi_by_chem.get("BBzP", 0.0), nan=0.0)
        + 0.3 * np.nan_to_num(edi_by_chem.get("DiNP", 0.0), nan=0.0)
    )
    hq_phth_efsa = phth_eq / 0.05

    def _summarize_hi(hq_dict: dict[str, np.ndarray], chem_subset: list[str] | None = None) -> tuple[dict[str, Any], np.ndarray, np.ndarray, np.ndarray]:
        keys = [k for k in (chem_subset or list(hq_dict.keys())) if k in hq_dict]
        mat = np.column_stack([hq_dict[k] for k in keys])
        valid = domain & np.all(np.isfinite(mat), axis=1)
        hi = np.where(valid, np.sum(mat, axis=1), np.nan)
        max_hq = np.where(valid, np.max(mat, axis=1), np.nan)
        mcr = np.where(valid & (max_hq > 0), hi / max_hq, np.nan)
        exceed_hi = (hi >= 1.0).astype(float)
        exceed_single = (max_hq >= 1.0).astype(float)
        hidden_mix = ((max_hq < 1.0) & (hi >= 1.0)).astype(float)
        pct_hi = survey_mean_and_se(exceed_hi, weights, strata, psu, domain=valid)
        pct_single = survey_mean_and_se(exceed_single, weights, strata, psu, domain=valid)
        pct_hidden = survey_mean_and_se(hidden_mix, weights, strata, psu, domain=valid)
        # Share of HI driven by each chemical (median share across valid domain)
        shares = np.where(hi[:, None] > 0, mat / np.maximum(hi[:, None], 1e-30), 0.0)
        w_v = weights[valid]
        top_drivers = {
            k: float(np.sum(w_v * shares[valid, j]) / np.sum(w_v))
            for j, k in enumerate(keys)
        }
        top_drivers = dict(sorted(top_drivers.items(), key=lambda kv: kv[1], reverse=True)[:8])
        return (
            {
                "n_valid": int(np.sum(valid)),
                "n_chemicals": len(keys),
                "chemicals": keys,
                "hi_dist": _weighted_summary(hi, weights, valid),
                "max_hq_dist": _weighted_summary(max_hq, weights, valid),
                "mcr_dist": _weighted_summary(mcr, weights, valid),
                "pct_hi_ge_1": round(100.0 * pct_hi["mean"], 4),
                "pct_hi_ge_1_se": round(100.0 * pct_hi["se"], 4),
                "pct_any_single_hq_ge_1": round(100.0 * pct_single["mean"], 4),
                "pct_hidden_mixture_exceedance": round(100.0 * pct_hidden["mean"], 4),
                "pct_hidden_mixture_exceedance_se": round(100.0 * pct_hidden["se"], 4),
                "mean_weighted_hi_share_top8": top_drivers,
            },
            hi,
            max_hq,
            mcr,
        )

    hi_cur_all, hi_cur_vec, _, _ = _summarize_hi(hq_cur)
    hi_leg_all, hi_leg_vec, _, _ = _summarize_hi(hq_leg)
    # Non-PFAS / non-BPA subset (classic threshold mixture test for hidden exceedances!)
    no_pfas_bpa = [k for k in hq_cur if k not in {"PFOA", "PFOS", "PFHxS", "PFDA", "PFNA", "BPA"}]
    hi_cur_nopfas_bpa, _, _, _ = _summarize_hi(hq_cur, no_pfas_bpa)
    hi_leg_pfas_only, _, _, _ = _summarize_hi(hq_leg, ["PFOA", "PFOS", "PFHxS", "PFDA", "PFNA"])

    # Target-organ modified Hazard Indices (mHI)
    organ_groups = {
        "immune": [k for k in hq_cur if "immune" in str(bench_map[k]["target_organ"])],
        "hepatic": [k for k in hq_cur if "hepatic" in str(bench_map[k]["target_organ"])],
        "metabolic": [k for k in hq_cur if "metabolic" in str(bench_map[k]["target_organ"])],
        "endocrine_thyroid": [k for k in hq_cur if any(t in str(bench_map[k]["target_organ"]) for t in ("endocrine", "thyroid"))],
        "neurological": [k for k in hq_cur if "neurological" in str(bench_map[k]["target_organ"])],
    }
    mhi_current = {og: _summarize_hi(hq_cur, ks)[0] for og, ks in organ_groups.items() if ks}
    mhi_legacy = {og: _summarize_hi(hq_leg, ks)[0] for og, ks in organ_groups.items() if ks}

    # Per-chemical EDI & HQ summary table
    chem_table = {}
    for cid in sorted(edi_by_chem):
        hc = hq_cur[cid]
        hl = hq_leg[cid]
        vc = domain & np.isfinite(hc)
        chem_table[cid] = {
            "dtxsid": dtx_by_chem[cid],
            "family": str(bench_map[cid]["family"]),
            "matrix": str(bench_map[cid]["matrix"]),
            "f_up_used": fup_used[cid],
            "logP_used": logp_used[cid],
            "armitage_f_free_iv": armitage_free_fraction_invitro(logp_used[cid]),
            "hbgv_current_mg_kg_d": float(bench_map[cid]["hbgv_current_mg_kg_d"]),
            "hbgv_legacy_mg_kg_d": float(bench_map[cid]["hbgv_legacy_mg_kg_d"]),
            "edi_mg_kg_d": _weighted_summary(edi_by_chem[cid], weights, domain),
            "c_plasma_total_uM": _weighted_summary(c_tot_um[cid], weights, domain),
            "c_plasma_free_uM": _weighted_summary(c_free_um[cid], weights, domain),
            "hq_current": _weighted_summary(hc, weights, domain),
            "pct_hq_current_ge_1": round(100.0 * survey_mean_and_se((hc >= 1.0).astype(float), weights, strata, psu, domain=vc)["mean"], 4),
            "hq_legacy": _weighted_summary(hl, weights, domain),
            "pct_hq_legacy_ge_1": round(100.0 * survey_mean_and_se((hl >= 1.0).astype(float), weights, strata, psu, domain=vc)["mean"], 4),
        }

    # Bioactivity CA / IA / BER evaluator parameterized for the 4 structural ablations
    def _eval_bio_mode(
        pot_map: dict[tuple[str, str], tuple[float, float]],
        *,
        use_fup: bool,
        use_armitage: bool,
        arnt_on: bool,
    ) -> tuple[dict[str, Any], np.ndarray, np.ndarray, np.ndarray]:
        c_src = c_free_um if use_fup else c_tot_um
        per_axis: dict[str, Any] = {}
        total_hi_ca = np.zeros(n, dtype=float)
        max_theta = np.zeros(n, dtype=float)
        global_min_ber = np.full(n, 1e12, dtype=float)
        total_active_pairs = 0

        for ax in RECEPTOR_AXES:
            cids_ax = [cid for cid, dtx in dtx_by_chem.items() if cid in c_src and (dtx, ax) in pot_map]
            # Avoid double-counting DEHP + MEHP simultaneously unless distinct (prefer MEHP if both active)
            if "DEHP" in cids_ax and "MEHP" in cids_ax:
                cids_ax.remove("DEHP")
            if not cids_ax:
                per_axis[ax] = {"n_active_chemicals": 0, "chemicals": []}
                continue
            total_active_pairs += len(cids_ax)
            c_mat = np.column_stack([c_src[cid] for cid in cids_ax])
            ac_vec = np.array(
                [
                    pot_map[(dtx_by_chem[cid], ax)][0]
                    * (armitage_free_fraction_invitro(logp_used[cid]) if use_armitage else 1.0)
                    for cid in cids_ax
                ],
                dtype=float,
            )
            eff_vec = np.array([pot_map[(dtx_by_chem[cid], ax)][1] for cid in cids_ax], dtype=float)
            endo = 0.5 if ax in {"ESR1", "ESR2", "AR", "THR"} else 0.0
            res_ax = compute_ca_ia_receptor_metrics(
                c_mat, ac_vec, eff_vec, endo_ratio=endo, arnt_competition=(arnt_on and ax == "AHR")
            )
            ok_ax = domain & np.any(np.isfinite(c_mat), axis=1)
            hi_v = res_ax["hi_internal_ca"]
            th_v = res_ax["theta_xeno"]
            ia_v = res_ax["e_ia"]
            ber_v = res_ax["min_ber"]
            total_hi_ca += np.nan_to_num(hi_v, nan=0.0)
            max_theta = np.maximum(max_theta, np.nan_to_num(th_v, nan=0.0))
            global_min_ber = np.minimum(global_min_ber, np.where(np.isfinite(ber_v), ber_v, 1e12))

            entry = {
                "n_active_chemicals": len(cids_ax),
                "chemicals": cids_ax,
                "ac50_used_uM": {cid: float(ac_vec[j]) for j, cid in enumerate(cids_ax)},
                "hi_internal_ca": _weighted_summary(hi_v, weights, ok_ax),
                "theta_xeno": _weighted_summary(th_v, weights, ok_ax),
                "e_ia": _weighted_summary(ia_v, weights, ok_ax),
                "min_ber": _weighted_summary(ber_v, weights, ok_ax),
                "mcr_bio": _weighted_summary(res_ax["mcr_bio"], weights, ok_ax),
                "pct_ber_lt_100": round(100.0 * survey_mean_and_se((ber_v < 100.0).astype(float), weights, strata, psu, domain=ok_ax)["mean"], 4),
                "pct_ber_lt_1000": round(100.0 * survey_mean_and_se((ber_v < 1000.0).astype(float), weights, strata, psu, domain=ok_ax)["mean"], 4),
                "ca_over_ia_ratio_p50": float(
                    np.median(hi_v[ok_ax & (ia_v > 1e-12)] / ia_v[ok_ax & (ia_v > 1e-12)])
                )
                if np.any(ok_ax & (ia_v > 1e-12))
                else 1.0,
            }
            if ax == "AHR":
                entry["arnt_competition_enabled"] = bool(arnt_on)
                entry["arnt_hif_frac_delta_p50"] = float(np.median(res_ax["arnt_hif_delta"][ok_ax])) if np.any(ok_ax) else 0.0
                entry["arnt_hif_frac_delta_p95"] = float(np.percentile(np.abs(res_ax["arnt_hif_delta"][ok_ax]), 95)) if np.any(ok_ax) else 0.0
            per_axis[ax] = entry

        # Combined log-BER summary across all active receptors
        g_e_ia = 1.0 - np.prod(
            [1.0 - np.clip(np.nan_to_num(total_hi_ca, nan=0.0) / (1.0 + np.nan_to_num(total_hi_ca, nan=0.0)), 0.0, 0.999999)],
            axis=0,
        )
        summary = {
            "total_active_chem_axis_pairs": int(total_active_pairs),
            "use_fup_unbound": bool(use_fup),
            "use_armitage_free_media": bool(use_armitage),
            "arnt_competition_on": bool(arnt_on),
            "sum_hi_internal_ca_all_axes": _weighted_summary(total_hi_ca, weights, domain),
            "max_theta_xeno_all_axes": _weighted_summary(max_theta, weights, domain),
            "global_min_ber": _weighted_summary(global_min_ber, weights, domain),
            "pct_global_ber_lt_100": round(100.0 * survey_mean_and_se((global_min_ber < 100.0).astype(float), weights, strata, psu, domain=domain)["mean"], 4),
            "pct_global_ber_lt_1000": round(100.0 * survey_mean_and_se((global_min_ber < 1000.0).astype(float), weights, strata, psu, domain=domain)["mean"], 4),
            "per_receptor_axis": per_axis,
        }
        return summary, total_hi_ca, max_theta, g_e_ia

    # Primary clean-room bioactivity mode: Selective Z>=3, f_up measured, nominal AC50, ARNT OFF
    bio_primary, hi_int_prim, theta_prim, eia_prim = _eval_bio_mode(pot_selective, use_fup=True, use_armitage=False, arnt_on=False)
    # Armitage sensitivity (nominal -> free media)
    bio_armitage, hi_int_arm, _, _ = _eval_bio_mode(pot_selective, use_fup=True, use_armitage=True, arnt_on=False)
    # Ablation A1: ARNT competition ON
    bio_a1_arnt_on, _, _, _ = _eval_bio_mode(pot_selective, use_fup=True, use_armitage=False, arnt_on=True)
    # Ablation A2: No plasma binding (f_up = 1.0, total nominal concentration)
    bio_a2_no_fup, _, _, _ = _eval_bio_mode(pot_selective, use_fup=False, use_armitage=False, arnt_on=False)
    # Ablation A3: Unfiltered ToxCast raw hits (no cytotoxicity burst Z>=3 filter)
    bio_a3_raw_burst, hi_int_raw, _, _ = _eval_bio_mode(pot_raw, use_fup=True, use_armitage=False, arnt_on=False)
    bio_a3_raw_no_fup, _, _, _ = _eval_bio_mode(pot_raw, use_fup=False, use_armitage=False, arnt_on=False)

    out = {
        "n_domain": int(np.sum(domain & (weights > 0))),
        "ce_24h_g_day_dist": _weighted_summary(ce24, weights, domain),
        "regulatory_risk": {
            "current_2023_2025_all": hi_cur_all,
            "legacy_all": hi_leg_all,
            "current_excl_pfas_and_bpa": hi_cur_nopfas_bpa,
            "legacy_pfas_only": hi_leg_pfas_only,
            "efsa_2020_sum4_pfas_hq": _weighted_summary(hq_pfas4_efsa, weights, pfas4_ok),
            "efsa_2020_sum4_pfas_pct_ge_1": round(
                100.0 * survey_mean_and_se((hq_pfas4_efsa >= 1.0).astype(float), weights, strata, psu, domain=pfas4_ok)["mean"], 4
            ),
            "efsa_2019_phthalates_group_hq": _weighted_summary(hq_phth_efsa, weights, domain),
            "efsa_2019_phthalates_pct_ge_1": round(
                100.0 * survey_mean_and_se((hq_phth_efsa >= 1.0).astype(float), weights, strata, psu, domain=domain)["mean"], 4
            ),
            "mhi_by_target_organ_current": mhi_current,
            "mhi_by_target_organ_legacy": mhi_legacy,
            "permethrin_3pba_comparator_hq": perm_hq_summary,
            "glyphosate_extension_hq": glyp_hq_summary,
        },
        "per_chemical_summary": chem_table,
        "bioactivity_primary_selective_fup": bio_primary,
        "bioactivity_armitage_free_media": bio_armitage,
        "ablations": {
            "A1_arnt_competition_ON": bio_a1_arnt_on,
            "A1_arnt_competition_OFF_ref": bio_primary["per_receptor_axis"].get("AHR", {}),
            "A2_no_albumin_binding_fup_1": bio_a2_no_fup,
            "A3_unfiltered_cytotox_burst_fup": bio_a3_raw_burst,
            "A3_unfiltered_cytotox_burst_no_fup": bio_a3_raw_no_fup,
            "A4_hbgv_current_vs_legacy_delta_pct_hi_ge_1": round(
                hi_cur_all["pct_hi_ge_1"] - hi_leg_all["pct_hi_ge_1"], 4
            ),
            "A4_hbgv_current_vs_legacy_delta_pct_hidden": round(
                hi_cur_all["pct_hidden_mixture_exceedance"] - hi_leg_all["pct_hidden_mixture_exceedance"], 4
            ),
        },
    }
    def _safe_log10(arr: np.ndarray) -> np.ndarray:
        pos = np.isfinite(arr) & (arr > 0.0)
        safe = np.where(pos, arr, 1.0)
        return np.where(pos, np.log10(safe), np.nan)

    vecs = {
        "log10_hi_reg_cur": _safe_log10(hi_cur_vec),
        "log10_hi_reg_leg": _safe_log10(hi_leg_vec),
        "log10_hi_int_ca": _safe_log10(hi_int_prim),
        "log10_hi_int_armitage": _safe_log10(hi_int_arm),
        "log10_hi_int_raw_burst": _safe_log10(hi_int_raw),
        "log10_max_theta": _safe_log10(theta_prim),
        "e_ia_global": eia_prim,
    }
    return out, vecs


def _compare_clinical_fit_validation(
    df_j: pd.DataFrame,
    vecs_j: dict[str, np.ndarray],
    weights: np.ndarray,
    strata: np.ndarray,
    psu: np.ndarray,
    dom_1a: np.ndarray,
    dom_fast: np.ndarray,
    cov_medians: dict[str, float],
) -> dict[str, Any]:
    """Compare AIC, delta-R2, and ROC-AUC of HI_reg vs HI_internal,CA vs E_IA in [J]."""
    cov_x, _, _ = build_covariate_matrix(df_j, include_bmi=True, include_egfr=True, impute_medians=cov_medians)
    n = len(df_j)
    predictors = [
        "log10_hi_reg_cur",
        "log10_hi_reg_leg",
        "log10_hi_int_ca",
        "log10_hi_int_armitage",
        "log10_hi_int_raw_burst",
        "e_ia_global",
    ]
    cont_out: dict[str, Any] = {}
    for oid, is_f in (("log_hscrp", False), ("log_homair", True), ("log_alt", False), ("log_ggt", False), ("non_hdl", False)):
        y = df_j[oid].to_numpy(dtype=float)
        do = dom_fast if is_f else dom_1a
        row_cmp: dict[str, Any] = {}
        for pname in predictors:
            pv = vecs_j[pname]
            ok = do & (weights > 0) & np.isfinite(y) & np.isfinite(pv) & np.all(np.isfinite(cov_x), axis=1)
            if int(np.sum(ok)) < 50 or float(np.std(pv[ok])) < 1e-12:
                row_cmp[pname] = {"status": "skipped_constant_or_sparse"}
                continue
            r0 = survey_wls(y, np.column_stack([np.ones(n), cov_x]), weights, strata, psu, domain=ok)
            r1 = survey_wls(y, np.column_stack([np.ones(n), pv, cov_x]), weights, strata, psu, domain=ok)
            row_cmp[pname] = {
                "beta": float(r1.coef[1]),
                "se": float(r1.se[1]),
                "p": float(r1.p_value[1]),
                "delta_r2": float(r1.r2_weighted - r0.r2_weighted),
                "delta_aic": float(r1.aic_approx - r0.aic_approx),
                "n": int(r1.n_domain),
            }
        cont_out[oid] = row_cmp

    # Binary clinical cutoff weighted ROC-AUC (hs-CRP > 3 mg/L, HOMA-IR >= 2.5)
    bin_out: dict[str, Any] = {}
    for bname, flag, do in (
        ("hscrp_gt_3_mg_L", (df_j["hscrp"].to_numpy(dtype=float) > 3.0).astype(float), dom_1a & np.isfinite(df_j["hscrp"].to_numpy(dtype=float))),
        ("homair_ge_2_5", (df_j["homair"].to_numpy(dtype=float) >= 2.5).astype(float), dom_fast & np.isfinite(df_j["homair"].to_numpy(dtype=float))),
    ):
        bcmp: dict[str, Any] = {}
        for pname in predictors:
            pv = vecs_j[pname]
            ok = do & (weights > 0) & np.isfinite(pv)
            if int(np.sum(ok)) < 50 or len(np.unique(flag[ok])) < 2 or float(np.std(pv[ok])) < 1e-12:
                bcmp[pname] = None
                continue
            auc = float(roc_auc_score(flag[ok], pv[ok], sample_weight=weights[ok]))
            bcmp[pname] = {"weighted_auc_unadjusted": auc, "n": int(np.sum(ok)), "n_cases": int(np.sum(flag[ok] == 1.0))}
        bin_out[bname] = bcmp

    return {"continuous_models": cont_out, "binary_roc_auc": bin_out}


def _run_ode_pbtk_verification(httk_map: dict[str, dict[str, Any]], bench_map: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Run 6-compartment Radau ODE PBTK benchmarks (5 archetypes) verifying mass balance < 1e-10."""
    results: dict[str, Any] = {}
    # 1. Persistent PFAS archetypes with calibrated OAT4/URAT1 + ASBT reabsorption
    for pfas_id in ("PFOA", "PFOS", "PFHxS"):
        hk = httk_map[pfas_id]
        bm = bench_map[pfas_id]
        fup = float(hk["Human.Funbound.plasma"])
        vd_l_kg = float(hk["pfas_vd_L_kg"]) if pd.notna(hk.get("pfas_vd_L_kg")) else float(bm["pfas_vd_mL_kg"]) / 1000.0
        hl_yr = (
            0.5 * (float(hk["pfas_hl_male_hr"]) + float(hk["pfas_hl_female_hr"])) / (365.25 * 24.0)
            if pd.notna(hk.get("pfas_hl_male_hr")) and pd.notna(hk.get("pfas_hl_female_hr"))
            else float(bm["pfas_t_half_yr"])
        )
        cal = calibrate_pfas_reabsorption(hl_yr, vd_l_kg, fup)
        pp = PBTKParams(
            name=pfas_id,
            mw=float(bm["mw_parent"]),
            f_up=fup,
            clint_ul_min_10e6=0.0,
            logp=float(hk["logP"]),
            is_pfas=True,
            f_reabs_renal=cal["f_reabs_renal"],
            k_bile_l_h=cal["k_bile_l_h"],
            f_reabs_ileal=cal["f_reabs_ileal"],
        )
        # Simulate chronic daily 1 ng/kg/day (~0.17 nmol/d for PFOA) over 5 half-lives
        dose_nmol_h = (1.0 * 70.0 / float(bm["mw_parent"])) / 24.0
        hor_h = 5.0 * hl_yr * 365.25 * 24.0
        sim = simulate_pbtk_ode(pp, dose_nmol_h, hor_h, vd_override_l=cal["vd_L"], method="Radau")
        # Analytical steady state: (dose * F_abs) / CL_net_total (nmol/L -> uM) * (1 - 2^-5)
        expected_end_um = ((dose_nmol_h * sim["f_absorbed_gut"]) / cal["cl_net_total_L_h"]) * 1e-3 * (1.0 - 2.0 ** -5)
        rel_disc = abs(sim["c_plasma_total_end_uM"] - expected_end_um) / max(expected_end_um, 1e-30)
        results[pfas_id] = {
            "calibration": cal,
            "ode_simulation": sim,
            "analytical_5hl_uM": float(expected_end_um),
            "ode_vs_analytical_rel_diff": float(rel_disc),
            "mass_balance_pass_1e_10": bool(sim["max_rel_mass_balance_error"] < 1e-10),
        }

    # 2. Non-persistent archetypes (with adipose compartment!)
    for cid in ("BPA", "DEHP", "Chlorpyrifos", "Deltamethrin", "D24"):
        hk = httk_map[cid]
        bm_key = "Pyrethroids_Delta" if cid == "Deltamethrin" else cid
        bm = bench_map[bm_key]
        fup = float(hk["Human.Funbound.plasma"]) if pd.notna(hk.get("Human.Funbound.plasma")) else FUP_LOQ_FLOOR
        clint = float(hk["Human.Clint"]) if pd.notna(hk.get("Human.Clint")) else 10.0
        pp = PBTKParams(
            name=cid,
            mw=float(bm["mw_parent"]),
            f_up=max(fup, FUP_LOQ_FLOOR) if fup <= 0 else fup,
            clint_ul_min_10e6=clint,
            logp=float(hk["logP"]),
            is_pfas=False,
        )
        # Chronic 1 ug/kg/day over 30 days (720 h)
        dose_nmol_h = (1000.0 * 70.0 / float(bm["mw_parent"])) / 24.0
        sim = simulate_pbtk_ode(pp, dose_nmol_h, 720.0, method="Radau")
        results[cid] = {
            "ode_simulation": sim,
            "mass_balance_pass_1e_10": bool(sim["max_rel_mass_balance_error"] < 1e-10),
        }

    return results


def main() -> int:
    val_path = REPO_ROOT / "results" / "exp1_validation_2017_2018_oneshot.json"
    disc_path = REPO_ROOT / "results" / "exp1_discovery_2015_2016_frozen.json"
    tc_path = REPO_ROOT / "data" / "curated" / "toxcast_v43_selective_ac50.csv"
    bench_path = REPO_ROOT / "data" / "curated" / "regulatory_benchmarks_2026.csv"
    httk_path = REPO_ROOT / "data" / "curated" / "httk_v3_parameters.csv"

    for req_p in (val_path, disc_path, tc_path, bench_path, httk_path):
        if not req_p.is_file():
            raise FileNotFoundError(f"Required upstream file missing for EXP-3: {req_p.name}")

    val_json = read_json_strict(val_path)
    disc_json = read_json_strict(disc_path)
    val_eval_utc = val_json["validation_oneshot_eval_utc"]

    bench_df = pd.read_csv(bench_path)
    bench_map = {str(r["chemical_id"]): r.to_dict() for _, r in bench_df.iterrows()}
    httk_df = pd.read_csv(httk_path)
    httk_map = {str(r["short_id"]): r.to_dict() for _, r in httk_df.iterrows()}

    tc_df = _load_toxcast_table(tc_path)
    pot_selective = _aggregate_potency(tc_df, selective_only=True)
    pot_raw = _aggregate_potency(tc_df, selective_only=False)
    print(f"[EXP-3] Loaded ToxCast table: {len(tc_df)} rows | selective pairs={len(pot_selective)} | raw active pairs={len(pot_raw)}", flush=True)

    # Load NHANES 2015-2016 [I] and 2017-2018 [J]
    cfg = load_cycles_config(REPO_ROOT)

    def _load_5p(ck: str, bridge: bool) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        sp = cfg["cycles"][ck]
        cc = sp["code"]
        m = merge_cycle_xpts(REPO_ROOT / sp["raw_dir"], sp["files"])
        if bridge:
            m = apply_deming_bridging(m, cfg, cycle_code=cc)
        d = derive_covariates_and_outcomes(m, cycle_code=cc)
        d, _ = compute_analytes(d, cfg["core_candidates"])
        d, _ = compute_analytes(d, cfg["extension_candidates"])
        w = pd.to_numeric(d["WTSB2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
        in5 = w > 0
        for pref in ("EPHPP", "PHTHTE", "UPHOPM", "OPD"):
            wc = f"WTSB2YR__{pref}_{cc}"
            if wc in d.columns:
                in5 &= pd.to_numeric(d[wc], errors="coerce").fillna(0.0).to_numpy(dtype=float) > 0
        st = pd.to_numeric(d["SDMVSTRA"], errors="coerce").to_numpy(dtype=float)
        ps = pd.to_numeric(d["SDMVPSU"], errors="coerce").to_numpy(dtype=float)
        dom = in5 & (d["age"].to_numpy(dtype=float) >= 20.0) & (d["pregnant"].to_numpy(dtype=float) != 1.0) & np.isfinite(d["ucr_mg_dl"].to_numpy(dtype=float))
        wf = pd.to_numeric(d["WTSAF2YR"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
        fh = d["fasting_hr"].to_numpy(dtype=float)
        dom_f = dom & (wf > 0) & np.isfinite(fh) & (fh >= 8.0) & (fh <= 24.0)
        return d, w, st, ps, dom, dom_f

    df_i, wi, sti, psi, dom_i, _ = _load_5p("discovery_2015_2016", bridge=True)
    df_j, wj, stj, psj, dom_j, dom_fj = _load_5p("validation_2017_2018", bridge=False)

    print("[EXP-3] Computing per-participant reverse dosimetry, HI_reg, BER, CA/IA & 4 ablations...", flush=True)
    res_i, _ = _evaluate_cohort_exp3(df_i, wi, sti, psi, dom_i, bench_map, httk_map, pot_selective, pot_raw)
    res_j, vecs_j = _evaluate_cohort_exp3(df_j, wj, stj, psj, dom_j, bench_map, httk_map, pot_selective, pot_raw)

    # Pooled 2015-2018 (4-year WTSB4YR = WTSB2YR / 2)
    shared_cols = sorted(set(df_i.columns) & set(df_j.columns))
    pool = pd.concat([df_i[shared_cols], df_j[shared_cols]], ignore_index=True)
    w4 = np.concatenate([wi / 2.0, wj / 2.0])
    st4 = np.concatenate([sti, stj + 1000.0])
    ps4 = np.concatenate([psi, psj])
    dom4 = np.concatenate([dom_i, dom_j])
    res_pool, _ = _evaluate_cohort_exp3(pool, w4, st4, ps4, dom4, bench_map, httk_map, pot_selective, pot_raw)

    # Explanatory comparison on held-out validation cohort 2017-2018 [J]
    cmp_j = _compare_clinical_fit_validation(df_j, vecs_j, wj, stj, psj, dom_j, dom_fj, disc_json["frozen_covariate_medians"])

    # 6-compartment Radau ODE PBTK mass-balance verification
    print("[EXP-3] Running 6-compartment Radau ODE PBTK mass-balance verification (8 archetypes)...", flush=True)
    ode_ver = _run_ode_pbtk_verification(httk_map, bench_map)
    for cname, cv in ode_ver.items():
        if not cv["mass_balance_pass_1e_10"]:
            raise RuntimeError(f"ODE mass balance exceeded 1e-10 for {cname}")

    # Global sensitivity: Sobol (N=2048) + LHS-PRCC (2000)
    print("[EXP-3] Running Sobol (N=2,048) and LHS-PRCC (N=2,000) global sensitivity analysis...", flush=True)
    med_obs = {
        k: float(np.nanmedian(pool.loc[dom4, k].to_numpy(dtype=float)))
        for k in ("sum_PFOA", "BPA", "sum_DEHP", "TCPy", "ucr_mg_dl", "weight_kg")
        if k in pool.columns
    }

    def _min_ac50_dtx(dtx: str, default: float) -> float:
        vals = [v[0] for (d, _), v in pot_selective.items() if d == dtx]
        if not vals:
            vals = [v[0] for (d, _), v in pot_raw.items() if d == dtx]
        return float(min(vals)) if vals else default

    gsa = _run_global_sensitivity(
        med_obs,
        httk_map,
        bench_map,
        pfoa_ac50_um=_min_ac50_dtx("DTXSID8031865", 20.0),
        bpa_ac50_um=_min_ac50_dtx("DTXSID7020182", 0.5),
        mehp_ac50_um=_min_ac50_dtx("DTXSID2025680", 10.0),
        cpf_ac50_um=_min_ac50_dtx("DTXSID4020458", 10.0),
        sobol_n=2048,
        prcc_n=2000,
        seed=SEED,
    )

    time.sleep(0.05)
    exp3_utc = utc_now_iso()
    if parse_utc_iso(exp3_utc) <= parse_utc_iso(val_eval_utc):
        raise RuntimeError(f"UTC violation: exp3_eval_utc {exp3_utc} <= validation_oneshot_eval_utc {val_eval_utc}")

    payload = sanitize_finite(
        {
            "schema_version": "1.0.0",
            "stage": "EXP-3 Clean-Room PBPK/TK Reverse Dosimetry, BER, CA vs IA, and Ablations",
            "seed": SEED,
            "exp3_eval_utc": exp3_utc,
            "upstream_validation_oneshot_eval_utc": val_eval_utc,
            "httk_source": "CRAN httk v3.0.0 (chem.physical_and_invitro.data + pfas.clearance)",
            "toxcast_input_summary": {
                "rows_mapped_to_9_axes": int(len(tc_df)),
                "selective_z3_chem_axis_pairs": int(len(pot_selective)),
                "raw_active_chem_axis_pairs": int(len(pot_raw)),
                "burst_filtered_out_pairs": int(max(len(pot_raw) - len(pot_selective), 0)),
            },
            "discovery_2015_2016": res_i,
            "validation_2017_2018": res_j,
            "pooled_2015_2018": res_pool,
            "clinical_explanatory_comparison_validation_J": cmp_j,
            "ode_pbtk_radau_verification": ode_ver,
            "global_sensitivity_analysis": gsa,
        }
    )

    out_path = REPO_ROOT / "results" / "exp3_pbpk_ber_ablations.json"
    write_json_strict(out_path, payload)
    print(f"[EXP-3] Saved -> {out_path.name} (exp3_eval_utc={exp3_utc})")
    rp = res_pool["regulatory_risk"]
    print(
        f"  Pooled HI_reg>=1 (current 2023-25): {rp['current_2023_2025_all']['pct_hi_ge_1']:.2f}% "
        f"(single HQ>=1: {rp['current_2023_2025_all']['pct_any_single_hq_ge_1']:.2f}%, "
        f"hidden mix: {rp['current_2023_2025_all']['pct_hidden_mixture_exceedance']:.2f}%, "
        f"median HI={rp['current_2023_2025_all']['hi_dist']['p50']:.2f}, median MCR={rp['current_2023_2025_all']['mcr_dist']['p50']:.2f})"
    )
    print(
        f"  Pooled HI_reg>=1 (legacy):          {rp['legacy_all']['pct_hi_ge_1']:.2f}% "
        f"(single HQ>=1: {rp['legacy_all']['pct_any_single_hq_ge_1']:.2f}%, "
        f"hidden mix: {rp['legacy_all']['pct_hidden_mixture_exceedance']:.2f}%, "
        f"median HI={rp['legacy_all']['hi_dist']['p50']:.4f}, median MCR={rp['legacy_all']['mcr_dist']['p50']:.2f})"
    )
    print(
        f"  Pooled global min BER p50 (selective, f_up): {res_pool['bioactivity_primary_selective_fup']['global_min_ber']['p50']:.1f} "
        f"| no f_up (A2): {res_pool['ablations']['A2_no_albumin_binding_fup_1']['global_min_ber']['p50']:.1f} "
        f"| raw burst (A3): {res_pool['ablations']['A3_unfiltered_cytotox_burst_fup']['global_min_ber']['p50']:.1f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
