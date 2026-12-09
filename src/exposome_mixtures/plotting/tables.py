"""Deterministic publication table generators (CSV + Markdown).

Produces ``Table1``-``Table3`` and ``TableS1``-``TableS6`` in ``tables/`` with
strict 1:1 traceability to ``results/*.json`` and ``data/curated/*.json``,
enforcing zero non-finite tokens (no NaN / Inf).
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any

from exposome_mixtures.io_provenance import read_json_strict, sha256_file

MISSING_TOKEN = "NOT_AVAILABLE"

RACE_LABELS: dict[str, str] = {
    "1": "Mexican American",
    "2": "Other Hispanic",
    "3": "Non-Hispanic White",
    "4": "Non-Hispanic Black",
    "6": "Non-Hispanic Asian",
    "7": "Other / Multi-racial",
}

OUTCOME_LABELS: dict[str, str] = {
    "log_hscrp": "log(hs-CRP, mg/L)",
    "log_homair": "log(HOMA-IR, fasting)",
    "log_alt": "log(ALT, U/L)",
    "log_ggt": "log(GGT, U/L)",
    "non_hdl": "Non-HDL Cholesterol (mg/dL)",
    "height_cm": "Adult Standing Height (cm, negative control)",
    "log_ast": "log(AST, U/L, secondary)",
    "log_tg": "log(Triglycerides, mg/dL, secondary)",
    "tc_hdl_ratio": "TC:HDL Ratio (secondary)",
    "ft3_ft4_ratio": "Free T3:T4 Ratio",
    "ft4": "Free T4 (ng/dL)",
    "log_tsh": "log(TSH, mIU/L)",
}


def _fmt(val: Any, digits: int = 4) -> str:
    """Format a scalar cleanly while forbidding NaN/Inf tokens."""
    if val is None:
        return MISSING_TOKEN
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, int):
        return str(val)
    if isinstance(val, float):
        if not math.isfinite(val):
            raise ValueError(f"Non-finite numeric value encountered while writing table: {val!r}")
        if val == 0.0:
            return f"{0.0:.{digits}f}"
        av = abs(val)
        if av < 1e-4 or av >= 1e7:
            return f"{val:.3e}"
        return f"{val:.{digits}f}"
    text = str(val).replace("\n", " ").replace("\r", " ").strip()
    if text.lower() in {"nan", "+nan", "-nan", "inf", "+inf", "-inf", "infinity"}:
        raise ValueError(f"Forbidden non-finite string token encountered: {val!r}")
    return text


def _write_dual_table(
    out_dir: Path,
    stem: str,
    title: str,
    source_note: str,
    columns: list[str],
    rows: list[list[Any]],
) -> dict[str, Any]:
    """Write identical tabular records to ``<stem>.csv`` and ``<stem>.md``."""
    out_dir.mkdir(parents=True, exist_ok=True)
    str_rows = [[_fmt(cell) if not isinstance(cell, str) else _fmt(cell) for cell in r] for r in rows]

    csv_path = out_dir / f"{stem}.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(columns)
        writer.writerows(str_rows)

    md_path = out_dir / f"{stem}.md"
    md_lines = [
        f"# {title}",
        "",
        f"*{source_note}*",
        "",
        "| " + " | ".join(c.replace("|", "/") for c in columns) + " |",
        "| " + " | ".join("---" for _ in columns) + " |",
    ]
    for r in str_rows:
        escaped = [cell.replace("|", "/") for cell in r]
        md_lines.append("| " + " | ".join(escaped) + " |")
    md_lines.append("")
    md_path.write_text("\n".join(md_lines), encoding="utf-8")

    return {
        "name": stem,
        "title": title,
        "rows": len(str_rows),
        "cols": len(columns),
        "csv_bytes": csv_path.stat().st_size,
        "md_bytes": md_path.stat().st_size,
        "csv_sha256": sha256_file(csv_path),
        "md_sha256": sha256_file(md_path),
    }


def _build_table1(repo: Path, d1: dict, v1: dict, p1: dict) -> dict[str, Any]:
    cols = [
        "section",
        "characteristic",
        "discovery_2015_2016_I",
        "validation_2017_2018_J",
        "pooled_2015_2018_1A",
        "notes",
    ]
    rows: list[list[Any]] = []
    att_d = d1["attrition"]
    att_v = v1["attrition"]
    pool = p1["pooled_2015_2018_1A"]
    dem_d = d1["demographics"]
    dem_v = v1["demographics"]
    dem_p = pool["demographics"]

    attr_items = [
        ("total_demo_rows", "Total NHANES DEMO rows"),
        ("subsample_b_5panel_wt_pos_12plus", "Subsample B 5-panel overlap, age >=12 y (WTSB2YR > 0)"),
        ("adults_age_ge_18", "Age >=18 y in 5-panel Subsample B"),
        ("adults_age_ge_20", "Adults age >=20 y in 5-panel Subsample B"),
        ("excluded_pregnant", "Excluded: pregnant adults"),
        ("adults_nonpregnant", "Non-pregnant adults age >=20 y"),
        ("adults_nonpreg_with_ucr", "Non-pregnant adults with urinary creatinine"),
        ("adults_complete_core_panel", "Complete 27-analyte core panel (primary domain)"),
        ("fasting_subcohort_wt_pos_8_24h", "Fasting 8-24 h subcohort (WTSAF2YR > 0, HOMA-IR)"),
    ]
    for key, label in attr_items:
        p_val = MISSING_TOKEN
        if key == "adults_age_ge_20":
            p_val = str(pool["n_5panel_adults_pre_excl"])
        elif key == "adults_complete_core_panel":
            p_val = str(pool["n_complete_adults"])
        elif key == "fasting_subcohort_wt_pos_8_24h":
            p_val = str(pool["n_fasting_complete_adults"])
        rows.append(["Attrition", label, str(att_d[key]), str(att_v[key]), p_val, "Unweighted N"])

    rows.append(
        [
            "Population",
            "Weighted U.S. adult population represented",
            f"{dem_d['weighted_population_est']:,.0f}",
            f"{dem_v['weighted_population_est']:,.0f}",
            f"{dem_p['weighted_population_est']:,.0f}",
            "WTSB2YR (pooled: WTSB4YR = WTSB2YR/2)",
        ]
    )

    cont_items = [
        ("age", "Age (years)", 2),
        ("sex_female", "Female proportion", 4),
        ("pir", "Family income-to-poverty ratio (PIR)", 2),
        ("bmi", "Body mass index (kg/m^2)", 2),
        ("egfr", "eGFR (CKD-EPI, mL/min/1.73 m^2)", 2),
        ("ucr_mg_dl", "Urinary creatinine (mg/dL)", 2),
        ("height_cm", "Standing height (cm, negative control)", 2),
        ("hscrp", "hs-CRP (mg/L, Deming-bridged)", 2),
        ("homair", "HOMA-IR (fasting subcohort)", 2),
        ("log_alt", "log(ALT, U/L, Deming-bridged)", 4),
        ("log_ggt", "log(GGT, U/L, Deming-bridged)", 4),
        ("non_hdl", "Non-HDL cholesterol (mg/dL)", 2),
    ]
    for key, label, dec in cont_items:
        def fmt_ms(dem: dict, k: str = key, d: int = dec) -> str:
            s = dem[k]
            return f"{s['mean']:.{d}f} +/- {s['se']:.{d}f} (n={s['n']})"

        rows.append(
            [
                "Weighted_Mean_SE",
                label,
                fmt_ms(dem_d),
                fmt_ms(dem_v),
                fmt_ms(dem_p),
                "Taylor-linearized survey mean +/- SE",
            ]
        )

    for code, rlabel in RACE_LABELS.items():
        rows.append(
            [
                "Race_Ethnicity_Prop",
                rlabel,
                f"{dem_d['race_eth_weighted_prop'].get(code, 0.0):.4f}",
                f"{dem_v['race_eth_weighted_prop'].get(code, 0.0):.4f}",
                f"{dem_p['race_eth_weighted_prop'].get(code, 0.0):.4f}",
                "Survey-weighted proportion (RIDRETH3)",
            ]
        )

    # Extension & ancillary cohort overview
    c1b = p1["cohort_1B_2013_2018_edc"]
    c1c = p1["cohort_1C_2011_2012_thyroid"]
    c1d = p1["cohort_1D_2021_2023_pfas"]
    rows.extend(
        [
            [
                "Extension_1A_ext",
                "7-panel overlap (+SSGLYP +SSNEON) complete adults",
                str(d1["extension_7panel_1A_ext"]["n_adults_7panel_overlap"]),
                str(v1["extension_7panel_1A_ext"]["n_adults_7panel_overlap"]),
                str(
                    d1["extension_7panel_1A_ext"]["n_adults_7panel_overlap"]
                    + v1["extension_7panel_1A_ext"]["n_adults_7panel_overlap"]
                ),
                "Glyphosate >=60% LOD added (28 analytes)",
            ],
            [
                "Ancillary_1B",
                "Cohort 1B (2013-2018 H+I+J EDCs, no pesticides/hs-CRP)",
                str(c1b["n_complete_adults_by_cycle"]["I"]),
                str(c1b["n_complete_adults_by_cycle"]["J"]),
                str(c1b["n_complete_adults_total"]),
                f"Includes 2013-2014 [H] n={c1b['n_complete_adults_by_cycle']['H']}; {len(c1b['analytes'])} analytes; WTSB6YR",
            ],
            [
                "Ancillary_1C",
                "Cohort 1C (2011-2012 [G] thyroid, Subsample A)",
                MISSING_TOKEN,
                MISSING_TOKEN,
                str(c1c["n_complete_adults"]),
                f"Pre-excl >=20y n={c1c['n_subsample_a_adults_20plus']}; {len(c1c['selected_analytes'])} analytes; WTSA2YR",
            ],
            [
                "Ancillary_1D",
                "Cohort 1D (2021-2023 [L] contemporary PFAS)",
                MISSING_TOKEN,
                MISSING_TOKEN,
                str(c1d["n_complete_adults"]),
                f"12+ wt>0 n={c1d['n_pfas_12plus_wt_pos']}; {len(c1d['selected_pfas_analytes'])} PFAS; WTSPF2YR",
            ],
        ]
    )

    return _write_dual_table(
        repo / "tables",
        "Table1",
        "Table 1. Survey-Weighted Demographic, Clinical, and Cohort-Attrition Characteristics Across Primary NHANES 2015-2018 and Ancillary Cohorts (EXP-1)",
        "Sources: results/exp1_discovery_2015_2016_frozen.json, exp1_validation_2017_2018_oneshot.json, and exp1_pooled_and_ancillary.json (SEED=20261208).",
        cols,
        rows,
    )


def _build_table2(repo: Path, d1: dict, v1: dict, p1: dict) -> dict[str, Any]:
    cols = [
        "cohort",
        "model_type",
        "chemical_scope",
        "outcome_id",
        "outcome_label",
        "n_domain",
        "df",
        "estimate",
        "se",
        "ci95_low",
        "ci95_high",
        "p_value",
        "q_bh",
        "pos_psi",
        "neg_psi",
        "extra_note",
    ]
    rows: list[list[Any]] = []
    primary_order = ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl"]

    # Discovery 2015-2016 primary qgcomp + WQS + secondary/neg control
    for oid in primary_order:
        q = d1["primary_outcomes"][oid]["qgcomp"]
        rows.append(
            [
                "Discovery_2015_2016_I",
                "qgcomp_taylor",
                "27_core_all",
                oid,
                OUTCOME_LABELS[oid],
                q["n_domain"],
                q["df"],
                _fmt(q["psi"]),
                _fmt(q["se_taylor"]),
                _fmt(q["ci95_taylor"][0]),
                _fmt(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh_primary5"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                f"p_boot={_fmt(q['p_boot'])}; R2={_fmt(q['r2_weighted'])}",
            ]
        )
        for wkey, wlabel in (("wqs_positive", "wqs_pos_holdout"), ("wqs_negative", "wqs_neg_holdout")):
            w = d1["primary_outcomes"][oid][wkey]
            rows.append(
                [
                    "Discovery_2015_2016_I",
                    wlabel,
                    "27_core_all",
                    oid,
                    OUTCOME_LABELS[oid],
                    w["n_domain"],
                    MISSING_TOKEN,
                    _fmt(w["beta_mean"]),
                    _fmt(w["se_combined"]),
                    _fmt(w["beta_emp_ci95"][0]),
                    _fmt(w["beta_emp_ci95"][1]),
                    _fmt(w["p_combined"]),
                    _fmt(w["q_bh_primary5"]),
                    MISSING_TOKEN,
                    MISSING_TOKEN,
                    f"median={_fmt(w['beta_median'])}; {w['n_holdouts']}x{w['n_boot_per_holdout']}",
                ]
            )

    for oid in ["height_cm", "log_ast", "log_tg", "tc_hdl_ratio"]:
        s = d1["secondary_and_negative_control"][oid]
        rows.append(
            [
                "Discovery_2015_2016_I",
                "qgcomp_taylor",
                "27_core_all",
                oid,
                OUTCOME_LABELS[oid],
                s["n_domain"],
                s["df"],
                _fmt(s["psi"]),
                _fmt(s["se_taylor"]),
                _fmt(s["ci95_taylor"][0]),
                _fmt(s["ci95_taylor"][1]),
                _fmt(s["p_taylor"]),
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"role={s['role']}",
            ]
        )

    # Validation 2017-2018 one-shot (refit + frozen index + WQS)
    for oid in primary_order:
        vo = v1["primary_outcomes"][oid]
        q = vo["qgcomp_refit"]
        rows.append(
            [
                "Validation_2017_2018_J",
                "qgcomp_refit_oneshot",
                "27_core_all",
                oid,
                OUTCOME_LABELS[oid],
                q["n_domain"],
                q["df"],
                _fmt(q["psi"]),
                _fmt(q["se_taylor"]),
                _fmt(q["ci95_taylor"][0]),
                _fmt(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh_primary5"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                f"same_sign={vo['same_sign_psi']}; p_boot={_fmt(q['p_boot'])}",
            ]
        )
        fq = vo["frozen_qgcomp_index"]
        rows.append(
            [
                "Validation_2017_2018_J",
                "frozen_qgcomp_index",
                "27_core_frozen_from_I",
                oid,
                OUTCOME_LABELS[oid],
                fq["n_domain"],
                fq["df"],
                _fmt(fq["beta_per_unit"]),
                _fmt(fq["se"]),
                _fmt(fq["ci95"][0]),
                _fmt(fq["ci95"][1]),
                _fmt(fq["p"]),
                _fmt(fq["q_bh_primary5"]),
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"delta_R2={_fmt(fq['delta_r2'])}; cal_slope={_fmt(fq['calibration_slope'])}",
            ]
        )
        for wkey, wlabel in (("frozen_wqs_pos_index", "frozen_wqs_pos"), ("frozen_wqs_neg_index", "frozen_wqs_neg")):
            fw = vo[wkey]
            rows.append(
                [
                    "Validation_2017_2018_J",
                    wlabel,
                    "27_core_frozen_from_I",
                    oid,
                    OUTCOME_LABELS[oid],
                    fw["n_domain"],
                    fw["df"],
                    _fmt(fw["beta_per_unit"]),
                    _fmt(fw["se"]),
                    _fmt(fw["ci95"][0]),
                    _fmt(fw["ci95"][1]),
                    _fmt(fw["p"]),
                    _fmt(fw["q_bh_primary5"]),
                    MISSING_TOKEN,
                    MISSING_TOKEN,
                    f"delta_R2={_fmt(fw['delta_r2'])}",
                ]
            )

    for oid in ["height_cm", "log_ast", "log_tg", "tc_hdl_ratio"]:
        s = v1["secondary_and_negative_control"][oid]
        rows.append(
            [
                "Validation_2017_2018_J",
                "qgcomp_refit_oneshot",
                "27_core_all",
                oid,
                OUTCOME_LABELS[oid],
                s["n_domain"],
                s["df"],
                _fmt(s["psi"]),
                _fmt(s["se_taylor"]),
                _fmt(s["ci95_taylor"][0]),
                _fmt(s["ci95_taylor"][1]),
                _fmt(s["p_taylor"]),
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"role={s['role']}",
            ]
        )

    # Pooled 2015-2018 (omnibus + negative control + by-class)
    pool = p1["pooled_2015_2018_1A"]
    for oid in primary_order:
        q = pool["primary_outcomes"][oid]["qgcomp"]
        rows.append(
            [
                "Pooled_2015_2018_1A",
                "qgcomp_taylor",
                "27_core_all",
                oid,
                OUTCOME_LABELS[oid],
                q["n_domain"],
                q["df"],
                _fmt(q["psi"]),
                _fmt(q["se_taylor"]),
                _fmt(q["ci95_taylor"][0]),
                _fmt(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh_primary5"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                f"p_boot={_fmt(q['p_boot'])}; WTSB4YR",
            ]
        )
    nc = pool["negative_control_height_cm"]
    rows.append(
        [
            "Pooled_2015_2018_1A",
            "qgcomp_taylor",
            "27_core_all",
            "height_cm",
            OUTCOME_LABELS["height_cm"],
            nc["n_domain"],
            nc["df"],
            _fmt(nc["psi"]),
            _fmt(nc["se_taylor"]),
            _fmt(nc["ci95_taylor"][0]),
            _fmt(nc["ci95_taylor"][1]),
            _fmt(nc["p_taylor"]),
            MISSING_TOKEN,
            MISSING_TOKEN,
            MISSING_TOKEN,
            "negative_control; WTSB4YR",
        ]
    )

    for cname, cmap in [
        ("Discovery_2015_2016_I", d1["by_class_qgcomp"]),
        ("Validation_2017_2018_J", v1["by_class_qgcomp"]),
        ("Pooled_2015_2018_1A", pool["by_class_qgcomp"]),
    ]:
        for fam in ["PFAS", "Phenols", "Phthalates", "Pesticides"]:
            for oid in primary_order:
                bc = cmap[fam][oid]
                chems_list = bc.get("chemicals", d1["by_class_qgcomp"][fam][oid].get("chemicals", []))
                rows.append(
                    [
                        cname,
                        "qgcomp_by_class",
                        f"class_{fam} ({len(chems_list)})",
                        oid,
                        OUTCOME_LABELS[oid],
                        bc["n_domain"],
                        bc.get("df", 30 if "Pooled" in cname else 15),
                        _fmt(bc["psi"]),
                        _fmt(bc["se_taylor"]),
                        _fmt(bc["ci95_taylor"][0]),
                        _fmt(bc["ci95_taylor"][1]),
                        _fmt(bc["p_taylor"]),
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        ",".join(chems_list),
                    ]
                )

    # Ancillary cohorts 1B, 1C, 1D
    c1b = p1["cohort_1B_2013_2018_edc"]
    for oid, q in c1b["outcomes_qgcomp"].items():
        rows.append(
            [
                "Ancillary_1B_2013_2018_EDC",
                "qgcomp_taylor",
                f"{len(c1b['analytes'])}_edc_analytes",
                oid,
                OUTCOME_LABELS[oid],
                q["n_domain"],
                q["df"],
                _fmt(q["psi"]),
                _fmt(q["se_taylor"]),
                _fmt(q["ci95_taylor"][0]),
                _fmt(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                "WTSB6YR; no pesticides/hs-CRP",
            ]
        )

    c1c = p1["cohort_1C_2011_2012_thyroid"]
    for oid in ["ft3_ft4_ratio", "ft4", "log_tsh"]:
        q = c1c["outcomes"][oid]["qgcomp"]
        rows.append(
            [
                "Ancillary_1C_2011_2012_Thyroid",
                "qgcomp_taylor",
                f"{len(c1c['selected_analytes'])}_edc_analytes",
                oid,
                OUTCOME_LABELS[oid],
                q["n_domain"],
                q["df"],
                _fmt(q["psi"]),
                _fmt(q["se_taylor"]),
                _fmt(q["ci95_taylor"][0]),
                _fmt(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q.get("q_bh_thyroid3")),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                f"Subsample A WTSA2YR; p_boot={_fmt(q['p_boot'])}",
            ]
        )

    c1d = p1["cohort_1D_2021_2023_pfas"]
    for oid in primary_order:
        q = c1d["outcomes"][oid]["qgcomp"]
        rows.append(
            [
                "Ancillary_1D_2021_2023_PFAS",
                "qgcomp_taylor",
                "4_pfas_analytes",
                oid,
                OUTCOME_LABELS[oid],
                q["n_domain"],
                q["df"],
                _fmt(q["psi"]),
                _fmt(q["se_taylor"]),
                _fmt(q["ci95_taylor"][0]),
                _fmt(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh_primary5"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                f"WTSPF2YR; p_boot={_fmt(q['p_boot'])}",
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "Table2",
        "Table 2. Master NHANES Mixture-Model Associations (Discovery 2015-2016, One-Shot Validation 2017-2018, Pooled 2015-2018, By-Class, and Ancillary Cohorts 1B-1D)",
        "Sources: results/exp1_discovery_2015_2016_frozen.json, exp1_validation_2017_2018_oneshot.json, and exp1_pooled_and_ancillary.json. Taylor-linearized survey inference.",
        cols,
        rows,
    )


def _build_table3(repo: Path, d3: dict) -> dict[str, Any]:
    cols = [
        "dataset",
        "domain_block",
        "scenario",
        "n_valid",
        "n_chemicals_or_pairs",
        "metric_name",
        "p05",
        "p25",
        "p50_median",
        "p75",
        "p95",
        "pct_threshold_a",
        "pct_threshold_b",
        "top_drivers_or_note",
    ]
    rows: list[list[Any]] = []
    for ds_key, ds_label in [
        ("pooled_2015_2018", "Pooled_2015_2018"),
        ("discovery_2015_2016", "Discovery_2015_2016_I"),
        ("validation_2017_2018", "Validation_2017_2018_J"),
    ]:
        blk = d3[ds_key]
        reg = blk["regulatory_risk"]
        for rkey, rlabel in [
            ("current_2023_2025_all", "Current EPA/EFSA 2023-2025 (20 chem)"),
            ("legacy_all", "Legacy IRIS/ATSDR (20 chem)"),
            ("current_excl_pfas_and_bpa", "Current excl. PFAS & BPA (14 chem)"),
            ("legacy_pfas_only", "Legacy PFAS only (5 chem)"),
        ]:
            r = reg[rkey]
            hd = r["hi_dist"]
            md = r["mcr_dist"]
            top_shares = sorted(r["mean_weighted_hi_share_top8"].items(), key=lambda x: -x[1])[:4]
            top_str = "; ".join(f"{k}:{v*100:.1f}%" for k, v in top_shares)
            rows.append(
                [
                    ds_label,
                    "Regulatory_HI",
                    rlabel,
                    r["n_valid"],
                    r["n_chemicals"],
                    "HI_reg",
                    _fmt(hd["p05"]),
                    _fmt(hd["p25"]),
                    _fmt(hd["p50"]),
                    _fmt(hd["p75"]),
                    _fmt(hd["p95"]),
                    f"HI>=1: {r['pct_hi_ge_1']:.2f}% (SE {r['pct_hi_ge_1_se']:.2f}%)",
                    f"Hidden: {r['pct_hidden_mixture_exceedance']:.2f}% (SE {r['pct_hidden_mixture_exceedance_se']:.2f}%)",
                    f"anyHQ>=1={r['pct_any_single_hq_ge_1']:.2f}%; med_MCR={md['p50']:.2f}; {top_str}",
                ]
            )
        ef_pfas = reg["efsa_2020_sum4_pfas_hq"]
        rows.append(
            [
                ds_label,
                "Regulatory_Group",
                "EFSA 2020 Sum4 PFAS TWI (4.4 ng/kg/wk)",
                ef_pfas["n"],
                4,
                "HQ_group",
                _fmt(ef_pfas["p05"]),
                _fmt(ef_pfas["p25"]),
                _fmt(ef_pfas["p50"]),
                _fmt(ef_pfas["p75"]),
                _fmt(ef_pfas["p95"]),
                f"HQ>=1: {reg['efsa_2020_sum4_pfas_pct_ge_1']:.2f}%",
                MISSING_TOKEN,
                "PFOA+PFOS+PFNA+PFHxS",
            ]
        )
        ef_pht = reg["efsa_2019_phthalates_group_hq"]
        rows.append(
            [
                ds_label,
                "Regulatory_Group",
                "EFSA 2019 Phthalates Group TDI (50 ug/kg/d)",
                ef_pht["n"],
                4,
                "HQ_group",
                _fmt(ef_pht["p05"]),
                _fmt(ef_pht["p25"]),
                _fmt(ef_pht["p50"]),
                _fmt(ef_pht["p75"]),
                _fmt(ef_pht["p95"]),
                f"HQ>=1: {reg['efsa_2019_phthalates_pct_ge_1']:.2f}%",
                MISSING_TOKEN,
                "DEHP+DBP+DiBP+BBzP RPFs",
            ]
        )
        gly = reg["glyphosate_extension_hq"]
        g_ef = gly["hq_efsa_0_5"]
        rows.append(
            [
                ds_label,
                "Regulatory_Extension",
                "Glyphosate 1A-ext vs EFSA 0.5 mg/kg/d",
                g_ef["n"],
                1,
                "HQ_single",
                _fmt(g_ef["p05"]),
                _fmt(g_ef["p25"]),
                _fmt(g_ef["p50"]),
                _fmt(g_ef["p75"]),
                _fmt(g_ef["p95"]),
                f"EPA 2.0 med HQ={_fmt(gly['hq_epa_2_0']['p50'])}",
                MISSING_TOKEN,
                f"med EDI={_fmt(gly['edi_mg_kg_d']['p50'])} mg/kg/d",
            ]
        )
        perm = reg["permethrin_3pba_comparator_hq"]
        rows.append(
            [
                ds_label,
                "Regulatory_Comparator",
                "Permethrin 3-PBA comparator",
                perm["n"],
                1,
                "HQ_single",
                _fmt(perm["p05"]),
                _fmt(perm["p25"]),
                _fmt(perm["p50"]),
                _fmt(perm["p75"]),
                _fmt(perm["p95"]),
                MISSING_TOKEN,
                MISSING_TOKEN,
                "Non-specific pyrethroid metabolite sensitivity",
            ]
        )

        # Bioactivity & Ablations A1-A3
        ab = blk["ablations"]
        bio_scenarios = [
            ("Primary: Selective Z>=3, f_up unbound, ARNT OFF", blk["bioactivity_primary_selective_fup"], "Baseline IVIVE"),
            ("Sensitivity: Armitage free in-vitro media (Z>=3, f_up)", blk["bioactivity_armitage_free_media"], "In-vitro lipid/protein partitioning"),
            (
                "Ablation A1: ARNT competition ON (Z>=3, f_up)",
                ab["A1_arnt_competition_ON"],
                f"AHR d(HIF1a:ARNT) p50={ab['A1_arnt_competition_ON']['per_receptor_axis']['AHR']['arnt_hif_frac_delta_p50']:.2e}; p95={ab['A1_arnt_competition_ON']['per_receptor_axis']['AHR']['arnt_hif_frac_delta_p95']:.2e}",
            ),
            ("Ablation A2: No albumin binding (f_up = 1.0, Z>=3)", ab["A2_no_albumin_binding_fup_1"], "Total plasma vs nominal AC50"),
            ("Ablation A3a: Unfiltered cytotox burst (raw, f_up)", ab["A3_unfiltered_cytotox_burst_fup"], "Includes 49 burst-flagged cohort pairs"),
            ("Ablation A3b: Unfiltered burst + f_up = 1.0", ab["A3_unfiltered_cytotox_burst_no_fup"], "Worst-case unadjusted nominal"),
        ]
        for slabel, sdict, snote in bio_scenarios:
            gb = sdict["global_min_ber"]
            hi_c = sdict["sum_hi_internal_ca_all_axes"]
            rows.append(
                [
                    ds_label,
                    "Bioactivity_BER_Ablation",
                    slabel,
                    gb["n"],
                    sdict["total_active_chem_axis_pairs"],
                    "global_min_BER",
                    _fmt(gb["p05"], 2),
                    _fmt(gb["p25"], 2),
                    _fmt(gb["p50"], 2),
                    _fmt(gb["p75"], 2),
                    _fmt(gb["p95"], 2),
                    f"BER<100: {sdict['pct_global_ber_lt_100']:.2f}%",
                    f"BER<1000: {sdict['pct_global_ber_lt_1000']:.2f}%",
                    f"sum_HI_CA p50={_fmt(hi_c['p50'])}; {snote}",
                ]
            )
        rows.append(
            [
                ds_label,
                "Ablation_A4_Delta",
                "Current 2023-2025 minus Legacy HBGV",
                reg["current_2023_2025_all"]["n_valid"],
                20,
                "delta_pct_points",
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"d(HI>=1): {ab['A4_hbgv_current_vs_legacy_delta_pct_hi_ge_1']:+.2f} pp",
                f"d(Hidden): {ab['A4_hbgv_current_vs_legacy_delta_pct_hidden']:+.2f} pp",
                "Shift driven by ultra-low PFHxS/PFOA/PFOS/PFDA & EFSA 2023 BPA HBGVs",
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "Table3",
        "Table 3. Cumulative Regulatory Risk (HI_reg, Hidden Exceedance, MCR), Bioactivity-to-Exposure Ratios (BER), and Structural Ablations A1-A4 (EXP-3)",
        "Source: results/exp3_pbpk_ber_ablations.json (httk v3.0.0 + published PFAS renal/enterohepatic clearance, SEED=20261208).",
        cols,
        rows,
    )


def _build_tables1(repo: Path, d1: dict, v1: dict) -> dict[str, Any]:
    cols = [
        "panel",
        "analyte_id",
        "label",
        "dtxsid",
        "family",
        "matrix",
        "status_core_ge60_in_I",
        "det_rate_I",
        "n_valid_I",
        "gm_I_obrien",
        "gsd_I_obrien",
        "p25_I",
        "p50_I",
        "p75_I",
        "p95_I",
        "det_rate_J",
        "n_valid_J",
        "gm_J_obrien",
        "gsd_J_obrien",
        "p25_J",
        "p50_J",
        "p75_J",
        "p95_J",
    ]
    det_v_map = {x["id"]: x for x in v1["detection_screening_core"]}
    exp_d_map = {x["id"]: x for x in d1["exposure_descriptives_obrien"]}
    exp_v_map = {x["id"]: x for x in v1["exposure_descriptives_obrien"]}
    core_set = set(d1["frozen_core_analytes"])
    bin_set = set(d1["binary_sensitivity_analytes_30_60pct"])

    rows: list[list[Any]] = []
    for item in d1["detection_screening_core"]:
        aid = item["id"]
        dv = det_v_map.get(aid, {})
        ed = exp_d_map.get(aid)
        ev = exp_v_map.get(aid)
        status = "core_continuous" if aid in core_set else ("binary_30_60pct" if aid in bin_set else "excluded_lt30pct")
        rows.append(
            [
                "Core_5panel",
                aid,
                item["label"],
                item["dtxsid"],
                item["family"],
                item["matrix"],
                status,
                _fmt(item["detection_rate"]),
                item["n_valid"],
                _fmt(ed["gm"]) if ed else MISSING_TOKEN,
                _fmt(ed["gsd"]) if ed else MISSING_TOKEN,
                _fmt(ed["p25"]) if ed else MISSING_TOKEN,
                _fmt(ed["p50"]) if ed else MISSING_TOKEN,
                _fmt(ed["p75"]) if ed else MISSING_TOKEN,
                _fmt(ed["p95"]) if ed else MISSING_TOKEN,
                _fmt(dv.get("detection_rate")),
                dv.get("n_valid", MISSING_TOKEN),
                _fmt(ev["gm"]) if ev else MISSING_TOKEN,
                _fmt(ev["gsd"]) if ev else MISSING_TOKEN,
                _fmt(ev["p25"]) if ev else MISSING_TOKEN,
                _fmt(ev["p50"]) if ev else MISSING_TOKEN,
                _fmt(ev["p75"]) if ev else MISSING_TOKEN,
                _fmt(ev["p95"]) if ev else MISSING_TOKEN,
            ]
        )

    ext_v_map = {x["id"]: x for x in v1["extension_7panel_1A_ext"]["extension_detection_J"]}
    sel_ext = set(d1["extension_7panel_1A_ext"]["selected_extension_analytes_ge_60pct"])
    for item in d1["extension_7panel_1A_ext"]["extension_detection"]:
        aid = item["id"]
        dv = ext_v_map.get(aid, {})
        rows.append(
            [
                "Extension_1A_ext",
                aid,
                item["label"],
                item["dtxsid"],
                item["family"],
                item["matrix"],
                "extension_ge60" if aid in sel_ext else "extension_lt60_excluded",
                _fmt(item["detection_rate"]),
                item["n_valid"],
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                _fmt(dv.get("detection_rate")),
                dv.get("n_valid", MISSING_TOKEN),
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "TableS1",
        "Table S1. Detection Screening (32 Core + 3 Extension Analytes) and O'Brien-Standardized Weighted Exposure Distributions in NHANES 2015-2016 [I] and 2017-2018 [J]",
        "Sources: results/exp1_discovery_2015_2016_frozen.json and exp1_validation_2017_2018_oneshot.json.",
        cols,
        rows,
    )


def _build_tables2(repo: Path, d1: dict, v1: dict) -> dict[str, Any]:
    cols = [
        "block",
        "cycle",
        "outcome_id",
        "specification_or_chemical",
        "n_domain",
        "df",
        "estimate",
        "se",
        "ci95_low",
        "ci95_high",
        "p_value",
        "q_bh_or_note",
    ]
    rows: list[list[Any]] = []
    primary_order = ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl"]

    for clabel, src in [("Discovery_I", d1), ("Validation_J", v1)]:
        for oid in primary_order:
            smap = src["primary_outcomes"][oid]["sensitivities"]
            for skey in sorted(smap.keys()):
                sv = smap[skey]
                if not isinstance(sv, dict):
                    continue
                if "psi" in sv:
                    ci = sv.get("ci95_taylor", [sv.get("ci_low"), sv.get("ci_high")])
                    rows.append(
                        [
                            "qgcomp_sensitivity",
                            clabel,
                            oid,
                            skey,
                            sv.get("n_domain", MISSING_TOKEN),
                            sv.get("df", MISSING_TOKEN),
                            _fmt(sv["psi"]),
                            _fmt(sv.get("se_taylor", sv.get("se"))),
                            _fmt(ci[0]) if isinstance(ci, list) and len(ci) == 2 else MISSING_TOKEN,
                            _fmt(ci[1]) if isinstance(ci, list) and len(ci) == 2 else MISSING_TOKEN,
                            _fmt(sv.get("p_taylor", sv.get("p"))),
                            f"pos={_fmt(sv.get('pos_psi'))}; neg={_fmt(sv.get('neg_psi'))}"
                            if "pos_psi" in sv
                            else "sensitivity",
                        ]
                    )
                elif "beta" in sv:
                    rows.append(
                        [
                            "qgcomp_sensitivity",
                            clabel,
                            oid,
                            skey,
                            sv.get("n_domain", MISSING_TOKEN),
                            _fmt(sv.get("df"), 2),
                            _fmt(sv["beta"]),
                            _fmt(sv.get("se")),
                            _fmt(sv.get("ci_low")),
                            _fmt(sv.get("ci_high")),
                            _fmt(sv.get("p")),
                            f"m={sv.get('m')}; fmi={_fmt(sv.get('fmi'))}; Rubin pooled",
                        ]
                    )
        # 1A-ext qgcomp
        eq = src["extension_7panel_1A_ext"]["qgcomp_by_outcome"]
        for oid in primary_order:
            if oid in eq:
                sv = eq[oid]
                ci = sv.get("ci95_taylor", [None, None])
                rows.append(
                    [
                        "extension_1A_ext_28chem",
                        clabel,
                        oid,
                        "plus_glyphosate",
                        sv.get("n_domain", MISSING_TOKEN),
                        sv.get("df", MISSING_TOKEN),
                        _fmt(sv["psi"]),
                        _fmt(sv.get("se_taylor")),
                        _fmt(ci[0]),
                        _fmt(ci[1]),
                        _fmt(sv.get("p_taylor")),
                        "27 core + Glyphosate",
                    ]
                )

    # Single-chemical concordance summary [I] vs [J]
    for oid in primary_order:
        cc = v1["primary_outcomes"][oid]["single_chemical_concordance_I_vs_J"]
        rows.append(
            [
                "single_chem_concordance",
                "I_vs_J",
                oid,
                "27_core_betas",
                27,
                MISSING_TOKEN,
                _fmt(cc["pearson_r"]),
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"spearman_rho={_fmt(cc['spearman_rho'])}; sign_agree={cc['sign_agreement_frac']*100:.1f}%",
            ]
        )

    # Single-chemical svyglm rows for both I and J (5 x 27 x 2 = 270 rows)
    for clabel, src in [("Discovery_I", d1), ("Validation_J", v1)]:
        for oid in primary_order:
            for item in src["primary_outcomes"][oid]["single_chemical_svyglm"]:
                rows.append(
                    [
                        "single_chem_svyglm_log2",
                        clabel,
                        oid,
                        item["chemical"],
                        item["n_domain"],
                        item["df"],
                        _fmt(item["beta_log2"]),
                        _fmt(item["se"]),
                        _fmt(item["ci_low"]),
                        _fmt(item["ci_high"]),
                        _fmt(item["p"]),
                        f"q_bh={_fmt(item['q_bh'])}",
                    ]
                )

    return _write_dual_table(
        repo / "tables",
        "TableS2",
        "Table S2. EXP-1 Sensitivity Analyses (Barr 2005, Censored MI m=20, Subgroups, Unbridged/Cycle Quartiles, 1A-ext) and Single-Chemical svyglm (log2) Estimates",
        "Sources: results/exp1_discovery_2015_2016_frozen.json and exp1_validation_2017_2018_oneshot.json.",
        cols,
        rows,
    )


def _build_tables3(repo: Path, d2: dict) -> dict[str, Any]:
    cols = [
        "section",
        "id_or_axis",
        "name_or_label",
        "family_or_genes",
        "casrn_or_assays",
        "n_tested",
        "n_active_raw_hitc90",
        "n_selective_z3",
        "n_burst_removed",
        "pct_burst_removed",
        "min_selective_ac50_um",
        "cytotox_lb_or_median_ac50_um",
        "converging_details",
    ]
    rows: list[list[Any]] = []
    tc = d2["toxcast_v43"]
    bf = tc["burst_filter_impact"]
    rows.append(
        [
            "Global_Summary",
            "ALL_AXES",
            "ToxCast invitrodb v4.3 receptor panel",
            "9_axes_31_tested_of_34",
            f"150_aeids (global_MAD={tc['global_mad_log10_um']:.4f})",
            bf["unique_chem_assay_pairs_tested"],
            bf["active_raw_hitc90"],
            bf["selective_z3_primary"],
            bf["burst_artifacts_removed"],
            _fmt(bf["pct_raw_hits_removed_by_burst_filter"], 2),
            MISSING_TOKEN,
            MISSING_TOKEN,
            f"canonical: {bf['canonical_subset_active_raw']}->{bf['canonical_subset_selective_z3']} ({bf['canonical_subset_burst_removed']} burst); hitc>=0.50: {bf['active_hitc50_sensitivity']}",
        ]
    )
    ice = tc["ice_v42_concordance"]
    cm = ice["confusion_matrix"]
    rows.append(
        [
            "ICE_v42_Concordance",
            "CROSS_VERSION",
            "NTP/NICEATM ICE invitroDB v4.2 overlap",
            "34_panel_chemicals",
            f"records={ice['invitrodb_v42_records']}",
            ice["overlapping_pairs_with_binary_call"],
            cm["tp"] + cm["fp"],
            cm["tp"],
            MISSING_TOKEN,
            f"agree={ice['percent_agreement']:.2f}%",
            f"kappa={ice['cohens_kappa']:.4f}",
            f"rho={ice['log10_ac50_spearman_rho']:.4f}",
            f"r={ice['log10_ac50_pearson_r']:.4f}; MAD={ice['log10_ac50_median_abs_diff']:.4f}; n_AC50={ice['concordant_active_ac50_pairs']}; TP={cm['tp']},FP={cm['fp']},FN={cm['fn']},TN={cm['tn']}",
        ]
    )

    for axis in ["ESR1", "ESR2", "AR", "PPARG", "PPARA", "PXR_CAR", "NFE2L2", "AHR", "THR"]:
        a = tc["by_receptor_axis"][axis]
        rows.append(
            [
                "By_Receptor_Axis",
                axis,
                a["label"],
                ",".join(a["genes"]),
                f"{a['n_assays_in_v43']} ({a['n_canonical_assays_in_v43']} canonical)",
                a["n_chem_assay_tested"],
                a["n_active_raw_hitc90"],
                a["n_selective_z3"],
                a["n_burst_removed"],
                _fmt(a["pct_burst_removed"], 2),
                _fmt(a.get("min_selective_ac50_um")),
                _fmt(a.get("median_selective_ac50_um")),
                f"{a['n_families_converging_selective']}/5 families ({','.join(a['selective_families'])}); {a['n_chemicals_selective_z3']} chems",
            ]
        )

    for c in tc["by_chemical"]:
        raw_h = c["n_active_raw_hitc90"]
        pct_b = (100.0 * c["n_burst_removed"] / raw_h) if raw_h > 0 else 0.0
        rows.append(
            [
                "By_Chemical",
                c["short_name"],
                c["name"],
                c["family"],
                f"{c['casrn']} / {c['dtxsid']}",
                c["n_assays_tested"],
                raw_h,
                c["n_selective_z3"],
                c["n_burst_removed"],
                _fmt(pct_b, 2),
                _fmt(c.get("min_selective_ac50_um")),
                _fmt(c.get("cytotox_lower_bound_um")),
                f"{c['n_selective_axes']} axes: {','.join(c['selective_axes']) if c['selective_axes'] else 'none'}",
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "TableS3",
        "Table S3. US EPA ToxCast/Tox21 invitrodb v4.3 Bioactivity, Cytotoxicity-Burst Filtering (Z >= 3.0), Per-Axis and Per-Chemical Summaries, and NTP ICE v4.2 Concordance",
        "Source: results/exp2_toxcast_ctd_convergence.json (invitrodb v4.3, Judson et al. 2016 Z-score filter).",
        cols,
        rows,
    )


def _build_tables4(repo: Path, d2: dict) -> dict[str, Any]:
    cols = [
        "section",
        "family_or_chem",
        "gene_or_tier",
        "pathway_module",
        "k_observed_or_day",
        "n_pool_or_conc_uM",
        "null_mean_or_log2fc",
        "null_sd_or_rho",
        "perm_z",
        "p_naive_or_welch",
        "q_bh_naive_or_welch",
        "p_perm_or_spearman",
        "q_bh_perm_or_spearman",
        "sig_status_note",
    ]
    rows: list[list[Any]] = []
    ctd = d2["ctd_human_9606"]
    for g in ctd["all_panel_16_genes"]:
        rows.append(
            [
                "CTD_AllPanel_16Genes",
                "ALL_34",
                g["gene_symbol"],
                g["pathway_module"],
                f"{g['k_observed_of_34']}/34",
                g["gene_total_chems_in_ctd"],
                _fmt(g["perm_null_mean"]),
                _fmt(g["perm_null_sd"]),
                _fmt(g["perm_z"]),
                _fmt(g["p_hypergeom"]),
                _fmt(g["q_bh_hypergeom"]),
                _fmt(g["p_perm"]),
                _fmt(g["q_bh_perm"]),
                f"naive={g['sig_hypergeom_fdr05']}; perm={g['sig_perm_fdr05']}; {g['n_families_hitting']}/5 fam",
            ]
        )

    for fg in ctd["family_x_gene_80_tests"]:
        rows.append(
            [
                "CTD_Family_x_Gene_80",
                fg["family"],
                fg["gene_symbol"],
                fg["pathway_module"],
                f"{fg['k_observed']}/{fg['n_family_chems_in_ctd']}",
                fg["gene_total_chems_in_ctd"],
                _fmt(fg["perm_null_mean"]),
                _fmt(fg["perm_null_sd"]),
                _fmt(fg["perm_z"]),
                _fmt(fg["p_hypergeom"]),
                _fmt(fg["q_bh_hypergeom"]),
                _fmt(fg["p_perm"]),
                _fmt(fg["q_bh_perm"]),
                f"naive={fg['sig_hypergeom_fdr05']}; perm={fg['sig_perm_fdr05']}; chems={','.join(fg['matched_chemicals'])}",
            ]
        )

    gse = d2["geo_transcriptomics"]["gse144775_3d_liver_spheroids_empirical"]
    for sc in gse["significant_contrasts"]:
        rows.append(
            [
                "GEO_GSE144775_Sig",
                sc["chemical"],
                sc["gene_symbol"],
                sc["pathway_module"],
                sc["day"],
                _fmt(sc["top_concentration_um"], 2),
                _fmt(sc["log2_fc_top_vs_dmso"]),
                _fmt(sc["spearman_dose_rho"]),
                MISSING_TOKEN,
                _fmt(sc["p_welch_top"]),
                _fmt(sc["q_bh_welch_top"]),
                _fmt(sc["p_spearman_dose"]),
                _fmt(sc["q_bh_spearman_dose"]),
                f"welch_sig={sc['sig_welch_fdr05']}; spearman_sig={sc['sig_spearman_fdr05']}; n={sc['n_top_conc']}v{sc['n_dmso']}",
            ]
        )

    ep = d2["h3k18la_epistemic_boundary"]
    for tier in ep["tiers"]:
        rows.append(
            [
                "Epistemic_Boundary",
                "H3K18la_contract",
                f"{tier['level']} {tier['label']}",
                "glycolytic_epigenetic",
                f"measured_nhanes={tier['measured_in_nhanes']}",
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                tier["permitted_claim"],
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "TableS4",
        "Table S4. CTD Human (TaxID:9606) Naive Hypergeometric vs. Degree-Preserving Curveball Permutations (10,000), GSE144775 Significant Contrasts, and H3K18la [P] Boundary",
        "Source: results/exp2_toxcast_ctd_convergence.json (CTD single-chemical TaxID:9606, 10,908 x 28,389 bipartite graph, 732,981 edges, 308,725 co-treatments excluded).",
        cols,
        rows,
    )


def _build_tables5(repo: Path, d3: dict) -> dict[str, Any]:
    cols = [
        "section",
        "entity",
        "family_or_group",
        "n_or_matrix",
        "param_a",
        "param_b",
        "p05",
        "p50_median",
        "p95",
        "pct_flag_a",
        "pct_flag_b",
        "note",
    ]
    rows: list[list[Any]] = []
    pool = d3["pooled_2015_2018"]

    # 20 chemicals EDI / C_plasma_free / HQ current & legacy
    for cname in sorted(pool["per_chemical_summary"].keys()):
        c = pool["per_chemical_summary"][cname]
        edi = c["edi_mg_kg_d"]
        cf = c["c_plasma_free_uM"]
        hqc = c["hq_current"]
        hql = c["hq_legacy"]
        rows.append(
            [
                "Per_Chemical_ReverseTK",
                cname,
                c["family"],
                f"n={edi['n']} ({c['matrix']})",
                f"f_up={_fmt(c['f_up_used'])}",
                f"f_free_iv={_fmt(c['armitage_f_free_iv'])}",
                _fmt(edi["p05"]),
                _fmt(edi["p50"]),
                _fmt(edi["p95"]),
                f"HQcur>=1: {c['pct_hq_current_ge_1']:.2f}%",
                f"HQleg>=1: {c['pct_hq_legacy_ge_1']:.2f}%",
                f"Cp_free p50={_fmt(cf['p50'])} uM; HQcur p50={_fmt(hqc['p50'])}; HQleg p50={_fmt(hql['p50'])}; HBGVcur={_fmt(c['hbgv_current_mg_kg_d'])}; HBGVleg={_fmt(c['hbgv_legacy_mg_kg_d'])}",
            ]
        )

    # Per receptor axis BER (primary vs Armitage)
    for mode_label, bdict in [
        ("Per_Axis_BER_Primary", pool["bioactivity_primary_selective_fup"]),
        ("Per_Axis_BER_Armitage", pool["bioactivity_armitage_free_media"]),
    ]:
        for axis in ["ESR1", "ESR2", "AR", "PPARG", "PPARA", "PXR_CAR", "NRF2", "NFE2L2", "AHR", "THR"]:
            if axis not in bdict["per_receptor_axis"]:
                continue
            a = bdict["per_receptor_axis"][axis]
            mb = a["min_ber"]
            rows.append(
                [
                    mode_label,
                    axis,
                    f"{a['n_active_chemicals']}_chems",
                    mb["n"],
                    f"CA/IA p50={_fmt(a['ca_over_ia_ratio_p50'])}",
                    f"MCR_bio p50={_fmt(a['mcr_bio']['p50'])}",
                    _fmt(mb["p05"], 2),
                    _fmt(mb["p50"], 2),
                    _fmt(mb["p95"], 2),
                    f"BER<100: {a['pct_ber_lt_100']:.2f}%",
                    f"BER<1000: {a['pct_ber_lt_1000']:.2f}%",
                    f"HI_CA p50={_fmt(a['hi_internal_ca']['p50'])}; E_IA p50={_fmt(a['e_ia']['p50'])}; theta p50={_fmt(a['theta_xeno']['p50'])}",
                ]
            )

    # Organ-specific mHI (current & legacy)
    reg = pool["regulatory_risk"]
    for mlabel, mkey in [("mHI_Organ_Current", "mhi_by_target_organ_current"), ("mHI_Organ_Legacy", "mhi_by_target_organ_legacy")]:
        for organ, od in reg[mkey].items():
            hd = od["hi_dist"]
            rows.append(
                [
                    mlabel,
                    organ,
                    f"{od['n_chemicals']}_chems",
                    od["n_valid"],
                    f"MCR p50={_fmt(od['mcr_dist']['p50'])}",
                    f"anyHQ>=1={od['pct_any_single_hq_ge_1']:.2f}%",
                    _fmt(hd["p05"]),
                    _fmt(hd["p50"]),
                    _fmt(hd["p95"]),
                    f"mHI>=1: {od['pct_hi_ge_1']:.2f}%",
                    f"Hidden: {od['pct_hidden_mixture_exceedance']:.2f}%",
                    ",".join(od["chemicals"]),
                ]
            )

    # 6-compartment Radau ODE verification (8 archetypes)
    for arch, od in d3["ode_pbtk_radau_verification"].items():
        sim = od["ode_simulation"]
        ana_diff = od.get("ode_vs_analytical_rel_diff")
        rows.append(
            [
                "ODE_Radau_6Comp",
                arch,
                "Radau_stiff",
                f"horizon={sim['horizon_h']:.0f}h",
                f"Vd={_fmt(sim['vd_effective_L'], 2)} L",
                f"f_abs={_fmt(sim['f_absorbed_gut'])}",
                f"Cp_tot={_fmt(sim['c_plasma_total_end_uM'])}",
                f"Cp_free={_fmt(sim['c_plasma_free_end_uM'])}",
                f"rel_MB_err={sim['max_rel_mass_balance_error']:.2e}",
                f"pass_1e-10={od['mass_balance_pass_1e_10']}",
                f"min_state={sim['min_state_nmol']:.1e}",
                f"adipose/plasma={_fmt(sim['adipose_to_plasma_ratio'])}"
                + (f"; ode_vs_ana={ana_diff:.2e}" if ana_diff is not None else ""),
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "TableS5",
        "Table S5. EXP-3 Per-Chemical Reverse Toxicokinetics (EDI, C_plasma,free, HQ), Per-Axis Internal BER & CA/IA, Organ-Specific mHI, and 6-Compartment Radau ODE Mass-Balance Verification",
        "Source: results/exp3_pbpk_ber_ablations.json (pooled NHANES 2015-2018).",
        cols,
        rows,
    )


def _build_tables6(repo: Path, d1: dict, v1: dict, d2: dict, d3: dict) -> dict[str, Any]:
    cols = [
        "section",
        "target_or_step",
        "parameter_or_path",
        "stat_a",
        "stat_b",
        "stat_c",
        "stat_d",
        "utc_or_note",
    ]
    rows: list[list[Any]] = []
    gsa = d3["global_sensitivity_analysis"]
    for out_key in ["log10_HI_internal_CA", "log10_HI_reg", "log10_theta_occ"]:
        sob = gsa["sobol"][out_key]
        prc = gsa["lhs_prcc"][out_key]
        for pname in sorted(sob.keys(), key=lambda x: -sob[x]["ST"]):
            s = sob[pname]
            p = prc[pname]
            rows.append(
                [
                    "Global_Sensitivity",
                    out_key,
                    pname,
                    f"S1={_fmt(s['S1'])}",
                    f"S1_ci={_fmt(s['S1_conf'])}",
                    f"ST={_fmt(s['ST'])}",
                    f"ST_ci={_fmt(s['ST_conf'])}",
                    f"LHS_PRCC={_fmt(p['prcc'])} (p={_fmt(p['p'])}); N_sobol={gsa['sobol_base_N']}, N_lhs={gsa['lhs_prcc_N']}",
                ]
            )

    # Clinical explanatory comparison in Validation [J]
    ce = d3["clinical_explanatory_comparison_validation_J"]
    for b_out, mmap in ce["binary_roc_auc"].items():
        for mname, mv in mmap.items():
            rows.append(
                [
                    "Clinical_Binary_AUC_J",
                    b_out,
                    mname,
                    f"AUC={_fmt(mv['weighted_auc_unadjusted'])}",
                    f"n={mv['n']}",
                    f"cases={mv['n_cases']}",
                    MISSING_TOKEN,
                    "Survey-weighted unadjusted ROC-AUC in Validation [J]",
                ]
            )
    for c_out, mmap in ce["continuous_models"].items():
        for mname, mv in mmap.items():
            rows.append(
                [
                    "Clinical_Continuous_J",
                    c_out,
                    mname,
                    f"beta={_fmt(mv['beta'])}",
                    f"se={_fmt(mv['se'])}",
                    f"p={_fmt(mv['p'])}",
                    f"dR2={_fmt(mv['delta_r2'])}",
                    f"dAIC={_fmt(mv['delta_aic'], 2)}; n={mv['n']}",
                ]
            )

    # Complete UTC chain & raw manifest provenance
    prereg = read_json_strict(repo / "preregistration" / "preregistration_protocol_v1.json")
    chain = [
        ("1_exp2_completed", "results/exp2_toxcast_ctd_convergence.json", d2["exp2_completed_utc"]),
        ("2_discovery_frozen", "results/exp1_discovery_2015_2016_frozen.json", d1["discovery_frozen_utc"]),
        ("3_preregistration_locked", "preregistration/preregistration_protocol_v1.json", prereg["preregistration_locked_utc"]),
        ("3b_lockfile", "preregistration/PREREGISTRATION_LOCK.sha256", prereg["preregistration_locked_utc"]),
        ("4_validation_ingest_start", "scripts/01c_ingest_and_eval_validation_2017_2018.py", v1["validation_ingest_start_utc"]),
        ("5_validation_raw_manifest", "data/curated/manifest_nhanes_validation_sha256.json", v1["validation_raw_manifest_utc"]),
        ("6_validation_oneshot_eval", "results/exp1_validation_2017_2018_oneshot.json", v1["validation_oneshot_eval_utc"]),
        ("7_exp3_eval", "results/exp3_pbpk_ber_ablations.json", d3["exp3_eval_utc"]),
    ]
    for step, rel, ts in chain:
        fp = repo / rel
        rows.append(
            [
                "UTC_Causal_Chain",
                step,
                rel,
                f"bytes={fp.stat().st_size}",
                f"sha256={sha256_file(fp)}",
                MISSING_TOKEN,
                MISSING_TOKEN,
                ts,
            ]
        )

    for mname in [
        "manifest_raw_exp2_sha256.json",
        "manifest_raw_exp3_sha256.json",
        "manifest_nhanes_discovery_sha256.json",
        "manifest_nhanes_ancillary_sha256.json",
        "manifest_nhanes_validation_sha256.json",
    ]:
        mp = repo / "data" / "curated" / mname
        md = read_json_strict(mp)
        ts = md.get("validation_raw_manifest_utc") or md.get("exp2_raw_manifest_utc") or md.get("generated_utc")
        rows.append(
            [
                "Raw_Data_Manifest",
                mname.replace("_sha256.json", ""),
                f"data/curated/{mname}",
                f"files={md['file_count']}",
                f"raw_bytes={md['total_bytes']}",
                f"merkle={md['catalog_merkle_sha256']}",
                f"file_sha256={sha256_file(mp)}",
                ts,
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "TableS6",
        "Table S6. Global Sensitivity Analysis (Sobol N=2,048 & LHS-PRCC N=2,000), Validation [J] Clinical Explanatory Comparison, and Cryptographic SHA-256 / UTC Provenance",
        "Sources: results/exp3_pbpk_ber_ablations.json, preregistration_protocol_v1.json, and data/curated/manifest_*_sha256.json.",
        cols,
        rows,
    )


def build_all_tables(repo: Path, *, only: set[str] | None = None) -> list[dict[str, Any]]:
    """Build publication tables (Table1-3, TableS1-6) in CSV + Markdown."""
    d1 = read_json_strict(repo / "results" / "exp1_discovery_2015_2016_frozen.json")
    v1 = read_json_strict(repo / "results" / "exp1_validation_2017_2018_oneshot.json")
    p1 = read_json_strict(repo / "results" / "exp1_pooled_and_ancillary.json")
    d2 = read_json_strict(repo / "results" / "exp2_toxcast_ctd_convergence.json")
    d3 = read_json_strict(repo / "results" / "exp3_pbpk_ber_ablations.json")

    builders = [
        ("Table1", lambda: _build_table1(repo, d1, v1, p1)),
        ("Table2", lambda: _build_table2(repo, d1, v1, p1)),
        ("Table3", lambda: _build_table3(repo, d3)),
        ("TableS1", lambda: _build_tables1(repo, d1, v1)),
        ("TableS2", lambda: _build_tables2(repo, d1, v1)),
        ("TableS3", lambda: _build_tables3(repo, d2)),
        ("TableS4", lambda: _build_tables4(repo, d2)),
        ("TableS5", lambda: _build_tables5(repo, d3)),
        ("TableS6", lambda: _build_tables6(repo, d1, v1, d2, d3)),
    ]
    if only is not None:
        unknown = only - {name for name, _ in builders}
        if unknown:
            raise ValueError(f"Unknown table name(s): {sorted(unknown)}")
    return [fn() for name, fn in builders if only is None or name in only]
