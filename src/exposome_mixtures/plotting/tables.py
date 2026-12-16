"""Deterministic publication table generators (CSV + Markdown + Online Resource 2 XLSX).

Produces ``Table1``-``Table3``, ``TableS1``-``TableS6``, and the consolidated
``tables/Supplementary_Tables_S1-S6.xlsx`` workbook with strict 1:1 traceability
to ``results/*.json`` and ``data/curated/*.json`` (v0.2.0), enforcing zero
non-finite tokens (no NaN / Inf) and zero Excel formula/error tokens.
"""

from __future__ import annotations

import csv
import io
import math
import re
import zipfile
from datetime import datetime
from pathlib import Path
from typing import Any

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

from exposome_mixtures.io_provenance import read_json_strict, sha256_file

MISSING_TOKEN = "NOT_AVAILABLE"
DETERMINISTIC_XLSX_DT = datetime(2026, 12, 10, 0, 0, 0)
ARTICLE_TITLE = (
    "In Vitro Bioassay Filtering, High-Throughput Toxicokinetics, and Cross-Cycle NHANES Evaluation "
    "of 27-Chemical Mixtures in Human Adults"
)
AUTHOR_NAME = "Jorge Luis Estrada-Cendón"  # corresponding author
AUTHOR_AFFILIATION = (
    "Academia de Histología, Faculty of Medicine, "
    "Benemérita Universidad Autónoma de Puebla (BUAP), Puebla, Mexico"
)
COAUTHOR_AFFILIATION = "Faculty of Medicine, Benemérita Universidad Autónoma de Puebla (BUAP), Puebla, Mexico"
AUTHORS_LINE = (
    "Jorge Luis Estrada-Cendón¹*, Aldo Cruz-Vázquez², Hiram Torres-Alva², "
    "Noelia Monserrat Méndez-García², Scarlett Castañeda-López²"
)
AFFILIATIONS_LINE = f"¹ {AUTHOR_AFFILIATION}; ² {COAUTHOR_AFFILIATION}"
AUTHOR_ORCID = "0009-0005-2096-7475"
ORCIDS_LINE = (
    "Jorge Luis Estrada-Cendón: https://orcid.org/0009-0005-2096-7475; "
    "Aldo Cruz-Vázquez: https://orcid.org/0009-0000-0058-4518; "
    "Hiram Torres-Alva: https://orcid.org/0009-0003-2481-1801; "
    "Noelia Monserrat Méndez-García: https://orcid.org/0009-0004-1200-3492; "
    "Scarlett Castañeda-López: https://orcid.org/0009-0004-0398-6941"
)
AUTHOR_EMAIL = "nodobioo@gmail.com"
TARGET_JOURNAL = "Archives of Toxicology"

STRICT_INT_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)$")
STRICT_FLOAT_RE = re.compile(r"^-?(?:0|[1-9][0-9]*)\.[0-9]+(?:[eE][+-]?[0-9]+)?$|^-?[1-9](?:\.[0-9]+)?[eE][+-]?[0-9]+$")
FORBIDDEN_NONFINITE = frozenset({"nan", "+nan", "-nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"})
EXCEL_ERROR_TOKENS = frozenset({"#NUM!", "#DIV/0!", "#VALUE!", "#NAME?", "#REF!", "#N/A"})

TABLES1_DTXSID_OVERRIDES: dict[str, tuple[str, str]] = {
    "sum_DMP": ("GROUP_DAP_DMP", "Nonspecific OP dialkyl methyl phosphate molar sum (DMP+DMTP+DMDTP); no single DTXSID"),
    "sum_DEP": ("GROUP_DAP_DEP", "Nonspecific OP dialkyl ethyl phosphate molar sum (DEP+DETP+DEDTP); no single DTXSID"),
    "OH_Imid": ("DTXSID5032442 (parent_ref)", "Parent-compound DTXSID reference (imidacloprid); urinary 5-OH-imidacloprid metabolite"),
    "N_des_Acet": ("DTXSID0034300 (parent_ref)", "Parent-compound DTXSID reference (acetamiprid); urinary N-desmethyl-acetamiprid metabolite"),
}

TABLES1_TITLE_MAP: dict[str, str] = {
    "TableS1": (
        "Table S1. Detection Screening (32 Core + 3 Extension Analytes), Side='left' Quartile Q0 Counts, "
        "and O'Brien-Standardized Weighted Exposure Distributions in NHANES 2015-2016 [I] and 2017-2018 [J]"
    ),
    "TableS2": (
        "Table S2. EXP-1 Global Multiplicity BH-FDR (m=17/18/20), Bootstrap t(df) & k/df Diagnostics, "
        "Sensitivity & Medication Analyses (1A/1C/1D), WQS/GP-KMR/ElasticNet, Binary 30-60% Analytes, "
        "1A-ext (+Glyphosate), Cohort Audits (PHAFSTHR, TCS, PAQ_L), and Single-Chemical svyglm (log2)"
    ),
    "TableS3": (
        "Table S3. US EPA ToxCast/Tox21 invitrodb v4.3 Bioactivity, Cytotoxicity-Burst Filtering (Z >= 3.0), "
        "Selectivity Quality Audit (Default 1000 uM, Species, Analytical QC, Replicates, Direction), "
        "Per-Axis and Per-Chemical Summaries, and NTP ICE v4.2 Concordance"
    ),
    "TableS4": (
        "Table S4. CTD Human (TaxID:9606) Curveball MCMC Diagnostics (ESS = 3,660.2), HIF1A Depletion, "
        "BPF MeSH Merge Note, Naive vs. 10,000 Curveball Permutations, GSE144775 Design & Contrasts, "
        "and Empirical H3K18la [P] Epistemic Boundary"
    ),
    "TableS5": (
        "Table S5. EXP-3 Tier-2 Target-Organ mHI, Tier-0 Authoritative-16 / Systemic-Calibrated / "
        "Conservative-Screening HI_reg, Counterfactuals, Per-Chemical Reverse TK, Per-Axis Internal BER, "
        "ToxCast Subset Sensitivities, and 6-Compartment Radau ODE Mass-Balance Verification"
    ),
    "TableS6": (
        "Table S6. 15-Parameter Global Sensitivity Analysis (log10-uniform Sobol N=2,048 & LHS-PRCC N=2,000), "
        "Multi-Axis Bliss E_IA Verification, Validation [J] Clinical Comparison (with m=30 BH-FDR q-values), "
        "and Cryptographic SHA-256 / UTC Provenance (30-File Lock)"
    ),
}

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
    "log_homair": "log(HOMA-IR, fasting 8-24 h)",
    "log_alt": "log(ALT, U/L)",
    "log_ggt": "log(GGT, U/L)",
    "non_hdl": "Non-HDL Cholesterol (mg/dL)",
    "tc": "Total Cholesterol (mg/dL)",
    "hdl": "HDL Cholesterol (mg/dL)",
    "height_cm": "Adult Standing Height (cm, negative control)",
    "log_ast": "log(AST, U/L, secondary)",
    "log_tg": "log(Triglycerides, mg/dL, secondary)",
    "tc_hdl_ratio": "TC:HDL Ratio (secondary)",
    "ft3_ft4_ratio": "Free T3:T4 Ratio ((pg/mL)/(ng/dL))",
    "ft4": "Free T4 (ng/dL)",
    "ft3": "Free T3 (pg/mL)",
    "log_tsh": "log(TSH, ln(mIU/L))",
    "tt4": "Total T4 (ug/dL)",
}


def _fmt(val: Any, digits: int = 4) -> str:
    """Format a scalar cleanly while forbidding NaN/Inf and unsigned zero rounding."""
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
        min_fixed = max(1e-4, 0.5 * (10.0 ** (-digits)))
        if av < min_fixed or av >= 1e7:
            return f"{val:.3e}"
        rendered = f"{val:.{digits}f}"
        if float(rendered) == 0.0:
            return f"{val:.3e}"
        return rendered
    text = str(val).replace("\n", " ").replace("\r", " ").strip()
    if text.lower() in FORBIDDEN_NONFINITE:
        raise ValueError(f"Forbidden non-finite string token encountered: {val!r}")
    return text


def _fmt_ci_bound(val: Any, digits: int = 4) -> str:
    """Format CI bounds to at least 4 dp, escalating to scientific notation so nonzero bounds stay signed."""
    if isinstance(val, float) and val != 0.0 and abs(val) < 0.005:
        return _fmt(val, digits=max(digits, 4))
    return _fmt(val, digits=digits)


def _fmt_sci(val: Any, sig: int = 3) -> str:
    """Format strictly positive/nonzero small floats in scientific notation."""
    if val is None:
        return MISSING_TOKEN
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"Non-finite float encountered: {val!r}")
    if fval == 0.0:
        return "0.0"
    return f"{fval:.{sig}e}"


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
    str_rows = [[_fmt(cell) for cell in r] for r in rows]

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
        ("fasting_subcohort_wt_pos_8_24h", "Fasting 8-24 h subcohort (dom_fast: WTSAF2YR > 0, HOMA-IR)"),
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

    pha_d = d1["phafsthr_merge_audit"]
    pha_v = v1["phafsthr_merge_audit"]
    rows.append(
        [
            "Data_Audit",
            "Missing fasting hours (PHAFSTHR, FASTQX precedence)",
            f"{pha_d['dom_1a_fasting_hr_missing']}/{pha_d['dom_1a_n']} ({pha_d['dom_1a_fasting_hr_pct_missing']:.1f}%)",
            f"{pha_v['dom_1a_fasting_hr_missing']}/{pha_v['dom_1a_n']} ({pha_v['dom_1a_fasting_hr_pct_missing']:.1f}%)",
            f"0/{pha_d['dom_1a_n'] + pha_v['dom_1a_n']} (0.0%)",
            f"FASTQX coalesced over INS_I (non-null [I]: {pha_d['prior_non_null']} -> {pha_d['coalesced_non_null']})",
        ]
    )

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
        ("age", "Age (years)", 2, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("sex_female", "Female proportion", 4, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("pir", "Family income-to-poverty ratio (PIR)", 2, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("bmi", "Body mass index (kg/m^2)", 2, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("egfr", "eGFR (CKD-EPI, mL/min/1.73 m^2)", 2, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("ucr_mg_dl", "Urinary creatinine (mg/dL)", 2, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("height_cm", "Standing height (cm, negative control)", 2, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("hscrp", "hs-CRP (mg/L, Deming-bridged)", 2, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        (
            "homair",
            "HOMA-IR (dom_fast: 8-24 h fasting, WTSB weight)",
            3,
            (
                f"Strictly restricted to dom_fast (8-24 h fasting & WTSAF2YR>0; "
                f"unfiltered all-available n excluded: [I]={dem_d['homair_all_available_unfiltered_n']}, "
                f"[J]={dem_v['homair_all_available_unfiltered_n']}, "
                f"Pool={dem_p['homair_all_available_unfiltered_n']})"
            ),
        ),
        (
            "homair_wtsaf2yr",
            "HOMA-IR (dom_fast: 8-24 h fasting, WTSAF weight)",
            3,
            "Sensitivity weighting using fasting-subsample weight WTSAF2YR (pooled WTSAF4YR = WTSAF2YR/2)",
        ),
        ("log_alt", "log(ALT, U/L, Deming-bridged)", 4, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("log_ggt", "log(GGT, U/L, Deming-bridged)", 4, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
        ("non_hdl", "Non-HDL cholesterol (mg/dL)", 2, "Taylor-linearized survey mean +/- SE (WTSB2YR/4YR)"),
    ]
    for key, label, dec, note in cont_items:

        def fmt_ms(dem: dict, k: str = key, d: int = dec) -> str:
            s = dem[k]
            return f"{s['mean']:.{d}f} +/- {s['se']:.{d}f} (n={s['n']})"

        rows.append(["Weighted_Mean_SE", label, fmt_ms(dem_d), fmt_ms(dem_v), fmt_ms(dem_p), note])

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

    c1b = p1["cohort_1B_2013_2018_edc"]
    c1c = p1["cohort_1C_2011_2012_thyroid"]
    c1d = p1["cohort_1D_2021_2023_pfas"]
    ext_d = d1["extension_7panel_1A_ext"]
    ext_v = v1["extension_7panel_1A_ext"]
    n_ext_d = ext_d.get("n_adults_glyphosate_overlap", ext_d["n_adults_7panel_overlap"])
    n_ext_v = ext_v.get("n_adults_glyphosate_overlap", ext_v["n_adults_7panel_overlap"])
    paq_l = c1d["paq_l_summary"]
    rows.extend(
        [
            [
                "Extension_1A_ext",
                "Glyphosate extension (+SSGLYP, WTSSGL2Y > 0) complete adults",
                str(n_ext_d),
                str(n_ext_v),
                str(n_ext_d + n_ext_v),
                (
                    f"Glyphosate >=60% LOD added (28 analytes); legacy +SSNEON (WTSSBI2Y>0) overlap "
                    f"[I] n={ext_d['n_adults_legacy_7panel_with_neon_overlap']}"
                ),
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
                f"Pre-excl >=20y n={c1c['n_subsample_a_adults_20plus']}; {len(c1c['selected_analytes'])} analytes; 5 thyroid endpoints; WTSA2YR",
            ],
            [
                "Ancillary_1D",
                "Cohort 1D (2021-2023 [L] contemporary PFAS)",
                MISSING_TOKEN,
                MISSING_TOKEN,
                str(c1d["n_complete_adults"]),
                (
                    f"12+ wt>0 n={c1d['n_pfas_12plus_wt_pos']}; fasting n={c1d['n_fasting_complete_adults']}; "
                    f"{len(c1d['selected_pfas_analytes'])} PFAS; PAQ_L var={paq_l['variance']:.4f} "
                    f"({paq_l['pct_nonzero']:.1f}% nonzero); WTSPF2YR"
                ),
            ],
        ]
    )

    return _write_dual_table(
        repo / "tables",
        "Table1",
        "Table 1. Survey-Weighted Demographic, Clinical, and Cohort-Attrition Characteristics Across Primary NHANES 2015-2018 and Ancillary Cohorts (EXP-1, v0.2.0)",
        (
            "Sources: results/exp1_discovery_2015_2016_frozen.json, exp1_validation_2017_2018_oneshot.json, "
            "and exp1_pooled_and_ancillary.json (v0.2.0, SEED=20261208). Footnote: HOMA-IR means are restricted "
            "strictly to dom_fast (8-24 h fasting with WTSAF2YR > 0: [I] n=698, [J] n=704, Pooled n=1,402) "
            "with PHAFSTHR coalesced using FASTQX precedence (0.0% missing in [I] and [J])."
        ),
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

    def _boot_kdf_note(q: dict, prefix: str = "", suffix: str = "") -> str:
        parts: list[str] = []
        if prefix:
            parts.append(prefix)
        if "p_boot" in q:
            bt = q.get("ci95_boot_t_df")
            bt_str = f"[{_fmt_ci_bound(bt[0])}, {_fmt_ci_bound(bt[1])}]" if isinstance(bt, list) and len(bt) == 2 else MISSING_TOKEN
            parts.append(f"p_boot={_fmt(q['p_boot'])}; boot_t_CI={bt_str}")
        if "k_params_total" in q and "df" in q:
            parts.append(f"k/df={q['k_params_total']}/{q['df']} ({q['k_over_df_ratio']:.2f})")
        if "r2_weighted" in q:
            parts.append(f"R2={_fmt(q['r2_weighted'])}")
        if suffix:
            parts.append(suffix)
        return "; ".join(parts)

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
                _fmt_ci_bound(q["ci95_taylor"][0]),
                _fmt_ci_bound(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh_primary5"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                _boot_kdf_note(q),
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
                    _fmt_ci_bound(w["beta_emp_ci95"][0]),
                    _fmt_ci_bound(w["beta_emp_ci95"][1]),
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
                _fmt_ci_bound(s["ci95_taylor"][0]),
                _fmt_ci_bound(s["ci95_taylor"][1]),
                _fmt(s["p_taylor"]),
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"role={s['role']}",
            ]
        )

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
                _fmt_ci_bound(q["ci95_taylor"][0]),
                _fmt_ci_bound(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh_primary5"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                _boot_kdf_note(q, prefix=f"same_sign={vo['same_sign_psi']}"),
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
                _fmt_ci_bound(fq["ci95"][0]),
                _fmt_ci_bound(fq["ci95"][1]),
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
                    _fmt_ci_bound(fw["ci95"][0]),
                    _fmt_ci_bound(fw["ci95"][1]),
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
                _fmt_ci_bound(s["ci95_taylor"][0]),
                _fmt_ci_bound(s["ci95_taylor"][1]),
                _fmt(s["p_taylor"]),
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"role={s['role']}",
            ]
        )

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
                _fmt_ci_bound(q["ci95_taylor"][0]),
                _fmt_ci_bound(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh_primary5"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                _boot_kdf_note(q, suffix="WTSB4YR"),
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
            _fmt_ci_bound(nc["ci95_taylor"][0]),
            _fmt_ci_bound(nc["ci95_taylor"][1]),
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
                        _fmt_ci_bound(bc["ci95_taylor"][0]),
                        _fmt_ci_bound(bc["ci95_taylor"][1]),
                        _fmt(bc["p_taylor"]),
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        ",".join(chems_list),
                    ]
                )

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
                _fmt_ci_bound(q["ci95_taylor"][0]),
                _fmt_ci_bound(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q["q_bh"]),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                "WTSB6YR; no pesticides/hs-CRP",
            ]
        )

    c1c = p1["cohort_1C_2011_2012_thyroid"]
    c1c_units = c1c.get("endpoint_units", {})
    for oid in ["ft3_ft4_ratio", "ft4", "ft3", "log_tsh", "tt4"]:
        if oid not in c1c["outcomes"]:
            continue
        q = c1c["outcomes"][oid]["qgcomp"]
        unit_str = c1c_units.get(oid, "")
        q3_str = f"q_bh_thyroid3={_fmt(q['q_bh_thyroid3'])}" if "q_bh_thyroid3" in q else "expanded_thyroid_panel"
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
                _fmt_ci_bound(q["ci95_taylor"][0]),
                _fmt_ci_bound(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q.get("q_bh_thyroid5", q.get("q_bh_thyroid3"))),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                _boot_kdf_note(q, prefix=f"unit={unit_str}; {q3_str}", suffix="Subsample A WTSA2YR; q_bh=thyroid5"),
            ]
        )

    c1d = p1["cohort_1D_2021_2023_pfas"]
    for oid in ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl", "tc", "hdl"]:
        if oid not in c1d["outcomes"]:
            continue
        q = c1d["outcomes"][oid]["qgcomp"]
        q_col = q["q_bh_primary5"] if "q_bh_primary5" in q else q["q_bh_all7"]
        q_note = (
            f"q_bh=primary5; q_bh_all7={_fmt(q['q_bh_all7'])}"
            if "q_bh_primary5" in q
            else "lipid_comparator; q_bh=all7"
        )
        rows.append(
            [
                "Ancillary_1D_2021_2023_PFAS",
                "qgcomp_taylor",
                f"{len(c1d['selected_pfas_analytes'])}_pfas_analytes",
                oid,
                OUTCOME_LABELS[oid],
                q["n_domain"],
                q["df"],
                _fmt(q["psi"]),
                _fmt(q["se_taylor"]),
                _fmt_ci_bound(q["ci95_taylor"][0]),
                _fmt_ci_bound(q["ci95_taylor"][1]),
                _fmt(q["p_taylor"]),
                _fmt(q_col),
                _fmt(q["pos_psi"]),
                _fmt(q["neg_psi"]),
                _boot_kdf_note(q, prefix=q_note, suffix="WTSPF2YR; PAQ_L var=8.0378"),
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "Table2",
        "Table 2. Master NHANES Mixture-Model Associations (Discovery 2015-2016, One-Shot Validation 2017-2018, Pooled 2015-2018, By-Class, and Ancillary Cohorts 1B-1D, v0.2.0)",
        (
            "Sources: results/exp1_discovery_2015_2016_frozen.json, exp1_validation_2017_2018_oneshot.json, "
            "and exp1_pooled_and_ancillary.json (v0.2.0). Taylor-linearized survey inference with 4-decimal "
            "precision (scientific notation if |x| < 1e-4) so near-zero confidence bounds retain exact sign. "
            "See Table S2 for global BH-FDR (m=17/18/20), WQS refits, ARD GP-KMR, ElasticNet, binary 30-60% "
            "analytes, medication exclusions, and covariate sensitivities."
        ),
        cols,
        rows,
    )


def _reg_row(ds_label: str, block: str, label: str, r: dict, metric: str = "HI_reg", extra: str = "") -> list[Any]:
    hd = r["hi_dist"]
    md = r["mcr_dist"]
    top_shares = sorted(r.get("mean_weighted_hi_share_top8", {}).items(), key=lambda x: -x[1])[:4]
    top_str = "; ".join(f"{k}:{v * 100:.1f}%" for k, v in top_shares)
    note_parts = [f"anyHQ>=1={r['pct_any_single_hq_ge_1']:.2f}%", f"med_MCR={md['p50']:.2f}"]
    if top_str:
        note_parts.append(top_str)
    if extra:
        note_parts.append(extra)
    return [
        ds_label,
        block,
        label,
        r["n_valid"],
        r["n_chemicals"],
        metric,
        _fmt(hd["p05"]),
        _fmt(hd["p25"]),
        _fmt(hd["p50"]),
        _fmt(hd["p75"]),
        _fmt(hd["p95"]),
        f"{metric}>=1: {r['pct_hi_ge_1']:.2f}% (SE {r['pct_hi_ge_1_se']:.2f}%)",
        f"Hidden: {r['pct_hidden_mixture_exceedance']:.2f}% (SE {r['pct_hidden_mixture_exceedance_se']:.2f}%)",
        "; ".join(note_parts),
    ]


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
    organ_order = [
        "immune",
        "endocrine_thyroid",
        "metabolic",
        "metabolic_excl_chlorpyrifos_ache",
        "hepatic",
        "neurological",
    ]
    sf_specs = [
        ("bp3_fue_sys_010_only", "Legacy CF: BP3 systemic F_ue = 0.10 only"),
        ("bp3_hbgv_0679_at_fue001_only", "Legacy CF: BP3 SCCS 0.679 at F_ue = 0.01 only"),
        ("bp3_sccs_0679_only", "Legacy CF: BP3 F_ue = 0.10 + SCCS 0.679 only"),
        ("leave_bp3_out", "Legacy CF: Leave-BP3-out (19 chem)"),
        ("tcpy_50pct_preformed_only", "Legacy CF: 50% preformed environmental TCPy only"),
        ("epa2016_pfas_2e5_only", "Legacy CF: EPA 2016 PFAS RfD 2e-5 mg/kg/d only"),
        ("epa2016_plus_bp3_0679_plus_tcpy_50pct", "Legacy CF: Combined (EPA 2016 PFAS + BP3 SCCS + 50% TCPy)"),
        ("jurisdiction_us_only", "Jurisdiction-stratified Current: US-only HBGVs"),
        ("jurisdiction_eu_only", "Jurisdiction-stratified Current: EU-only HBGVs"),
        ("jurisdiction_eu_only_with_pfas_sum4", "Jurisdiction-stratified Current: EU-only + EFSA Sum4 PFAS"),
    ]
    subset_specs = [
        ("human_only", "ToxCast subset: Human-only assays", "Excludes 9 non-human selective pairs"),
        ("analytical_qc_pass", "ToxCast subset: Analytical QC = pass only", "Excludes 30 PFAS caution + 7 PFHxS not_assessed"),
        ("ice_flags_le_2", "ToxCast subset: ICE v4.2 flags <= 2", "Max observed flag count = 2 (matches primary)"),
        ("median_hitc_ge_090", "ToxCast subset: Multi-sample median hitc >= 0.90", "Excludes discordant spid hits below 0.90 median"),
        ("agonist_gain_only", "ToxCast subset: Agonist / gain direction only", "Stratified directional sensitivity"),
        ("antagonist_loss_only", "ToxCast subset: Antagonist / loss direction only", "Stratified directional sensitivity"),
        (
            "empirical_cytotox_only",
            "ToxCast subset: Empirical cytotox LB < 1,000 uM only",
            "Caveat: MEHP drops out (default 1,000 uM, nhit=3/87), allowing parent DEHP (PXR_CAR) to re-enter under DEHP/MEHP deduplication",
        ),
    ]

    for ds_key, ds_label in [
        ("pooled_2015_2018", "Pooled_2015_2018"),
        ("discovery_2015_2016", "Discovery_2015_2016_I"),
        ("validation_2017_2018", "Validation_2017_2018_J"),
    ]:
        blk = d3[ds_key]
        reg = blk["regulatory_risk"]

        # Tier-2 target-organ mHI elevated to first-class primary mechanistic regulatory rows (B-C1)
        for organ in organ_order:
            od = reg["mhi_by_target_organ_legacy"][organ]
            rows.append(
                _reg_row(
                    ds_label,
                    "Tier2_Organ_mHI_Legacy",
                    f"Target-organ mHI Legacy: {organ}",
                    od,
                    metric="mHI",
                    extra=f"chems={','.join(od['chemicals'])}",
                )
            )
        for organ in organ_order:
            od = reg["mhi_by_target_organ_current"][organ]
            rows.append(
                _reg_row(
                    ds_label,
                    "Tier2_Organ_mHI_Current",
                    f"Target-organ mHI Current 2023-2025: {organ}",
                    od,
                    metric="mHI",
                    extra=f"chems={','.join(od['chemicals'])}",
                )
            )

        # Tier-0 Authoritative-16, Full-20 Systemic-Calibrated, and Full-20 Conservative Screening (B-C1/B-C2)
        t_auth = reg["tier0_authoritative_only"]
        excl_str = "excl=" + ",".join(t_auth["excluded_screening_or_proxy"])
        rows.append(_reg_row(ds_label, "Tier0_Authoritative16_HI", "Authoritative-16 Current 2023-2025 (US/EU HBGVs)", t_auth["current"], extra=excl_str))
        rows.append(_reg_row(ds_label, "Tier0_Authoritative16_HI", "Authoritative-16 Legacy (ATSDR 2021 PFAS)", t_auth["legacy_atsdr2021"], extra=excl_str))
        rows.append(_reg_row(ds_label, "Tier0_Authoritative16_HI", "Authoritative-16 Legacy (EPA 2016 PFAS 2e-5)", t_auth["legacy_epa2016_pfas_2e5"], extra=excl_str))

        t_sys = reg["tier0_full20_systemic_calibrated"]
        rows.append(_reg_row(ds_label, "Tier0_Full20_Systemic_HI", "Full-20 Systemic-Calibrated Current (BP3 F_ue=0.10, SCCS 0.679, 50% TCPy)", t_sys["current"], extra=t_sys["note"]))
        rows.append(_reg_row(ds_label, "Tier0_Full20_Systemic_HI", "Full-20 Systemic-Calibrated Legacy (BP3 F_ue=0.10, SCCS 0.679, 50% TCPy)", t_sys["legacy"], extra=t_sys["note"]))

        t_con = reg["tier0_full20_conservative_screening"]
        rows.append(_reg_row(ds_label, "Tier0_Full20_Conservative_HI", "Full-20 Conservative Screening Current (BP3 F_ue=0.01, 0.10, 100% TCPy)", t_con["current"], extra=t_con["note"]))
        rows.append(_reg_row(ds_label, "Tier0_Full20_Conservative_HI", "Full-20 Conservative Screening Legacy (BP3 F_ue=0.01, 0.10, 100% TCPy)", t_con["legacy"], extra=t_con["note"]))

        rows.append(_reg_row(ds_label, "Regulatory_Subgroup_HI", "Current excl. PFAS & BPA (14 chem)", reg["current_excl_pfas_and_bpa"]))
        rows.append(_reg_row(ds_label, "Regulatory_Subgroup_HI", "Legacy PFAS only (5 chem, ATSDR 2021)", reg["legacy_pfas_only"]))

        # Single-factor legacy counterfactuals, jurisdiction stratification, and CPF FQPA cPAD females 20-49
        sf = reg["single_factor_counterfactuals_legacy"]
        for skey, slabel in sf_specs:
            blk_name = "Jurisdiction_HI_Current" if skey.startswith("jurisdiction_") else "Counterfactual_HI_Legacy"
            rows.append(_reg_row(ds_label, blk_name, slabel, sf[skey]))
        cpf = sf["chlorpyrifos_fqpa_cpad_3e5_females_20_49"]
        for hkey, pkey, clbl in [
            ("parent_100pct_tcpy_hq", "parent_100pct_tcpy_pct_ge_1", "CPF FQPA cPAD 3e-5 mg/kg/d (females 20-49 y, 100% parent TCPy)"),
            ("preformed_50pct_tcpy_hq", "preformed_50pct_tcpy_pct_ge_1", "CPF FQPA cPAD 3e-5 mg/kg/d (females 20-49 y, 50% preformed TCPy)"),
        ]:
            hd = cpf[hkey]
            rows.append(
                [
                    ds_label,
                    "Counterfactual_Subpop_HQ",
                    clbl,
                    cpf["n_valid_females_20_49"],
                    1,
                    "HQ_single",
                    _fmt(hd["p05"]),
                    _fmt(hd["p25"]),
                    _fmt(hd["p50"]),
                    _fmt(hd["p75"]),
                    _fmt(hd["p95"]),
                    f"HQ>=1: {cpf[pkey]:.2f}%",
                    MISSING_TOKEN,
                    f"EPA FQPA 10x cPAD={cpf['cpad_mg_kg_d']:.1e} mg/kg/d",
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
                "DEHP+DBP+BBzP+DiNP RPFs (strict complete-case; excludes DiBP)",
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

        # Panel B: Bioactivity BER, TK sensitivities, and Ablations A1-A3
        ab = blk["ablations"]
        mono = blk["a3_monotonicity_check"]
        ahr_a1 = ab["A1_arnt_competition_ON"]["per_receptor_axis"]["AHR"]
        bio_scenarios = [
            (
                "Primary systemic: Z>=3, BP3 F_ue=0.10, f_up>=1e-4, DuBois BSA eGFR, min(AC50)",
                blk["bioactivity_primary_selective_fup"],
                "Baseline systemic IVIVE (ARNT OFF)",
            ),
            (
                "Sensitivity: Complete-20 participants only",
                blk["bioactivity_complete20_n3095"],
                "Common complete-case denominator with full-20 HI_reg",
            ),
            (
                "Sensitivity: BP3 conservative F_ue = 0.01",
                blk["bioactivity_bp3_conservative_fue001"],
                "Applied-dermal BP3 excretion fraction",
            ),
            (
                "Sensitivity: Leave-BP3-out (19 chem)",
                blk["bioactivity_leave_bp3_out"],
                "Removes oxybenzone from internal mixture BER",
            ),
            (
                "Sensitivity: Armitage 96-well free in-vitro media",
                blk["bioactivity_armitage_free_media"],
                "In-vitro lipid/protein partitioning (96-well)",
            ),
            (
                "Sensitivity: Ionized Tox21 1536-well free media",
                blk["bioactivity_ionized_tox21_1536well"],
                "Henderson-Hasselbalch ionized media partitioning (1536-well)",
            ),
            (
                "Sensitivity: Phenols F_gut = 0.02 (first-pass)",
                blk["bioactivity_phenols_fgut_002"],
                "Extensive intestinal/hepatic glucuronidation sensitivity",
            ),
            (
                "Ablation A1: ARNT competition ON (Z>=3, f_up)",
                ab["A1_arnt_competition_ON"],
                f"AHR d(HIF1a:ARNT) p50={ahr_a1['arnt_hif_frac_delta_p50']:.2e}; p95={ahr_a1['arnt_hif_frac_delta_p95']:.2e}",
            ),
            (
                "Ablation A2: No albumin binding (f_up = 1.0, floored)",
                ab["A2_no_albumin_binding_fup_1"],
                "Total plasma (f_up>=1e-4 floor) vs nominal AC50",
            ),
            (
                "Ablation A2b: No albumin binding (f_up = 1.0, unfloored)",
                ab["A2b_unfloored_fup_no_binding"],
                "Unfloored httk f_up (BBzP top driver)",
            ),
            (
                "Ablation A3a: Unfiltered cytotox burst (raw, f_up)",
                ab["A3_unfiltered_cytotox_burst_fup"],
                (
                    f"Includes 49 burst-flagged pairs; monotone min(AC50): "
                    f"{mono['n_potency_inversions']} potency / {mono['n_participant_ber_inversions']} BER inversions"
                ),
            ),
            (
                "Ablation A3b: Unfiltered burst + f_up = 1.0 (floored)",
                ab["A3_unfiltered_cytotox_burst_no_fup"],
                "Unfiltered nominal AC50 vs total plasma",
            ),
        ]
        for slabel, sdict, snote in bio_scenarios:
            gb = sdict["global_min_ber"]
            hi_c = sdict["sum_hi_internal_ca_all_axes"]
            e_ia = sdict.get("global_e_ia_bliss_all_axes")
            top0 = sdict["top8_median_ber_drivers"][0]
            eia_str = f"; Bliss E_IA p50={_fmt(e_ia['p50'])}" if e_ia else ""
            top_str = f"; top={top0['chemical']} {top0['critical_axis']} ({top0['median_ber']:,.1f})"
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
                    f"sum_HI_CA p50={_fmt(hi_c['p50'])}{eia_str}{top_str}; {snote}",
                ]
            )

        tcs = blk["toxcast_subset_sensitivities"]
        for skey, slabel, snote in subset_specs:
            sd = tcs[skey]
            gb = sd["global_min_ber"]
            top0 = sd["top8_median_ber_drivers"][0]
            rows.append(
                [
                    ds_label,
                    "Bioactivity_ToxCast_Subset",
                    slabel,
                    gb["n"],
                    sd["total_active_chem_axis_pairs"],
                    "global_min_BER",
                    _fmt(gb["p05"], 2),
                    _fmt(gb["p25"], 2),
                    _fmt(gb["p50"], 2),
                    _fmt(gb["p75"], 2),
                    _fmt(gb["p95"], 2),
                    f"BER<100: {sd['pct_global_ber_lt_100']:.2f}%",
                    f"BER<1000: {sd['pct_global_ber_lt_1000']:.2f}%",
                    f"top={top0['chemical']} {top0['critical_axis']} ({top0['median_ber']:,.1f}); rows={sd['n_rows_input']}; {snote}",
                ]
            )

        rows.append(
            [
                ds_label,
                "Ablation_A4_Delta",
                "Full-20 Conservative: Current 2023-2025 minus Legacy",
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
        d_auth_hid = t_auth["current"]["pct_hidden_mixture_exceedance"] - t_auth["legacy_atsdr2021"]["pct_hidden_mixture_exceedance"]
        rows.append(
            [
                ds_label,
                "Ablation_A4_Delta",
                "Authoritative-16: Current 2023-2025 minus Legacy ATSDR 2021",
                t_auth["current"]["n_valid"],
                t_auth["n_authoritative_chemicals"],
                "delta_pct_points",
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"d(HI>=1): {ab['A4_authoritative16_current_vs_legacy_delta_pct_hi_ge_1']:+.2f} pp",
                f"d(Hidden): {d_auth_hid:+.2f} pp",
                "Restricted to 16 authoritative US/EU HBGVs (excl. BPS, BP3, PPB, DiBP)",
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "Table3",
        "Table 3. Target-Organ mHI (Tier-2), Tier-0 Regulatory HI_reg (Authoritative-16, Systemic-Calibrated, Conservative-Screening), Counterfactuals, Systemic Bioactivity BER, Ablations A1-A4, and ToxCast Subset Sensitivities (EXP-3, v0.2.0)",
        (
            "Source: results/exp3_pbpk_ber_ablations.json (v0.2.0; httk v3.0.0 + published PFAS renal/enterohepatic "
            "clearance, SEED=20261208). EFSA 2019 4-phthalate group TDI uses DEHP+DBP+BBzP+DiNP RPFs (strict complete-case; "
            "pooled n=3,357). Primary bioactivity BER uses systemic BP3 F_ue=0.10, f_up>=1e-4 floor, DuBois BSA de-indexed eGFR, "
            "and strictly monotone min(AC50) aggregation (0 potency / 0 BER inversions in A3). Footnote for empirical_cytotox_only: "
            "MEHP carries an EPA tcplCytoPt default 1,000 uM cytotoxicity placeholder (nhit=3/87) and drops out under strict "
            "empirical filtering, allowing parent DEHP (PXR_CAR, median BER=1,549.9) to re-enter under DEHP/MEHP deduplication."
        ),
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
        "identifier_and_quartile_note",
    ]
    det_v_map = {x["id"]: x for x in v1["detection_screening_core"]}
    exp_d_map = {x["id"]: x for x in d1["exposure_descriptives_obrien"]}
    exp_v_map = {x["id"]: x for x in v1["exposure_descriptives_obrien"]}
    core_set = set(d1["frozen_core_analytes"])
    bin_set = set(d1["binary_sensitivity_analytes_30_60pct"])
    qob_i = d1.get("quartile_bin_counts_obrien", {})
    qob_j = v1.get("quartile_bin_counts_obrien", {})
    qraw_i = d1.get("quartile_bin_counts_raw", {})
    qraw_j = v1.get("quartile_bin_counts_raw", {})

    def _q0(qmap: dict, aid: str) -> int | None:
        entry = qmap.get(aid)
        if isinstance(entry, list) and entry:
            return int(entry[0])
        if isinstance(entry, dict):
            for k in ("0", "Q0", 0):
                if k in entry:
                    return int(entry[k])
        return None

    rows: list[list[Any]] = []
    for item in d1["detection_screening_core"]:
        aid = item["id"]
        dv = det_v_map.get(aid, {})
        ed = exp_d_map.get(aid)
        ev = exp_v_map.get(aid)
        status = "core_continuous" if aid in core_set else ("binary_30_60pct" if aid in bin_set else "excluded_lt30pct")
        dtx_disp, id_note = TABLES1_DTXSID_OVERRIDES.get(aid, (item["dtxsid"], ""))
        notes: list[str] = []
        if id_note:
            notes.append(id_note)
        q0_i = _q0(qob_i, aid)
        q0_j = _q0(qob_j, aid)
        if q0_i is not None and q0_j is not None:
            notes.append(f"O'Brien Q0 (side='left'): [I]={q0_i}, [J]={q0_j}")
        qr_i = _q0(qraw_i, aid)
        qr_j = _q0(qraw_j, aid)
        if aid in {"TCS", "PFDA"} and qr_i is not None and qr_j is not None:
            notes.append(f"Raw Q0: [I]={qr_i}, [J]={qr_j}")
        if aid == "TCS":
            tcs_j = v1["tcs_detection_rate_validation_J"]
            notes.append(f"Below 60% in [J] ({tcs_j['detection_rate'] * 100:.2f}%, n={tcs_j['n_valid']}); see excl_tcs_26_analytes in Table S2")
        rows.append(
            [
                "Core_5panel",
                aid,
                item["label"],
                dtx_disp,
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
                "; ".join(notes) if notes else MISSING_TOKEN,
            ]
        )

    ext_v_map = {x["id"]: x for x in v1["extension_7panel_1A_ext"]["extension_detection_J"]}
    sel_ext = set(d1["extension_7panel_1A_ext"]["selected_extension_analytes_ge_60pct"])
    for item in d1["extension_7panel_1A_ext"]["extension_detection"]:
        aid = item["id"]
        dv = ext_v_map.get(aid, {})
        dtx_disp, id_note = TABLES1_DTXSID_OVERRIDES.get(aid, (item["dtxsid"], ""))
        rows.append(
            [
                "Extension_1A_ext",
                aid,
                item["label"],
                dtx_disp,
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
                id_note if id_note else "1A-ext glyphosate subsample (WTSSGL2Y > 0)",
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "TableS1",
        TABLES1_TITLE_MAP["TableS1"],
        (
            "Sources: results/exp1_discovery_2015_2016_frozen.json and exp1_validation_2017_2018_oneshot.json (v0.2.0). "
            "Nonspecific dialkyl phosphate sums use group tokens GROUP_DAP_DMP and GROUP_DAP_DEP; neonicotinoid "
            "metabolites OH_Imid and N_des_Acet note parent-compound reference DTXSIDs."
        ),
        cols,
        rows,
    )


def _append_sens_rows(rows: list[list[Any]], block: str, clabel: str, oid: str, smap: dict) -> None:
    for skey in sorted(smap.keys()):
        sv = smap[skey]
        if not isinstance(sv, dict):
            continue
        if "medication_flag" in sv:
            if not sv.get("available", True):
                rows.append(
                    [
                        block,
                        clabel,
                        oid,
                        f"{skey}_unavailable",
                        sv.get("n_domain", MISSING_TOKEN),
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        f"flag={sv['medication_flag']}; available=false (RXQ_RX_L lacks RXDDRUG)",
                    ]
                )
                continue
            prev_txt = (
                f"flagged={sv['n_flagged']}/{sv['n_known']} "
                f"(unwt={sv['prevalence_unweighted'] * 100:.2f}%, wt={sv['prevalence_weighted'] * 100:.2f}%)"
            )
            for mode in ("adjusted", "excluded"):
                sub = sv.get(mode)
                if not isinstance(sub, dict) or "psi" not in sub:
                    continue
                ci = sub.get("ci95_taylor", [None, None])
                kdf = f"; k/df={sub['k_params_total']}/{sub['df']}" if "k_params_total" in sub else ""
                rows.append(
                    [
                        block,
                        clabel,
                        oid,
                        f"{skey}_{mode}",
                        sub.get("n_domain", MISSING_TOKEN),
                        sub.get("df", MISSING_TOKEN),
                        _fmt(sub["psi"]),
                        _fmt(sub.get("se_taylor")),
                        _fmt_ci_bound(ci[0]),
                        _fmt_ci_bound(ci[1]),
                        _fmt(sub.get("p_taylor")),
                        f"{prev_txt}{kdf}",
                    ]
                )
        elif "psi" in sv:
            ci = sv.get("ci95_taylor", [sv.get("ci_low"), sv.get("ci_high")])
            extra = (
                f"pos={_fmt(sv.get('pos_psi'))}; neg={_fmt(sv.get('neg_psi'))}"
                if "pos_psi" in sv
                else "sensitivity"
            )
            if "k_params_total" in sv and "df" in sv:
                extra += f"; k/df={sv['k_params_total']}/{sv['df']}"
            if skey == "no_bmi":
                extra += "; refitted BMI-free O'Brien UCr"
            rows.append(
                [
                    block,
                    clabel,
                    oid,
                    skey,
                    sv.get("n_domain", MISSING_TOKEN),
                    sv.get("df", MISSING_TOKEN),
                    _fmt(sv["psi"]),
                    _fmt(sv.get("se_taylor", sv.get("se"))),
                    _fmt_ci_bound(ci[0]) if isinstance(ci, list) and len(ci) == 2 else MISSING_TOKEN,
                    _fmt_ci_bound(ci[1]) if isinstance(ci, list) and len(ci) == 2 else MISSING_TOKEN,
                    _fmt(sv.get("p_taylor", sv.get("p"))),
                    extra,
                ]
            )
        elif "beta" in sv:
            rows.append(
                [
                    block,
                    clabel,
                    oid,
                    skey,
                    sv.get("n_domain", MISSING_TOKEN),
                    _fmt(sv.get("df"), 2),
                    _fmt(sv["beta"]),
                    _fmt(sv.get("se")),
                    _fmt_ci_bound(sv.get("ci_low")),
                    _fmt_ci_bound(sv.get("ci_high")),
                    _fmt(sv.get("p")),
                    f"m={sv.get('m')}; fmi={_fmt(sv.get('fmi'))}; Rubin pooled",
                ]
            )


def _build_tables2(repo: Path, d1: dict, v1: dict, p1: dict) -> dict[str, Any]:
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

    # Global multiplicity BH-FDR (m=17, m=18, m=20)
    gf = p1["global_multiplicity_bh_fdr"]
    for fkey in ("family_m17", "family_m18_incl_1d_homair", "family_m20_incl_1d_homair_tc_hdl"):
        fblk = gf[fkey]
        for t in fblk["tests"]:
            rows.append(
                [
                    f"global_bh_fdr_{fkey}",
                    t["cohort"],
                    t["outcome"],
                    t["id"],
                    t["n_domain"],
                    MISSING_TOKEN,
                    _fmt(t["psi"]),
                    _fmt(t["se_taylor"]),
                    MISSING_TOKEN,
                    MISSING_TOKEN,
                    _fmt(t["p_taylor"]),
                    f"q_bh={_fmt(t['q_bh'])}; fdr_lt_005={_fmt(t['fdr_lt_005'])}; m={fblk['m']} (n_sig={fblk['n_fdr_lt_005']})",
                ]
            )

    # Primary bootstrap t(df) & k/df diagnostics across I, J, Pooled 1A, 1C, 1D
    boot_sources: list[tuple[str, str, dict]] = []
    for oid in primary_order:
        boot_sources.append(("Discovery_I", oid, d1["primary_outcomes"][oid]["qgcomp"]))
        boot_sources.append(("Validation_J", oid, v1["primary_outcomes"][oid]["qgcomp_refit"]))
        boot_sources.append(("Pooled_1A", oid, p1["pooled_2015_2018_1A"]["primary_outcomes"][oid]["qgcomp"]))
    for oid in ["ft3_ft4_ratio", "ft4", "ft3", "log_tsh", "tt4"]:
        if oid in p1["cohort_1C_2011_2012_thyroid"]["outcomes"]:
            boot_sources.append(("Ancillary_1C", oid, p1["cohort_1C_2011_2012_thyroid"]["outcomes"][oid]["qgcomp"]))
    for oid in ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl", "tc", "hdl"]:
        if oid in p1["cohort_1D_2021_2023_pfas"]["outcomes"]:
            boot_sources.append(("Ancillary_1D", oid, p1["cohort_1D_2021_2023_pfas"]["outcomes"][oid]["qgcomp"]))
    for clbl, oid, q in boot_sources:
        bt = q.get("ci95_boot_t_df", [None, None])
        bp = q.get("ci95_boot", [None, None])
        rows.append(
            [
                "qgcomp_boot_t_df_and_k_df",
                clbl,
                oid,
                f"n_boot={q.get('n_boot', 500)}",
                q["n_domain"],
                q["df"],
                _fmt(q["psi"]),
                _fmt(q.get("se_boot")),
                _fmt_ci_bound(bt[0]),
                _fmt_ci_bound(bt[1]),
                _fmt(q.get("p_boot")),
                (
                    f"p_boot_pct={_fmt(q.get('p_boot_percentile'))}; "
                    f"pct_CI=[{_fmt_ci_bound(bp[0])},{_fmt_ci_bound(bp[1])}]; "
                    f"k/df={q['k_params_total']}/{q['df']} ({q['k_over_df_ratio']:.4f}); "
                    f"p_taylor={_fmt(q['p_taylor'])}"
                ),
            ]
        )

    # Cohort 1A sensitivities (incl. medication adjusted/excluded, no_bmi, excl_tcs, parsimonious, categorical, hscrp<=10)
    for clabel, src in [("Discovery_I", d1), ("Validation_J", v1)]:
        for oid in primary_order:
            _append_sens_rows(rows, "qgcomp_sensitivity", clabel, oid, src["primary_outcomes"][oid]["sensitivities"])

        # Extension 1A-ext (+Glyphosate)
        ext = src["extension_7panel_1A_ext"]
        eq = ext["qgcomp_by_outcome"]
        for oid in primary_order:
            if oid in eq:
                sv = eq[oid]
                ci = sv.get("ci95_taylor", [None, None])
                extra = "27 core + Glyphosate (WTSSGL2Y > 0)"
                if "n_adults_legacy_7panel_with_neon_overlap" in ext:
                    extra += f"; legacy +WTSSBI2Y n={ext['n_adults_legacy_7panel_with_neon_overlap']}"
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
                        _fmt_ci_bound(ci[0]),
                        _fmt_ci_bound(ci[1]),
                        _fmt(sv.get("p_taylor")),
                        extra,
                    ]
                )

        # WQS refits, ARD GP-KMR, ElasticNet
        for oid in primary_order:
            po = src["primary_outcomes"][oid]
            w_pairs = (
                (("wqs_positive", "wqs_pos_holdout"), ("wqs_negative", "wqs_neg_holdout"))
                if clabel == "Discovery_I"
                else (("wqs_positive_refit", "wqs_pos_refit"), ("wqs_negative_refit", "wqs_neg_refit"))
            )
            for wk, wl in w_pairs:
                if wk in po:
                    w = po[wk]
                    ci_w = w.get("beta_emp_ci95", [None, None])
                    rows.append(
                        [
                            "wqs_holdout_model",
                            clabel,
                            oid,
                            wl,
                            w["n_domain"],
                            MISSING_TOKEN,
                            _fmt(w["beta_mean"]),
                            _fmt(w["se_combined"]),
                            _fmt_ci_bound(ci_w[0]),
                            _fmt_ci_bound(ci_w[1]),
                            _fmt(w["p_combined"]),
                            f"median={_fmt(w['beta_median'])}; {w['n_holdouts']}x{w['n_boot_per_holdout']}",
                        ]
                    )
            gp_key = "ard_gp_kmr" if clabel == "Discovery_I" else "ard_gp_kmr_refit"
            if gp_key in po:
                gp = po[gp_key]
                frel = "; ".join(f"{k}={v:.3f}" for k, v in sorted(gp["family_relevance"].items()))
                rows.append(
                    [
                        "ard_gp_kmr_model",
                        clabel,
                        oid,
                        gp_key,
                        gp["n_domain"],
                        gp["n_gp_fit"],
                        _fmt(gp["log_marginal_likelihood"], 2),
                        _fmt(gp["noise_variance"], 4),
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        f"hit_noise_lb={_fmt(gp['hit_noise_lower_bound'])}; restarts={gp['n_restarts_optimizer']}; fam_rel: {frel}",
                    ]
                )
            if clabel == "Discovery_I" and "elastic_net" in po:
                en = po["elastic_net"]
                sel_c = ",".join(en["selected_chemicals"][:8]) + ("..." if len(en["selected_chemicals"]) > 8 else "")
                rows.append(
                    [
                        "elastic_net_model",
                        clabel,
                        oid,
                        "weighted_elastic_net_cv",
                        en["n_domain"],
                        en["n_selected"],
                        _fmt(en["alpha_chosen"]),
                        _fmt(en["l1_ratio_chosen"]),
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        MISSING_TOKEN,
                        f"n_selected={en['n_selected']}; selected={sel_c if sel_c else 'none'}",
                    ]
                )
            elif clabel == "Validation_J" and "frozen_elastic_net" in po:
                fe = po["frozen_elastic_net"]
                ci_f = fe.get("ci95", [None, None])
                rows.append(
                    [
                        "elastic_net_model",
                        clabel,
                        oid,
                        "frozen_elastic_net_index",
                        fe.get("n_domain", MISSING_TOKEN),
                        fe.get("df", MISSING_TOKEN),
                        _fmt(fe.get("beta_per_unit")),
                        _fmt(fe.get("se")),
                        _fmt_ci_bound(ci_f[0]) if isinstance(ci_f, list) and len(ci_f) == 2 else MISSING_TOKEN,
                        _fmt_ci_bound(ci_f[1]) if isinstance(ci_f, list) and len(ci_f) == 2 else MISSING_TOKEN,
                        _fmt(fe.get("p")),
                        f"delta_R2={_fmt(fe.get('delta_r2'))}",
                    ]
                )

            # Binary 30-60% analytes (PFUnDA, MeFOSAA, BPF, EPB, transDCCA)
            bmod = po.get("binary_30_60pct_models")
            if isinstance(bmod, dict):
                jnt = bmod["joint_core_plus_binary"]
                for jlabel, pkey, skey, ckey, pval_k in [
                    ("joint32_total_psi", "psi_total32", "se_total32", "ci95_total32", "p_total32"),
                    ("joint32_core27_adj_bin5", "psi_core27_adj_bin5", "se_core27", "ci95_core27", "p_core27"),
                    ("joint32_bin5_sum", "psi_bin5", "se_bin5", "ci95_bin5", "p_bin5"),
                ]:
                    ci_j = jnt[ckey]
                    rows.append(
                        [
                            "binary_30_60pct_joint32",
                            clabel,
                            oid,
                            jlabel,
                            jnt["n_domain"],
                            jnt["df"],
                            _fmt(jnt[pkey]),
                            _fmt(jnt[skey]),
                            _fmt_ci_bound(ci_j[0]),
                            _fmt_ci_bound(ci_j[1]),
                            _fmt(jnt[pval_k]),
                            f"added={','.join(jnt['binary_analytes'])}; k/df={jnt['k_params_total']}/{jnt['df']} ({jnt['k_over_df_ratio']:.2f})",
                        ]
                    )
                for ind in bmod["individual_binary_svyglm"]:
                    rows.append(
                        [
                            "binary_30_60pct_indiv",
                            clabel,
                            oid,
                            ind["chemical"],
                            ind["n_domain"],
                            ind["df"],
                            _fmt(ind["beta_detected_vs_below_lod"]),
                            _fmt(ind["se"]),
                            _fmt_ci_bound(ind["ci_low"]),
                            _fmt_ci_bound(ind["ci_high"]),
                            _fmt(ind["p"]),
                            (
                                f"q_bh={_fmt(ind['q_bh'])}; "
                                f"det_unwt={ind['detection_rate_unweighted'] * 100:.2f}%; "
                                f"det_wt={ind['detection_rate_weighted'] * 100:.2f}%; n_det={ind['n_detected']}"
                            ),
                        ]
                    )

    # Ancillary 1C & 1D medication and fasting-weight sensitivities
    c1c = p1["cohort_1C_2011_2012_thyroid"]
    for oid in ["ft3_ft4_ratio", "ft4", "ft3", "log_tsh", "tt4"]:
        if oid in c1c["outcomes"] and "sensitivities" in c1c["outcomes"][oid]:
            _append_sens_rows(rows, "ancillary_1C_sensitivity", "Ancillary_1C_G", oid, c1c["outcomes"][oid]["sensitivities"])
    c1d = p1["cohort_1D_2021_2023_pfas"]
    for oid in ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl", "tc", "hdl"]:
        if oid in c1d["outcomes"] and "sensitivities" in c1d["outcomes"][oid]:
            _append_sens_rows(rows, "ancillary_1D_sensitivity", "Ancillary_1D_L", oid, c1d["outcomes"][oid]["sensitivities"])

    # Cohort audit diagnostics (PHAFSTHR, TCS [J] detection, PAQ_L variance, RXQ_RX_L note)
    for clbl, pha in [
        ("Discovery_I", d1["phafsthr_merge_audit"]),
        ("Validation_J", v1["phafsthr_merge_audit"]),
    ]:
        rows.append(
            [
                "cohort_audit_diagnostic",
                clbl,
                "PHAFSTHR",
                "fastqx_precedence_merge",
                pha["dom_1a_n"],
                MISSING_TOKEN,
                pha["dom_1a_fasting_hr_missing"],
                _fmt(pha["dom_1a_fasting_hr_pct_missing"], 2),
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"prior={pha['prior_source']} ({pha['prior_non_null']}) -> coalesced={pha['coalesced_non_null']}/{pha['total_rows']}",
            ]
        )
    tcs_j = v1["tcs_detection_rate_validation_J"]
    rows.append(
        [
            "cohort_audit_diagnostic",
            "Validation_J",
            "TCS",
            "validation_detection_rate",
            tcs_j["n_valid"],
            MISSING_TOKEN,
            _fmt(tcs_j["detection_rate"]),
            MISSING_TOKEN,
            MISSING_TOKEN,
            MISSING_TOKEN,
            MISSING_TOKEN,
            f"below_60pct_in_validation={_fmt(tcs_j['below_60pct_in_validation'])} (43.86%)",
        ]
    )
    paq = c1d["paq_l_summary"]
    rows.append(
        [
            "cohort_audit_diagnostic",
            "Ancillary_1D_L",
            "PAQ_L",
            "physical_activity_metric_distribution",
            paq["n_domain"],
            paq["n_non_missing"],
            _fmt(paq["variance"]),
            _fmt(paq["sd"]),
            _fmt(paq["min"]),
            _fmt(paq["max"]),
            MISSING_TOKEN,
            f"mean={paq['mean']:.4f}; pct_nonzero={paq['pct_nonzero']:.3f}%; {c1d['rxq_rx_l_redesign_note']}",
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
                f"spearman_rho={_fmt(cc['spearman_rho'])}; sign_agree={cc['sign_agreement_frac'] * 100:.1f}%",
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
                        _fmt_ci_bound(item["ci_low"]),
                        _fmt_ci_bound(item["ci_high"]),
                        _fmt(item["p"]),
                        f"q_bh={_fmt(item['q_bh'])}",
                    ]
                )

    return _write_dual_table(
        repo / "tables",
        "TableS2",
        TABLES1_TITLE_MAP["TableS2"],
        (
            "Sources: results/exp1_discovery_2015_2016_frozen.json, exp1_validation_2017_2018_oneshot.json, "
            "and exp1_pooled_and_ancillary.json (v0.2.0)."
        ),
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

    # Selectivity quality audit block (v0.2.0: B-M3 / B-M4)
    sqa = tc["selectivity_quality_audit"]
    cy = sqa["cytotoxicity_default_1000_um_audit"]
    emp = cy["empirical_cytotox_only_summary"]
    sp = sqa["species_audit"]
    sp_h = sp["human_only_selective_summary"]
    aqc = sqa["analytical_qc_selective_audit"]
    aqc_p = aqc["analytical_qc_pass_sensitivity_summary"]
    rep = sqa["replicate_concordance_selective_audit"]
    rep_m = rep["median_hitc_ge_090_sensitivity_summary"]
    sd_t = sqa["signal_direction_audit"]["all_tested_unique_pairs_by_direction"]
    sd_s = sqa["signal_direction_audit"]["selective_unique_pairs_by_direction"]
    ifa = sqa["ice_v42_flag_audit"]
    rows.extend(
        [
            [
                "Selectivity_Quality_Audit",
                "ice_v42_flags",
                "Primary rule vs. secondary ICE v4.2 flags <= 2",
                "all_families",
                f"max_flag_obs={ifa['max_ice_flag_count_observed']}",
                bf["unique_chem_assay_pairs_tested"],
                bf["active_raw_hitc90"],
                bf["selective_z3_primary"],
                bf["burst_artifacts_removed"],
                "100.00",
                MISSING_TOKEN,
                MISSING_TOKEN,
                (
                    f"dist_sel={ifa['flag_count_distribution_selective']}; "
                    f"unmatched={ifa['n_unmatched_selective']} defaults to 0 (301==301); "
                    "primary applies NO quality-flag filter (v4.3 mc6 absent in PubChem summary)"
                ),
            ],
            [
                "Selectivity_Quality_Audit",
                "cytotox_nhit_lt_3",
                "Default 1,000 uM cytotox subset: nhit < 3",
                f"{cy['cytotox_nhit_lt_3']['n_tested_chemicals']}/31_chems",
                f"{cy['cytotox_nhit_lt_3']['n_chemicals_with_selective_hits']}_chems_selective",
                MISSING_TOKEN,
                MISSING_TOKEN,
                cy["cytotox_nhit_lt_3"]["n_selective_hits"],
                MISSING_TOKEN,
                f"{cy['cytotox_nhit_lt_3']['pct_of_selective_hits']:.2f}",
                MISSING_TOKEN,
                "1000.0000",
                f"chems={','.join(cy['cytotox_nhit_lt_3']['chemicals'])}; PFHxS cytotox {cy['pfhxs_cytotox_nhit']}/{cy['pfhxs_cytotox_ntested']}",
            ],
            [
                "Selectivity_Quality_Audit",
                "cytotox_nhit_3_or_4_lt5pct",
                "Default 1,000 uM cytotox subset: nhit in {3,4} & <5%",
                f"{cy['cytotox_nhit_3_or_4_below_5pct_default_1000_um']['n_tested_chemicals']}/31_chems",
                f"{cy['cytotox_nhit_3_or_4_below_5pct_default_1000_um']['n_chemicals_with_selective_hits']}_chems_selective",
                MISSING_TOKEN,
                MISSING_TOKEN,
                cy["cytotox_nhit_3_or_4_below_5pct_default_1000_um"]["n_selective_hits"],
                MISSING_TOKEN,
                f"{cy['cytotox_nhit_3_or_4_below_5pct_default_1000_um']['pct_of_selective_hits']:.2f}",
                MISSING_TOKEN,
                "1000.0000",
                f"chems={','.join(cy['cytotox_nhit_3_or_4_below_5pct_default_1000_um']['chemicals'])} (tcplCytoPt <5% hit-rate rule)",
            ],
            [
                "Selectivity_Quality_Audit",
                "cytotox_lb_eq_1000_total",
                "Total default 1,000 uM cytotox placeholder (nhit<3 + <5%)",
                f"{cy['cytotox_lower_bound_eq_1000_um']['n_tested_chemicals']}/31_chems",
                f"{cy['cytotox_lower_bound_eq_1000_um']['n_chemicals_with_selective_hits']}_chems_selective",
                MISSING_TOKEN,
                MISSING_TOKEN,
                cy["cytotox_lower_bound_eq_1000_um"]["n_selective_hits"],
                MISSING_TOKEN,
                f"{cy['cytotox_lower_bound_eq_1000_um']['pct_of_selective_hits']:.2f}",
                MISSING_TOKEN,
                "1000.0000",
                "109 + 99 = 208/301 (69.10%) of selective hits carry EPA default 1,000 uM LB placeholder",
            ],
            [
                "Selectivity_Quality_Audit",
                "cytotox_empirical_only",
                "Empirical cytotoxicity lower bound (< 1,000 uM)",
                f"{emp['n_tested_chemicals']}/31_chems",
                f"nhit={emp['cytotox_nhit_range'][0]}-{emp['cytotox_nhit_range'][1]}",
                emp["n_tested_pairs"],
                emp["n_active_raw"],
                emp["n_selective_hits"],
                emp["n_burst_removed"],
                f"{emp['pct_burst_removed']:.2f}",
                f"{emp['cytotox_lower_bound_um_range'][0]:.4f}",
                f"{emp['cytotox_lower_bound_um_range'][1]:.4f}",
                f"{emp['pct_of_primary_selective_hits']:.2f}% of 301 selective hits; {emp['n_axes_with_all_5_families']}/9 5-fam axes; chems={','.join(emp['chemicals'])}",
            ],
            [
                "Selectivity_Quality_Audit",
                "species_human_only",
                "Human-only assay species filter",
                f"{sp_h['n_chemicals_selective']}_chems_sel",
                f"non_human_sel={sp['n_selective_non_human']}",
                sp_h["n_tested_pairs"],
                sp_h["n_active_raw"],
                sp_h["n_selective_hits"],
                sp_h["n_burst_removed"],
                f"{sp_h['pct_burst_removed']:.2f}",
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"tested_human={sp['pct_tested_human']:.2f}%; sel_human={sp['pct_selective_human']:.2f}%; {sp_h['n_axes_with_all_5_families']}/9 5-fam axes; by_org={sp['selective_unique_pairs_by_organism']}",
            ],
            [
                "Selectivity_Quality_Audit",
                "analytical_qc_pass",
                "Tox21/ToxCast analytical QC = pass only",
                f"{aqc_p['n_chemicals_selective']}_chems_sel",
                "caution=30,not_assessed=7",
                aqc_p["n_tested_pairs"],
                aqc_p["n_active_raw"],
                aqc_p["n_selective_hits"],
                aqc_p["n_burst_removed"],
                f"{aqc_p['pct_burst_removed']:.2f}",
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"{aqc_p['pct_of_primary_selective_hits']:.2f}% of 301; {aqc_p['n_axes_with_all_5_families']}/9 5-fam axes (all 37/37 PFAS excluded: caution={aqc['caution_selective_by_chemical']}, not_assessed={aqc['not_assessed_selective_by_chemical']})",
            ],
            [
                "Selectivity_Quality_Audit",
                "replicate_concordance",
                "Multi-sample (spid) concordance & median hitc >= 0.90",
                f"{rep_m['n_chemicals_selective']}_chems_sel",
                f"single={rep['n_single_sample']},multi={rep['n_multi_sample']}",
                rep_m["n_tested_pairs"],
                rep_m["n_active_raw"],
                rep_m["n_selective_hits"],
                rep_m["n_burst_removed"],
                f"{rep_m['pct_burst_removed']:.2f}",
                MISSING_TOKEN,
                MISSING_TOKEN,
                f"concordant={rep['n_concordant_multi_sample']}; discordant_spid={rep['n_discordant_spid']} ({rep['pct_discordant_spid']:.2f}%); med_hitc>=0.90: {rep['n_median_hitc_ge_090']}/301 ({rep_m['n_axes_with_all_5_families']}/9 5-fam); med_hitc>=0.50: {rep['n_median_hitc_ge_050']}/301",
            ],
            [
                "Selectivity_Quality_Audit",
                "signal_direction_gain",
                "Assay signal direction: gain (agonist / induction)",
                "all_families",
                "unique_pairs",
                sd_t["gain"],
                MISSING_TOKEN,
                sd_s["gain"],
                MISSING_TOKEN,
                f"{100.0 * sd_s['gain'] / bf['selective_z3_primary']:.2f}",
                MISSING_TOKEN,
                MISSING_TOKEN,
                "Percent column shows share of 301 primary selective hits",
            ],
            [
                "Selectivity_Quality_Audit",
                "signal_direction_loss",
                "Assay signal direction: loss (antagonist / repression)",
                "all_families",
                "unique_pairs",
                sd_t["loss"],
                MISSING_TOKEN,
                sd_s["loss"],
                MISSING_TOKEN,
                f"{100.0 * sd_s['loss'] / bf['selective_z3_primary']:.2f}",
                MISSING_TOKEN,
                MISSING_TOKEN,
                "Percent column shows share of 301 primary selective hits",
            ],
            [
                "Selectivity_Quality_Audit",
                "signal_direction_bidirectional",
                "Assay signal direction: bidirectional",
                "all_families",
                "unique_pairs",
                sd_t["bidirectional"],
                MISSING_TOKEN,
                sd_s["bidirectional"],
                MISSING_TOKEN,
                f"{100.0 * sd_s['bidirectional'] / bf['selective_z3_primary']:.2f}",
                MISSING_TOKEN,
                MISSING_TOKEN,
                "Percent column shows share of 301 primary selective hits",
            ],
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
        cy_tag = ""
        if c["n_assays_tested"] > 0 and "cytotox_ntested" in c:
            flag_def = "default_1000uM" if c.get("cytotox_is_default_1000_um") else "empirical_LB"
            cy_tag = f" | cytotox {c.get('cytotox_nhit')}/{c.get('cytotox_ntested')} ({flag_def})"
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
                f"{c['n_selective_axes']} axes: {','.join(c['selective_axes']) if c['selective_axes'] else 'none'}{cy_tag}",
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "TableS3",
        TABLES1_TITLE_MAP["TableS3"],
        "Source: results/exp2_toxcast_ctd_convergence.json (v0.2.0; invitrodb v4.3, Judson et al. 2016 Z-score filter).",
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
    pdg = ctd["permutation_diagnostics"]
    hif = ctd["hif1a_depletion_summary"]
    rows.extend(
        [
            [
                "CTD_Curveball_Diagnostics",
                "MCMC_TRACE",
                "16_panel_genes",
                "bipartite_null",
                f"n_perm={pdg['n_permutations']}",
                f"burn={pdg['burn_in_sweeps']},thin={pdg['thin_sweeps']}",
                _fmt(pdg["trace_all_panel_16genes_mean"], 3),
                _fmt(pdg["trace_all_panel_16genes_sd"], 3),
                f"ESS={pdg['ess']:.1f}",
                f"lag1={pdg['lag1_autocorr']:.4f}",
                f"lag10={pdg['lag10_autocorr']:.4f}",
                f"lag100={pdg['lag100_autocorr']:.4f}",
                f"drift={pdg['max_row_degree_drift']}/{pdg['max_col_degree_drift']}",
                f"accepted_burn_in_trades={pdg['accepted_burn_in_trades']}; sampling_trades={pdg['accepted_trades_sampling']}; hub_pool={pdg['hub_pool_size']}; Strona et al. 2014",
            ],
            [
                "CTD_Curveball_Diagnostics",
                "ALL_34",
                "HIF1A_depletion",
                "nuclear_hypoxia",
                f"{hif['k_observed_of_34']}/34",
                MISSING_TOKEN,
                _fmt(hif["perm_null_mean"]),
                _fmt(hif["perm_null_sd"]),
                _fmt(hif["perm_z"]),
                MISSING_TOKEN,
                MISSING_TOKEN,
                _fmt_sci(hif["p_perm_depletion"]),
                _fmt(hif["q_bh_perm_enrichment"]),
                hif["note"],
            ],
            [
                "CTD_Curveball_Diagnostics",
                "BPF",
                "MeSH_synonym_merge",
                "annotation_audit",
                "2_MeSH_merged",
                2207,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                MISSING_TOKEN,
                ctd["bpf_mesh_merge_note"],
            ],
        ]
    )

    for g in ctd["all_panel_16_genes"]:
        dep_note = f"; p_dep={_fmt_sci(g['p_perm_depletion'])}" if "p_perm_depletion" in g and g["perm_z"] < -2.0 else ""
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
                f"naive={g['sig_hypergeom_fdr05']}; perm={g['sig_perm_fdr05']}; {g['n_families_hitting']}/5 fam{dep_note}",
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
    rc = gse["replicate_counts_summary"]
    qr = gse["welch_fdr_hits_spearman_q_range"]
    rows.append(
        [
            "GEO_GSE144775_Design",
            "PFOA_PFOS",
            "10_genes_x_8_conds",
            "TempO-Seq_3D_liver",
            "D1,D4,D10,D14",
            "PFOA:100/100/50/20; PFOS:20 uM",
            MISSING_TOKEN,
            MISSING_TOKEN,
            MISSING_TOKEN,
            _fmt_sci(gse["min_p_welch_top"]),
            _fmt_sci(gse["min_q_bh_welch_top"]),
            MISSING_TOKEN,
            f"{qr[0]:.4f}-{qr[1]:.4f}",
            (
                f"n_samples={rc['n_samples_total']} (treated={rc['n_treated_per_top_conc_range'][0]}-{rc['n_treated_per_top_conc_range'][1]} "
                f"vs pooled_DMSO={rc['n_dmso_pooled_per_day_range'][0]}-{rc['n_dmso_pooled_per_day_range'][1]}); "
                f"welch_sig={gse['n_sig_welch_top_fdr05']}/80; spearman_sig={gse['n_sig_spearman_dose_fdr05']}/80; "
                f"overlap={gse['n_welch_fdr_hits_with_spearman_fdr_lt_005']}/{gse['n_sig_welch_top_fdr05']}; "
                f"plate_batch_in_SOFT={gse['plate_batch_metadata_in_series_soft']}"
            ),
        ]
    )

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

    # Empirical H3K18la epistemic boundary (B-M16: zero overclaim on [R] tier)
    glyco_genes = [g for g in ctd["all_panel_16_genes"] if g["pathway_module"] != "nuclear_hypoxia"]
    n_glyco_sig = sum(1 for g in glyco_genes if g["sig_perm_fdr05"])
    pfk = next(g for g in glyco_genes if g["gene_symbol"] == "PFKFB3")
    nuc_sig = [g["gene_symbol"] for g in ctd["all_panel_16_genes"] if g["sig_perm_fdr05"]]
    r_empirical_claim = (
        f"No degree-controlled toxicogenomic support for the {len(glyco_genes)} glycolytic/epigenetic genes "
        f"(PFKFB3, HK2, LDHA, SLC16A1, EP300, HDAC1, HDAC3): {n_glyco_sig}/{len(glyco_genes)} survive CTD "
        f"TaxID:9606 Curveball permutation (10,000 perms, ESS={pdg['ess']:.1f}, BH-FDR q<0.05; "
        f"PFKFB3 z={pfk['perm_z']:.2f}, q={pfk['q_bh_perm']:.4f}); 5/7 (PFKFB3, HK2, SLC16A1, HDAC1, HDAC3) "
        f"are unprobed in GSE144775 and {gse['n_welch_fdr_hits_with_spearman_fdr_lt_005']}/{gse['n_sig_welch_top_fdr05']} "
        f"top-dose Welch FDR<0.05 hits show a monotonic Spearman dose trend (q range {qr[0]:.4f}-{qr[1]:.4f}); "
        "GSE284321 and GSE274318 are metadata/coverage-only audits (no DE re-analysis). "
        f"Degree-controlled CTD convergence is confined to {len(nuc_sig)}/16 nuclear receptors ({', '.join(nuc_sig)})."
    )
    ep = d2["h3k18la_epistemic_boundary"]
    for tier in ep["tiers"]:
        claim = r_empirical_claim if tier["level"] == "[R]" else tier["permitted_claim"]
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
                claim,
            ]
        )

    return _write_dual_table(
        repo / "tables",
        "TableS4",
        TABLES1_TITLE_MAP["TableS4"],
        (
            f"Source: results/exp2_toxcast_ctd_convergence.json (v0.2.0; CTD single-chemical TaxID:9606, "
            f"10,908 x 28,389 bipartite graph, 732,981 edges, 308,725 co-treatments excluded; "
            f"Curveball ESS={pdg['ess']:.1f}, accepted burn-in trades={pdg['accepted_burn_in_trades']:,})."
        ),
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
    reg = pool["regulatory_risk"]

    # Elevated Tier-2 Organ-specific mHI (Legacy & Current)
    organ_order = [
        "immune",
        "endocrine_thyroid",
        "metabolic",
        "metabolic_excl_chlorpyrifos_ache",
        "hepatic",
        "neurological",
    ]
    for mlabel, mkey in [("Tier2_mHI_Organ_Legacy", "mhi_by_target_organ_legacy"), ("Tier2_mHI_Organ_Current", "mhi_by_target_organ_current")]:
        for organ in organ_order:
            od = reg[mkey][organ]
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
                    f"mHI>=1: {od['pct_hi_ge_1']:.2f}% (SE {od['pct_hi_ge_1_se']:.2f}%)",
                    f"Hidden: {od['pct_hidden_mixture_exceedance']:.2f}% (SE {od['pct_hidden_mixture_exceedance_se']:.2f}%)",
                    ",".join(od["chemicals"]),
                ]
            )

    # Tier-0 summary & single-factor counterfactuals (Pooled 2015-2018)
    tier_items = [
        ("Tier0_Authoritative16", "current_2023_2025", reg["tier0_authoritative_only"]["current"], "Excl. BPS, BP3, PPB, DiBP"),
        ("Tier0_Authoritative16", "legacy_atsdr2021", reg["tier0_authoritative_only"]["legacy_atsdr2021"], "Excl. BPS, BP3, PPB, DiBP"),
        ("Tier0_Authoritative16", "legacy_epa2016_pfas_2e5", reg["tier0_authoritative_only"]["legacy_epa2016_pfas_2e5"], "Excl. BPS, BP3, PPB, DiBP"),
        ("Tier0_Full20_Systemic", "current_2023_2025", reg["tier0_full20_systemic_calibrated"]["current"], reg["tier0_full20_systemic_calibrated"]["note"]),
        ("Tier0_Full20_Systemic", "legacy", reg["tier0_full20_systemic_calibrated"]["legacy"], reg["tier0_full20_systemic_calibrated"]["note"]),
        ("Tier0_Full20_Conservative", "current_2023_2025", reg["tier0_full20_conservative_screening"]["current"], reg["tier0_full20_conservative_screening"]["note"]),
        ("Tier0_Full20_Conservative", "legacy", reg["tier0_full20_conservative_screening"]["legacy"], reg["tier0_full20_conservative_screening"]["note"]),
    ]
    sf = reg["single_factor_counterfactuals_legacy"]
    for skey in sorted(sf.keys()):
        if skey == "chlorpyrifos_fqpa_cpad_3e5_females_20_49":
            continue
        sec = "Jurisdiction_Current" if skey.startswith("jurisdiction_") else "Counterfactual_Legacy"
        tier_items.append((sec, skey, sf[skey], f"chems={','.join(sf[skey]['chemicals'])}"))
    for sec, ent, rd, note in tier_items:
        hd = rd["hi_dist"]
        rows.append(
            [
                sec,
                ent,
                f"{rd['n_chemicals']}_chems",
                rd["n_valid"],
                f"MCR p50={_fmt(rd['mcr_dist']['p50'])}",
                f"anyHQ>=1={rd['pct_any_single_hq_ge_1']:.2f}%",
                _fmt(hd["p05"]),
                _fmt(hd["p50"]),
                _fmt(hd["p95"]),
                f"HI>=1: {rd['pct_hi_ge_1']:.2f}% (SE {rd['pct_hi_ge_1_se']:.2f}%)",
                f"Hidden: {rd['pct_hidden_mixture_exceedance']:.2f}% (SE {rd['pct_hidden_mixture_exceedance_se']:.2f}%)",
                note,
            ]
        )
    cpf = sf["chlorpyrifos_fqpa_cpad_3e5_females_20_49"]
    for hkey, pkey, ent in [
        ("parent_100pct_tcpy_hq", "parent_100pct_tcpy_pct_ge_1", "cpf_fqpa_cpad_females20_49_100pct"),
        ("preformed_50pct_tcpy_hq", "preformed_50pct_tcpy_pct_ge_1", "cpf_fqpa_cpad_females20_49_50pct"),
    ]:
        hd = cpf[hkey]
        rows.append(
            [
                "Counterfactual_Subpop",
                ent,
                "1_chem",
                cpf["n_valid_females_20_49"],
                f"cPAD={cpf['cpad_mg_kg_d']:.1e}",
                "females_20_49y",
                _fmt(hd["p05"]),
                _fmt(hd["p50"]),
                _fmt(hd["p95"]),
                f"HQ>=1: {cpf[pkey]:.2f}%",
                MISSING_TOKEN,
                "Chlorpyrifos EPA FQPA 10x cPAD subgroup sensitivity",
            ]
        )

    # 20 chemicals EDI / C_plasma_free / HQ current & legacy
    for cname in sorted(pool["per_chemical_summary"].keys()):
        c = pool["per_chemical_summary"][cname]
        edi = c["edi_mg_kg_d"]
        cf = c["c_plasma_free_uM"]
        hqc = c["hq_current"]
        hql = c["hq_legacy"]
        sys_str = f"; EDI_sys p50={_fmt(c['edi_systemic_mg_kg_d']['p50'])}" if "edi_systemic_mg_kg_d" in c else ""
        unfl_str = f"; f_up_unfl={_fmt(c['f_up_unfloored'])}" if "f_up_unfloored" in c else ""
        ion_str = f"; f_free_ion={_fmt(c['armitage_f_free_ionized_tox21'])}" if "armitage_f_free_ionized_tox21" in c else ""
        rows.append(
            [
                "Per_Chemical_ReverseTK",
                cname,
                f"{c['family']} [{c.get('benchmark_tier', 'unknown')}/{c.get('jurisdiction', 'NA')}]",
                f"n={edi['n']} ({c['matrix']})",
                f"f_up={_fmt(c['f_up_used'])}{unfl_str}",
                f"f_free_96={_fmt(c['armitage_f_free_iv'])}{ion_str}",
                _fmt(edi["p05"]),
                _fmt(edi["p50"]),
                _fmt(edi["p95"]),
                f"HQcur>=1: {c['pct_hq_current_ge_1']:.2f}%",
                f"HQleg>=1: {c['pct_hq_legacy_ge_1']:.2f}%",
                f"Cp_free p50={_fmt(cf['p50'])} uM{sys_str}; HQcur p50={_fmt(hqc['p50'])}; HQleg p50={_fmt(hql['p50'])}; HBGVcur={_fmt(c['hbgv_current_mg_kg_d'])}; HBGVleg={_fmt(c['hbgv_legacy_mg_kg_d'])}",
            ]
        )

    # Per receptor axis BER (primary, Armitage 96-well, Ionized Tox21 1536-well)
    for mode_label, bdict in [
        ("Per_Axis_BER_Primary", pool["bioactivity_primary_selective_fup"]),
        ("Per_Axis_BER_Armitage96", pool["bioactivity_armitage_free_media"]),
        ("Per_Axis_BER_Ionized1536", pool["bioactivity_ionized_tox21_1536well"]),
    ]:
        for axis in ["ESR1", "ESR2", "AR", "PPARG", "PPARA", "PXR_CAR", "NFE2L2", "AHR", "THR"]:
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

    # ToxCast subset global min BER
    for skey, sd in pool["toxcast_subset_sensitivities"].items():
        gb = sd["global_min_ber"]
        top0 = sd["top8_median_ber_drivers"][0]
        extra = (
            " (MEHP drops out under default 1,000 uM cytotox -> parent DEHP PXR_CAR re-enters under DEHP/MEHP dedup)"
            if skey == "empirical_cytotox_only"
            else ""
        )
        rows.append(
            [
                "ToxCast_Subset_BER",
                skey,
                f"{sd['total_active_chem_axis_pairs']}_pairs",
                gb["n"],
                f"axes={sd['n_active_axes']}",
                f"rows={sd['n_rows_input']}",
                _fmt(gb["p05"], 2),
                _fmt(gb["p50"], 2),
                _fmt(gb["p95"], 2),
                f"BER<100: {sd['pct_global_ber_lt_100']:.2f}%",
                f"BER<1000: {sd['pct_global_ber_lt_1000']:.2f}%",
                f"top={top0['chemical']} {top0['critical_axis']} med={top0['median_ber']:,.1f}{extra}",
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
        TABLES1_TITLE_MAP["TableS5"],
        "Source: results/exp3_pbpk_ber_ablations.json (v0.2.0; pooled NHANES 2015-2018).",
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
    rows.append(
        [
            "Global_Sensitivity_Note",
            f"scale={gsa['parameter_scale']}",
            f"k_params={len(gsa['parameter_bounds'])}",
            f"N_sobol={gsa['sobol_base_N']}",
            f"total_evals={gsa['sobol_total_evaluations']}",
            f"N_lhs={gsa['lhs_prcc_N']}",
            MISSING_TOKEN,
            f"{gsa['mehp_clearance_note']} | {gsa['fup_cancellation_note']}",
        ]
    )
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

    # True multi-axis Bliss Independent Action (g_e_ia) verification (B-C7)
    pool = d3["pooled_2015_2018"]
    for bkey, blbl in [
        ("bioactivity_primary_selective_fup", "primary_systemic"),
        ("bioactivity_complete20_n3095", "complete20_n3095"),
        ("bioactivity_bp3_conservative_fue001", "bp3_fue_001"),
        ("bioactivity_leave_bp3_out", "leave_bp3_out"),
        ("bioactivity_armitage_free_media", "armitage_96well"),
        ("bioactivity_ionized_tox21_1536well", "ionized_tox21_1536well"),
        ("bioactivity_phenols_fgut_002", "phenols_fgut_002"),
    ]:
        sd = pool[bkey]
        ge = sd["global_e_ia_bliss_all_axes"]
        rows.append(
            [
                "MultiAxis_Bliss_E_IA",
                blbl,
                "g_e_ia_bliss_all_axes",
                f"p05={_fmt(ge['p05'])}",
                f"p50={_fmt(ge['p50'])}",
                f"p95={_fmt(ge['p95'])}",
                f"max_diff_vs_CA={_fmt(sd['global_e_ia_max_abs_diff_vs_ca_hill'])}",
                f"differs_from_ca_hill={_fmt(sd['global_e_ia_differs_from_ca_hill'])}; n={ge['n']}",
            ]
        )

    # Clinical explanatory comparison in Validation [J] (incl. m=30 BH-FDR q-values)
    ce = d3["clinical_explanatory_comparison_validation_J"]
    cfs = ce["continuous_bh_fdr_summary"]
    rows.append(
        [
            "Clinical_Continuous_BH_Summary",
            "Validation_J",
            "all_continuous_regressions",
            f"m_total={cfs['m_total']}",
            f"n_fdr_lt_005={cfs['n_fdr_lt_005']}",
            MISSING_TOKEN,
            MISSING_TOKEN,
            "BH-FDR across all 5 clinical outcomes x 6 exposure scores in Validation [J]",
        ]
    )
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
                    f"q_bh_all30={_fmt(mv['q_bh_all30'])}",
                    f"dR2={_fmt(mv['delta_r2'])}; dAIC={_fmt(mv['delta_aic'], 2)}; n={mv['n']}",
                ]
            )

    # Complete UTC chain & raw manifest provenance (v0.2.0 30-file lock)
    prereg = read_json_strict(repo / "preregistration" / "preregistration_protocol_v1.json")
    lock_lines = [ln for ln in (repo / "preregistration" / "PREREGISTRATION_LOCK.sha256").read_text(encoding="utf-8").splitlines() if ln.strip()]
    n_locked = len(lock_lines)
    n_locked_inputs = len(prereg.get("locked_input_sha256", {}))
    rows.append(
        [
            "Preregistration_Metadata",
            prereg["release_mode"],
            "preregistration/PREREGISTRATION_LOCK.sha256",
            f"locked_files={n_locked} ({n_locked_inputs}_inputs+protocol)",
            f"external_registry={_fmt(prereg['external_prospective_registry'])}",
            f"val_dir_entries={prereg['validation_directory_status_at_lock'].get('entry_count', 0)}",
            f"lock_verified_J={_fmt(v1['preregistration_lock_verified'])}",
            f"lock_sha256={v1['preregistration_lock_sha256']}; audit_trail=preregistration/CHANGELOG_AUDIT_TRAIL_v0.2.0.md",
        ]
    )
    chain = [
        ("1_exp2_completed", "results/exp2_toxcast_ctd_convergence.json", d2["exp2_completed_utc"]),
        ("2_discovery_frozen", "results/exp1_discovery_2015_2016_frozen.json", d1["discovery_frozen_utc"]),
        ("3_preregistration_locked", "preregistration/preregistration_protocol_v1.json", prereg["preregistration_locked_utc"]),
        ("3b_lockfile_30files", "preregistration/PREREGISTRATION_LOCK.sha256", prereg["preregistration_locked_utc"]),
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
        TABLES1_TITLE_MAP["TableS6"],
        "Sources: results/exp3_pbpk_ber_ablations.json, preregistration_protocol_v1.json, and data/curated/manifest_*_sha256.json (v0.2.0).",
        cols,
        rows,
    )


def _assign_safe_cell(cell: openpyxl.cell.cell.Cell, raw: str) -> None:
    """Assign finite numeric value or explicit literal string (never Excel formulas or error tokens)."""
    text = raw.strip()
    if text.lower() in FORBIDDEN_NONFINITE or text.upper() in EXCEL_ERROR_TOKENS:
        raise ValueError(f"Forbidden Excel token in supplementary table cell: {raw!r}")
    if STRICT_INT_RE.match(text) and len(text.lstrip("-")) <= 15:
        cell.value = int(text)
        return
    if STRICT_FLOAT_RE.match(text):
        fval = float(text)
        if not math.isfinite(fval):
            raise ValueError(f"Non-finite float literal in CSV: {raw!r}")
        cell.value = fval
        return
    # Explicitly force string data_type so leading '+', '-', '=', '@' are never parsed as formulas
    cell.value = text
    cell.data_type = "s"


def _write_deterministic_xlsx(wb: openpyxl.Workbook, out_path: Path) -> None:
    """Serialize openpyxl workbook with deterministic ZIP ordering and fixed UTC timestamps."""
    buf = io.BytesIO()
    wb.save(buf)
    buf.seek(0)
    fixed_dt = (
        DETERMINISTIC_XLSX_DT.year,
        DETERMINISTIC_XLSX_DT.month,
        DETERMINISTIC_XLSX_DT.day,
        DETERMINISTIC_XLSX_DT.hour,
        DETERMINISTIC_XLSX_DT.minute,
        DETERMINISTIC_XLSX_DT.second,
    )
    fixed_iso = DETERMINISTIC_XLSX_DT.strftime("%Y-%m-%dT%H:%M:%SZ").encode("ascii")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(buf, "r") as zin, zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zout:
        for name in sorted(zin.namelist()):
            data = zin.read(name)
            if name == "docProps/core.xml":
                data = re.sub(
                    rb"(<dcterms:modified[^>]*>)[^<]*(</dcterms:modified>)",
                    rb"\g<1>" + fixed_iso + rb"\g<2>",
                    data,
                )
            zi = zipfile.ZipInfo(filename=name, date_time=fixed_dt)
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = 0o644 << 16
            zout.writestr(zi, data)


def build_supplementary_excel_workbook(
    repo: Path,
    table_meta: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Assemble ``tables/Supplementary_Tables_S1-S6.xlsx`` (Online Resource 2) 1:1 from CSVs."""
    meta_by_name = {m["name"]: m for m in (table_meta or [])}
    wb = openpyxl.Workbook()
    wb.properties.creator = AUTHOR_NAME
    wb.properties.lastModifiedBy = AUTHOR_NAME
    wb.properties.title = "Supplementary Tables S1-S6 (Online Resource 2)"
    wb.properties.subject = ARTICLE_TITLE
    wb.properties.description = f"{TARGET_JOURNAL} Online Resource 2 — exposome-mixtures-public v0.2.0"
    wb.properties.created = DETERMINISTIC_XLSX_DT
    wb.properties.modified = DETERMINISTIC_XLSX_DT

    header_fill = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
    sub_fill = PatternFill(start_color="E8EEF5", end_color="E8EEF5", fill_type="solid")
    zebra_fill = PatternFill(start_color="F6F8FA", end_color="F6F8FA", fill_type="solid")
    thin = Side(border_style="thin", color="D0D7DE")
    cell_border = Border(left=thin, right=thin, top=thin, bottom=thin)

    title_font = Font(name="Arial", size=12, bold=True, color="1B365D")
    label_font = Font(name="Arial", size=9.5, bold=True, color="1A1A1A")
    header_font = Font(name="Arial", size=9.5, bold=True, color="FFFFFF")
    body_font = Font(name="Arial", size=9.0, color="1A1A1A")

    ws_idx = wb.active
    ws_idx.title = "README_Index"
    ws_idx.views.sheetView[0].showGridLines = True

    ws_idx.merge_cells("A1:F1")
    c_top = ws_idx["A1"]
    c_top.value = f"{TARGET_JOURNAL} — Online Resource 2: Supplementary Tables S1–S6"
    c_top.data_type = "s"
    c_top.font = title_font
    c_top.alignment = Alignment(vertical="center", horizontal="left")
    ws_idx.row_dimensions[1].height = 24

    esm_rows = [
        ("Article Title", ARTICLE_TITLE),
        ("Journal", TARGET_JOURNAL),
        ("Electronic Supplementary Material", "Online Resource 2 (tables/Supplementary_Tables_S1-S6.xlsx)"),
        ("Authors", AUTHORS_LINE),
        ("Affiliations", AFFILIATIONS_LINE),
        ("ORCIDs", ORCIDS_LINE),
        ("Corresponding Author", f"{AUTHOR_NAME} ({AUTHOR_EMAIL})"),
        ("Dataset / Code Version", "exposome-mixtures-public v0.2.0 (2026-12-10; SEED = 20261208)"),
        ("Epistemic Boundary Note", "Histone lactylation (PFKFB3-lactate-H3K18la) is strictly a falsifiable proposal [P], not measured or inferred in NHANES."),
        ("Missing-Value Convention", f"'{MISSING_TOKEN}' denotes structurally inapplicable or unavailable entries (zero NaN, Inf, or Excel error tokens)."),
    ]
    for r_i, (k_lbl, v_txt) in enumerate(esm_rows, start=2):
        ck = ws_idx.cell(row=r_i, column=1)
        _assign_safe_cell(ck, k_lbl)
        ck.font = label_font
        ck.fill = sub_fill
        ck.border = cell_border
        ck.alignment = Alignment(vertical="top", horizontal="left", wrap_text=True)
        ws_idx.merge_cells(start_row=r_i, start_column=2, end_row=r_i, end_column=6)
        cv = ws_idx.cell(row=r_i, column=2)
        _assign_safe_cell(cv, v_txt)
        cv.font = body_font
        cv.border = cell_border
        cv.alignment = Alignment(vertical="top", horizontal="left", wrap_text=True)
        for col_pad in range(3, 7):
            ws_idx.cell(row=r_i, column=col_pad).border = cell_border
        ws_idx.row_dimensions[r_i].height = 26 if len(v_txt) > 105 else 18

    idx_header_row = len(esm_rows) + 3
    idx_headers = ["Worksheet", "Source CSV", "Table Title", "Data Rows", "Columns", "Source CSV SHA-256"]
    for c_i, h_txt in enumerate(idx_headers, start=1):
        ch = ws_idx.cell(row=idx_header_row, column=c_i)
        _assign_safe_cell(ch, h_txt)
        ch.font = header_font
        ch.fill = header_fill
        ch.border = cell_border
        ch.alignment = Alignment(vertical="center", horizontal="left")
    ws_idx.row_dimensions[idx_header_row].height = 20

    sheet_summary: list[dict[str, Any]] = []
    for s_num in range(1, 7):
        stem = f"TableS{s_num}"
        sheet_name = f"Table_S{s_num}"
        csv_path = repo / "tables" / f"{stem}.csv"
        if not csv_path.is_file():
            raise FileNotFoundError(f"Required CSV missing for workbook assembly: {csv_path}")
        with csv_path.open("r", encoding="utf-8", newline="") as fh:
            all_rows = list(csv.reader(fh))
        headers = all_rows[0]
        data_rows = all_rows[1:]

        ws = wb.create_sheet(title=sheet_name)
        ws.freeze_panes = "A2"
        max_lens = [len(h) for h in headers]

        for c_i, h_txt in enumerate(headers, start=1):
            ch = ws.cell(row=1, column=c_i)
            _assign_safe_cell(ch, h_txt)
            ch.font = header_font
            ch.fill = header_fill
            ch.border = cell_border
            ch.alignment = Alignment(vertical="center", horizontal="left", wrap_text=True)
        ws.row_dimensions[1].height = 22

        for r_i, r_vals in enumerate(data_rows, start=2):
            use_zebra = r_i % 2 == 1
            for c_i, raw_val in enumerate(r_vals, start=1):
                cell = ws.cell(row=r_i, column=c_i)
                _assign_safe_cell(cell, raw_val)
                cell.font = body_font
                cell.border = cell_border
                if use_zebra:
                    cell.fill = zebra_fill
                cell.alignment = Alignment(
                    vertical="top",
                    horizontal="right" if isinstance(cell.value, (int, float)) else "left",
                    wrap_text=len(raw_val) > 48,
                )
                if len(raw_val) > max_lens[c_i - 1]:
                    max_lens[c_i - 1] = len(raw_val)

        for c_i, mlen in enumerate(max_lens, start=1):
            ws.column_dimensions[get_column_letter(c_i)].width = max(10.0, min(46.0, float(mlen) + 3.0))
        if headers:
            ws.auto_filter.ref = f"A1:{get_column_letter(len(headers))}{max(1, len(all_rows))}"

        csv_digest = meta_by_name[stem]["csv_sha256"] if stem in meta_by_name else sha256_file(csv_path)
        title_str = meta_by_name[stem]["title"] if stem in meta_by_name else TABLES1_TITLE_MAP[stem]
        r_idx = idx_header_row + s_num
        idx_vals = [sheet_name, f"tables/{stem}.csv", title_str, str(len(data_rows)), str(len(headers)), csv_digest]
        for c_i, val in enumerate(idx_vals, start=1):
            ci = ws_idx.cell(row=r_idx, column=c_i)
            _assign_safe_cell(ci, val)
            ci.font = body_font
            ci.border = cell_border
            if s_num % 2 == 0:
                ci.fill = zebra_fill
            ci.alignment = Alignment(
                vertical="top",
                horizontal="right" if c_i in (4, 5) else "left",
                wrap_text=c_i == 3,
            )
        ws_idx.row_dimensions[r_idx].height = 36
        sheet_summary.append({"sheet": sheet_name, "rows": len(data_rows), "cols": len(headers)})

    ws_idx.freeze_panes = f"A{idx_header_row + 1}"
    for c_i, width in enumerate([30.0, 22.0, 56.0, 12.0, 10.0, 38.0], start=1):
        ws_idx.column_dimensions[get_column_letter(c_i)].width = width

    out_path = repo / "tables" / "Supplementary_Tables_S1-S6.xlsx"
    _write_deterministic_xlsx(wb, out_path)
    return {
        "path": "tables/Supplementary_Tables_S1-S6.xlsx",
        "sheets": wb.sheetnames,
        "sheet_count": len(wb.sheetnames),
        "sheet_summary": sheet_summary,
        "bytes": out_path.stat().st_size,
        "sha256": sha256_file(out_path),
    }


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
        ("TableS2", lambda: _build_tables2(repo, d1, v1, p1)),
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
