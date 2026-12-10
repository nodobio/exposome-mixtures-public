"""Deterministic 600 DPI publication figure generators (PNG + vectorial PDF).

Produces ``Fig1``-``Fig5``, ``FigS1``-``FigS3``, and ``Graphical_Abstract``
(exact ``8.25 x 4.45 in`` @ ``600 DPI`` = ``4950 x 2670 px``) in ``figures/``
directly from ``results/*.json`` and ``data/curated/toxcast_v43_selective_ac50.csv``
(v0.2.0) using an Okabe-Ito / Viridis colorblind-safe palette on ``#FFFFFF``.
"""

from __future__ import annotations

import csv
import math
from datetime import datetime
from pathlib import Path
from typing import Any

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

from exposome_mixtures.io_provenance import read_json_strict, sha256_file
from exposome_mixtures.plotting.style import (
    FAMILY_COLORS,
    OKABE_ITO,
    add_panel_label,
    apply_pub_style,
    save_pub_figure,
)

SHORT_OUTCOME = {
    "log_hscrp": "log(hs-CRP)",
    "log_homair": "log(HOMA-IR)",
    "log_alt": "log(ALT)",
    "log_ggt": "log(GGT)",
    "non_hdl": "Non-HDL (mg/dL)",
    "height_cm": "Height (cm)\n[neg. ctrl]",
}

FAMILY_LABEL = {
    "PFAS": "PFAS",
    "phenols_uv": "Phenols / UV",
    "parabens": "Parabens",
    "phthalates": "Phthalates",
    "pesticides": "Pesticides",
    "Phenols": "Phenols",
    "Phthalates": "Phthalates",
    "Pesticides": "Pesticides",
}


def _parse_utc(iso: str) -> datetime:
    return datetime.fromisoformat(iso.replace("Z", "+00:00"))


def _record_fig(name: str, png_path: Path, pdf_path: Path) -> dict[str, Any]:
    return {
        "name": name,
        "png_bytes": png_path.stat().st_size,
        "pdf_bytes": pdf_path.stat().st_size,
        "png_sha256": sha256_file(png_path),
        "pdf_sha256": sha256_file(pdf_path),
    }


def _make_fig1(repo: Path, d1: dict, v1: dict, p1: dict, d2: dict, d3: dict) -> dict[str, Any]:
    """Fig1: Study architecture, monotonic ISO-8601 UTC chain, and NHANES sample attrition."""
    fig = plt.figure(figsize=(11.6, 7.0), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.16, 1.0],
        width_ratios=[1.22, 1.0],
        hspace=0.40,
        wspace=0.28,
        left=0.05,
        right=0.98,
        top=0.92,
        bottom=0.09,
    )

    prereg = read_json_strict(repo / "preregistration" / "preregistration_protocol_v1.json")
    val_man = read_json_strict(repo / "data" / "curated" / "manifest_nhanes_validation_sha256.json")
    lock_lines = [
        ln
        for ln in (repo / "preregistration" / "PREREGISTRATION_LOCK.sha256").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    n_locked = len(lock_lines)
    n_val_xpt = int(val_man["file_count"])
    n_i = d1["attrition"]["adults_complete_core_panel"]
    n_i_fast = d1["attrition"]["fasting_subcohort_wt_pos_8_24h"]
    n_j = v1["attrition"]["adults_complete_core_panel"]
    n_j_fast = v1["attrition"]["fasting_subcohort_wt_pos_8_24h"]
    n_pool = p1["pooled_2015_2018_1A"]["n_complete_adults"]
    n_1b = p1["cohort_1B_2013_2018_edc"]["n_complete_adults_total"]
    n_1c = p1["cohort_1C_2011_2012_thyroid"]["n_complete_adults"]
    n_1d = p1["cohort_1D_2021_2023_pfas"]["n_complete_adults"]
    bf = d2["toxcast_v43"]["burst_filter_impact"]
    ice = d2["toxcast_v43"]["ice_v42_concordance"]
    ess = d2["ctd_human_9606"]["permutation_diagnostics"]["ess"]
    max_mass_err = max(v["ode_simulation"]["max_rel_mass_balance_error"] for v in d3["ode_pbtk_radau_verification"].values())
    n_gsa = len(d3["global_sensitivity_analysis"]["parameter_bounds"])

    # Panel A: Workflow architecture diagram spanning top row
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 38)
    ax_a.axis("off")
    ax_a.set_title(
        "Triangulated Clean-Room Workflow (v0.2.0): Real-World Co-Exposure, Bioactivity, and Toxicokinetics",
        loc="left",
        pad=6,
        fontsize=9.4,
    )
    add_panel_label(ax_a, "A", x=-0.015, y=1.03)

    def draw_box(x: float, y: float, w: float, h: float, title: str, body: str, color: str, fill: str) -> None:
        rect = mpatches.FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.6,rounding_size=1.2",
            linewidth=1.25,
            edgecolor=color,
            facecolor=fill,
        )
        ax_a.add_patch(rect)
        ax_a.text(x + w / 2, y + h - 2.1, title, ha="center", va="top", fontsize=7.5, fontweight="bold", color=color)
        ax_a.text(x + w / 2, y + h / 2 - 1.5, body, ha="center", va="center", fontsize=6.3, color="#1F2937", linespacing=1.27)

    def arrow(x0: float, y0: float, x1: float, y1: float, color: str = "#444444") -> None:
        ax_a.annotate(
            "",
            xy=(x1, y1),
            xytext=(x0, y0),
            arrowprops={"arrowstyle": "-|>,head_length=0.55,head_width=0.32", "color": color, "lw": 1.15},
        )

    draw_box(
        1.0, 21.0, 21.0, 13.8,
        "EXP-1 Discovery [I]",
        f"NHANES 2015–2016 (Subsample B)\n5 panels, 27 core (>=60% LOD)\nn = {n_i:,} ({n_i_fast:,} fasting; 0% PHAFSTHR miss.)\nO'Brien UCr + Deming bridge\n+ Rx/medication flags (DIQ/BPQ/RXQ)",
        OKABE_ITO["blue"], "#EDF5FB",
    )
    draw_box(
        26.3, 21.0, 19.0, 13.8,
        "SHA-256 Lock (UTC)",
        f"PREREGISTRATION_LOCK\n{n_locked} immutable files sealed\nraw_nhanes_validation/ = 0 entries\nPost-audit reproducible rebuild\n(external_registry = false)",
        OKABE_ITO["charcoal"], "#F3F4F6",
    )
    draw_box(
        49.6, 21.0, 21.4, 13.8,
        "EXP-1 Validation [J]",
        f"NHANES 2017–2018 (post-lock)\nOne-shot evaluation\nn = {n_j:,} ({n_j_fast:,} fasting)\nqgcomp, WQS, ARD GP-KMR, ENet\nNeg. control: standing height",
        OKABE_ITO["sky"], "#ECF7FC",
    )
    draw_box(
        75.3, 21.0, 23.4, 13.8,
        "Ancillary Cohorts",
        f"Pooled 1A: n = {n_pool:,} (WTSB4YR)\n1B EDC 2013–18: n = {n_1b:,}\n1C Thyroid 2011–12: n = {n_1c:,} (5 endpts)\n1D PFAS 2021–23: n = {n_1d:,} (7 endpts)\nGlobal BH-FDR (m = 17 / 18 / 20)",
        OKABE_ITO["blue"], "#F4F8FC",
    )

    draw_box(
        1.0, 2.2, 29.3, 13.8,
        "EXP-2 Mechanistic Convergence",
        f"ToxCast invitrodb v4.3 (31/34 tested, 150 aeids)\nJudson 2016 burst filter (Z >= 3): {bf['active_raw_hitc90']} -> {bf['selective_z3_primary']} hits\nICE v4.2: {ice['percent_agreement']:.2f}% (κ = {ice['cohens_kappa']:.3f}); species/QC/rep. audit\nCTD 9606: 10,000 Curveball (ESS = {ess:,.1f})\nGEO: GSE284321, GSE274318, GSE144775",
        OKABE_ITO["green"], "#EBF7F3",
    )
    draw_box(
        34.8, 2.2, 31.4, 13.8,
        "HT-TK + 6-Comp. Radau ODE (EXP-3)",
        f"CRAN httk v3.0.0 + PFAS renal/ileal clearance\n6-comp. Radau ODE (mass balance <= {max_mass_err:.2e})\nTier-2 organ mHI; Auth.-16 / Sys.-Cal. / Cons. HI\nSystemic BER (BP3 F_ue=0.10) + Armitage / Ion. 1536\nAblations A1–A4 + {n_gsa}-param Sobol & PRCC",
        OKABE_ITO["vermilion"], "#FDF1EB",
    )
    draw_box(
        70.7, 2.2, 28.0, 13.8,
        "Epistemic Guardrail [P]",
        "H3K18la lactylation = STRICTLY [P]\nNot measured or inferred in NHANES\n0/7 CTD glycolytic/epig. survive perm.\n5/7 unprobed in GSE144775; 0/9 ρ overlap\nExplicit wet-lab falsification criterion",
        OKABE_ITO["purple"], "#FAF0F5",
    )

    arrow(22.6, 27.9, 25.7, 27.9, OKABE_ITO["blue"])
    arrow(45.9, 27.9, 49.0, 27.9, OKABE_ITO["charcoal"])
    arrow(71.6, 27.9, 74.7, 27.9, OKABE_ITO["sky"])
    arrow(15.6, 16.6, 33.8, 20.4, OKABE_ITO["green"])
    arrow(30.9, 9.1, 34.2, 9.1, OKABE_ITO["green"])
    arrow(60.3, 20.4, 52.0, 16.6, OKABE_ITO["vermilion"])
    arrow(66.8, 9.1, 70.1, 9.1, OKABE_ITO["purple"])

    # Panel B: Strictly Monotonic ISO-8601 UTC Timeline relative to pipeline t0
    ax_b = fig.add_subplot(gs[1, 0])
    events = [
        ("1. EXP-2 frozen", d2["exp2_completed_utc"], OKABE_ITO["green"], "ToxCast + CTD + GEO"),
        ("2. EXP-1 [I] frozen", d1["discovery_frozen_utc"], OKABE_ITO["blue"], "2015–2016 discovery"),
        ("3. Prereg. LOCK", prereg["preregistration_locked_utc"], OKABE_ITO["charcoal"], f"{n_locked} files · val. dir = 0"),
        ("4. [J] ingest start", v1["validation_ingest_start_utc"], OKABE_ITO["orange"], "Begin *_J.xpt ingest"),
        ("5. [J] manifest", v1["validation_raw_manifest_utc"], OKABE_ITO["orange"], f"{n_val_xpt}/{n_val_xpt} XPT sealed"),
        ("6. [J] one-shot eval", v1["validation_oneshot_eval_utc"], OKABE_ITO["sky"], "Post-lock single run"),
        ("7. EXP-3 HT-TK eval", d3["exp3_eval_utc"], OKABE_ITO["vermilion"], "BER + A1–A4 + Sobol"),
    ]
    dts = [_parse_utc(e[1]) for e in events]
    t0 = min(dts)
    t_mins = [(dt - t0).total_seconds() / 60.0 for dt in dts]
    span = max(max(t_mins), 1.0)
    pad_l = span * 0.055
    pad_r = span * 0.085
    dx_lbl = span * 0.025

    ys = np.arange(len(events))[::-1]
    ax_b.plot(t_mins, ys, color="#B0B8C1", lw=1.4, zorder=1)
    ax_b.axvline(t_mins[2], color=OKABE_ITO["vermilion"], ls="--", lw=1.0, alpha=0.85, zorder=1)
    ax_b.text(
        t_mins[2] - dx_lbl * 0.7, 0.05,
        f"Lock barrier\n({n_locked} files, val. = 0)",
        fontsize=6.1, color=OKABE_ITO["vermilion"], fontweight="bold", va="bottom", ha="right",
        bbox={"facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.85, "pad": 0.25},
    )
    for y, tm, (lbl, iso, col, sub) in zip(ys, t_mins, events, strict=True):
        short_t = iso.split("T")[1][:8] + "Z"
        marker = "s" if "LOCK" in lbl else "o"
        ax_b.scatter([tm], [y], s=58, color=col, edgecolor="#FFFFFF", lw=0.8, marker=marker, zorder=3)
        if tm < span * 0.55:
            ax_b.text(
                tm + dx_lbl, y, f"{short_t} (+{tm:.1f}m) · {sub}",
                va="center", ha="left", fontsize=6.0, color="#222222",
                bbox={"facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.82, "pad": 0.15},
            )
        else:
            ax_b.text(
                tm - dx_lbl, y, f"{short_t} (+{tm:.1f}m) · {sub}",
                va="center", ha="right", fontsize=6.0, color="#222222",
                bbox={"facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.82, "pad": 0.15},
            )

    t0_disp = t0.strftime("%Y-%m-%dT%H:%M:%SZ")
    ax_b.set_yticks(ys)
    ax_b.set_yticklabels([e[0] for e in events], fontsize=7.1)
    ax_b.set_xlim(-pad_l, span + pad_r)
    ax_b.set_ylim(-0.7, 6.7)
    ax_b.set_xlabel(f"Elapsed time since {t0_disp} (minutes)")
    ax_b.set_title("Monotonic UTC Causal Chain (t1 < t2 < t3 < t4 <= t5 < t6 < t7)", loc="left", fontsize=8.4)
    ax_b.grid(axis="x", alpha=0.6)
    add_panel_label(ax_b, "B", x=-0.22, y=1.05)

    # Panel C: NHANES sample attrition (Discovery [I] vs Validation [J])
    ax_c = fig.add_subplot(gs[1, 1])
    stages = [
        ("total_demo_rows", "Total DEMO\nparticipants"),
        ("subsample_b_5panel_wt_pos_12plus", "5-panel Sub. B\nage >=12 y"),
        ("adults_age_ge_20", "Adults\nage >=20 y"),
        ("adults_nonpreg_with_ucr", "Non-preg.\nwith UCr"),
        ("adults_complete_core_panel", "Complete 27\ncore panel"),
        ("fasting_subcohort_wt_pos_8_24h", "Fasting 8–24 h\n(HOMA-IR)"),
    ]
    x = np.arange(len(stages))
    w = 0.37
    vals_i = [d1["attrition"][k] for k, _ in stages]
    vals_j = [v1["attrition"][k] for k, _ in stages]
    ymax = max(vals_i + vals_j)
    b1 = ax_c.bar(x - w / 2, vals_i, w, color=OKABE_ITO["blue"], label="Discovery 2015–2016 [I]")
    b2 = ax_c.bar(x + w / 2, vals_j, w, color=OKABE_ITO["orange"], label="Validation 2017–2018 [J]")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax_c.text(
                bar.get_x() + bar.get_width() / 2, h + ymax * 0.014, f"{int(h):,}",
                ha="center", va="bottom", fontsize=5.4, color="#222222",
            )
    ax_c.set_xticks(x)
    ax_c.set_xticklabels([lbl for _, lbl in stages], fontsize=6.4)
    ax_c.set_ylabel("Unweighted participants (N)")
    ax_c.set_ylim(0, ymax * 1.15)
    ax_c.set_title("NHANES Subsample B Attrition (No Disjoint Merges)", loc="left", fontsize=8.4)
    ax_c.legend(loc="upper right", fontsize=6.6)
    ax_c.grid(axis="y", alpha=0.6)
    add_panel_label(ax_c, "C", x=-0.13, y=1.05)

    out_stem = repo / "figures" / "Fig1"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig1", png_p, pdf_p)


def _make_fig2(repo: Path, d1: dict, v1: dict, p1: dict) -> dict[str, Any]:
    """Fig2: EXP-1 mixture associations (validation, by-class, ancillary 1C 5-endpoint & 1D)."""
    fig = plt.figure(figsize=(11.8, 7.4), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.12, 1.05],
        width_ratios=[1.34, 1.04],
        hspace=0.40,
        wspace=0.33,
        left=0.09,
        right=0.97,
        top=0.92,
        bottom=0.09,
    )

    pool = p1["pooled_2015_2018_1A"]
    primary_order = ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl"]
    log_outcomes = ["log_hscrp", "log_homair", "log_alt", "log_ggt"]
    n_same = sum(1 for o in primary_order if v1["primary_outcomes"][o]["same_sign_psi"])

    # Panel A: Forest plot of qgcomp psi (log-scale primary outcomes)
    ax_a = fig.add_subplot(gs[0, 0])
    y_base = np.arange(len(log_outcomes))[::-1]
    offsets = [0.22, 0.0, -0.22]
    series_spec = [
        ("Discovery 2015–2016 [I]", OKABE_ITO["blue"], "o", lambda o: d1["primary_outcomes"][o]["qgcomp"]),
        ("Validation 2017–2018 [J] (one-shot)", OKABE_ITO["orange"], "s", lambda o: v1["primary_outcomes"][o]["qgcomp_refit"]),
        ("Pooled 2015–2018 1A", OKABE_ITO["charcoal"], "D", lambda o: pool["primary_outcomes"][o]["qgcomp"]),
    ]
    ax_a.axvline(0.0, color="#666666", ls="--", lw=0.9, zorder=1)
    min_lo, max_hi = 0.0, 0.0
    for (slabel, col, mk, getter), dy in zip(series_spec, offsets, strict=True):
        xs, xerr_l, xerr_u, ys = [], [], [], []
        for idx, oid in enumerate(log_outcomes):
            q = getter(oid)
            est = q["psi"]
            lo, hi = q["ci95_taylor"]
            min_lo = min(min_lo, lo)
            max_hi = max(max_hi, hi)
            xs.append(est)
            xerr_l.append(est - lo)
            xerr_u.append(hi - est)
            ys.append(y_base[idx] + dy)
        ax_a.errorbar(
            xs, ys, xerr=[xerr_l, xerr_u], fmt=mk, color=col, markersize=5.0,
            capsize=2.5, elinewidth=1.15, label=slabel, zorder=3,
        )
        for idx, oid in enumerate(log_outcomes):
            q = getter(oid)
            star = "*" if q["p_taylor"] < 0.05 else ""
            hi = q["ci95_taylor"][1]
            tx = max(hi + 0.015, 0.014)
            ax_a.text(
                tx, y_base[idx] + dy,
                f"{q['psi']:+.3f} (p={q['p_taylor']:.3f}{star})",
                va="center", ha="left", fontsize=5.7, color=col,
                bbox={"facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.86, "pad": 0.25},
            )

    ax_a.set_yticks(y_base)
    ax_a.set_yticklabels([SHORT_OUTCOME[o] for o in log_outcomes], fontsize=7.7)
    ax_a.set_xlim(min(-0.52, min_lo - 0.10), max(0.56, max_hi + 0.34))
    ax_a.set_ylim(-0.55, 3.6)
    ax_a.set_xlabel("Quantile g-computation overall mixture effect, ψ (per simultaneous quartile, log scale)")
    ax_a.set_title(f"Omnibus 27-Analyte qgcomp ({n_same}/5 Same Sign in Validation [J])", loc="left", fontsize=8.7)
    ax_a.legend(loc="lower left", fontsize=6.3)
    ax_a.grid(axis="x", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.15, y=1.05)

    # Panel B: Non-HDL cholesterol & negative control (height_cm) on native units
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], hspace=0.82)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0])

    ax_b1.axvline(0.0, color="#666666", ls="--", lw=0.85)
    nh_rows = [
        ("[I] Disc.", d1["primary_outcomes"]["non_hdl"]["qgcomp"], OKABE_ITO["blue"], "o"),
        ("[J] Val.", v1["primary_outcomes"]["non_hdl"]["qgcomp_refit"], OKABE_ITO["orange"], "s"),
        ("Pooled 1A", pool["primary_outcomes"]["non_hdl"]["qgcomp"], OKABE_ITO["charcoal"], "D"),
        ("1D PFAS [L]", p1["cohort_1D_2021_2023_pfas"]["outcomes"]["non_hdl"]["qgcomp"], OKABE_ITO["vermilion"], "^"),
    ]
    nh_lo, nh_hi = 0.0, 0.0
    for i, (lbl, q, col, mk) in enumerate(nh_rows[::-1]):
        est, (lo, hi) = q["psi"], q["ci95_taylor"]
        nh_lo, nh_hi = min(nh_lo, lo), max(nh_hi, hi)
        ax_b1.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ms=4.8, capsize=2.4, lw=1.15)
        ptxt = f"p={q['p_taylor']:.1e}" if q["p_taylor"] < 1e-3 else f"p={q['p_taylor']:.3f}"
        ax_b1.text(hi + 0.7, i, f"{est:+.2f} ({ptxt})", va="center", ha="left", fontsize=5.6, color=col)
    ax_b1.set_yticks(range(4))
    ax_b1.set_yticklabels([r[0] for r in nh_rows[::-1]], fontsize=6.9)
    ax_b1.set_xlim(nh_lo - 2.8, nh_hi + 13.8)
    ax_b1.set_xlabel("ψ (mg/dL per quartile)", fontsize=7.1)
    ax_b1.set_title("Non-HDL Cholesterol (mg/dL) & Cohort 1D PFAS", loc="left", fontsize=8.2)
    ax_b1.grid(axis="x", alpha=0.55)
    add_panel_label(ax_b1, "B", x=-0.18, y=1.10)

    ax_b2.axvline(0.0, color="#666666", ls="--", lw=0.85)
    ht_rows = [
        ("[I] Disc.", d1["secondary_and_negative_control"]["height_cm"], OKABE_ITO["blue"], "o"),
        ("[J] Val.", v1["secondary_and_negative_control"]["height_cm"], OKABE_ITO["orange"], "s"),
        ("Pooled 1A", pool["negative_control_height_cm"], OKABE_ITO["charcoal"], "D"),
    ]
    ht_lo, ht_hi = 0.0, 0.0
    for i, (lbl, q, col, mk) in enumerate(ht_rows[::-1]):
        est, (lo, hi) = q["psi"], q["ci95_taylor"]
        ht_lo, ht_hi = min(ht_lo, lo), max(ht_hi, hi)
        ax_b2.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ms=4.8, capsize=2.4, lw=1.15)
        ax_b2.text(hi + 0.12, i, f"{est:+.2f} cm (p={q['p_taylor']:.3f})", va="center", ha="left", fontsize=5.6, color=col)
    ax_b2.set_yticks(range(3))
    ax_b2.set_yticklabels([r[0] for r in ht_rows[::-1]], fontsize=6.9)
    ax_b2.set_xlim(ht_lo - 0.5, ht_hi + 2.3)
    ax_b2.set_xlabel("ψ (cm per quartile; expected null)", fontsize=7.1)
    ax_b2.set_title("Negative Control Outcome: Adult Standing Height (BMXHT)", loc="left", fontsize=8.2)
    ax_b2.grid(axis="x", alpha=0.55)

    # Panel C: Pooled 2015-2018 by-class qgcomp heatmap
    ax_c = fig.add_subplot(gs[1, 0])
    fams = ["PFAS", "Phenols", "Phthalates", "Pesticides"]
    tmat = np.zeros((len(fams), len(primary_order)))
    pmat = np.ones_like(tmat)
    psimat = np.zeros_like(tmat)
    for i, f in enumerate(fams):
        for j, o in enumerate(primary_order):
            bc = pool["by_class_qgcomp"][f][o]
            psimat[i, j] = bc["psi"]
            pmat[i, j] = bc["p_taylor"]
            tmat[i, j] = bc["psi"] / bc["se_taylor"]

    im = ax_c.imshow(tmat, cmap="PuOr_r", vmin=-3.5, vmax=3.5, aspect="auto")
    for i in range(len(fams)):
        for j in range(len(primary_order)):
            p_val = pmat[i, j]
            star = "**" if p_val < 0.01 else ("*" if p_val < 0.05 else "")
            val_str = f"{psimat[i, j]:+.2f}" if primary_order[j] == "non_hdl" else f"{psimat[i, j]:+.3f}"
            txt_col = "#FFFFFF" if abs(tmat[i, j]) > 2.25 else "#111111"
            ax_c.text(
                j, i, f"{val_str}{star}\n(p={p_val:.3f})",
                ha="center", va="center", fontsize=6.3, color=txt_col,
                fontweight="bold" if p_val < 0.05 else "normal",
            )
    ax_c.set_xticks(range(len(primary_order)))
    ax_c.set_xticklabels([SHORT_OUTCOME[o] for o in primary_order], fontsize=6.9)
    ax_c.set_yticks(range(len(fams)))
    ax_c.set_yticklabels(
        [f"{f}\n(k={len(d1['by_class_qgcomp'][f]['log_alt']['chemicals'])})" for f in fams],
        fontsize=7.2,
    )
    ax_c.set_title(f"Pooled 1A By-Class qgcomp: Opposite-Signed Class Effects (n = {pool['n_complete_adults']:,})", loc="left", fontsize=8.5)
    cbar = fig.colorbar(im, ax=ax_c, fraction=0.04, pad=0.02)
    cbar.set_label("Taylor t-statistic (ψ / SE)", fontsize=6.9)
    cbar.ax.tick_params(labelsize=6.4)
    add_panel_label(ax_c, "C", x=-0.15, y=1.05)

    # Panel D: Ancillary Cohort 1C Thyroid (5 endpoints, explicit units) & Cohort 1D PFAS (log outcomes)
    ax_d = fig.add_subplot(gs[1, 1])
    c1c_blk = p1["cohort_1C_2011_2012_thyroid"]
    c1d_blk = p1["cohort_1D_2021_2023_pfas"]
    c1c = c1c_blk["outcomes"]
    c1d = c1d_blk["outcomes"]
    anc_items = [
        ("1C: FT3:FT4 (pg/mL)/(ng/dL)", c1c["ft3_ft4_ratio"]["qgcomp"], c1c["ft3_ft4_ratio"]["qgcomp"]["q_bh_thyroid5"], OKABE_ITO["purple"]),
        ("1C: FT4 (ng/dL)", c1c["ft4"]["qgcomp"], c1c["ft4"]["qgcomp"]["q_bh_thyroid5"], OKABE_ITO["purple"]),
        ("1C: FT3 (pg/mL)", c1c["ft3"]["qgcomp"], c1c["ft3"]["qgcomp"]["q_bh_thyroid5"], OKABE_ITO["purple"]),
        ("1C: log(TSH, mIU/L)", c1c["log_tsh"]["qgcomp"], c1c["log_tsh"]["qgcomp"]["q_bh_thyroid5"], OKABE_ITO["purple"]),
        ("1C: Total T4 (µg/dL)", c1c["tt4"]["qgcomp"], c1c["tt4"]["qgcomp"]["q_bh_thyroid5"], OKABE_ITO["purple"]),
        ("1D: log(hs-CRP, mg/L)", c1d["log_hscrp"]["qgcomp"], c1d["log_hscrp"]["qgcomp"]["q_bh_primary5"], OKABE_ITO["vermilion"]),
        ("1D: log(HOMA-IR)", c1d["log_homair"]["qgcomp"], c1d["log_homair"]["qgcomp"]["q_bh_primary5"], OKABE_ITO["vermilion"]),
        ("1D: log(ALT, U/L)", c1d["log_alt"]["qgcomp"], c1d["log_alt"]["qgcomp"]["q_bh_primary5"], OKABE_ITO["vermilion"]),
        ("1D: log(GGT, U/L)", c1d["log_ggt"]["qgcomp"], c1d["log_ggt"]["qgcomp"]["q_bh_primary5"], OKABE_ITO["vermilion"]),
    ]
    ax_d.axvline(0.0, color="#666666", ls="--", lw=0.85)
    ax_d.axhline(3.5, color="#CCCCCC", ls=":", lw=0.9)
    d_lo, d_hi = 0.0, 0.0
    for i, (lbl, q, qbh, col) in enumerate(anc_items[::-1]):
        est, (lo, hi) = q["psi"], q["ci95_taylor"]
        d_lo, d_hi = min(d_lo, lo), max(d_hi, hi)
        mk = "s" if lbl.startswith("1C") else "^"
        ax_d.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ms=4.5, capsize=2.2, lw=1.1)
        sig_tag = " †" if qbh < 0.05 else (" *" if q["p_taylor"] < 0.05 else "")
        tx = max(hi + 0.018, 0.015)
        ax_d.text(
            tx, i, f"{est:+.3f} (q={qbh:.3f}{sig_tag})",
            va="center", ha="left", fontsize=5.3, color=col,
            bbox={"facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.85, "pad": 0.18},
        )
    ax_d.set_yticks(range(len(anc_items)))
    ax_d.set_yticklabels([x[0] for x in anc_items[::-1]], fontsize=6.1)
    ax_d.set_xlim(d_lo - 0.08, max(0.55, d_hi + 0.44))
    ax_d.set_xlabel("qgcomp ψ per quartile (native/log unit; † q < 0.05; * p < 0.05)", fontsize=6.9)
    ax_d.set_title(
        f"Ancillary 1C Thyroid (n={c1c_blk['n_complete_adults']:,}) & 1D PFAS (n={c1d_blk['n_complete_adults']:,})",
        loc="left",
        fontsize=8.2,
    )
    ax_d.grid(axis="x", alpha=0.55)
    add_panel_label(ax_d, "D", x=-0.26, y=1.05)

    out_stem = repo / "figures" / "Fig2"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig2", png_p, pdf_p)


def _make_fig3(repo: Path, d2: dict) -> dict[str, Any]:
    """Fig3: ToxCast invitrodb v4.3 receptor convergence, burst filter, quality audit, and ICE v4.2 concordance."""
    fig = plt.figure(figsize=(11.8, 7.0), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.04, 1.0],
        width_ratios=[1.08, 1.44],
        hspace=0.39,
        wspace=0.28,
        left=0.07,
        right=0.97,
        top=0.92,
        bottom=0.09,
    )

    tc = d2["toxcast_v43"]
    bf = tc["burst_filter_impact"]
    sqa = tc["selectivity_quality_audit"]
    cy_def = sqa["cytotoxicity_default_1000_um_audit"]["cytotox_lower_bound_eq_1000_um"]
    sp_a = sqa["species_audit"]
    aqc_p = sqa["analytical_qc_selective_audit"]["analytical_qc_pass_sensitivity_summary"]
    rep_a = sqa["replicate_concordance_selective_audit"]

    axes_order = ["ESR1", "ESR2", "PXR_CAR", "PPARG", "AR", "NFE2L2", "PPARA", "AHR", "THR"]
    axes_order = sorted(axes_order, key=lambda a: tc["by_receptor_axis"][a]["n_active_raw_hitc90"])

    # Panel A: Stacked selective vs cytotoxicity burst removed
    ax_a = fig.add_subplot(gs[0, 0])
    y = np.arange(len(axes_order))
    sel = [tc["by_receptor_axis"][a]["n_selective_z3"] for a in axes_order]
    bst = [tc["by_receptor_axis"][a]["n_burst_removed"] for a in axes_order]
    ax_a.barh(
        y, sel, color=OKABE_ITO["blue"],
        label=f"Selective (Z >= 3.0 & AC50 < LB): {bf['selective_z3_primary']}",
    )
    ax_a.barh(
        y, bst, left=sel, color=OKABE_ITO["vermilion"], alpha=0.82,
        label=f"Cytotoxicity-burst removed: {bf['burst_artifacts_removed']} ({bf['pct_raw_hits_removed_by_burst_filter']:.1f}%)",
    )
    max_tot = max(s + b for s, b in zip(sel, bst, strict=True))
    for i, a in enumerate(axes_order):
        tot = sel[i] + bst[i]
        nf = tc["by_receptor_axis"][a]["n_families_converging_selective"]
        ax_a.text(tot + 3.0, i, f"{sel[i]}/{tot} ({nf}/5 fam)", va="center", ha="left", fontsize=6.1, color="#222222")
    audit_txt = (
        f"Quality audit (of {bf['selective_z3_primary']} selective):\n"
        f"Human: {sp_a['n_selective_human']} ({sp_a['pct_selective_human']:.1f}%)\n"
        f"Default 1,000 µM LB: {cy_def['n_selective_hits']} ({cy_def['pct_of_selective_hits']:.1f}%)\n"
        f"QC pass: {aqc_p['n_selective_hits']} (37 PFAS flagged)\n"
        f"Discordant spid: {rep_a['n_discordant_spid']} ({rep_a['pct_discordant_spid']:.1f}%)"
    )
    ax_a.text(
        0.98, 0.25, audit_txt, transform=ax_a.transAxes, va="bottom", ha="right",
        fontsize=5.35, color="#1F2937",
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1", "alpha": 0.94},
    )
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([a.replace("_", "/") for a in axes_order], fontsize=7.4)
    ax_a.set_xlim(0, max_tot * 1.33)
    ax_a.set_xlabel("Active chemical–assay pairs (hitc >= 0.90)")
    ax_a.set_title("Judson (2016) Cytotoxicity-Burst Filter & Quality Audit", loc="left", fontsize=8.4)
    ax_a.legend(loc="lower right", fontsize=5.8)
    ax_a.grid(axis="x", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.16, y=1.05)

    # Read toxcast CSV for Panels B and C
    csv_path = repo / "data" / "curated" / "toxcast_v43_selective_ac50.csv"
    min_ac50: dict[tuple[str, str], float] = {}
    chem_fam: dict[str, str] = {}
    ice_x: list[float] = []
    ice_y: list[float] = []
    seen_ice: set[tuple[str, str]] = set()
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            sn = r["short_name"]
            ax_name = r["receptor_axis"]
            chem_fam[sn] = r["family"]
            if r["is_selective_z3"] == "True" and r["ac50_um"]:
                val = float(r["ac50_um"])
                if val > 0:
                    cur = min_ac50.get((sn, ax_name))
                    if cur is None or val < cur:
                        min_ac50[(sn, ax_name)] = val
            key_pair = (r["dtxsid"], r["aeid"])
            if (
                key_pair not in seen_ice
                and r["is_active_raw"] == "True"
                and r["ice_v42_call"] == "Active"
                and r["ac50_um"]
                and r["ice_v42_ac50_um"]
            ):
                v43 = float(r["ac50_um"])
                v42 = float(r["ice_v42_ac50_um"])
                if v43 > 0 and v42 > 0:
                    seen_ice.add(key_pair)
                    ice_x.append(math.log10(v42))
                    ice_y.append(math.log10(v43))

    # Panel B: Chemical x receptor-axis -log10(min selective AC50, uM) heatmap
    ax_b = fig.add_subplot(gs[:, 1])
    fam_order = ["PFAS", "phenols_uv", "parabens", "phthalates", "pesticides"]
    col_axes = ["ESR1", "ESR2", "AR", "PPARG", "PXR_CAR", "NFE2L2", "PPARA", "AHR", "THR"]
    chems_sorted = [
        c["short_name"]
        for c in sorted(
            tc["by_chemical"],
            key=lambda x: (fam_order.index(x["family"]), -x["n_selective_axes"], x["short_name"]),
        )
        if c["n_assays_tested"] > 0 and c["n_selective_z3"] > 0
    ]
    mat = np.full((len(chems_sorted), len(col_axes)), np.nan)
    for i, ch in enumerate(chems_sorted):
        for j, a in enumerate(col_axes):
            if (ch, a) in min_ac50:
                mat[i, j] = -math.log10(min_ac50[(ch, a)])

    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(color="#F3F4F6")
    im = ax_b.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=-2.2, vmax=1.2, aspect="auto")

    prev_fam = None
    fam_spans: list[tuple[str, int, int]] = []
    start_i = 0
    for i, ch in enumerate(chems_sorted):
        f = chem_fam[ch]
        if prev_fam is not None and f != prev_fam:
            ax_b.axhline(i - 0.5, color="#222222", lw=0.9)
            fam_spans.append((prev_fam, start_i, i - 1))
            start_i = i
        prev_fam = f
    if prev_fam is not None:
        fam_spans.append((prev_fam, start_i, len(chems_sorted) - 1))

    for i in range(len(chems_sorted)):
        for j in range(len(col_axes)):
            if not np.isnan(mat[i, j]):
                ac = min_ac50[(chems_sorted[i], col_axes[j])]
                lbl = f"{ac:.1f}" if ac < 10 else f"{ac:.0f}"
                tcol = "#111111" if mat[i, j] > 0.15 else "#FFFFFF"
                ax_b.text(j, i, lbl, ha="center", va="center", fontsize=5.2, color=tcol)

    for f, s_i, e_i in fam_spans:
        mid = (s_i + e_i) / 2.0
        ax_b.text(
            len(col_axes) - 0.35, mid, FAMILY_LABEL.get(f, f),
            va="center", ha="left", fontsize=6.3, fontweight="bold",
            color=FAMILY_COLORS.get(f, "#333333"), clip_on=False,
        )

    def_set = set(cy_def["chemicals"])
    ax_b.set_xticks(range(len(col_axes)))
    ax_b.set_xticklabels([a.replace("_", "/") for a in col_axes], fontsize=7.0, rotation=28, ha="right")
    ax_b.set_yticks(range(len(chems_sorted)))
    ax_b.set_yticklabels([f"{ch}*" if ch in def_set else ch for ch in chems_sorted], fontsize=6.5)
    ax_b.set_title("Min. Selective AC50 (µM; * = Default 1,000 µM Cytotox LB)", loc="left", fontsize=8.4)
    cbar = fig.colorbar(im, ax=ax_b, fraction=0.032, pad=0.15)
    cbar.set_label("Potency: −log10(min selective AC50, µM)", fontsize=7.0)
    cbar.ax.tick_params(labelsize=6.5)
    add_panel_label(ax_b, "B", x=-0.11, y=1.02)

    # Panel C: ToxCast v4.3 vs NTP ICE v4.2 log10(AC50) scatter
    ax_c = fig.add_subplot(gs[1, 0])
    ice = tc["ice_v42_concordance"]
    ax_c.plot([-3.0, 3.0], [-3.0, 3.0], color="#666666", ls="--", lw=0.9, label="Identity (y = x)")
    ax_c.scatter(ice_x, ice_y, s=14, alpha=0.55, color=OKABE_ITO["green"], edgecolor="none", rasterized=False)
    stats_txt = (
        f"Binary overlap: N = {ice['overlapping_pairs_with_binary_call']:,}\n"
        f"Agreement: {ice['percent_agreement']:.2f}% (κ = {ice['cohens_kappa']:.4f})\n"
        f"Active AC50 pairs: n = {ice['concordant_active_ac50_pairs']}\n"
        f"Spearman ρ = {ice['log10_ac50_spearman_rho']:.4f}\n"
        f"Pearson r = {ice['log10_ac50_pearson_r']:.4f} | MAD = {ice['log10_ac50_median_abs_diff']:.2f}"
    )
    ax_c.text(
        0.04, 0.95, stats_txt, transform=ax_c.transAxes, va="top", ha="left",
        fontsize=6.2, bbox={"boxstyle": "round,pad=0.35", "facecolor": "#FFFFFF", "edgecolor": "#CCCCCC", "alpha": 0.94},
    )
    ax_c.set_xlim(-2.6, 2.7)
    ax_c.set_ylim(-2.6, 2.7)
    ax_c.set_xlabel("NTP ICE invitroDB v4.2  log10(AC50, µM)")
    ax_c.set_ylabel("ToxCast invitrodb v4.3  log10(AC50, µM)")
    ax_c.set_title("Cross-Version Potency Concordance (v4.3 vs ICE v4.2)", loc="left", fontsize=8.4)
    ax_c.grid(alpha=0.55)
    add_panel_label(ax_c, "C", x=-0.16, y=1.05)

    out_stem = repo / "figures" / "Fig3"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig3", png_p, pdf_p)


def _make_fig4(repo: Path, d2: dict) -> dict[str, Any]:
    """Fig4: CTD publication-bias audit (naive vs Curveball ESS=3,660.2) & GSE144775."""
    fig = plt.figure(figsize=(11.8, 6.8), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.12, 1.0],
        width_ratios=[1.07, 1.25],
        hspace=0.42,
        wspace=0.28,
        left=0.07,
        right=0.97,
        top=0.92,
        bottom=0.09,
    )

    ctd = d2["ctd_human_9606"]
    pdg = ctd["permutation_diagnostics"]
    genes_all = sorted(ctd["all_panel_16_genes"], key=lambda g: g["perm_z"])
    n_naive_16 = sum(1 for g in genes_all if g["sig_hypergeom_fdr05"])
    n_perm_16 = sum(1 for g in genes_all if g["sig_perm_fdr05"])

    # Panel A: Dumbbell plot of -log10(q_BH): naive hypergeometric vs Curveball permutation
    ax_a = fig.add_subplot(gs[:, 0])
    y = np.arange(len(genes_all))
    q_naive = [-math.log10(max(g["q_bh_hypergeom"], 1e-35)) for g in genes_all]
    q_perm = [-math.log10(max(g["q_bh_perm"], 1e-4)) for g in genes_all]
    thresh = -math.log10(0.05)
    for i in range(len(genes_all)):
        ax_a.plot([q_perm[i], q_naive[i]], [i, i], color="#B0B8C1", lw=1.35, zorder=1)
    ax_a.scatter(
        q_naive, y, color=OKABE_ITO["vermilion"], s=42, marker="o",
        label=f"Naive hypergeometric ({n_naive_16}/16 sig.)", zorder=3,
    )
    ax_a.scatter(
        q_perm, y, color=OKABE_ITO["blue"], s=46, marker="s",
        label=f"Curveball 10k perms, ESS={pdg['ess']:,.1f} ({n_perm_16}/16 sig.)", zorder=4,
    )
    ax_a.axvline(thresh, color="#222222", ls="--", lw=0.95, label="BH-FDR q = 0.05 (−log10 = 1.30)")

    ylabels = []
    for g in genes_all:
        mod = " [P-axis]" if g["pathway_module"] != "nuclear_hypoxia" else ""
        ylabels.append(f"{g['gene_symbol']} ({g['k_observed_of_34']}/34){mod}")
    ax_a.set_yticks(y)
    ax_a.set_yticklabels(ylabels, fontsize=6.8)
    for i, g in enumerate(genes_all):
        if g["sig_perm_fdr05"]:
            ax_a.text(q_perm[i] + 0.55, i - 0.25, f"z={g['perm_z']:+.2f}", fontsize=5.5, color=OKABE_ITO["blue"], fontweight="bold")
        elif g["gene_symbol"] == "HIF1A":
            ax_a.text(
                q_naive[i] + 0.55, i,
                f"depleted: z={g['perm_z']:.2f} (p_dep={g['p_perm_depletion']:.1e})",
                va="center", ha="left", fontsize=5.2, color=OKABE_ITO["slate"], style="italic",
            )
    mcmc_txt = (
        f"Burn-in: {pdg['accepted_burn_in_trades']:,} trades\n"
        f"Lag-1 r = {pdg['lag1_autocorr']:.3f} | Lag-10 r = {pdg['lag10_autocorr']:.3f}\n"
        f"Max degree drift = {pdg['max_row_degree_drift']}"
    )
    ax_a.text(
        0.97, 0.16, mcmc_txt, transform=ax_a.transAxes, va="bottom", ha="right",
        fontsize=5.4, color="#333333",
        bbox={"boxstyle": "round,pad=0.26", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1"},
    )
    ax_a.set_xlabel("−log10(BH-FDR q-value; enrichment)")
    ax_a.set_xlim(-0.8, max(max(q_naive) + 2.5, 29.0))
    ax_a.set_title("Publication-Bias Audit in CTD Human (TaxID:9606)", loc="left", fontsize=8.6)
    ax_a.legend(loc="lower right", fontsize=5.9)
    ax_a.grid(axis="x", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.25, y=1.02)

    # Panel B: 5 families x 16 genes Curveball permutation z-score heatmap
    ax_b = fig.add_subplot(gs[0, 1])
    fams = ["PFAS", "phenols_uv", "parabens", "phthalates", "pesticides"]
    g_order = [
        "PPARG", "ESR1", "ESR2", "AR", "THRA", "THRB", "AHR", "ARNT", "HIF1A",
        "PFKFB3", "HK2", "LDHA", "SLC16A1", "EP300", "HDAC1", "HDAC3",
    ]
    t80 = ctd["family_x_gene_80_tests"]
    lookup = {(x["family"], x["gene_symbol"]): x for x in t80}
    n_perm_80 = sum(1 for x in t80 if x["sig_perm_fdr05"])
    n_naive_only_80 = sum(1 for x in t80 if x["sig_hypergeom_fdr05"] and not x["sig_perm_fdr05"])
    zmat = np.zeros((len(fams), len(g_order)))
    for i, f in enumerate(fams):
        for j, gs_sym in enumerate(g_order):
            zmat[i, j] = lookup[(f, gs_sym)]["perm_z"]

    im = ax_b.imshow(zmat, cmap="RdBu_r", vmin=-4.0, vmax=4.0, aspect="auto")
    ax_b.axvline(8.5, color="#111111", lw=1.2, ls="--")
    for i, f in enumerate(fams):
        for j, gs_sym in enumerate(g_order):
            rec = lookup[(f, gs_sym)]
            mark = "★" if rec["sig_perm_fdr05"] else ("·" if rec["sig_hypergeom_fdr05"] else "")
            if mark:
                tc_col = "#FFFFFF" if abs(zmat[i, j]) > 2.2 else "#111111"
                ax_b.text(j, i, mark, ha="center", va="center", fontsize=8.5 if mark == "★" else 10.0, color=tc_col, fontweight="bold")
    ax_b.set_xticks(range(len(g_order)))
    ax_b.set_xticklabels(g_order, fontsize=6.4, rotation=38, ha="right")
    ax_b.set_yticks(range(len(fams)))
    ax_b.set_yticklabels([FAMILY_LABEL[f] for f in fams], fontsize=7.1)
    ax_b.text(4.0, -0.58, "Nuclear / Hypoxia", ha="center", va="bottom", fontsize=6.3, color="#333333", fontweight="bold")
    ax_b.text(12.0, -0.58, "Glycolytic / Epigenetic [P]", ha="center", va="bottom", fontsize=6.3, color=OKABE_ITO["purple"], fontweight="bold")
    ax_b.set_title(
        f"80 Family × Gene Tests: ★ Perm q<0.05 ({n_perm_80}/80) vs · Naive Only ({n_naive_only_80}/80)",
        loc="left", fontsize=8.2, pad=22,
    )
    cb = fig.colorbar(im, ax=ax_b, fraction=0.036, pad=0.02)
    cb.set_label("Curveball z-score", fontsize=6.8)
    cb.ax.tick_params(labelsize=6.3)
    add_panel_label(ax_b, "B", x=-0.13, y=1.08)

    # Panel C: GSE144775 3D human liver spheroids (PFOA & PFOS, D1-D14, 10 profiled genes)
    ax_c = fig.add_subplot(gs[1, 1])
    gse = d2["geo_transcriptomics"]["gse144775_3d_liver_spheroids_empirical"]
    days = ["D1", "D4", "D10", "D14"]
    conds = [(ch, d) for ch in ("PFOA", "PFOS") for d in days]
    genes_geo = ["PPARG", "THRB", "ESR1", "ESR2", "AR", "AHR", "ARNT", "HIF1A", "LDHA", "EP300"]
    glook = {(c["chemical"], c["day"], c["gene_symbol"]): c for c in gse["all_contrasts"]}
    top_map = gse["top_concentrations_by_chemical_day"]
    fcmat = np.zeros((len(conds), len(genes_geo)))
    for i, (ch, d) in enumerate(conds):
        for j, gs_sym in enumerate(genes_geo):
            fcmat[i, j] = glook[(ch, d, gs_sym)]["log2_fc_top_vs_dmso"]

    im2 = ax_c.imshow(fcmat, cmap="BrBG", vmin=-1.3, vmax=1.3, aspect="auto")
    ax_c.axhline(3.5, color="#111111", lw=1.0)
    for i, (ch, d) in enumerate(conds):
        for j, gs_sym in enumerate(genes_geo):
            rec = glook[(ch, d, gs_sym)]
            tags = ""
            if rec["sig_welch_fdr05"]:
                tags += "*"
            if rec["sig_spearman_fdr05"]:
                tags += "ρ"
            tc_col = "#FFFFFF" if abs(fcmat[i, j]) > 0.72 else "#111111"
            ax_c.text(
                j, i, f"{fcmat[i, j]:+.2f}{tags}",
                ha="center", va="center", fontsize=5.2, color=tc_col,
                fontweight="bold" if tags else "normal",
            )
    ax_c.set_xticks(range(len(genes_geo)))
    ax_c.set_xticklabels(genes_geo, fontsize=6.8, rotation=28, ha="right")
    ax_c.set_yticks(range(len(conds)))
    ax_c.set_yticklabels(
        [f"{ch} {d} ({top_map[ch][d]['top_concentration_um']:.0f}µM)" for ch, d in conds],
        fontsize=6.1,
    )
    ov = gse["n_welch_fdr_hits_with_spearman_fdr_lt_005"]
    nw = gse["n_sig_welch_top_fdr05"]
    ax_c.set_title(
        f"GSE144775 3D Liver Spheroids (* Welch, ρ Trend FDR<0.05; {ov}/{nw} overlap)",
        loc="left", fontsize=7.9,
    )
    cb2 = fig.colorbar(im2, ax=ax_c, fraction=0.036, pad=0.02)
    cb2.set_label("log2 Fold Change", fontsize=6.8)
    cb2.ax.tick_params(labelsize=6.3)
    add_panel_label(ax_c, "C", x=-0.16, y=1.06)

    out_stem = repo / "figures" / "Fig4"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig4", png_p, pdf_p)


def _make_fig5(repo: Path, d3: dict) -> dict[str, Any]:
    """Fig5: EXP-3 tiered HI_reg & organ mHI, drivers, BER ablations (A1-A3, A2 vs A2b), and per-axis BER."""
    fig = plt.figure(figsize=(12.6, 8.2), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        hspace=0.52,
        wspace=0.30,
        left=0.12,
        right=0.97,
        top=0.92,
        bottom=0.08,
    )
    pool = d3["pooled_2015_2018"]
    reg = pool["regulatory_risk"]
    t_auth = reg["tier0_authoritative_only"]
    t_con = reg["tier0_full20_conservative_screening"]
    t_sys = reg["tier0_full20_systemic_calibrated"]
    mhi_l = reg["mhi_by_target_organ_legacy"]

    # Panel A: Weighted exceedance across Tier-0 regimes and legacy Tier-2 organ-specific mHI
    ax_a = fig.add_subplot(gs[0, 0])
    scen = [
        ("Curr. 23–25\nAuth.-16", t_auth["current"]["pct_any_single_hq_ge_1"], t_auth["current"]["pct_hidden_mixture_exceedance"]),
        ("Leg. Full-20\nCons.", t_con["legacy"]["pct_any_single_hq_ge_1"], t_con["legacy"]["pct_hidden_mixture_exceedance"]),
        ("Leg. Auth.-16\nATSDR21", t_auth["legacy_atsdr2021"]["pct_any_single_hq_ge_1"], t_auth["legacy_atsdr2021"]["pct_hidden_mixture_exceedance"]),
        ("Leg. Full-20\nSys.-Cal.", t_sys["legacy"]["pct_any_single_hq_ge_1"], t_sys["legacy"]["pct_hidden_mixture_exceedance"]),
        ("Leg. Auth.-16\nEPA2016", t_auth["legacy_epa2016_pfas_2e5"]["pct_any_single_hq_ge_1"], t_auth["legacy_epa2016_pfas_2e5"]["pct_hidden_mixture_exceedance"]),
        ("mHI\nEndoc.", mhi_l["endocrine_thyroid"]["pct_any_single_hq_ge_1"], mhi_l["endocrine_thyroid"]["pct_hidden_mixture_exceedance"]),
        ("mHI\nMetab.", mhi_l["metabolic"]["pct_any_single_hq_ge_1"], mhi_l["metabolic"]["pct_hidden_mixture_exceedance"]),
        ("mHI\nMet−CPF", mhi_l["metabolic_excl_chlorpyrifos_ache"]["pct_any_single_hq_ge_1"], mhi_l["metabolic_excl_chlorpyrifos_ache"]["pct_hidden_mixture_exceedance"]),
        ("mHI\nImmune", mhi_l["immune"]["pct_any_single_hq_ge_1"], mhi_l["immune"]["pct_hidden_mixture_exceedance"]),
    ]
    x = np.arange(len(scen))
    s_single = [r[1] for r in scen]
    s_hidden = [r[2] for r in scen]
    ax_a.bar(x, s_single, 0.66, color=OKABE_ITO["blue"], label="Single-chemical max HQ >= 1")
    ax_a.bar(x, s_hidden, 0.66, bottom=s_single, color=OKABE_ITO["orange"], label="Hidden mixture exceedance (max HQ < 1 & HI >= 1)")
    ax_a.axvline(4.5, color="#555555", ls=":", lw=0.95)
    for i, (_lbl, sg, hd) in enumerate(scen):
        tot = sg + hd
        if hd >= 8.0:
            ax_a.text(i, sg + hd / 2, f"+{hd:.1f}", ha="center", va="center", fontsize=5.1, color="#111111", fontweight="bold")
        ax_a.text(i, tot + 1.8, f"{tot:.1f}%", ha="center", va="bottom", fontsize=5.4, fontweight="bold", color="#222222")
    ax_a.text(2.0, 108.5, "Tier-0 HI_reg", ha="center", va="top", fontsize=5.8, color="#333333", fontweight="bold")
    ax_a.text(6.5, 84.5, "Tier-2 Legacy\nOrgan mHI", ha="center", va="top", fontsize=5.7, color="#333333", fontweight="bold")
    grp_note = (
        f"EFSA Σ4 PFAS: {reg['efsa_2020_sum4_pfas_pct_ge_1']:.1f}% | "
        f"EFSA 2019 4-Phth: {reg['efsa_2019_phthalates_pct_ge_1']:.2f}%"
    )
    ax_a.text(
        0.99, 0.56, grp_note, transform=ax_a.transAxes, ha="right", va="top",
        fontsize=5.2, color="#333333",
        bbox={"boxstyle": "round,pad=0.20", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1"},
    )
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([r[0] for r in scen], fontsize=5.35)
    ax_a.set_ylim(0, 118)
    ax_a.set_ylabel("Survey-weighted U.S. adults (%)")
    ax_a.set_title("Ablation A4: Tier-0 HI_reg & Tier-2 Organ-Specific mHI (Pooled)", loc="left", fontsize=8.3)
    ax_a.legend(loc="upper right", fontsize=5.7)
    ax_a.grid(axis="y", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.16, y=1.05)

    # Panel B: Mean weighted HI_reg shares across Tier-0 regimes
    ax_b = fig.add_subplot(gs[0, 1])
    driver_keys = ["PFHxS", "BPA", "BP3", "PFOS", "Chlorpyrifos", "PFOA", "DEHP", "PFNA", "Other"]
    driver_cols = {
        "PFHxS": OKABE_ITO["blue"],
        "BPA": OKABE_ITO["vermilion"],
        "BP3": OKABE_ITO["orange"],
        "PFOS": OKABE_ITO["sky"],
        "Chlorpyrifos": OKABE_ITO["green"],
        "PFOA": "#336699",
        "DEHP": OKABE_ITO["purple"],
        "PFNA": OKABE_ITO["yellow"],
        "Other": "#BDBDBD",
    }
    share_blocks = [
        (f"Curr. 23–25\nAuth.-16\n(med={t_auth['current']['hi_dist']['p50']:.0f})", t_auth["current"]["mean_weighted_hi_share_top8"]),
        (f"Leg. Full-20\nCons.\n(med={t_con['legacy']['hi_dist']['p50']:.2f})", t_con["legacy"]["mean_weighted_hi_share_top8"]),
        (f"Leg. Auth.-16\nATSDR21\n(med={t_auth['legacy_atsdr2021']['hi_dist']['p50']:.2f})", t_auth["legacy_atsdr2021"]["mean_weighted_hi_share_top8"]),
        (f"Leg. Full-20\nSys.-Cal.\n(med={t_sys['legacy']['hi_dist']['p50']:.2f})", t_sys["legacy"]["mean_weighted_hi_share_top8"]),
        (f"Leg. Auth.-16\nEPA2016\n(med={t_auth['legacy_epa2016_pfas_2e5']['hi_dist']['p50']:.2f})", t_auth["legacy_epa2016_pfas_2e5"]["mean_weighted_hi_share_top8"]),
    ]
    xb = np.arange(len(share_blocks))
    bottoms = np.zeros(len(share_blocks))
    for dk in driver_keys:
        vals = []
        for _, smap in share_blocks:
            if dk == "Other":
                used = sum(smap.get(k, 0.0) for k in driver_keys[:-1])
                vals.append(max(0.0, (1.0 - used) * 100.0))
            else:
                vals.append(smap.get(dk, 0.0) * 100.0)
        vals_arr = np.array(vals)
        ax_b.bar(xb, vals_arr, 0.60, bottom=bottoms, color=driver_cols[dk], label=dk, edgecolor="#FFFFFF", lw=0.4)
        for i, v in enumerate(vals_arr):
            if v >= 9.5:
                tcol = "#FFFFFF" if dk in {"PFHxS", "BPA", "PFOA"} else "#111111"
                short_dk = "CPF" if dk == "Chlorpyrifos" else dk
                ax_b.text(i, bottoms[i] + v / 2, f"{short_dk}\n{v:.1f}%", ha="center", va="center", fontsize=5.2, color=tcol, fontweight="bold")
        bottoms += vals_arr
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([b[0] for b in share_blocks], fontsize=5.9)
    ax_b.set_ylim(0, 104)
    ax_b.set_ylabel("Mean survey-weighted share of HI_reg (%)")
    ax_b.set_title("Chemical Drivers of HI_reg Across Benchmark Regimes", loc="left", fontsize=8.3)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=5, fontsize=5.6, frameon=True)
    ax_b.grid(axis="y", alpha=0.55)
    add_panel_label(ax_b, "B", x=-0.13, y=1.05)

    # Panel C: Systemic BER sensitivities & Structural Ablations A1-A3 (incl. A2 floored vs A2b unfloored)
    ax_c = fig.add_subplot(gs[1, 0])
    ab = pool["ablations"]
    mono = pool["a3_monotonicity_check"]
    prim = pool["bioactivity_primary_selective_fup"]
    a2_fl = ab["A2_no_albumin_binding_fup_1"]
    a2_un = ab["A2b_unfloored_fup_no_binding"]
    ratio_a2 = prim["global_min_ber"]["p50"] / a2_fl["global_min_ber"]["p50"]
    ratio_a2b = prim["global_min_ber"]["p50"] / a2_un["global_min_ber"]["p50"]
    ahr_a1 = ab["A1_arnt_competition_ON"]["per_receptor_axis"]["AHR"]

    ber_specs = [
        ("Leave-BP3-out (19 chem)", pool["bioactivity_leave_bp3_out"], "#336699"),
        ("Primary (BP3 F_ue=0.10)", prim, OKABE_ITO["blue"]),
        ("A1: ARNT comp. ON*", ab["A1_arnt_competition_ON"], OKABE_ITO["green"]),
        ("A3a: Raw burst + f_up†", ab["A3_unfiltered_cytotox_burst_fup"], OKABE_ITO["purple"]),
        ("BP3 cons. (F_ue=0.01)", pool["bioactivity_bp3_conservative_fue001"], "#7A5195"),
        ("Armitage 96-well free", pool["bioactivity_armitage_free_media"], OKABE_ITO["sky"]),
        ("Ionized Tox21 1536-well", pool["bioactivity_ionized_tox21_1536well"], "#009E9E"),
        ("A2: No f_up (floored)", a2_fl, OKABE_ITO["vermilion"]),
        ("A3b: Raw burst, f_up=1", ab["A3_unfiltered_cytotox_burst_no_fup"], OKABE_ITO["orange"]),
        ("A2b: No f_up (unfloored)", a2_un, "#8B0000"),
    ]
    yc = np.arange(len(ber_specs))[::-1]
    ax_c.axvline(100.0, color=OKABE_ITO["vermilion"], ls="--", lw=0.9, label="BER = 100")
    ax_c.axvline(1000.0, color="#666666", ls=":", lw=0.9, label="BER = 1,000")
    min_p05 = min(sd["global_min_ber"]["p05"] for _, sd, _ in ber_specs)
    max_p95 = max(sd["global_min_ber"]["p95"] for _, sd, _ in ber_specs)
    for y_i, (_lbl, sd, col) in zip(yc, ber_specs, strict=True):
        gb = sd["global_min_ber"]
        ax_c.plot([gb["p05"], gb["p95"]], [y_i, y_i], color=col, lw=1.25, alpha=0.78)
        ax_c.plot([gb["p25"], gb["p75"]], [y_i, y_i], color=col, lw=4.2, solid_capstyle="butt")
        ax_c.scatter([gb["p50"]], [y_i], color="#FFFFFF", edgecolor=col, s=26, lw=1.2, zorder=4)
        ax_c.text(
            gb["p95"] * 1.28, y_i,
            f"med={gb['p50']:,.0f} | <100: {sd['pct_global_ber_lt_100']:.1f}%",
            va="center", ha="left", fontsize=5.15, color="#222222",
            bbox={"facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.86, "pad": 0.14},
        )
    ax_c.set_xscale("log")
    ax_c.set_xlim(max(0.2, min_p05 * 0.45), max_p95 * 95.0)
    ax_c.set_ylim(-1.35, len(ber_specs) - 0.35)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([b[0] for b in ber_specs], fontsize=6.15)
    ax_c.set_xlabel("Global minimum BER (P05–P25–P50–P75–P95, log10 scale)")
    ax_c.set_title(
        f"BER & A1–A3 ({ratio_a2:.1f}× Floored / {ratio_a2b:.1f}× Unfloored No-f_up Drop)",
        loc="left", fontsize=8.0,
    )
    ax_c.text(
        0.015, 0.02,
        f"*A1 ARNT: med Δ={ahr_a1['arnt_hif_frac_delta_p50']:.2e}; P95={ahr_a1['arnt_hif_frac_delta_p95']:.2e}  |  †A3: {mono['n_potency_inversions']} potency / {mono['n_participant_ber_inversions']} BER inv.",
        transform=ax_c.transAxes, fontsize=4.95, color="#333333",
        bbox={"boxstyle": "round,pad=0.20", "facecolor": "#F8FAFC", "edgecolor": "#CCCCCC"},
    )
    ax_c.legend(loc="lower right", bbox_to_anchor=(1.0, 0.09), fontsize=5.5)
    ax_c.grid(axis="x", alpha=0.5, which="major")
    add_panel_label(ax_c, "C", x=-0.22, y=1.05)

    # Panel D: Per-receptor-axis min BER (Primary vs Armitage 96-well vs Ionized Tox21 1536-well)
    ax_d = fig.add_subplot(gs[1, 1])
    prim_ax = prim["per_receptor_axis"]
    arm_ax = pool["bioactivity_armitage_free_media"]["per_receptor_axis"]
    ion_ax = pool["bioactivity_ionized_tox21_1536well"]["per_receptor_axis"]
    r_order = sorted(prim_ax.keys(), key=lambda a: prim_ax[a]["min_ber"]["p50"], reverse=True)
    yd = np.arange(len(r_order))
    ax_d.axvline(100.0, color=OKABE_ITO["vermilion"], ls="--", lw=0.9)
    ax_d.axvline(1000.0, color="#666666", ls=":", lw=0.9)
    d_min, d_max = 1e9, 1.0
    for i, a in enumerate(r_order):
        for dy, src_ax, col, lbl_s in [
            (0.22, prim_ax, OKABE_ITO["blue"], "Primary systemic (nominal AC50)"),
            (0.0, arm_ax, OKABE_ITO["sky"], "Armitage 96-well free media"),
            (-0.22, ion_ax, OKABE_ITO["vermilion"], "Ionized Tox21 1536-well"),
        ]:
            g = src_ax[a]["min_ber"]
            d_min, d_max = min(d_min, g["p05"]), max(d_max, g["p95"])
            ax_d.plot([g["p05"], g["p95"]], [i + dy, i + dy], color=col, lw=1.05)
            ax_d.plot([g["p25"], g["p75"]], [i + dy, i + dy], color=col, lw=2.9, solid_capstyle="butt")
            ax_d.scatter([g["p50"]], [i + dy], color="#FFFFFF", edgecolor=col, s=18, lw=0.95, zorder=4, label=lbl_s if i == 0 else None)

    ax_d.set_xscale("log")
    ax_d.set_xlim(max(5.0, d_min * 0.45), d_max * 2.2)
    ax_d.set_ylim(-1.65, len(r_order) - 0.35)
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([f"{a.replace('_', '/')} (k={prim_ax[a]['n_active_chemicals']})" for a in r_order], fontsize=6.7)
    ax_d.set_xlabel("Axis minimum BER (AC50 / C_plasma,free; P05–P95)")
    ax_d.set_title("Per-Receptor Internal BER Distributions (Pooled 2015–2018)", loc="left", fontsize=8.3)
    ax_d.legend(loc="lower right", fontsize=5.7)
    ax_d.grid(axis="x", alpha=0.5, which="major")
    add_panel_label(ax_d, "D", x=-0.16, y=1.05)

    out_stem = repo / "figures" / "Fig5"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig5", png_p, pdf_p)


def _make_figs1(repo: Path, d1: dict, v1: dict) -> dict[str, Any]:
    """FigS1: 27x27 Spearman correlation matrix [I] and single-chemical beta concordance [I] vs [J]."""
    fig = plt.figure(figsize=(11.8, 5.9), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.28, left=0.07, right=0.97, top=0.90, bottom=0.14)

    ax_a = fig.add_subplot(gs[0, 0])
    sc = d1["spearman_correlation_core"]
    an = sc["analytes"]
    mat = np.array(sc["matrix"], dtype=float)
    fmap = d1["family_map"]
    im = ax_a.imshow(mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="equal")
    prev = None
    for i, a in enumerate(an):
        f = fmap.get(a, "")
        if prev is not None and f != prev:
            ax_a.axhline(i - 0.5, color="#111111", lw=0.85)
            ax_a.axvline(i - 0.5, color="#111111", lw=0.85)
        prev = f
    ax_a.set_xticks(range(len(an)))
    ax_a.set_xticklabels(an, fontsize=5.3, rotation=65, ha="right")
    ax_a.set_yticks(range(len(an)))
    ax_a.set_yticklabels(an, fontsize=5.3)
    ax_a.set_title("Pairwise Spearman Correlation of 27 Core Analytes ([I], O'Brien)", loc="left", fontsize=8.4)
    cb = fig.colorbar(im, ax=ax_a, fraction=0.042, pad=0.02)
    cb.set_label("Spearman ρ", fontsize=7.0)
    cb.ax.tick_params(labelsize=6.4)
    add_panel_label(ax_a, "A", x=-0.12, y=1.03)

    gs_b = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=gs[0, 1], hspace=0.50, wspace=0.35)
    outs = ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl"]
    for idx, oid in enumerate(outs):
        ax = fig.add_subplot(gs_b[idx // 2, idx % 2])
        b_i = {x["chemical"]: x["beta_log2"] for x in d1["primary_outcomes"][oid]["single_chemical_svyglm"]}
        b_j = {x["chemical"]: x["beta_log2"] for x in v1["primary_outcomes"][oid]["single_chemical_svyglm"]}
        chems = sorted(b_i.keys())
        xs = np.array([b_i[c] for c in chems])
        ys = np.array([b_j[c] for c in chems])
        cols = [FAMILY_COLORS.get(fmap.get(c, ""), "#555555") for c in chems]
        lim = max(float(np.max(np.abs(xs))), float(np.max(np.abs(ys)))) * 1.24
        ax.axhline(0, color="#BBBBBB", lw=0.6)
        ax.axvline(0, color="#BBBBBB", lw=0.6)
        ax.plot([-lim, lim], [-lim, lim], color="#777777", ls="--", lw=0.7)
        ax.scatter(xs, ys, c=cols, s=20, alpha=0.88, edgecolor="#FFFFFF", lw=0.35)
        cc = v1["primary_outcomes"][oid]["single_chemical_concordance_I_vs_J"]
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_title(
            f"{SHORT_OUTCOME[oid]}\nr={cc['pearson_r']:.2f}, ρ={cc['spearman_rho']:.2f}, sign={cc['sign_agreement_frac'] * 100:.0f}%",
            fontsize=6.5, pad=3,
        )
        ax.tick_params(labelsize=5.7)
        if idx // 2 == 2 or idx == 3:
            ax.set_xlabel("β [I] per log2", fontsize=6.2)
        if idx % 2 == 0:
            ax.set_ylabel("β [J] per log2", fontsize=6.2)
        if idx == 0:
            add_panel_label(ax, "B", x=-0.30, y=1.18)

    ax_leg = fig.add_subplot(gs_b[2, 1])
    ax_leg.axis("off")
    handles = [
        mpatches.Patch(color=FAMILY_COLORS[f], label=f)
        for f in ("PFAS", "Phenols", "Phthalates", "Pesticides")
    ]
    ax_leg.legend(handles=handles, title="Chemical Class", loc="center", fontsize=6.8, title_fontsize=7.2)

    out_stem = repo / "figures" / "FigS1"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("FigS1", png_p, pdf_p)


def _make_figs2(repo: Path, d1: dict, v1: dict) -> dict[str, Any]:
    """FigS2: EXP-1 sensitivity analyses (unclipped dynamic xlim) and pos_psi vs neg_psi cancellation."""
    fig = plt.figure(figsize=(12.2, 6.8), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.42, 1.0], wspace=0.28, left=0.13, right=0.97, top=0.90, bottom=0.12)

    gs_a = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 0], hspace=0.34, wspace=0.16)
    outs = ["log_hscrp", "log_homair", "log_alt", "log_ggt"]
    spec_keys = [
        ("primary", "Primary (O'Brien)"),
        ("barr_2005_log_ucr", "Barr 2005 log(UCr)"),
        ("censored_mi_m20", "Censored MI (m=20)"),
        ("parsimonious_covariates", "Parsimonious (9-cov)"),
        ("categorical_covariates", "Categorical covs."),
        ("no_bmi", "Without BMI (refit)"),
        ("excl_tcs_26_analytes", "Excl. TCS (26 chem)"),
        ("med_excluded", "Excl. outcome Rx"),
        ("egfr_ge_60", "eGFR >= 60"),
        ("female_only", "Female only"),
        ("male_only", "Male only"),
        ("ext_glyphosate", "1A-ext (+Glyphosate)"),
    ]
    med_key_for = {
        "log_hscrp": "med_systemic_steroid_rx",
        "log_homair": "med_antidiabetic_or_insulin_rx",
        "log_alt": "med_statin_or_lipid_rx",
        "log_ggt": "med_statin_or_lipid_rx",
    }

    def _get_spec(src: dict, oid: str, sk: str, is_val: bool) -> tuple[float, float, float] | None:
        if sk == "primary":
            q = src["primary_outcomes"][oid]["qgcomp_refit" if is_val else "qgcomp"]
            return q["psi"], q["ci95_taylor"][0], q["ci95_taylor"][1]
        if sk == "ext_glyphosate":
            q = src["extension_7panel_1A_ext"]["qgcomp_by_outcome"].get(oid)
            if not q:
                return None
            return q["psi"], q["ci95_taylor"][0], q["ci95_taylor"][1]
        if sk == "med_excluded":
            mv = src["primary_outcomes"][oid]["sensitivities"].get(med_key_for[oid], {})
            ex = mv.get("excluded") if mv.get("available") else None
            if not ex:
                return None
            return ex["psi"], ex["ci95_taylor"][0], ex["ci95_taylor"][1]
        sv = src["primary_outcomes"][oid]["sensitivities"].get(sk)
        if not sv:
            return None
        if "psi" in sv:
            ci = sv["ci95_taylor"]
            return sv["psi"], ci[0], ci[1]
        if "beta" in sv:
            return sv["beta"], sv["ci_low"], sv["ci_high"]
        return None

    # Compute safe symmetric x-limit across all plotted whiskers so zero bounds ever clip
    all_ext = 0.75
    cached: dict[tuple[str, str], tuple[tuple[float, float, float] | None, tuple[float, float, float] | None]] = {}
    for oid in outs:
        for sk, _ in spec_keys:
            ri = _get_spec(d1, oid, sk, False)
            rj = _get_spec(v1, oid, sk, True)
            cached[(oid, sk)] = (ri, rj)
            for rec in (ri, rj):
                if rec is not None:
                    all_ext = max(all_ext, abs(rec[1]), abs(rec[2]))
    xlim_a = math.ceil(all_ext * 1.10 * 20.0) / 20.0

    for idx, oid in enumerate(outs):
        ax = fig.add_subplot(gs_a[idx // 2, idx % 2])
        ax.axvline(0.0, color="#666666", ls="--", lw=0.75)
        y = np.arange(len(spec_keys))[::-1]
        for i, (sk, _slbl) in enumerate(spec_keys):
            ri, rj = cached[(oid, sk)]
            if ri:
                ax.errorbar(
                    [ri[0]], [y[i] + 0.16], xerr=[[ri[0] - ri[1]], [ri[2] - ri[0]]],
                    fmt="o", ms=3.0, lw=0.85, color=OKABE_ITO["blue"],
                    label="Discovery [I]" if (idx == 0 and i == 0) else None,
                )
            if rj:
                ax.errorbar(
                    [rj[0]], [y[i] - 0.16], xerr=[[rj[0] - rj[1]], [rj[2] - rj[0]]],
                    fmt="s", ms=2.8, lw=0.85, color=OKABE_ITO["orange"],
                    label="Validation [J]" if (idx == 0 and i == 0) else None,
                )
        ax.set_yticks(y)
        if idx % 2 == 0:
            ax.set_yticklabels([sl for _, sl in spec_keys], fontsize=5.8)
        else:
            ax.set_yticklabels([])
        ax.set_title(SHORT_OUTCOME[oid], fontsize=7.7, loc="left")
        ax.set_xlim(-xlim_a, xlim_a)
        ax.grid(axis="x", alpha=0.45)
        if idx // 2 == 1:
            ax.set_xlabel("qgcomp ψ (95% CI)", fontsize=6.7)
        if idx == 0:
            ax.legend(loc="lower left", fontsize=5.5)
            add_panel_label(ax, "A", x=-0.43, y=1.08)

    # Panel B: Positive vs negative partial mixture effect decomposition
    ax_b = fig.add_subplot(gs[0, 1])
    labels_b = []
    pos_vals, neg_vals, net_vals = [], [], []
    for oid in outs:
        for tag, q in [
            ("[I]", d1["primary_outcomes"][oid]["qgcomp"]),
            ("[J]", v1["primary_outcomes"][oid]["qgcomp_refit"]),
        ]:
            labels_b.append(f"{SHORT_OUTCOME[oid]} {tag}")
            pos_vals.append(q["pos_psi"])
            neg_vals.append(q["neg_psi"])
            net_vals.append(q["psi"])
    yb = np.arange(len(labels_b))[::-1]
    ax_b.axvline(0.0, color="#333333", lw=0.85)
    ax_b.barh(yb, pos_vals, height=0.58, color=OKABE_ITO["vermilion"], alpha=0.82, label="Positive partial ψ (+)")
    ax_b.barh(yb, neg_vals, height=0.58, color=OKABE_ITO["blue"], alpha=0.82, label="Negative partial ψ (−)")
    ax_b.scatter(net_vals, yb, color="#111111", marker="D", s=32, zorder=4, label="Net omnibus ψ")
    max_b = max(max(pos_vals), max(abs(v) for v in neg_vals))
    for y_i, pv, nv in zip(yb, pos_vals, neg_vals, strict=True):
        ax_b.text(pv + max_b * 0.025, y_i, f"+{pv:.2f}", va="center", ha="left", fontsize=5.7, color=OKABE_ITO["vermilion"])
        ax_b.text(nv - max_b * 0.025, y_i, f"{nv:.2f}", va="center", ha="right", fontsize=5.7, color=OKABE_ITO["blue"])
    xlim_b = math.ceil(max_b * 1.30 * 10.0) / 10.0
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(labels_b, fontsize=6.8)
    ax_b.set_xlim(-xlim_b, xlim_b)
    ax_b.set_xlabel("Partial and net quantile g-computation effects (log units)")
    ax_b.set_title("Cancellation of Opposing Chemical Effects (27-Analyte Omnibus)", loc="left", fontsize=8.2)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.115), ncol=3, fontsize=6.0)
    ax_b.grid(axis="x", alpha=0.55)
    add_panel_label(ax_b, "B", x=-0.25, y=1.03)

    out_stem = repo / "figures" / "FigS2"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("FigS2", png_p, pdf_p)


def _make_figs3(repo: Path, d3: dict) -> dict[str, Any]:
    """FigS3: 15-param Sobol GSA, LHS-PRCC, Radau ODE mass-balance, and Validation [J] binary AUC."""
    fig = plt.figure(figsize=(12.2, 7.4), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.16, 1.0],
        hspace=0.40,
        wspace=0.33,
        left=0.12,
        right=0.97,
        top=0.92,
        bottom=0.09,
    )
    gsa = d3["global_sensitivity_analysis"]
    nice_p = {
        "ac50_mult": "ToxCast AC50 mult.",
        "armitage_f_free_mult": "Armitage f_free mult.",
        "ce_24h_g_day": "24-h UCr excretion",
        "clint_bp3": "CL_int (BP-3)",
        "clint_bpa": "CL_int (BPA)",
        "endo_ratio": "Endogenous ratio",
        "f_up_bpa": "f_up (BPA)*",
        "f_up_pfhxs": "f_up (PFHxS)",
        "f_up_pfoa": "f_up (PFOA)",
        "fue_bp3_sys": "f_ue,sys (BP-3)",
        "fue_bpa": "f_ue (BPA)",
        "fue_dehp": "f_ue (DEHP)",
        "t_half_pfhxs_yr": "t1/2 (PFHxS, yr)",
        "t_half_pfoa_yr": "t1/2 (PFOA, yr)",
        "vd_pfoa_mL_kg": "V_d (PFOA)",
    }

    # Panel A: 15-parameter Sobol S1 & ST for log10(HI_internal,CA)
    ax_a = fig.add_subplot(gs[0, 0])
    sob_ca = gsa["sobol"]["log10_HI_internal_CA"]
    params_ca = sorted(sob_ca.keys(), key=lambda p: sob_ca[p]["ST"])
    y = np.arange(len(params_ca))
    h = 0.37
    st_vals = [sob_ca[p]["ST"] for p in params_ca]
    st_ci = [sob_ca[p]["ST_conf"] for p in params_ca]
    ax_a.barh(
        y + h / 2, st_vals, h, xerr=st_ci,
        color=OKABE_ITO["blue"], capsize=1.6, error_kw={"lw": 0.75}, label="Total-order ST (±95% CI)",
    )
    ax_a.barh(
        y - h / 2, [max(0.0, sob_ca[p]["S1"]) for p in params_ca], h,
        xerr=[sob_ca[p]["S1_conf"] for p in params_ca],
        color=OKABE_ITO["sky"], capsize=1.6, error_kw={"lw": 0.75}, label="First-order S1 (±95% CI)",
    )
    max_st = max(v + c for v, c in zip(st_vals, st_ci, strict=True))
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([nice_p.get(p, p) for p in params_ca], fontsize=5.9)
    ax_a.set_xlim(0, max(0.72, max_st * 1.18))
    ax_a.set_xlabel(f"Sobol index ({len(params_ca)} params, log10-uniform, N = {gsa['sobol_base_N']:,})")
    ax_a.set_title("Sobol Variance Decomposition: log10(HI_internal,CA)", loc="left", fontsize=8.3)
    ax_a.text(
        0.98, 0.24,
        f"*f_up (BPA) cancels in\noral 3comp-ss (ST={sob_ca['f_up_bpa']['ST']:.1e})",
        transform=ax_a.transAxes, ha="right", va="bottom", fontsize=5.2, color="#333333",
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1"},
    )
    ax_a.legend(loc="lower right", fontsize=5.9)
    ax_a.grid(axis="x", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.27, y=1.04)

    # Panel B: 15-parameter LHS-PRCC tornado
    ax_b = fig.add_subplot(gs[0, 1])
    prc_ca = gsa["lhs_prcc"]["log10_HI_internal_CA"]
    prc_reg = gsa["lhs_prcc"]["log10_HI_reg"]
    sob_reg = gsa["sobol"]["log10_HI_reg"]
    p_ord = sorted(prc_ca.keys(), key=lambda p: max(abs(prc_ca[p]["prcc"]), abs(prc_reg[p]["prcc"])))
    yb = np.arange(len(p_ord))
    ax_b.axvline(0.0, color="#333333", lw=0.8)
    ax_b.barh(yb + h / 2, [prc_ca[p]["prcc"] for p in p_ord], h, color=OKABE_ITO["green"], label="log10(HI_internal,CA)")
    ax_b.barh(yb - h / 2, [prc_reg[p]["prcc"] for p in p_ord], h, color=OKABE_ITO["vermilion"], label="log10(HI_reg)")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([nice_p.get(p, p) for p in p_ord], fontsize=5.9)
    ax_b.set_xlim(-1.08, 1.08)
    ax_b.set_xlabel(f"Partial Rank Correlation Coefficient (LHS N = {gsa['lhs_prcc_N']:,})")
    ax_b.set_title(
        f"Monotonic Influence (HI_reg top ST: t1/2 PFHxS = {sob_reg['t_half_pfhxs_yr']['ST']:.3f})",
        loc="left", fontsize=8.0,
    )
    ax_b.legend(loc="lower left", fontsize=5.9)
    ax_b.grid(axis="x", alpha=0.55)
    add_panel_label(ax_b, "B", x=-0.25, y=1.04)

    # Panel C: 6-compartment Radau ODE relative mass-balance errors (8 archetypes)
    ax_c = fig.add_subplot(gs[1, 0])
    ode = d3["ode_pbtk_radau_verification"]
    archs = sorted(ode.keys(), key=lambda k: ode[k]["ode_simulation"]["max_rel_mass_balance_error"])
    errs = [ode[k]["ode_simulation"]["max_rel_mass_balance_error"] for k in archs]
    yc = np.arange(len(archs))
    ax_c.barh(yc, errs, color=OKABE_ITO["purple"], height=0.58)
    ax_c.axvline(1e-10, color=OKABE_ITO["vermilion"], ls="--", lw=1.05, label="Acceptance threshold (1×10⁻¹⁰)")
    for i, e in enumerate(errs):
        ax_c.text(e * 1.4, i, f"{e:.2e}", va="center", ha="left", fontsize=6.0, color="#222222")
    ax_c.set_xscale("log")
    ax_c.set_xlim(min(errs) * 0.25, 1.2e-9)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(archs, fontsize=7.0)
    ax_c.set_xlabel("Max relative mass-balance error (|Δmass| / intake)")
    n_pass = sum(1 for k in archs if ode[k]["mass_balance_pass_1e_10"])
    ax_c.set_title(f"6-Compartment Radau ODE Mass-Balance ({n_pass}/{len(archs)} PASS)", loc="left", fontsize=8.3)
    ax_c.legend(loc="lower right", fontsize=6.0)
    ax_c.grid(axis="x", alpha=0.55, which="major")
    add_panel_label(ax_c, "C", x=-0.22, y=1.05)

    # Panel D: Validation [J] unadjusted weighted ROC-AUC for binary clinical thresholds
    ax_d = fig.add_subplot(gs[1, 1])
    ce = d3["clinical_explanatory_comparison_validation_J"]
    bauc = ce["binary_roc_auc"]
    cfs = ce["continuous_bh_fdr_summary"]
    m_order = [
        ("log10_hi_reg_cur", "log10(HI_reg current)"),
        ("log10_hi_reg_leg", "log10(HI_reg legacy)"),
        ("log10_hi_int_ca", "log10(HI_internal,CA)"),
        ("log10_hi_int_armitage", "log10(HI_int Armitage)"),
        ("log10_hi_int_raw_burst", "log10(HI_int raw burst)"),
        ("e_ia_global", "Global E_IA (Bliss)"),
    ]
    yd = np.arange(len(m_order))[::-1]
    ax_d.axvline(0.5, color="#555555", ls="--", lw=0.9, label="Chance (AUC = 0.50)")
    w = 0.36
    v_homa = [bauc["homair_ge_2_5"][k]["weighted_auc_unadjusted"] for k, _ in m_order]
    v_crp = [bauc["hscrp_gt_3_mg_L"][k]["weighted_auc_unadjusted"] for k, _ in m_order]
    n_h_min = min(bauc["homair_ge_2_5"][k]["n"] for k, _ in m_order)
    n_h_max = max(bauc["homair_ge_2_5"][k]["n"] for k, _ in m_order)
    n_c_min = min(bauc["hscrp_gt_3_mg_L"][k]["n"] for k, _ in m_order)
    n_c_max = max(bauc["hscrp_gt_3_mg_L"][k]["n"] for k, _ in m_order)
    ax_d.barh(yd + w / 2, v_homa, w, color=OKABE_ITO["blue"], label=f"HOMA-IR >= 2.5 (n={n_h_min:,}–{n_h_max:,})")
    ax_d.barh(yd - w / 2, v_crp, w, color=OKABE_ITO["orange"], label=f"hs-CRP > 3 mg/L (n={n_c_min:,}–{n_c_max:,})")
    for i, (vh, vc) in enumerate(zip(v_homa, v_crp, strict=True)):
        ax_d.text(vh + 0.005, yd[i] + w / 2, f"{vh:.3f}", va="center", ha="left", fontsize=5.6, color=OKABE_ITO["blue"])
        ax_d.text(vc + 0.005, yd[i] - w / 2, f"{vc:.3f}", va="center", ha="left", fontsize=5.6, color=OKABE_ITO["orange"])
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([lbl for _, lbl in m_order], fontsize=6.6)
    ax_d.set_xlim(0.35, 0.72)
    ax_d.set_xlabel("Survey-weighted unadjusted ROC-AUC in Validation [J]")
    ax_d.set_title(
        f"Validation [J] Clinical Check ({cfs['n_fdr_lt_005']}/{cfs['m_total']} cont. BH q<0.05)",
        loc="left", fontsize=8.2,
    )
    ax_d.legend(loc="lower right", fontsize=5.8)
    ax_d.grid(axis="x", alpha=0.55)
    add_panel_label(ax_d, "D", x=-0.24, y=1.05)

    out_stem = repo / "figures" / "FigS3"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("FigS3", png_p, pdf_p)


def build_graphical_abstract(repo: Path, d1: dict, v1: dict, p1: dict, d2: dict, d3: dict) -> dict[str, Any]:
    """Generate Graphical_Abstract.{png,pdf} (exact 8.25 x 4.45 in @ 600 DPI = 4950 x 2670 px)."""
    fig = plt.figure(figsize=(8.25, 4.45), facecolor="#FFFFFF")

    # Background canvas axis for banner, 3 rounded cards, inter-panel arrows, and footer
    bg = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    bg.set_xlim(0, 100)
    bg.set_ylim(0, 100)
    bg.axis("off")

    # Top title banner
    bg.add_patch(mpatches.Rectangle((0.0, 86.5), 100.0, 13.5, facecolor="#1B365D", edgecolor="none"))
    bg.text(
        50.0, 94.6,
        "27-Chemical Endocrine & Pesticide Mixtures: Filtering, HT-TK & NHANES Audit",
        ha="center", va="center", fontsize=10.3, fontweight="bold", color="#FFFFFF",
    )
    bg.text(
        50.0, 89.6,
        "ToxCast v4.3 / CTD Curveball  →  httk v3.0.0 Reverse TK, f_up & Organ mHI  →  NHANES 2011–2023 (SEED = 20261208)",
        ha="center", va="center", fontsize=6.4, color="#DCE7F3",
    )

    cards = [
        (1.8, 8.2, 30.2, 74.8, OKABE_ITO["green"], "#F2FAF7", "1. In Vitro De-Artifacting (EXP-2)"),
        (34.9, 8.2, 30.2, 74.8, OKABE_ITO["vermilion"], "#FEF6F1", "2. HT-TK, f_up & HBGV/mHI (EXP-3)"),
        (68.0, 8.2, 30.2, 74.8, OKABE_ITO["blue"], "#F2F8FC", "3. Cross-Cycle NHANES (EXP-1)"),
    ]
    for cx, cy, cw, ch, col, fill, heading in cards:
        bg.add_patch(
            mpatches.FancyBboxPatch(
                (cx, cy), cw, ch,
                boxstyle="round,pad=0.35,rounding_size=1.3",
                linewidth=1.35, edgecolor=col, facecolor=fill,
            )
        )
        bg.add_patch(
            mpatches.FancyBboxPatch(
                (cx, cy + ch - 7.8), cw, 7.8,
                boxstyle="round,pad=0.35,rounding_size=1.1",
                linewidth=0.0, facecolor=col,
            )
        )
        bg.text(
            cx + cw / 2, cy + ch - 3.9, heading,
            ha="center", va="center", fontsize=7.1, fontweight="bold", color="#FFFFFF",
        )

    for ax_x in (32.45, 65.55):
        bg.annotate(
            "", xy=(ax_x + 2.0, 45.5), xytext=(ax_x, 45.5),
            arrowprops={"arrowstyle": "-|>,head_length=0.55,head_width=0.40", "color": "#1B365D", "lw": 1.8},
        )

    # Pull strictly live v0.2.0 values
    bf = d2["toxcast_v43"]["burst_filter_impact"]
    sqa = d2["toxcast_v43"]["selectivity_quality_audit"]
    n_emp = sqa["cytotoxicity_default_1000_um_audit"]["empirical_cytotox_only_summary"]["n_selective_hits"]
    n_def = sqa["cytotoxicity_default_1000_um_audit"]["cytotox_lower_bound_eq_1000_um"]["n_selective_hits"]
    ctd = d2["ctd_human_9606"]
    ess = ctd["permutation_diagnostics"]["ess"]
    n_perm_16 = sum(1 for g in ctd["all_panel_16_genes"] if g["sig_perm_fdr05"])
    n_glyco_sig = sum(1 for g in ctd["all_panel_16_genes"] if g["pathway_module"] != "nuclear_hypoxia" and g["sig_perm_fdr05"])
    n_perm_80 = sum(1 for x in ctd["family_x_gene_80_tests"] if x["sig_perm_fdr05"])
    n_naive_80 = sum(1 for x in ctd["family_x_gene_80_tests"] if x["sig_hypergeom_fdr05"])

    # --- Card 1 mini-axes: ToxCast burst filter + CTD Curveball ---
    ax1a = fig.add_axes([0.095, 0.488, 0.210, 0.228], facecolor="#FFFFFF")
    tc_y = np.array([1.0, 0.0])
    ax1a.barh([1.0], [bf["active_raw_hitc90"]], height=0.50, color="#CBD5E1", edgecolor="#64748B", lw=0.6)
    ax1a.barh([0.0], [n_emp], height=0.50, color=OKABE_ITO["green"], label=f"Emp. LB ({n_emp})")
    ax1a.barh([0.0], [n_def], left=[n_emp], height=0.50, color=OKABE_ITO["sky"], label=f"Def. 1 mM ({n_def})")
    ax1a.text(bf["active_raw_hitc90"] + 14, 1.0, f"{bf['active_raw_hitc90']}", va="center", fontsize=6.0, fontweight="bold")
    ax1a.text(
        bf["selective_z3_primary"] + 14, 0.0,
        f"{bf['selective_z3_primary']} (−{bf['pct_raw_hits_removed_by_burst_filter']:.0f}%)",
        va="center", fontsize=5.8, fontweight="bold", color="#0F5132",
    )
    ax1a.set_yticks(tc_y)
    ax1a.set_yticklabels(["Raw\nhitc≥0.9", "Selective\nZ ≥ 3.0"], fontsize=5.5, fontweight="bold")
    ax1a.set_xlim(0, 700)
    ax1a.set_ylim(-0.92, 1.48)
    ax1a.set_title("ToxCast v4.3 Active Pairs", fontsize=6.5, fontweight="bold", pad=3, color="#1A1A1A")
    ax1a.tick_params(axis="x", labelsize=5.1)
    ax1a.legend(loc="lower center", ncol=2, fontsize=4.5, frameon=False, columnspacing=0.8, handlelength=0.9, borderpad=0.1)
    for sp in ("top", "right"):
        ax1a.spines[sp].set_visible(False)

    ax1b = fig.add_axes([0.095, 0.212, 0.210, 0.205], facecolor="#FFFFFF")
    cy_pos = np.array([1.0, 0.0])
    w_c = 0.34
    ax1b.barh(cy_pos + w_c / 2, [100.0, 100.0 * n_naive_80 / 80.0], height=w_c, color=OKABE_ITO["vermilion"], label="Naive hypergeom.")
    ax1b.barh(cy_pos - w_c / 2, [100.0 * n_perm_16 / 16.0, 100.0 * n_perm_80 / 80.0], height=w_c, color=OKABE_ITO["blue"], label=f"Curveball (ESS={ess:,.0f})")
    ax1b.text(102, 1.0 + w_c / 2, "16/16", va="center", fontsize=4.9, fontweight="bold", color=OKABE_ITO["vermilion"])
    ax1b.text(100.0 * n_perm_16 / 16.0 + 2.5, 1.0 - w_c / 2, f"{n_perm_16}/16", va="center", fontsize=5.1, fontweight="bold", color=OKABE_ITO["blue"])
    ax1b.text(100.0 * n_naive_80 / 80.0 + 2.5, 0.0 + w_c / 2, f"{n_naive_80}/80", va="center", fontsize=4.9, fontweight="bold", color=OKABE_ITO["vermilion"])
    ax1b.text(100.0 * n_perm_80 / 80.0 + 2.5, 0.0 - w_c / 2, f"{n_perm_80}/80", va="center", fontsize=5.1, fontweight="bold", color=OKABE_ITO["blue"])
    ax1b.set_yticks(cy_pos)
    ax1b.set_yticklabels(["16 panel\ngenes", "80 fam×\ngene"], fontsize=5.4, fontweight="bold")
    ax1b.set_xlim(0, 138)
    ax1b.set_ylim(-0.62, 1.48)
    ax1b.set_xlabel("% significant (BH q < 0.05)", fontsize=5.3)
    ax1b.set_title("CTD Human Bias Control", fontsize=6.5, fontweight="bold", pad=3, color="#1A1A1A")
    ax1b.tick_params(axis="x", labelsize=5.0)
    ax1b.legend(loc="lower right", fontsize=4.35, frameon=True, borderpad=0.20, handlelength=0.9)
    for sp in ("top", "right"):
        ax1b.spines[sp].set_visible(False)

    bg.text(
        16.9, 11.4,
        f"Glycolytic/epig.: {n_glyco_sig}/7 CTD perm. · H3K18la = [P] only",
        ha="center", va="center", fontsize=5.15, fontweight="bold", color=OKABE_ITO["purple"],
    )

    # --- Card 2 mini-axes: Tier-0/Tier-2 HI>=1 (%) + Internal min BER collapse ---
    pool3 = d3["pooled_2015_2018"]
    reg = pool3["regulatory_risk"]
    prim_ber = pool3["bioactivity_primary_selective_fup"]["global_min_ber"]["p50"]
    ion_ber = pool3["bioactivity_ionized_tox21_1536well"]["global_min_ber"]["p50"]
    a2_ber = pool3["ablations"]["A2_no_albumin_binding_fup_1"]["global_min_ber"]["p50"]
    a2b_ber = pool3["ablations"]["A2b_unfloored_fup_no_binding"]["global_min_ber"]["p50"]
    ahr_p50 = pool3["ablations"]["A1_arnt_competition_ON"]["per_receptor_axis"]["AHR"]["arnt_hif_frac_delta_p50"]
    mono = pool3["a3_monotonicity_check"]

    ax2a = fig.add_axes([0.440, 0.488, 0.197, 0.228], facecolor="#FFFFFF")
    hi_items = [
        ("Curr. Auth-16", reg["tier0_authoritative_only"]["current"]["pct_hi_ge_1"], OKABE_ITO["vermilion"]),
        ("Leg. Cons.-20", reg["tier0_full20_conservative_screening"]["legacy"]["pct_hi_ge_1"], OKABE_ITO["orange"]),
        ("Leg. Auth-16", reg["tier0_authoritative_only"]["legacy_atsdr2021"]["pct_hi_ge_1"], OKABE_ITO["blue"]),
        ("Leg. Sys.-20", reg["tier0_full20_systemic_calibrated"]["legacy"]["pct_hi_ge_1"], OKABE_ITO["sky"]),
        ("mHI Met−CPF", reg["mhi_by_target_organ_legacy"]["metabolic_excl_chlorpyrifos_ache"]["pct_hi_ge_1"], OKABE_ITO["green"]),
    ][::-1]
    y2a = np.arange(len(hi_items))
    ax2a.barh(y2a, [v for _, v, _ in hi_items], height=0.64, color=[c for _, _, c in hi_items])
    for i, (_, v, _) in enumerate(hi_items):
        ax2a.text(v + 2.5, i, f"{v:.0f}%", va="center", fontsize=5.2, fontweight="bold")
    ax2a.set_yticks(y2a)
    ax2a.set_yticklabels([k for k, _, _ in hi_items], fontsize=4.95, fontweight="bold")
    ax2a.set_xlim(0, 132)
    ax2a.set_title("U.S. Adults HI or mHI ≥ 1 (%)", fontsize=6.4, fontweight="bold", pad=3)
    ax2a.tick_params(axis="x", labelsize=5.0)
    for sp in ("top", "right"):
        ax2a.spines[sp].set_visible(False)

    ax2b = fig.add_axes([0.440, 0.212, 0.197, 0.205], facecolor="#FFFFFF")
    ber_items = [
        ("Primary sys.", prim_ber, OKABE_ITO["blue"], f"{prim_ber:,.0f}"),
        ("Ion. 1536w", ion_ber, OKABE_ITO["sky"], f"{ion_ber:,.0f}"),
        ("No f_up (fl.)", a2_ber, OKABE_ITO["orange"], f"{a2_ber:.0f} ({prim_ber / a2_ber:.0f}×↓)"),
        ("No f_up (unfl.)", a2b_ber, OKABE_ITO["vermilion"], f"{a2b_ber:.0f} ({prim_ber / a2b_ber:.0f}×↓)"),
    ][::-1]
    y2b = np.arange(len(ber_items))
    ax2b.axvline(100.0, color=OKABE_ITO["vermilion"], ls="--", lw=0.85)
    for i, (_, bv, col, btxt) in enumerate(ber_items):
        ax2b.plot([10.0, bv], [i, i], color=col, lw=2.2)
        ax2b.scatter([bv], [i], color=col, s=28, zorder=4)
        ax2b.text(bv * 1.32, i, btxt, va="center", fontsize=4.85, fontweight="bold", color="#1A1A1A")
    ax2b.set_xscale("log")
    ax2b.set_xlim(10.0, 4.0e5)
    ax2b.set_yticks(y2b)
    ax2b.set_yticklabels([k for k, _, _, _ in ber_items], fontsize=4.85, fontweight="bold")
    ax2b.set_xlabel("Median global min BER (log10)", fontsize=5.3)
    ax2b.set_title("Internal Margin vs. f_up Ablation", fontsize=6.35, fontweight="bold", pad=3)
    ax2b.tick_params(axis="x", labelsize=4.9)
    for sp in ("top", "right"):
        ax2b.spines[sp].set_visible(False)

    bg.text(
        50.0, 11.4,
        f"A1 ARNT: null ({ahr_p50:.1e}) · A3 burst: {mono['n_participant_ber_inversions']} inversions",
        ha="center", va="center", fontsize=5.15, fontweight="bold", color="#7C2D12",
    )

    # --- Card 3: Structured summary metrics for Cross-Cycle NHANES (EXP-1) ---
    q_nh = p1["cohort_1D_2021_2023_pfas"]["outcomes"]["non_hdl"]["qgcomp"]
    q_nh_nostat = p1["cohort_1D_2021_2023_pfas"]["outcomes"]["non_hdl"]["sensitivities"]["med_statin_or_lipid_rx"]["excluded"]
    q_ft4 = p1["cohort_1C_2011_2012_thyroid"]["outcomes"]["ft4"]["qgcomp"]
    q_rat = p1["cohort_1C_2011_2012_thyroid"]["outcomes"]["ft3_ft4_ratio"]["qgcomp"]
    q_homa_j = v1["primary_outcomes"]["log_homair"]["qgcomp_refit"]
    q_ht_p = p1["pooled_2015_2018_1A"]["negative_control_height_cm"]
    gf17 = p1["global_multiplicity_bh_fdr"]["family_m17"]
    n_same = sum(
        1 for o in ("log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl")
        if v1["primary_outcomes"][o]["same_sign_psi"]
    )
    nh_boxes = [
        (
            62.5, "#E6F4EA", OKABE_ITO["green"],
            f"Cohort 1D PFAS (2021–2023, n = {p1['cohort_1D_2021_2023_pfas']['n_complete_adults']:,})",
            f"Non-HDL: {q_nh['psi']:+.2f} mg/dL (q = {q_nh['q_bh_primary5']:.1e})",
            f"Robust excl. statins ({q_nh_nostat['psi']:+.2f}, p = {q_nh_nostat['p_taylor']:.1e})",
        ),
        (
            48.2, "#F3E8F6", OKABE_ITO["purple"],
            "Cohort 1C Thyroid (2011–2012, n = 1,511)",
            f"FT4: {q_ft4['psi']:+.3f} ng/dL | FT3:FT4: {q_rat['psi']:+.3f}",
            f"Both q5 = {q_ft4['q_bh_thyroid5']:.3f}; robust excl. thyroid Rx",
        ),
        (
            33.9, "#FFF7E6", OKABE_ITO["orange"],
            "Cohort 1A [J] Validation (n = 1,509)",
            f"0/5 primary BH q < 0.05 ({n_same}/5 same sign)",
            f"HOMA-IR: ψ = {q_homa_j['psi']:+.3f} (p = {q_homa_j['p_taylor']:.3f}, q = {q_homa_j['q_bh_primary5']:.3f})",
        ),
        (
            19.6, "#F1F5F9", "#64748B",
            "Null & Specificity Controls",
            f"Height [neg. ctrl]: {q_ht_p['psi']:+.2f} cm (p = {q_ht_p['p_taylor']:.2f})",
            "EXP-3 scores vs [J] traits: 0/30 BH q < 0.05",
        ),
    ]
    for by, bfill, bedge, btitle, bval, bsub in nh_boxes:
        bg.add_patch(
            mpatches.FancyBboxPatch(
                (69.8, by - 5.2), 26.6, 11.4,
                boxstyle="round,pad=0.25,rounding_size=0.9",
                linewidth=1.0, edgecolor=bedge, facecolor=bfill,
            )
        )
        bg.text(71.0, by + 3.8, btitle, ha="left", va="center", fontsize=5.55, fontweight="bold", color=bedge)
        bg.text(71.0, by + 0.1, bval, ha="left", va="center", fontsize=6.15, fontweight="bold", color="#111827")
        bg.text(71.0, by - 3.2, bsub, ha="left", va="center", fontsize=5.15, color="#374151")

    bg.text(
        83.1, 11.4,
        f"Global BH-FDR: {gf17['n_fdr_lt_005']}/{gf17['m']} tests q < 0.05 (0% PHAFSTHR miss.)",
        ha="center", va="center", fontsize=5.35, fontweight="bold", color="#004C78",
    )

    # Bottom concise takeaway strip (comfortably centered within margins)
    bg.text(
        50.0, 4.0,
        "Takeaway: Controlling cytotoxicity bursts, CTD degree bias, unbound plasma fraction (f_up), and HBGV tier assumptions prevents\n"
        "orders-of-magnitude risk inflation; reproducible cross-cycle NHANES signals localize to PFAS–non-HDL and EDC–thyroid axes.",
        ha="center", va="center", fontsize=5.35, color="#1F2937", fontweight="bold", linespacing=1.35,
    )

    out_stem = repo / "figures" / "Graphical_Abstract"
    png_p, pdf_p = save_pub_figure(fig, out_stem, bbox_inches=None)
    plt.close(fig)
    return _record_fig("Graphical_Abstract", png_p, pdf_p)


def build_all_figures(repo: Path, *, only: set[str] | None = None) -> list[dict[str, Any]]:
    """Build publication figures (Fig1-5, FigS1-3, Graphical_Abstract) at 600 DPI (PNG + PDF)."""
    apply_pub_style()
    d1 = read_json_strict(repo / "results" / "exp1_discovery_2015_2016_frozen.json")
    v1 = read_json_strict(repo / "results" / "exp1_validation_2017_2018_oneshot.json")
    p1 = read_json_strict(repo / "results" / "exp1_pooled_and_ancillary.json")
    d2 = read_json_strict(repo / "results" / "exp2_toxcast_ctd_convergence.json")
    d3 = read_json_strict(repo / "results" / "exp3_pbpk_ber_ablations.json")

    builders = [
        ("Fig1", lambda: _make_fig1(repo, d1, v1, p1, d2, d3)),
        ("Fig2", lambda: _make_fig2(repo, d1, v1, p1)),
        ("Fig3", lambda: _make_fig3(repo, d2)),
        ("Fig4", lambda: _make_fig4(repo, d2)),
        ("Fig5", lambda: _make_fig5(repo, d3)),
        ("FigS1", lambda: _make_figs1(repo, d1, v1)),
        ("FigS2", lambda: _make_figs2(repo, d1, v1)),
        ("FigS3", lambda: _make_figs3(repo, d3)),
        ("Graphical_Abstract", lambda: build_graphical_abstract(repo, d1, v1, p1, d2, d3)),
    ]
    if only is not None:
        unknown = only - {name for name, _ in builders}
        if unknown:
            raise ValueError(f"Unknown figure name(s): {sorted(unknown)}")
    return [fn() for name, fn in builders if only is None or name in only]
