"""Deterministic 600 DPI publication figure generators (PNG + vectorial PDF).

Produces ``Fig1``-``Fig5`` and ``FigS1``-``FigS3`` in ``figures/`` directly
from ``results/*.json`` and ``data/curated/toxcast_v43_selective_ac50.csv``
using an Okabe-Ito / Viridis colorblind-safe palette on ``#FFFFFF``.
"""

from __future__ import annotations

import csv
import math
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


def _record_fig(name: str, png_path: Path, pdf_path: Path) -> dict[str, Any]:
    return {
        "name": name,
        "png_bytes": png_path.stat().st_size,
        "pdf_bytes": pdf_path.stat().st_size,
        "png_sha256": sha256_file(png_path),
        "pdf_sha256": sha256_file(pdf_path),
    }


def _make_fig1(repo: Path, d1: dict, v1: dict, d2: dict, d3: dict) -> dict[str, Any]:
    """Fig1: Study architecture, monotonic UTC chain, and NHANES sample attrition."""
    fig = plt.figure(figsize=(11.2, 6.8), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.15, 1.0],
        width_ratios=[1.18, 1.0],
        hspace=0.38,
        wspace=0.28,
        left=0.05,
        right=0.98,
        top=0.92,
        bottom=0.09,
    )

    # Panel A: Workflow architecture diagram spanning top row
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 38)
    ax_a.axis("off")
    ax_a.set_title(
        "Triangulated Clean-Room Workflow: Real-World Co-Exposure, Bioactivity, and Toxicokinetics",
        loc="left",
        pad=6,
        fontsize=9.5,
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
        ax_a.text(x + w / 2, y + h - 2.3, title, ha="center", va="top", fontsize=7.6, fontweight="bold", color=color)
        ax_a.text(x + w / 2, y + h / 2 - 1.5, body, ha="center", va="center", fontsize=6.5, color="#1F2937", linespacing=1.28)

    def arrow(x0: float, y0: float, x1: float, y1: float, color: str = "#444444") -> None:
        ax_a.annotate(
            "",
            xy=(x1, y1),
            xytext=(x0, y0),
            arrowprops={"arrowstyle": "-|>,head_length=0.55,head_width=0.32", "color": color, "lw": 1.15},
        )

    # Row 1: EXP-1 pipeline
    draw_box(
        1.0, 21.0, 21.0, 13.5,
        "EXP-1 Discovery [I]",
        "NHANES 2015–2016\nSubsample B (WTSB2YR)\n5 panels, 27 core (>=60% LOD)\nn = 1,536 (703 fasting)\nO'Brien UCr + Deming bridge",
        OKABE_ITO["blue"], "#EDF5FB",
    )
    draw_box(
        26.5, 21.0, 18.5, 13.5,
        "SHA-256 Lock (UTC)",
        "PREREGISTRATION_LOCK\n13 immutable files sealed\nraw_nhanes_validation/\nverified empty (0 entries)\nFrozen cuts & model weights",
        OKABE_ITO["charcoal"], "#F3F4F6",
    )
    draw_box(
        49.5, 21.0, 21.5, 13.5,
        "EXP-1 Validation [J]",
        "NHANES 2017–2018 (blind)\nOne-shot evaluation\nn = 1,509 (706 fasting)\nqgcomp, WQS, ARD GP-KMR\nNeg. control: standing height",
        OKABE_ITO["sky"], "#ECF7FC",
    )
    draw_box(
        75.5, 21.0, 23.0, 13.5,
        "Ancillary Cohorts",
        "Pooled 1A: n = 3,045 (WTSB4YR)\n1B EDC 2013–18: n = 4,667\n1C Thyroid 2011–12: n = 1,511\n1D PFAS 2021–23: n = 2,179\n(no N=0 disjoint merges)",
        OKABE_ITO["blue"], "#F4F8FC",
    )

    # Row 2: EXP-2 & EXP-3
    draw_box(
        1.0, 2.5, 29.0, 13.5,
        "EXP-2 Mechanistic Convergence",
        "ToxCast invitrodb v4.3 (31/34 tested, 150 aeids)\nJudson 2016 burst filter (Z >= 3.0): 532 -> 301 hits\nNTP ICE v4.2 concordance: 98.91% (kappa = 0.972)\nCTD TaxID:9606: 10,000 Curveball perms (16 genes)\nGEO: GSE284321, GSE274318, GSE144775",
        OKABE_ITO["green"], "#EBF7F3",
    )
    draw_box(
        35.0, 2.5, 31.0, 13.5,
        "EXP-3 Reverse TK / PBPK & BER",
        "CRAN httk v3.0.0 + PFAS renal/ileal clearance\n6-comp. Radau ODE (mass balance <= 1.4e-13)\nCurrent (EPA/EFSA 2023–25) vs Legacy HBGVs\nHI_reg, hidden exceedance, MCR, BER (Armitage)\nAblations A1–A4 + Sobol (N=2,048) & PRCC",
        OKABE_ITO["vermilion"], "#FDF1EB",
    )
    draw_box(
        71.0, 2.5, 27.5, 13.5,
        "Epistemic Guardrail [P]",
        "H3K18la lactylation = STRICTLY [P]\nNot measured or inferred in NHANES\nCTD glycolytic/epigenetic nodes null\nafter degree-preserving permutation\nExplicit wet-lab falsification criterion",
        OKABE_ITO["purple"], "#FAF0F5",
    )

    arrow(22.6, 27.7, 25.9, 27.7, OKABE_ITO["blue"])
    arrow(45.6, 27.7, 48.9, 27.7, OKABE_ITO["charcoal"])
    arrow(71.6, 27.7, 74.9, 27.7, OKABE_ITO["sky"])
    arrow(15.5, 16.6, 33.5, 20.5, OKABE_ITO["green"])
    arrow(30.6, 9.2, 34.4, 9.2, OKABE_ITO["green"])
    arrow(60.2, 20.4, 52.0, 16.6, OKABE_ITO["vermilion"])
    arrow(66.6, 9.2, 70.4, 9.2, OKABE_ITO["purple"])

    # Panel B: Monotonic UTC Timeline (2026-12-08)
    ax_b = fig.add_subplot(gs[1, 0])
    prereg = read_json_strict(repo / "preregistration" / "preregistration_protocol_v1.json")
    events = [
        ("1. EXP-2 frozen", d2["exp2_completed_utc"], OKABE_ITO["green"], "ToxCast + CTD + GEO"),
        ("2. EXP-1 [I] frozen", d1["discovery_frozen_utc"], OKABE_ITO["blue"], "2015–2016 discovery"),
        ("3. Prereg. LOCK", prereg["preregistration_locked_utc"], OKABE_ITO["charcoal"], "13 files · val. dir = 0"),
        ("4. [J] ingest start", v1["validation_ingest_start_utc"], OKABE_ITO["orange"], "Begin *_J.xpt download"),
        ("5. [J] manifest", v1["validation_raw_manifest_utc"], OKABE_ITO["orange"], "23/23 XPT sealed"),
        ("6. [J] one-shot eval", v1["validation_oneshot_eval_utc"], OKABE_ITO["sky"], "Blind single execution"),
        ("7. EXP-3 PBPK eval", d3["exp3_eval_utc"], OKABE_ITO["vermilion"], "BER + A1–A4 + Sobol"),
    ]

    def _to_min_since_2138(iso: str) -> float:
        hms = iso.split("T")[1].rstrip("Z")
        h, m, s = hms.split(":")
        return (int(h) * 3600 + int(m) * 60 + float(s) - (21 * 3600 + 38 * 60)) / 60.0

    ys = np.arange(len(events))[::-1]
    t_mins = [_to_min_since_2138(e[1]) for e in events]
    ax_b.plot(t_mins, ys, color="#B0B8C1", lw=1.4, zorder=1)
    ax_b.axvline(t_mins[2], color=OKABE_ITO["vermilion"], ls="--", lw=1.0, alpha=0.85, zorder=1)
    ax_b.text(
        t_mins[2] + 0.18, 6.25, "Lock barrier\n(val. dir = 0 files)",
        fontsize=6.3, color=OKABE_ITO["vermilion"], fontweight="bold", va="top",
    )
    for y, tm, (lbl, iso, col, sub) in zip(ys, t_mins, events, strict=True):
        short_t = iso.split("T")[1][:8] + "Z"
        marker = "s" if "LOCK" in lbl else "o"
        ax_b.scatter([tm], [y], s=58, color=col, edgecolor="#FFFFFF", lw=0.8, marker=marker, zorder=3)
        if tm < 7.2:
            ax_b.text(tm + 0.28, y, f"{short_t}  ({sub})", va="center", ha="left", fontsize=6.4, color="#222222")
        else:
            ax_b.text(tm - 0.28, y, f"{short_t}  ({sub})", va="center", ha="right", fontsize=6.4, color="#222222")

    ax_b.set_yticks(ys)
    ax_b.set_yticklabels([e[0] for e in events], fontsize=7.2)
    ax_b.set_xlim(-0.5, 11.4)
    ax_b.set_ylim(-0.7, 6.7)
    ax_b.set_xlabel("Elapsed time since 2026-12-08T21:38:00Z (minutes)")
    ax_b.set_title("Strictly Monotonic UTC Causal Chain (t1 < t2 < t3 < t4 <= t5 < t6 < t7)", loc="left", fontsize=8.5)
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
    b1 = ax_c.bar(x - w / 2, vals_i, w, color=OKABE_ITO["blue"], label="Discovery 2015–2016 [I]")
    b2 = ax_c.bar(x + w / 2, vals_j, w, color=OKABE_ITO["orange"], label="Validation 2017–2018 [J]")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax_c.text(
                bar.get_x() + bar.get_width() / 2, h + 150, f"{int(h):,}",
                ha="center", va="bottom", fontsize=5.6, rotation=0, color="#222222",
            )
    ax_c.set_xticks(x)
    ax_c.set_xticklabels([lbl for _, lbl in stages], fontsize=6.5)
    ax_c.set_ylabel("Unweighted participants (N)")
    ax_c.set_ylim(0, 11400)
    ax_c.set_title("NHANES Subsample B Attrition (No Disjoint Merges)", loc="left", fontsize=8.5)
    ax_c.legend(loc="upper right", fontsize=6.7)
    ax_c.grid(axis="y", alpha=0.6)
    add_panel_label(ax_c, "C", x=-0.13, y=1.05)

    out_stem = repo / "figures" / "Fig1"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig1", png_p, pdf_p)


def _make_fig2(repo: Path, d1: dict, v1: dict, p1: dict) -> dict[str, Any]:
    """Fig2: EXP-1 mixture associations (one-shot validation, by-class, ancillary 1C/1D)."""
    fig = plt.figure(figsize=(11.6, 7.2), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.12, 1.0],
        width_ratios=[1.35, 1.0],
        hspace=0.40,
        wspace=0.32,
        left=0.09,
        right=0.97,
        top=0.92,
        bottom=0.09,
    )

    pool = p1["pooled_2015_2018_1A"]
    log_outcomes = ["log_hscrp", "log_homair", "log_alt", "log_ggt"]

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
    for (slabel, col, mk, getter), dy in zip(series_spec, offsets, strict=True):
        xs, xerr_l, xerr_u, ys = [], [], [], []
        for idx, oid in enumerate(log_outcomes):
            q = getter(oid)
            est = q["psi"]
            lo, hi = q["ci95_taylor"]
            xs.append(est)
            xerr_l.append(est - lo)
            xerr_u.append(hi - est)
            ys.append(y_base[idx] + dy)
        ax_a.errorbar(
            xs, ys, xerr=[xerr_l, xerr_u], fmt=mk, color=col, markersize=5.2,
            capsize=2.6, elinewidth=1.15, label=slabel, zorder=3,
        )
        for idx, oid in enumerate(log_outcomes):
            q = getter(oid)
            star = "*" if q["p_taylor"] < 0.05 else ""
            hi = q["ci95_taylor"][1]
            tx = hi + 0.014 if hi >= 0.0 else max(hi + 0.014, 0.012)
            ax_a.text(
                tx, y_base[idx] + dy,
                f"{q['psi']:+.3f} (p={q['p_taylor']:.3f}{star})",
                va="center", ha="left", fontsize=5.8, color=col,
                bbox={"facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.85, "pad": 0.3},
            )

    ax_a.set_yticks(y_base)
    ax_a.set_yticklabels([SHORT_OUTCOME[o] for o in log_outcomes], fontsize=7.8)
    ax_a.set_xlim(-0.56, 0.56)
    ax_a.set_ylim(-0.55, 3.6)
    ax_a.set_xlabel("Quantile g-computation overall mixture effect, ψ (per simultaneous quartile, log scale)")
    ax_a.set_title("Omnibus 27-Analyte qgcomp (5/5 Same Sign in Blind [J])", loc="left", fontsize=8.8)
    ax_a.legend(loc="lower left", fontsize=6.4)
    ax_a.grid(axis="x", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.15, y=1.05)

    # Panel B: Non-HDL cholesterol & negative control (height_cm) on native units
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], hspace=0.80)
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0])

    # Non-HDL
    ax_b1.axvline(0.0, color="#666666", ls="--", lw=0.85)
    nh_rows = [
        ("[I] Disc.", d1["primary_outcomes"]["non_hdl"]["qgcomp"], OKABE_ITO["blue"], "o"),
        ("[J] Val.", v1["primary_outcomes"]["non_hdl"]["qgcomp_refit"], OKABE_ITO["orange"], "s"),
        ("Pooled 1A", pool["primary_outcomes"]["non_hdl"]["qgcomp"], OKABE_ITO["charcoal"], "D"),
        ("1D PFAS [L]", p1["cohort_1D_2021_2023_pfas"]["outcomes"]["non_hdl"]["qgcomp"], OKABE_ITO["vermilion"], "^"),
    ]
    for i, (lbl, q, col, mk) in enumerate(nh_rows[::-1]):
        est, (lo, hi) = q["psi"], q["ci95_taylor"]
        ax_b1.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ms=5.0, capsize=2.5, lw=1.15)
        ptxt = f"p={q['p_taylor']:.1e}" if q["p_taylor"] < 1e-3 else f"p={q['p_taylor']:.3f}"
        ax_b1.text(hi + 0.6, i, f"{est:+.2f} ({ptxt})", va="center", ha="left", fontsize=5.8, color=col)
    ax_b1.set_yticks(range(4))
    ax_b1.set_yticklabels([r[0] for r in nh_rows[::-1]], fontsize=7.0)
    ax_b1.set_xlim(-19.5, 19.5)
    ax_b1.set_xlabel("ψ (mg/dL per quartile)", fontsize=7.2)
    ax_b1.set_title("Non-HDL Cholesterol (Native Scale) & Cohort 1D PFAS", loc="left", fontsize=8.3)
    ax_b1.grid(axis="x", alpha=0.55)
    add_panel_label(ax_b1, "B", x=-0.18, y=1.10)

    # Negative control: Adult height (cm)
    ax_b2.axvline(0.0, color="#666666", ls="--", lw=0.85)
    ht_rows = [
        ("[I] Disc.", d1["secondary_and_negative_control"]["height_cm"], OKABE_ITO["blue"], "o"),
        ("[J] Val.", v1["secondary_and_negative_control"]["height_cm"], OKABE_ITO["orange"], "s"),
        ("Pooled 1A", pool["negative_control_height_cm"], OKABE_ITO["charcoal"], "D"),
    ]
    for i, (lbl, q, col, mk) in enumerate(ht_rows[::-1]):
        est, (lo, hi) = q["psi"], q["ci95_taylor"]
        ax_b2.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ms=5.0, capsize=2.5, lw=1.15)
        ax_b2.text(hi + 0.12, i, f"{est:+.2f} cm (p={q['p_taylor']:.3f})", va="center", ha="left", fontsize=5.8, color=col)
    ax_b2.set_yticks(range(3))
    ax_b2.set_yticklabels([r[0] for r in ht_rows[::-1]], fontsize=7.0)
    ax_b2.set_xlim(-2.6, 3.2)
    ax_b2.set_xlabel("ψ (cm per quartile; expected null)", fontsize=7.2)
    ax_b2.set_title("Negative Control Outcome: Adult Standing Height (BMXHT)", loc="left", fontsize=8.3)
    ax_b2.grid(axis="x", alpha=0.55)

    # Panel C: Pooled 2015-2018 by-class qgcomp heatmap (t-statistic color, psi + p text)
    ax_c = fig.add_subplot(gs[1, 0])
    fams = ["PFAS", "Phenols", "Phthalates", "Pesticides"]
    outs = ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl"]
    tmat = np.zeros((len(fams), len(outs)))
    pmat = np.ones_like(tmat)
    psimat = np.zeros_like(tmat)
    for i, f in enumerate(fams):
        for j, o in enumerate(outs):
            bc = pool["by_class_qgcomp"][f][o]
            psimat[i, j] = bc["psi"]
            pmat[i, j] = bc["p_taylor"]
            tmat[i, j] = bc["psi"] / bc["se_taylor"]

    im = ax_c.imshow(tmat, cmap="PuOr_r", vmin=-3.5, vmax=3.5, aspect="auto")
    for i in range(len(fams)):
        for j in range(len(outs)):
            p_val = pmat[i, j]
            star = "**" if p_val < 0.01 else ("*" if p_val < 0.05 else "")
            val_str = f"{psimat[i, j]:+.2f}" if outs[j] == "non_hdl" else f"{psimat[i, j]:+.3f}"
            txt_col = "#FFFFFF" if abs(tmat[i, j]) > 2.25 else "#111111"
            ax_c.text(
                j, i, f"{val_str}{star}\n(p={p_val:.3f})",
                ha="center", va="center", fontsize=6.4, color=txt_col,
                fontweight="bold" if p_val < 0.05 else "normal",
            )
    ax_c.set_xticks(range(len(outs)))
    ax_c.set_xticklabels([SHORT_OUTCOME[o] for o in outs], fontsize=7.0)
    ax_c.set_yticks(range(len(fams)))
    ax_c.set_yticklabels(
        [f"{f}\n(k={len(d1['by_class_qgcomp'][f]['log_alt']['chemicals'])})" for f in fams],
        fontsize=7.3,
    )
    ax_c.set_title("Pooled 1A By-Class qgcomp: Opposite-Signed Class Effects (n = 3,045)", loc="left", fontsize=8.6)
    cbar = fig.colorbar(im, ax=ax_c, fraction=0.04, pad=0.02)
    cbar.set_label("Taylor t-statistic (ψ / SE)", fontsize=7.0)
    cbar.ax.tick_params(labelsize=6.5)
    add_panel_label(ax_c, "C", x=-0.15, y=1.05)

    # Panel D: Ancillary Cohort 1C Thyroid (2011-2012) & Cohort 1D PFAS (2021-2023) log outcomes
    ax_d = fig.add_subplot(gs[1, 1])
    c1c = p1["cohort_1C_2011_2012_thyroid"]["outcomes"]
    c1d = p1["cohort_1D_2021_2023_pfas"]["outcomes"]
    anc_items = [
        ("1C: Free T3:T4 ratio", c1c["ft3_ft4_ratio"]["qgcomp"], c1c["ft3_ft4_ratio"]["qgcomp"]["q_bh_thyroid3"], OKABE_ITO["purple"]),
        ("1C: Free T4 (ng/dL)", c1c["ft4"]["qgcomp"], c1c["ft4"]["qgcomp"]["q_bh_thyroid3"], OKABE_ITO["purple"]),
        ("1C: log(TSH)", c1c["log_tsh"]["qgcomp"], c1c["log_tsh"]["qgcomp"]["q_bh_thyroid3"], OKABE_ITO["purple"]),
        ("1D: log(hs-CRP)", c1d["log_hscrp"]["qgcomp"], c1d["log_hscrp"]["qgcomp"]["q_bh_primary5"], OKABE_ITO["vermilion"]),
        ("1D: log(HOMA-IR)", c1d["log_homair"]["qgcomp"], c1d["log_homair"]["qgcomp"]["q_bh_primary5"], OKABE_ITO["vermilion"]),
        ("1D: log(ALT)", c1d["log_alt"]["qgcomp"], c1d["log_alt"]["qgcomp"]["q_bh_primary5"], OKABE_ITO["vermilion"]),
        ("1D: log(GGT)", c1d["log_ggt"]["qgcomp"], c1d["log_ggt"]["qgcomp"]["q_bh_primary5"], OKABE_ITO["vermilion"]),
    ]
    ax_d.axvline(0.0, color="#666666", ls="--", lw=0.85)
    ax_d.axhline(3.5, color="#CCCCCC", ls=":", lw=0.9)
    for i, (lbl, q, qbh, col) in enumerate(anc_items[::-1]):
        est, (lo, hi) = q["psi"], q["ci95_taylor"]
        mk = "s" if lbl.startswith("1C") else "^"
        ax_d.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ms=5.0, capsize=2.4, lw=1.15)
        sig_tag = " †" if qbh < 0.05 else (" *" if q["p_taylor"] < 0.05 else "")
        tx = hi + 0.014 if hi >= 0.0 else max(hi + 0.014, 0.012)
        ax_d.text(
            tx, i, f"{est:+.3f} (q={qbh:.3f}{sig_tag})",
            va="center", ha="left", fontsize=5.8, color=col,
            bbox={"facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.85, "pad": 0.3},
        )
    ax_d.set_yticks(range(len(anc_items)))
    ax_d.set_yticklabels([x[0] for x in anc_items[::-1]], fontsize=6.9)
    ax_d.set_xlim(-0.42, 0.42)
    ax_d.set_xlabel("qgcomp ψ per quartile († BH q < 0.05; * p < 0.05)")
    ax_d.set_title("Ancillary 1C Thyroid (n=1,511) & 1D PFAS (n=2,179)", loc="left", fontsize=8.4)
    ax_d.grid(axis="x", alpha=0.55)
    add_panel_label(ax_d, "D", x=-0.22, y=1.05)

    out_stem = repo / "figures" / "Fig2"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig2", png_p, pdf_p)


def _make_fig3(repo: Path, d2: dict) -> dict[str, Any]:
    """Fig3: ToxCast invitrodb v4.3 receptor convergence, burst filter, and ICE v4.2 concordance."""
    fig = plt.figure(figsize=(11.8, 6.9), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.0, 1.05],
        width_ratios=[1.05, 1.45],
        hspace=0.38,
        wspace=0.28,
        left=0.07,
        right=0.97,
        top=0.92,
        bottom=0.09,
    )

    tc = d2["toxcast_v43"]
    axes_order = ["ESR1", "ESR2", "PXR_CAR", "PPARG", "AR", "NFE2L2", "PPARA", "AHR", "THR"]
    axes_order = sorted(axes_order, key=lambda a: tc["by_receptor_axis"][a]["n_active_raw_hitc90"])

    # Panel A: Stacked selective vs cytotoxicity burst removed
    ax_a = fig.add_subplot(gs[0, 0])
    y = np.arange(len(axes_order))
    sel = [tc["by_receptor_axis"][a]["n_selective_z3"] for a in axes_order]
    bst = [tc["by_receptor_axis"][a]["n_burst_removed"] for a in axes_order]
    ax_a.barh(y, sel, color=OKABE_ITO["blue"], label="Selective (Z >= 3.0 & AC50 < LB): 301")
    ax_a.barh(y, bst, left=sel, color=OKABE_ITO["vermilion"], alpha=0.82, label="Cytotoxicity-burst removed: 231 (43.4%)")
    for i, a in enumerate(axes_order):
        tot = sel[i] + bst[i]
        nf = tc["by_receptor_axis"][a]["n_families_converging_selective"]
        ax_a.text(tot + 3.0, i, f"{sel[i]}/{tot} ({nf}/5 fam)", va="center", ha="left", fontsize=6.3, color="#222222")
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([a.replace("_", "/") for a in axes_order], fontsize=7.5)
    ax_a.set_xlim(0, 238)
    ax_a.set_xlabel("Active chemical–assay pairs (hitc >= 0.90)")
    ax_a.set_title("Judson (2016) Cytotoxicity-Burst Filter Across 9 Axes", loc="left", fontsize=8.5)
    ax_a.legend(loc="lower right", fontsize=6.2)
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
            # Unique (dtxsid, aeid) concordant active AC50 pairs vs ICE v4.2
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

    # Panel B: Chemical x receptor-axis -log10(min selective AC50, uM) heatmap (spans right column)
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
                mat[i, j] = -math.log10(min_ac50[(ch, a)])  # pAC50 in uM (higher = more potent)

    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(color="#F3F4F6")
    im = ax_b.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=-2.2, vmax=1.2, aspect="auto")

    # Family separator lines and labels on right margin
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
            va="center", ha="left", fontsize=6.4, fontweight="bold",
            color=FAMILY_COLORS.get(f, "#333333"), clip_on=False,
        )

    ax_b.set_xticks(range(len(col_axes)))
    ax_b.set_xticklabels([a.replace("_", "/") for a in col_axes], fontsize=7.0, rotation=28, ha="right")
    ax_b.set_yticks(range(len(chems_sorted)))
    ax_b.set_yticklabels(chems_sorted, fontsize=6.7)
    ax_b.set_title("Min. Selective AC50 (µM; Color = −log10 AC50) Across Active Chemicals", loc="left", fontsize=8.6)
    cbar = fig.colorbar(im, ax=ax_b, fraction=0.032, pad=0.14)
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
        fontsize=6.3, bbox={"boxstyle": "round,pad=0.35", "facecolor": "#FFFFFF", "edgecolor": "#CCCCCC", "alpha": 0.94},
    )
    ax_c.set_xlim(-2.6, 2.7)
    ax_c.set_ylim(-2.6, 2.7)
    ax_c.set_xlabel("NTP ICE invitroDB v4.2  log10(AC50, µM)")
    ax_c.set_ylabel("ToxCast invitrodb v4.3  log10(AC50, µM)")
    ax_c.set_title("Cross-Version Potency Concordance (v4.3 vs ICE v4.2)", loc="left", fontsize=8.5)
    ax_c.grid(alpha=0.55)
    add_panel_label(ax_c, "C", x=-0.16, y=1.05)

    out_stem = repo / "figures" / "Fig3"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig3", png_p, pdf_p)


def _make_fig4(repo: Path, d2: dict) -> dict[str, Any]:
    """Fig4: CTD publication-bias audit (naive vs Curveball permutations) & GSE144775."""
    fig = plt.figure(figsize=(11.8, 6.7), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        height_ratios=[1.12, 1.0],
        width_ratios=[1.05, 1.25],
        hspace=0.40,
        wspace=0.28,
        left=0.07,
        right=0.97,
        top=0.92,
        bottom=0.09,
    )

    ctd = d2["ctd_human_9606"]
    genes_all = sorted(ctd["all_panel_16_genes"], key=lambda g: g["perm_z"])

    # Panel A: Dumbbell plot of -log10(q_BH): naive hypergeometric vs Curveball permutation
    ax_a = fig.add_subplot(gs[:, 0])
    y = np.arange(len(genes_all))
    q_naive = [-math.log10(max(g["q_bh_hypergeom"], 1e-35)) for g in genes_all]
    q_perm = [-math.log10(max(g["q_bh_perm"], 1e-4)) for g in genes_all]
    thresh = -math.log10(0.05)
    for i in range(len(genes_all)):
        ax_a.plot([q_perm[i], q_naive[i]], [i, i], color="#B0B8C1", lw=1.35, zorder=1)
    ax_a.scatter(q_naive, y, color=OKABE_ITO["vermilion"], s=42, marker="o", label="Naive hypergeometric (16/16 sig.)", zorder=3)
    ax_a.scatter(q_perm, y, color=OKABE_ITO["blue"], s=46, marker="s", label="Curveball 10,000 perms (5/16 sig.)", zorder=4)
    ax_a.axvline(thresh, color="#222222", ls="--", lw=0.95, label="BH-FDR q = 0.05 (−log10 = 1.30)")

    ylabels = []
    for g in genes_all:
        mod = " [P-axis]" if g["pathway_module"] != "nuclear_hypoxia" else ""
        ylabels.append(f"{g['gene_symbol']} ({g['k_observed_of_34']}/34){mod}")
    ax_a.set_yticks(y)
    ax_a.set_yticklabels(ylabels, fontsize=6.9)
    for i, g in enumerate(genes_all):
        if g["sig_perm_fdr05"]:
            ax_a.text(q_perm[i] + 0.55, i - 0.25, f"z={g['perm_z']:+.2f}", fontsize=5.6, color=OKABE_ITO["blue"], fontweight="bold")
    ax_a.set_xlabel("−log10(BH-FDR q-value)")
    ax_a.set_xlim(-0.8, 29.0)
    ax_a.set_title("Publication-Bias Audit in CTD Human (TaxID:9606)", loc="left", fontsize=8.6)
    ax_a.legend(loc="lower right", fontsize=6.3)
    ax_a.grid(axis="x", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.24, y=1.02)

    # Panel B: 5 families x 16 genes Curveball permutation z-score heatmap
    ax_b = fig.add_subplot(gs[0, 1])
    fams = ["PFAS", "phenols_uv", "parabens", "phthalates", "pesticides"]
    g_order = [
        "PPARG", "ESR1", "ESR2", "AR", "THRA", "THRB", "AHR", "ARNT", "HIF1A",
        "PFKFB3", "HK2", "LDHA", "SLC16A1", "EP300", "HDAC1", "HDAC3",
    ]
    lookup = {(x["family"], x["gene_symbol"]): x for x in ctd["family_x_gene_80_tests"]}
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
                tc = "#FFFFFF" if abs(zmat[i, j]) > 2.2 else "#111111"
                ax_b.text(j, i, mark, ha="center", va="center", fontsize=8.5 if mark == "★" else 10.0, color=tc, fontweight="bold")
    ax_b.set_xticks(range(len(g_order)))
    ax_b.set_xticklabels(g_order, fontsize=6.5, rotation=38, ha="right")
    ax_b.set_yticks(range(len(fams)))
    ax_b.set_yticklabels([FAMILY_LABEL[f] for f in fams], fontsize=7.2)
    ax_b.text(4.0, -0.58, "Nuclear / Hypoxia", ha="center", va="bottom", fontsize=6.4, color="#333333", fontweight="bold")
    ax_b.text(12.0, -0.58, "Glycolytic / Epigenetic [P]", ha="center", va="bottom", fontsize=6.4, color=OKABE_ITO["purple"], fontweight="bold")
    ax_b.set_title("80 Family × Gene Tests: ★ Perm q<0.05 (6/80) vs · Naive Only (26/80)", loc="left", fontsize=8.3, pad=22)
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
            tc = "#FFFFFF" if abs(fcmat[i, j]) > 0.72 else "#111111"
            ax_c.text(
                j, i, f"{fcmat[i, j]:+.2f}{tags}",
                ha="center", va="center", fontsize=5.3, color=tc,
                fontweight="bold" if tags else "normal",
            )
    ax_c.set_xticks(range(len(genes_geo)))
    ax_c.set_xticklabels(genes_geo, fontsize=6.9, rotation=28, ha="right")
    ax_c.set_yticks(range(len(conds)))
    ax_c.set_yticklabels([f"{ch} {d}" for ch, d in conds], fontsize=6.7)
    ax_c.set_title("GSE144775 Human 3D Liver Spheroids: Top Conc. vs DMSO (* Welch, ρ Trend FDR<0.05)", loc="left", fontsize=8.0)
    cb2 = fig.colorbar(im2, ax=ax_c, fraction=0.036, pad=0.02)
    cb2.set_label("log2 Fold Change", fontsize=6.8)
    cb2.ax.tick_params(labelsize=6.3)
    add_panel_label(ax_c, "C", x=-0.13, y=1.06)

    out_stem = repo / "figures" / "Fig4"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig4", png_p, pdf_p)


def _make_fig5(repo: Path, d3: dict) -> dict[str, Any]:
    """Fig5: EXP-3 cumulative HI_reg, hidden exceedance, drivers, BER ablations, and per-axis BER."""
    fig = plt.figure(figsize=(12.0, 7.8), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        hspace=0.52,
        wspace=0.29,
        left=0.09,
        right=0.97,
        top=0.92,
        bottom=0.08,
    )
    pool = d3["pooled_2015_2018"]
    reg = pool["regulatory_risk"]

    # Panel A: Weighted exceedance decomposition (single HQ>=1 vs hidden mixture exceedance)
    ax_a = fig.add_subplot(gs[0, 0])
    scen = [
        ("Current\n2023–25\n(20 chem)", reg["current_2023_2025_all"]["pct_any_single_hq_ge_1"], reg["current_2023_2025_all"]["pct_hidden_mixture_exceedance"]),
        ("Legacy\nIRIS/ATSDR\n(20 chem)", reg["legacy_all"]["pct_any_single_hq_ge_1"], reg["legacy_all"]["pct_hidden_mixture_exceedance"]),
        ("Excl. PFAS\n& BPA\n(14 chem)", reg["current_excl_pfas_and_bpa"]["pct_any_single_hq_ge_1"], reg["current_excl_pfas_and_bpa"]["pct_hidden_mixture_exceedance"]),
        ("Legacy\nPFAS only\n(5 chem)", reg["legacy_pfas_only"]["pct_any_single_hq_ge_1"], reg["legacy_pfas_only"]["pct_hidden_mixture_exceedance"]),
        ("EFSA 2020\nΣ4 PFAS\n(TWI)", reg["efsa_2020_sum4_pfas_pct_ge_1"], 0.0),
        ("EFSA 2019\nPhthalates\n(TDI)", reg["efsa_2019_phthalates_pct_ge_1"], 0.0),
    ]
    x = np.arange(len(scen))
    s_single = [r[1] for r in scen]
    s_hidden = [r[2] for r in scen]
    ax_a.bar(x, s_single, 0.62, color=OKABE_ITO["blue"], label="Single-chemical max HQ >= 1 (or group HQ >= 1)")
    ax_a.bar(x, s_hidden, 0.62, bottom=s_single, color=OKABE_ITO["orange"], label="Hidden mixture exceedance (max HQ < 1 & HI >= 1)")
    for i, (lbl, sg, hd) in enumerate(scen):
        tot = sg + hd
        if hd >= 5.0:
            ax_a.text(i, sg + hd / 2, f"+{hd:.1f}%", ha="center", va="center", fontsize=6.1, color="#111111", fontweight="bold")
        ax_a.text(i, tot + 1.8, f"{tot:.1f}%", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color="#222222")
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([r[0] for r in scen], fontsize=6.3)
    ax_a.set_ylim(0, 114)
    ax_a.set_ylabel("Survey-weighted U.S. adults (%)")
    ax_a.set_title("Ablation A4: Cumulative Exceedance & Hidden Mixture Risk", loc="left", fontsize=8.5)
    ax_a.legend(loc="upper right", fontsize=6.1)
    ax_a.grid(axis="y", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.13, y=1.05)

    # Panel B: Mean weighted HI_reg shares (stacked bars)
    ax_b = fig.add_subplot(gs[0, 1])
    driver_keys = ["PFHxS", "BPA", "BP3", "PFOS", "Chlorpyrifos", "PFOA", "PFDA", "Other"]
    driver_cols = {
        "PFHxS": OKABE_ITO["blue"],
        "BPA": OKABE_ITO["vermilion"],
        "BP3": OKABE_ITO["orange"],
        "PFOS": OKABE_ITO["sky"],
        "Chlorpyrifos": OKABE_ITO["green"],
        "PFOA": "#336699",
        "PFDA": OKABE_ITO["purple"],
        "Other": "#BDBDBD",
    }
    share_blocks = [
        (
            f"Current\n2023–25\n(med HI={reg['current_2023_2025_all']['hi_dist']['p50']:.0f})",
            reg["current_2023_2025_all"]["mean_weighted_hi_share_top8"],
        ),
        (
            f"Legacy\nIRIS/ATSDR\n(med HI={reg['legacy_all']['hi_dist']['p50']:.2f})",
            reg["legacy_all"]["mean_weighted_hi_share_top8"],
        ),
        (
            f"Excl. PFAS\n& BPA\n(med HI={reg['current_excl_pfas_and_bpa']['hi_dist']['p50']:.2f})",
            reg["current_excl_pfas_and_bpa"]["mean_weighted_hi_share_top8"],
        ),
        (
            f"Legacy\nPFAS only\n(med HI={reg['legacy_pfas_only']['hi_dist']['p50']:.2f})",
            reg["legacy_pfas_only"]["mean_weighted_hi_share_top8"],
        ),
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
        ax_b.bar(xb, vals_arr, 0.58, bottom=bottoms, color=driver_cols[dk], label=dk, edgecolor="#FFFFFF", lw=0.4)
        for i, v in enumerate(vals_arr):
            if v >= 9.0:
                tcol = "#FFFFFF" if dk in {"PFHxS", "BPA", "PFOA"} else "#111111"
                ax_b.text(i, bottoms[i] + v / 2, f"{dk}\n{v:.1f}%", ha="center", va="center", fontsize=5.6, color=tcol, fontweight="bold")
        bottoms += vals_arr
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([b[0] for b in share_blocks], fontsize=6.6)
    ax_b.set_ylim(0, 104)
    ax_b.set_ylabel("Mean survey-weighted share of HI_reg (%)")
    ax_b.set_title("Chemical Drivers of HI_reg Across Benchmark Regimes", loc="left", fontsize=8.5)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.21), ncol=4, fontsize=6.1, frameon=True)
    ax_b.grid(axis="y", alpha=0.55)
    add_panel_label(ax_b, "B", x=-0.13, y=1.05)

    # Panel C: Structural Ablations A1-A3 + Armitage global min BER (quantile range plot, log10)
    ax_c = fig.add_subplot(gs[1, 0])
    ab = pool["ablations"]
    ber_specs = [
        ("Primary (Z>=3, f_up)", pool["bioactivity_primary_selective_fup"], OKABE_ITO["blue"]),
        ("Armitage free media", pool["bioactivity_armitage_free_media"], OKABE_ITO["sky"]),
        ("A1: ARNT comp. ON*", ab["A1_arnt_competition_ON"], OKABE_ITO["green"]),
        ("A3a: Raw burst + f_up", ab["A3_unfiltered_cytotox_burst_fup"], OKABE_ITO["purple"]),
        ("A2: No binding (f_up=1)", ab["A2_no_albumin_binding_fup_1"], OKABE_ITO["vermilion"]),
        ("A3b: Raw burst + f_up=1", ab["A3_unfiltered_cytotox_burst_no_fup"], OKABE_ITO["orange"]),
    ]
    yc = np.arange(len(ber_specs))[::-1]
    ax_c.axvline(100.0, color=OKABE_ITO["vermilion"], ls="--", lw=0.95, label="BER = 100")
    ax_c.axvline(1000.0, color="#666666", ls=":", lw=0.95, label="BER = 1,000")
    for y_i, (lbl, sd, col) in zip(yc, ber_specs, strict=True):
        gb = sd["global_min_ber"]
        ax_c.plot([gb["p05"], gb["p95"]], [y_i, y_i], color=col, lw=1.35, alpha=0.75)
        ax_c.plot([gb["p25"], gb["p75"]], [y_i, y_i], color=col, lw=5.0, solid_capstyle="butt")
        ax_c.scatter([gb["p50"]], [y_i], color="#FFFFFF", edgecolor=col, s=36, lw=1.4, zorder=4)
        ax_c.text(
            gb["p95"] * 1.25, y_i,
            f"med={gb['p50']:,.0f} | <100: {sd['pct_global_ber_lt_100']:.1f}%",
            va="center", ha="left", fontsize=5.8, color="#222222",
        )
    ax_c.set_xscale("log")
    ax_c.set_xlim(0.7, 9.0e5)
    ax_c.set_ylim(-1.05, 5.55)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([b[0] for b in ber_specs], fontsize=6.9)
    ax_c.set_xlabel("Global minimum Bioactivity-to-Exposure Ratio (BER; P05–P25–P50–P75–P95)")
    ax_c.set_title("Structural Ablations A1–A3 (155× Collapse Without f_up)", loc="left", fontsize=8.5)
    ax_c.text(
        0.02, 0.03, "*A1 ARNT: med Δ(HIF-1α:ARNT) = −6.6×10⁻⁶; P95 |Δ| = 0.025% (null)",
        transform=ax_c.transAxes, fontsize=5.6, color="#333333",
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#F8FAFC", "edgecolor": "#CCCCCC"},
    )
    ax_c.legend(loc="lower right", fontsize=6.0)
    ax_c.grid(axis="x", alpha=0.5, which="major")
    add_panel_label(ax_c, "C", x=-0.16, y=1.05)

    # Panel D: Per-receptor-axis min BER (Primary vs Armitage free media)
    ax_d = fig.add_subplot(gs[1, 1])
    prim_ax = pool["bioactivity_primary_selective_fup"]["per_receptor_axis"]
    arm_ax = pool["bioactivity_armitage_free_media"]["per_receptor_axis"]
    r_order = sorted(prim_ax.keys(), key=lambda a: prim_ax[a]["min_ber"]["p50"], reverse=True)
    yd = np.arange(len(r_order))
    ax_d.axvline(100.0, color=OKABE_ITO["vermilion"], ls="--", lw=0.9)
    ax_d.axvline(1000.0, color="#666666", ls=":", lw=0.9)
    for i, a in enumerate(r_order):
        gp = prim_ax[a]["min_ber"]
        ga = arm_ax[a]["min_ber"]
        ax_d.plot([gp["p05"], gp["p95"]], [i + 0.16, i + 0.16], color=OKABE_ITO["blue"], lw=1.2)
        ax_d.plot([gp["p25"], gp["p75"]], [i + 0.16, i + 0.16], color=OKABE_ITO["blue"], lw=3.8)
        ax_d.scatter([gp["p50"]], [i + 0.16], color="#FFFFFF", edgecolor=OKABE_ITO["blue"], s=24, lw=1.1, zorder=4, label="Primary (nominal AC50)" if i == 0 else None)

        ax_d.plot([ga["p05"], ga["p95"]], [i - 0.16, i - 0.16], color=OKABE_ITO["sky"], lw=1.2)
        ax_d.plot([ga["p25"], ga["p75"]], [i - 0.16, i - 0.16], color=OKABE_ITO["sky"], lw=3.8)
        ax_d.scatter([ga["p50"]], [i - 0.16], color="#FFFFFF", edgecolor=OKABE_ITO["sky"], s=24, lw=1.1, zorder=4, label="Armitage free media" if i == 0 else None)

    ax_d.set_xscale("log")
    ax_d.set_xlim(15, 2.0e7)
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([f"{a.replace('_', '/')} (k={prim_ax[a]['n_active_chemicals']})" for a in r_order], fontsize=6.9)
    ax_d.set_xlabel("Axis minimum BER (AC50 / C_plasma,free; P05–P95)")
    ax_d.set_title("Per-Receptor Internal BER Distributions (Pooled 2015–2018)", loc="left", fontsize=8.4)
    ax_d.legend(loc="lower right", fontsize=6.1)
    ax_d.grid(axis="x", alpha=0.5, which="major")
    add_panel_label(ax_d, "D", x=-0.16, y=1.05)

    out_stem = repo / "figures" / "Fig5"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("Fig5", png_p, pdf_p)


def _make_figs1(repo: Path, d1: dict, v1: dict) -> dict[str, Any]:
    """FigS1: 27x27 Spearman correlation matrix [I] and single-chemical beta concordance [I] vs [J]."""
    fig = plt.figure(figsize=(11.8, 5.8), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.28, left=0.07, right=0.97, top=0.90, bottom=0.14)

    # Panel A: 27x27 Spearman correlation matrix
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

    # Panel B: 5-outcome small multiples of single-chemical svyglm log2 beta concordance [I] vs [J]
    gs_b = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=gs[0, 1], hspace=0.48, wspace=0.34)
    outs = ["log_hscrp", "log_homair", "log_alt", "log_ggt", "non_hdl"]
    for idx, oid in enumerate(outs):
        ax = fig.add_subplot(gs_b[idx // 2, idx % 2])
        b_i = {x["chemical"]: x["beta_log2"] for x in d1["primary_outcomes"][oid]["single_chemical_svyglm"]}
        b_j = {x["chemical"]: x["beta_log2"] for x in v1["primary_outcomes"][oid]["single_chemical_svyglm"]}
        chems = sorted(b_i.keys())
        xs = np.array([b_i[c] for c in chems])
        ys = np.array([b_j[c] for c in chems])
        cols = [FAMILY_COLORS.get(fmap.get(c, ""), "#555555") for c in chems]
        lim = max(np.max(np.abs(xs)), np.max(np.abs(ys))) * 1.22
        ax.axhline(0, color="#BBBBBB", lw=0.6)
        ax.axvline(0, color="#BBBBBB", lw=0.6)
        ax.plot([-lim, lim], [-lim, lim], color="#777777", ls="--", lw=0.7)
        ax.scatter(xs, ys, c=cols, s=20, alpha=0.88, edgecolor="#FFFFFF", lw=0.35)
        cc = v1["primary_outcomes"][oid]["single_chemical_concordance_I_vs_J"]
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_title(
            f"{SHORT_OUTCOME[oid]}\nr={cc['pearson_r']:.2f}, ρ={cc['spearman_rho']:.2f}, sign={cc['sign_agreement_frac']*100:.0f}%",
            fontsize=6.6, pad=3,
        )
        ax.tick_params(labelsize=5.8)
        if idx // 2 == 2 or idx == 3:
            ax.set_xlabel("β [I] per log2", fontsize=6.3)
        if idx % 2 == 0:
            ax.set_ylabel("β [J] per log2", fontsize=6.3)
        if idx == 0:
            add_panel_label(ax, "B", x=-0.30, y=1.18)

    # Legend in empty 6th slot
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
    """FigS2: EXP-1 sensitivity analyses and qgcomp pos_psi vs neg_psi cancellation."""
    fig = plt.figure(figsize=(11.8, 6.4), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.38, 1.0], wspace=0.28, left=0.11, right=0.97, top=0.89, bottom=0.12)

    # Panel A: Sensitivity dot-whisker for the 4 log-scale outcomes across Discovery [I] & Validation [J]
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 0], hspace=0.35, wspace=0.18)
    outs = ["log_hscrp", "log_homair", "log_alt", "log_ggt"]
    spec_keys = [
        ("primary", "Primary (O'Brien)"),
        ("barr_2005_log_ucr", "Barr 2005 log(UCr)"),
        ("censored_mi_m20", "Censored MI (m=20)"),
        ("no_bmi", "Without BMI"),
        ("no_egfr", "Without eGFR"),
        ("egfr_ge_60", "eGFR >= 60"),
        ("female_only", "Female only"),
        ("male_only", "Male only"),
        ("ext_glyphosate", "1A-ext (+Glyphosate)"),
    ]

    def _get_spec(src: dict, oid: str, sk: str, is_val: bool) -> tuple[float, float, float] | None:
        if sk == "primary":
            q = src["primary_outcomes"][oid]["qgcomp_refit" if is_val else "qgcomp"]
            return q["psi"], q["ci95_taylor"][0], q["ci95_taylor"][1]
        if sk == "ext_glyphosate":
            q = src["extension_7panel_1A_ext"]["qgcomp_by_outcome"].get(oid)
            if not q:
                return None
            return q["psi"], q["ci95_taylor"][0], q["ci95_taylor"][1]
        sv = src["primary_outcomes"][oid]["sensitivities"].get(sk)
        if not sv:
            return None
        if "psi" in sv:
            ci = sv["ci95_taylor"]
            return sv["psi"], ci[0], ci[1]
        if "beta" in sv:
            return sv["beta"], sv["ci_low"], sv["ci_high"]
        return None

    for idx, oid in enumerate(outs):
        ax = fig.add_subplot(gs_a[idx // 2, idx % 2])
        ax.axvline(0.0, color="#666666", ls="--", lw=0.75)
        y = np.arange(len(spec_keys))[::-1]
        for i, (sk, _slbl) in enumerate(spec_keys):
            ri = _get_spec(d1, oid, sk, False)
            rj = _get_spec(v1, oid, sk, True)
            if ri:
                ax.errorbar(
                    [ri[0]], [y[i] + 0.14], xerr=[[ri[0] - ri[1]], [ri[2] - ri[0]]],
                    fmt="o", ms=3.4, lw=0.9, color=OKABE_ITO["blue"],
                    label="Discovery [I]" if (idx == 0 and i == 0) else None,
                )
            if rj:
                ax.errorbar(
                    [rj[0]], [y[i] - 0.14], xerr=[[rj[0] - rj[1]], [rj[2] - rj[0]]],
                    fmt="s", ms=3.2, lw=0.9, color=OKABE_ITO["orange"],
                    label="Validation [J]" if (idx == 0 and i == 0) else None,
                )
        ax.set_yticks(y)
        if idx % 2 == 0:
            ax.set_yticklabels([sl for _, sl in spec_keys], fontsize=6.2)
        else:
            ax.set_yticklabels([])
        ax.set_title(SHORT_OUTCOME[oid], fontsize=7.8, loc="left")
        ax.set_xlim(-0.85, 0.85)
        ax.grid(axis="x", alpha=0.45)
        if idx // 2 == 1:
            ax.set_xlabel("qgcomp ψ (95% CI)", fontsize=6.8)
        if idx == 0:
            ax.legend(loc="lower left", fontsize=5.8)
            add_panel_label(ax, "A", x=-0.38, y=1.09)

    # Panel B: Positive vs negative partial mixture effect decomposition (pos_psi vs neg_psi)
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
    ax_b.scatter(net_vals, yb, color="#111111", marker="D", s=34, zorder=4, label="Net omnibus ψ")
    for y_i, pv, nv, tv in zip(yb, pos_vals, neg_vals, net_vals, strict=True):
        ax_b.text(pv + 0.02, y_i, f"+{pv:.2f}", va="center", ha="left", fontsize=5.8, color=OKABE_ITO["vermilion"])
        ax_b.text(nv - 0.02, y_i, f"{nv:.2f}", va="center", ha="right", fontsize=5.8, color=OKABE_ITO["blue"])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(labels_b, fontsize=6.9)
    ax_b.set_xlim(-1.05, 1.05)
    ax_b.set_xlabel("Partial and net quantile g-computation effects (log units)")
    ax_b.set_title("Cancellation of Opposing Chemical Effects in 27-Analyte Omnibus", loc="left", fontsize=8.3)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.115), ncol=3, fontsize=6.2)
    ax_b.grid(axis="x", alpha=0.55)
    add_panel_label(ax_b, "B", x=-0.24, y=1.03)

    out_stem = repo / "figures" / "FigS2"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("FigS2", png_p, pdf_p)


def _make_figs3(repo: Path, d3: dict) -> dict[str, Any]:
    """FigS3: Sobol GSA, LHS-PRCC, Radau ODE mass-balance, and Validation [J] binary AUC."""
    fig = plt.figure(figsize=(11.8, 6.9), facecolor="#FFFFFF")
    gs = gridspec.GridSpec(
        2,
        2,
        hspace=0.40,
        wspace=0.31,
        left=0.10,
        right=0.97,
        top=0.92,
        bottom=0.09,
    )
    gsa = d3["global_sensitivity_analysis"]
    nice_p = {
        "ac50_mult": "ToxCast AC50 mult.",
        "armitage_f_free_mult": "Armitage f_free mult.",
        "ce_24h_g_day": "24-h UCr excretion",
        "fue_bpa": "f_ue (BPA)",
        "fue_dehp": "f_ue (DEHP)",
        "f_up_bpa": "f_up (BPA)",
        "f_up_pfoa": "f_up (PFOA)",
        "clint_bpa": "CL_int (BPA)",
        "t_half_pfoa_yr": "t1/2 (PFOA, yr)",
        "vd_pfoa_mL_kg": "V_d (PFOA)",
        "endo_ratio": "Endogenous ratio",
    }

    # Panel A: Sobol S1 & ST for log10(HI_internal,CA)
    ax_a = fig.add_subplot(gs[0, 0])
    sob_ca = gsa["sobol"]["log10_HI_internal_CA"]
    params_ca = sorted(sob_ca.keys(), key=lambda p: sob_ca[p]["ST"])
    y = np.arange(len(params_ca))
    h = 0.36
    ax_a.barh(
        y + h / 2, [sob_ca[p]["ST"] for p in params_ca], h,
        xerr=[sob_ca[p]["ST_conf"] for p in params_ca],
        color=OKABE_ITO["blue"], capsize=2, label="Total-order ST (±95% CI)",
    )
    ax_a.barh(
        y - h / 2, [max(0.0, sob_ca[p]["S1"]) for p in params_ca], h,
        xerr=[sob_ca[p]["S1_conf"] for p in params_ca],
        color=OKABE_ITO["sky"], capsize=2, label="First-order S1 (±95% CI)",
    )
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([nice_p.get(p, p) for p in params_ca], fontsize=6.7)
    ax_a.set_xlim(0, 0.78)
    ax_a.set_xlabel("Sobol sensitivity index (N = 2,048 base)")
    ax_a.set_title("Sobol Variance Decomposition: log10(HI_internal,CA)", loc="left", fontsize=8.4)
    ax_a.legend(loc="lower right", fontsize=6.2)
    ax_a.grid(axis="x", alpha=0.55)
    add_panel_label(ax_a, "A", x=-0.24, y=1.05)

    # Panel B: Sobol ST for log10(HI_reg) vs LHS-PRCC tornado
    ax_b = fig.add_subplot(gs[0, 1])
    prc_ca = gsa["lhs_prcc"]["log10_HI_internal_CA"]
    prc_reg = gsa["lhs_prcc"]["log10_HI_reg"]
    p_ord = sorted(prc_ca.keys(), key=lambda p: max(abs(prc_ca[p]["prcc"]), abs(prc_reg[p]["prcc"])))
    yb = np.arange(len(p_ord))
    ax_b.axvline(0.0, color="#333333", lw=0.8)
    ax_b.barh(yb + h / 2, [prc_ca[p]["prcc"] for p in p_ord], h, color=OKABE_ITO["green"], label="log10(HI_internal,CA)")
    ax_b.barh(yb - h / 2, [prc_reg[p]["prcc"] for p in p_ord], h, color=OKABE_ITO["vermilion"], label="log10(HI_reg)")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([nice_p.get(p, p) for p in p_ord], fontsize=6.7)
    ax_b.set_xlim(-1.08, 1.08)
    ax_b.set_xlabel("Partial Rank Correlation Coefficient (LHS N = 2,000)")
    ax_b.set_title("Monotonic Parameter Influence (LHS-PRCC)", loc="left", fontsize=8.4)
    ax_b.legend(loc="lower left", fontsize=6.2)
    ax_b.grid(axis="x", alpha=0.55)
    add_panel_label(ax_b, "B", x=-0.22, y=1.05)

    # Panel C: 6-compartment Radau ODE relative mass-balance errors (8 archetypes)
    ax_c = fig.add_subplot(gs[1, 0])
    ode = d3["ode_pbtk_radau_verification"]
    archs = sorted(ode.keys(), key=lambda k: ode[k]["ode_simulation"]["max_rel_mass_balance_error"])
    errs = [ode[k]["ode_simulation"]["max_rel_mass_balance_error"] for k in archs]
    yc = np.arange(len(archs))
    ax_c.barh(yc, errs, color=OKABE_ITO["purple"], height=0.58)
    ax_c.axvline(1e-10, color=OKABE_ITO["vermilion"], ls="--", lw=1.05, label="Acceptance threshold (1×10⁻¹⁰)")
    for i, e in enumerate(errs):
        ax_c.text(e * 1.4, i, f"{e:.2e}", va="center", ha="left", fontsize=6.1, color="#222222")
    ax_c.set_xscale("log")
    ax_c.set_xlim(5e-16, 1e-9)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(archs, fontsize=7.2)
    ax_c.set_xlabel("Max relative mass-balance error (|Δmass| / intake)")
    ax_c.set_title("6-Compartment Radau ODE Mass-Balance Check (8/8 PASS)", loc="left", fontsize=8.4)
    ax_c.legend(loc="lower right", fontsize=6.2)
    ax_c.grid(axis="x", alpha=0.55, which="major")
    add_panel_label(ax_c, "C", x=-0.20, y=1.05)

    # Panel D: Validation [J] unadjusted weighted ROC-AUC for binary clinical thresholds
    ax_d = fig.add_subplot(gs[1, 1])
    bauc = d3["clinical_explanatory_comparison_validation_J"]["binary_roc_auc"]
    m_order = [
        ("log10_hi_reg_cur", "log10(HI_reg current)"),
        ("log10_hi_reg_leg", "log10(HI_reg legacy)"),
        ("log10_hi_int_ca", "log10(HI_internal,CA)"),
        ("log10_hi_int_armitage", "log10(HI_int Armitage)"),
        ("log10_hi_int_raw_burst", "log10(HI_int raw burst)"),
        ("e_ia_global", "Global E_IA"),
    ]
    yd = np.arange(len(m_order))[::-1]
    ax_d.axvline(0.5, color="#555555", ls="--", lw=0.9, label="Chance (AUC = 0.50)")
    w = 0.36
    v_homa = [bauc["homair_ge_2_5"][k]["weighted_auc_unadjusted"] for k, _ in m_order]
    v_crp = [bauc["hscrp_gt_3_mg_L"][k]["weighted_auc_unadjusted"] for k, _ in m_order]
    ax_d.barh(yd + w / 2, v_homa, w, color=OKABE_ITO["blue"], label="HOMA-IR >= 2.5 (n=709–748)")
    ax_d.barh(yd - w / 2, v_crp, w, color=OKABE_ITO["orange"], label="hs-CRP > 3 mg/L (n=1,520–1,592)")
    for i, (vh, vc) in enumerate(zip(v_homa, v_crp, strict=True)):
        ax_d.text(vh + 0.006, yd[i] + w / 2, f"{vh:.3f}", va="center", ha="left", fontsize=5.7, color=OKABE_ITO["blue"])
        ax_d.text(vc + 0.006, yd[i] - w / 2, f"{vc:.3f}", va="center", ha="left", fontsize=5.7, color=OKABE_ITO["orange"])
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([lbl for _, lbl in m_order], fontsize=6.7)
    ax_d.set_xlim(0.35, 0.72)
    ax_d.set_xlabel("Survey-weighted unadjusted ROC-AUC in Validation [J]")
    ax_d.set_title("Honest Null Check: Exposure Scores Are Not Clinical Classifiers", loc="left", fontsize=8.2)
    ax_d.legend(loc="lower right", fontsize=6.0)
    ax_d.grid(axis="x", alpha=0.55)
    add_panel_label(ax_d, "D", x=-0.22, y=1.05)

    out_stem = repo / "figures" / "FigS3"
    png_p, pdf_p = save_pub_figure(fig, out_stem)
    plt.close(fig)
    return _record_fig("FigS3", png_p, pdf_p)


def build_all_figures(repo: Path, *, only: set[str] | None = None) -> list[dict[str, Any]]:
    """Build publication figures (Fig1-5, FigS1-3) at 600 DPI (PNG + PDF)."""
    apply_pub_style()
    d1 = read_json_strict(repo / "results" / "exp1_discovery_2015_2016_frozen.json")
    v1 = read_json_strict(repo / "results" / "exp1_validation_2017_2018_oneshot.json")
    p1 = read_json_strict(repo / "results" / "exp1_pooled_and_ancillary.json")
    d2 = read_json_strict(repo / "results" / "exp2_toxcast_ctd_convergence.json")
    d3 = read_json_strict(repo / "results" / "exp3_pbpk_ber_ablations.json")

    builders = [
        ("Fig1", lambda: _make_fig1(repo, d1, v1, d2, d3)),
        ("Fig2", lambda: _make_fig2(repo, d1, v1, p1)),
        ("Fig3", lambda: _make_fig3(repo, d2)),
        ("Fig4", lambda: _make_fig4(repo, d2)),
        ("Fig5", lambda: _make_fig5(repo, d3)),
        ("FigS1", lambda: _make_figs1(repo, d1, v1)),
        ("FigS2", lambda: _make_figs2(repo, d1, v1)),
        ("FigS3", lambda: _make_figs3(repo, d3)),
    ]
    if only is not None:
        unknown = only - {name for name, _ in builders}
        if unknown:
            raise ValueError(f"Unknown figure name(s): {sorted(unknown)}")
    return [fn() for name, fn in builders if only is None or name in only]
