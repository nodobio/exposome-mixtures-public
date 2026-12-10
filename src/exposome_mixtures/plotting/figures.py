"""[R] Publication figures rendered directly from sealed v0.2.0 inputs."""

from __future__ import annotations

import csv
import math
from datetime import datetime
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, LogFormatterMathtext, MaxNLocator, NullLocator
from matplotlib.transforms import ScaledTranslation

from exposome_mixtures.io_provenance import read_json_strict, sha256_file
from exposome_mixtures.plotting.style import (
    BLUE,
    DOUBLE_COLUMN_IN,
    FAMILY_COLORS,
    GREEN,
    GUIDE,
    INK,
    OCHRE,
    RED,
    SECONDARY,
    SLATE,
    WHITE,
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
}
OUTCOMES = tuple(SHORT_OUTCOME)
LOG_OUTCOMES = OUTCOMES[:-1]
FAMILY_LABEL = {
    "PFAS": "PFAS",
    "phenols_uv": "Phenols / UV",
    "parabens": "Parabens",
    "phthalates": "Phthalates",
    "pesticides": "Pesticides",
}

DISCOVERY = ("o", BLUE)
VALIDATION = ("s", OCHRE)
POOLED = ("D", INK)
ANCILLARY = ("^", RED)


def _page(height):
    fig = plt.figure(figsize=(DOUBLE_COLUMN_IN, height), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.10, h_pad=0.12, wspace=0.08, hspace=0.12)
    return fig


def _heading(ax, letter, title, *, pad=7):
    add_panel_label(ax, letter, pad=pad)
    ax.annotate(
        title, (0, 1), xycoords="axes fraction", xytext=(15, pad), textcoords="offset points",
        annotation_clip=False, fontsize=8.5, va="baseline",
    )


def _note(ax, text, *, pad=7):
    ax.annotate(
        text, (0, 1), xycoords="axes fraction", xytext=(0, pad), textcoords="offset points",
        annotation_clip=False, fontsize=7, color=SECONDARY, va="baseline",
    )


def _legend_below(ax, *, ncols=1, offset=29, **kwargs):
    return ax.legend(
        loc="upper left", bbox_to_anchor=(0, 0), bbox_transform=ax.transAxes +
        ScaledTranslation(0, -offset / 72, ax.figure.dpi_scale_trans),
        ncols=ncols, **kwargs,
    )


def _reference(ax, x, *, linestyle=":", **kwargs):
    ax.axvline(x, color="#666666", linestyle=linestyle, linewidth=0.7, **kwargs)


def _log_axis(ax, ticks):
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(LogFormatterMathtext())
    ax.xaxis.set_minor_locator(NullLocator())


def _forest_point(ax, y, estimate, style, *, label=None):
    psi, lo, hi = estimate
    marker, color = style
    ax.errorbar(
        psi, y, xerr=[[psi - lo], [hi - psi]], fmt=marker, color=color,
        markersize=4.8, elinewidth=1.1, capsize=0, label=label, zorder=3,
    )


def _estimate(q):
    return q["psi"], *q["ci95_taylor"]


def _forest_rows(ax, rows):
    _reference(ax, 0)
    low, high = 0.0, 0.0
    y = np.arange(len(rows))[::-1]
    for row_y, (_, q, style) in zip(y, rows, strict=True):
        psi, lo, hi = _estimate(q)
        _forest_point(ax, row_y, (psi, lo, hi), style)
        low, high = min(low, lo), max(high, hi)
    margin = 0.07 * (high - low)
    ax.set(xlim=(low - margin, high + margin), ylim=(-0.5, len(rows) - 0.5))
    ax.set_yticks(y, [label for label, _, _ in rows])
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.grid(axis="x")
    return y


def _diverging_map():
    colors = plt.get_cmap("RdBu_r")(np.linspace(0.04, 0.96, 256))
    colors[:, :3] = 0.82 * colors[:, :3] + 0.18 * 0.82
    return ListedColormap(colors)


def _heatmap(ax, matrix, cmap, color_label, *, vmin, vmax, ticks=None, bar_height=1.0):
    nrows, ncols = matrix.shape
    mesh = ax.pcolormesh(
        np.arange(ncols + 1) - 0.5, np.arange(nrows + 1) - 0.5,
        np.ma.masked_invalid(matrix), cmap=cmap, vmin=vmin, vmax=vmax, shading="flat",
    )
    ax.set(xlim=(-0.5, ncols - 0.5), ylim=(nrows - 0.5, -0.5))
    cax = ax.inset_axes([1.035, (1 - bar_height) / 2, 0.024, bar_height])
    cb = ax.figure.colorbar(mesh, cax=cax, ticks=ticks)
    cb.set_label(color_label)
    cb.outline.set_linewidth(0.45)
    cb.solids.set_rasterized(False)
    cb.ax.tick_params(length=2.5)
    return mesh


def _cell_ink(mesh, value):
    rgb = np.array(mesh.to_rgba(value)[:3])
    linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    return WHITE if linear @ [0.2126, 0.7152, 0.0722] < 0.20 else INK


def _scientific(value):
    mantissa, exponent = f"{value:.2e}".split("e")
    return "$" + rf"{mantissa}\times 10^{{{int(exponent)}}}$"


def _module(ax, x, y, w, h, title, body, color):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=WHITE, edgecolor="#333333", linewidth=0.75))
    ax.plot([x, x], [y + h * 0.70, y + h], color=color, linewidth=1.8, solid_capstyle="butt")
    ax.text(x + 0.021, y + h * 0.73, title, va="center", fontsize=8.5)
    ax.text(x + 0.021, y + h * 0.34, body, va="center", fontsize=7, linespacing=1.45)


def _arrow(ax, x0, y0, x1, y1):
    ax.annotate(
        "", (x1, y1), (x0, y0),
        arrowprops={"arrowstyle": "->", "color": "#333333", "lw": 0.8, "shrinkA": 0, "shrinkB": 0},
    )


def _record_fig(name: str, png_path: Path, pdf_path: Path) -> dict[str, Any]:
    return {
        "name": name,
        "png_bytes": png_path.stat().st_size,
        "pdf_bytes": pdf_path.stat().st_size,
        "png_sha256": sha256_file(png_path),
        "pdf_sha256": sha256_file(pdf_path),
    }


def _finish(fig, repo, name):
    try:
        paths = save_pub_figure(fig, repo / "figures" / name)
        return _record_fig(name, *paths)
    finally:
        plt.close(fig)


def _make_fig1(repo: Path, d1: dict, v1: dict, d2: dict, d3: dict) -> dict[str, Any]:
    """[R] Study architecture, locked UTC chain and Subsample B attrition."""
    fig = _page(6.9)
    gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.05, 1.15])
    ax_a, ax_b, ax_c = [fig.add_subplot(slot) for slot in gs]
    prereg = read_json_strict(repo / "preregistration" / "preregistration_protocol_v1.json")
    lock = repo / "preregistration" / "PREREGISTRATION_LOCK.sha256"
    n_locked = sum(bool(line.strip()) for line in lock.read_text(encoding="utf-8").splitlines())
    max_error = max(
        v["ode_simulation"]["max_rel_mass_balance_error"] for v in d3["ode_pbtk_radau_verification"].values()
    )

    ax_a.set(xlim=(0, 1), ylim=(0, 1))
    ax_a.set_axis_off()
    _heading(ax_a, "A", "Study architecture")
    _module(
        ax_a, 0.005, 0.53, 0.433, 0.45, "EXP-1  Population mixtures",
        "[I] Discovery · [J] Validation\nNHANES survey-weighted qgcomp", BLUE,
    )
    _module(
        ax_a, 0.005, 0.02, 0.433, 0.45, "EXP-2  Bioassay convergence",
        "ToxCast v4.3 · CTD Curveball\nGSE144775 liver spheroids", GREEN,
    )
    _module(
        ax_a, 0.553, 0.25, 0.442, 0.50, "EXP-3  Internal exposure",
        "HT-TK at steady state\nSix-compartment Radau ODE\n"
        f"Max. mass-balance error: {_scientific(max_error)}", RED,
    )
    ax_a.plot(
        [0.438, 0.494, 0.494, 0.438], [0.755, 0.755, 0.245, 0.245],
        color="#333333", lw=0.8,
    )
    _arrow(ax_a, 0.494, 0.50, 0.553, 0.50)

    events = [
        ("t₁  EXP-2 frozen", d2["exp2_completed_utc"]),
        ("t₂  Discovery frozen", d1["discovery_frozen_utc"]),
        ("t₃  SHA-256 lock", prereg["preregistration_locked_utc"]),
        ("t₄  [J] ingest starts", v1["validation_ingest_start_utc"]),
        ("t₅  [J] manifest sealed", v1["validation_raw_manifest_utc"]),
        ("t₆  [J] one-shot evaluation", v1["validation_oneshot_eval_utc"]),
        ("t₇  EXP-3 evaluation", d3["exp3_eval_utc"]),
    ]
    timestamps = [datetime.fromisoformat(stamp) for _, stamp in events]
    start = timestamps[0]
    elapsed = [(stamp - start).total_seconds() / 60 for stamp in timestamps]
    y = np.arange(len(events))[::-1]
    ax_b.plot(elapsed, y, color=SLATE, linewidth=0.8, zorder=2)
    ax_b.scatter(elapsed, y, s=17, color=BLUE, zorder=3)
    ax_b.scatter(elapsed[2], y[2], s=23, color=RED, marker="s", zorder=4)
    for time, row in zip(timestamps, y, strict=True):
        ax_b.annotate(
            time.strftime("%H:%M:%S"), (1, row), xycoords=ax_b.get_yaxis_transform(),
            xytext=(8, 0), textcoords="offset points", va="center", fontsize=7, color=SECONDARY,
        )
    ax_b.set_yticks(y, [name for name, _ in events])
    ax_b.set(xlim=(-0.9, max(elapsed) + 1.3), ylim=(-0.5, 6.5), xlabel=f"Minutes since {start:%d %b %Y, %H:%M:%S} UTC")
    ax_b.grid(axis="x")
    _heading(ax_b, "B", "UTC audit trail", pad=21)
    registry = str(prereg["external_prospective_registry"]).lower()
    _note(ax_b, f"t₁ < t₂ < t₃ < t₄ ≤ t₅ < t₆ < t₇   ·   {n_locked} locked entries   ·   External registry: {registry}")

    stages = [
        ("total_demo_rows", "All participants"),
        ("subsample_b_5panel_wt_pos_12plus", "Subsample B, age ≥12"),
        ("adults_age_ge_20", "Adults, age ≥20"),
        ("adults_nonpreg_with_ucr", "Nonpregnant, with UCr"),
        ("adults_complete_core_panel", "Complete 27-analyte panel"),
        ("fasting_subcohort_wt_pos_8_24h", "Fasting 8–24 h"),
    ]
    y = np.arange(len(stages))[::-1]
    ymax = 0
    for offset, result, color, label, hatch in [
        (0.19, d1, BLUE, "[I] 2015–2016", None),
        (-0.19, v1, OCHRE, "[J] 2017–2018", "///"),
    ]:
        counts = [result["attrition"][key] for key, _ in stages]
        bars = ax_c.barh(
            y + offset, counts, height=0.34, color=color, label=label,
            hatch=hatch, edgecolor=WHITE if hatch else "none", linewidth=0.4,
        )
        ax_c.bar_label(bars, fmt=lambda n: f"{n:,.0f}", padding=3, fontsize=7, color=SECONDARY)
        ymax = max(ymax, max(counts))
    ax_c.set_yticks(y, [label for _, label in stages])
    ax_c.set(xlim=(0, ymax * 1.14), xlabel="Unweighted participants")
    ax_c.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax_c.grid(axis="x")
    _heading(ax_c, "C", "NHANES Subsample B attrition")
    ax_c.legend(loc="lower right", bbox_to_anchor=(1, 1.025), ncols=2)
    return _finish(fig, repo, "Fig1")


def _make_fig2(repo: Path, d1: dict, v1: dict, p1: dict) -> dict[str, Any]:
    """[R] Primary and ancillary survey-weighted mixture associations."""
    fig = _page(7.55)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.43, 0.81, 1.04], width_ratios=[1.0, 0.92])
    pool = p1["pooled_2015_2018_1A"]
    thyroid = p1["cohort_1C_2011_2012_thyroid"]
    pfas = p1["cohort_1D_2021_2023_pfas"]
    discovery = d1["primary_outcomes"]
    validation = v1["primary_outcomes"]
    pooled = pool["primary_outcomes"]

    ax_a = fig.add_subplot(gs[0, 0])
    _reference(ax_a, 0)
    y = np.arange(len(LOG_OUTCOMES))[::-1]
    extent = 0.0
    series = [
        ("[I] Discovery", discovery, "qgcomp", d1["attrition"]["adults_complete_core_panel"], DISCOVERY, 0.23),
        ("[J] Validation", validation, "qgcomp_refit", v1["attrition"]["adults_complete_core_panel"], VALIDATION, 0),
        ("Pooled 1A", pooled, "qgcomp", pool["n_complete_adults"], POOLED, -0.23),
    ]
    for label, src, key, n, style, offset in series:
        for i, outcome in enumerate(LOG_OUTCOMES):
            estimate = _estimate(src[outcome][key])
            extent = max(extent, *(abs(x) for x in estimate[1:]))
            _forest_point(ax_a, y[i] + offset, estimate, style, label=f"{label} ({n:,})" if i == 0 else None)
    same = sum(validation[key]["same_sign_psi"] for key in OUTCOMES)
    sig = sum(validation[key]["qgcomp_refit"]["q_bh_primary5"] < 0.05 for key in OUTCOMES)
    ax_a.set_yticks(y, [SHORT_OUTCOME[key] for key in LOG_OUTCOMES])
    limit = max(0.49, extent * 1.07)
    ax_a.set(xlim=(-limit, limit), ylim=(-0.58, 3.58), xlabel="ψ per quartile (95% CI)")
    ax_a.xaxis.set_major_locator(MaxNLocator(5, symmetric=True))
    ax_a.grid(axis="x")
    _heading(ax_a, "A", "27-analyte qgcomp", pad=21)
    _note(ax_a, f"[J] Same sign: {same}/5 · q < 0.05: {sig}/5")
    _legend_below(ax_a, offset=31)

    gs_b = gs[0, 1].subgridspec(2, 1, hspace=0.17)
    ax_b1, ax_b2 = [fig.add_subplot(slot) for slot in gs_b]
    non_hdl = pfas["outcomes"]["non_hdl"]["qgcomp"]
    _forest_rows(ax_b1, [
        ("[I]", discovery["non_hdl"]["qgcomp"], DISCOVERY),
        ("[J]", validation["non_hdl"]["qgcomp_refit"], VALIDATION),
        ("Pooled 1A", pooled["non_hdl"]["qgcomp"], POOLED),
        ("1D PFAS", non_hdl, ANCILLARY),
    ])
    ax_b1.set_xlabel("ψ (mg/dL per quartile)")
    _heading(ax_b1, "B", "Non-HDL and height", pad=21)
    _note(ax_b1, f"1D PFAS: {non_hdl['psi']:+.4f} mg/dL, p = {_scientific(non_hdl['p_taylor'])}")
    _forest_rows(ax_b2, [
        ("[I]", d1["secondary_and_negative_control"]["height_cm"], DISCOVERY),
        ("[J]", v1["secondary_and_negative_control"]["height_cm"], VALIDATION),
        ("Pooled 1A", pool["negative_control_height_cm"], POOLED),
    ])
    ax_b2.set_title("Standing height (negative control)", loc="left")
    ax_b2.set_xlabel("ψ (cm per quartile)")

    ax_c = fig.add_subplot(gs[1, :])
    families = ("PFAS", "Phenols", "Phthalates", "Pesticides")
    by_class = pool["by_class_qgcomp"]
    tmat = np.array([[by_class[f][o]["psi"] / by_class[f][o]["se_taylor"] for o in OUTCOMES] for f in families])
    t_max = max(3.5, math.ceil(np.abs(tmat).max()))
    mesh = _heatmap(ax_c, tmat, _diverging_map(), "Taylor t", vmin=-t_max, vmax=t_max, ticks=[-t_max, 0, t_max])
    for i, family in enumerate(families):
        for j, outcome in enumerate(OUTCOMES):
            q = by_class[family][outcome]
            digits = 2 if outcome == "non_hdl" else 3
            ax_c.text(
                j, i, f"{q['psi']:+.{digits}f}\n(p = {q['p_taylor']:.3f})",
                ha="center", va="center", fontsize=7, color=_cell_ink(mesh, tmat[i, j]),
            )
    ax_c.set_xticks(range(len(OUTCOMES)), [SHORT_OUTCOME[key] for key in LOG_OUTCOMES] + ["Non-HDL\n(mg/dL)"])
    ax_c.set_yticks(range(len(families)), [
        f"{family} (k={len(d1['by_class_qgcomp'][family]['log_alt']['chemicals'])})" for family in families
    ])
    _heading(ax_c, "C", "Pooled 1A by class", pad=20)
    _note(ax_c, f"n = {pool['n_complete_adults']:,} · Cells show ψ and Taylor p")

    ax_d = fig.add_subplot(gs[2, :])
    endpoints = [
        ("1C  FT3:FT4 (pg/mL)/(ng/dL)", "ft3_ft4_ratio"),
        ("1C  FT4 (ng/dL)", "ft4"),
        ("1C  FT3 (pg/mL)", "ft3"),
        ("1C  log(TSH)", "log_tsh"),
        ("1C  Total T4 (µg/dL)", "tt4"),
    ]
    rows = [(label, thyroid["outcomes"][key]["qgcomp"], ("s", GREEN)) for label, key in endpoints]
    rows += [(f"1D  {SHORT_OUTCOME[key]}", pfas["outcomes"][key]["qgcomp"], ANCILLARY) for key in LOG_OUTCOMES]
    y = _forest_rows(ax_d, rows)
    ax_d.axhline(3.5, color=GUIDE, linewidth=0.7)
    for row_y, (name, q, _) in zip(y, rows, strict=True):
        q_bh = q["q_bh_thyroid5"] if name.startswith("1C") else q["q_bh_primary5"]
        for dx, value in [(34, f"{q['psi']:+.4f}"), (66, f"{q_bh:.4f}")]:
            ax_d.annotate(
                value, (1, row_y), xycoords=ax_d.get_yaxis_transform(), xytext=(dx, 0),
                textcoords="offset points", va="center", ha="right", fontsize=7, color=SECONDARY,
            )
    for dx, column in [(34, "ψ"), (66, "q")]:
        ax_d.annotate(
            column, (1, 1), xycoords="axes fraction", xytext=(dx, 7), textcoords="offset points",
            ha="right", fontsize=7, annotation_clip=False, color=SECONDARY,
        )
    ax_d.set_xlabel("ψ per quartile (95% CI, endpoint units)")
    _heading(ax_d, "D", "Ancillary 1C and 1D", pad=32)
    thyroid_ns = [thyroid["outcomes"][key]["qgcomp"]["n_domain"] for _, key in endpoints]
    _note(
        ax_d, f"1C thyroid: {thyroid['n_complete_adults']:,} adults, {min(thyroid_ns):,}–{max(thyroid_ns):,} by endpoint\n"
        f"1D PFAS: {pfas['n_complete_adults']:,} adults, {pfas['n_fasting_complete_adults']:,} fasting",
    )
    return _finish(fig, repo, "Fig2")



def _make_fig3(repo: Path, d2: dict) -> dict[str, Any]:
    """[R] Selective ToxCast bioactivity and cross-version potency concordance."""
    fig = _page(6.55)
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.12])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[:, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    toxcast = d2["toxcast_v43"]
    burst = toxcast["burst_filter_impact"]
    audit = toxcast["selectivity_quality_audit"]
    defaults = audit["cytotoxicity_default_1000_um_audit"]["cytotox_lower_bound_eq_1000_um"]
    species = audit["species_audit"]
    qc = audit["analytical_qc_selective_audit"]["analytical_qc_pass_sensitivity_summary"]
    replicate = audit["replicate_concordance_selective_audit"]

    receptor = toxcast["by_receptor_axis"]
    axes = sorted(receptor, key=lambda axis: receptor[axis]["n_active_raw_hitc90"])
    y = np.arange(len(axes))
    selective = [receptor[axis]["n_selective_z3"] for axis in axes]
    removed = [receptor[axis]["n_burst_removed"] for axis in axes]
    ax_a.barh(y, selective, height=0.65, color=BLUE, label=f"Selective: {burst['selective_z3_primary']}")
    ax_a.barh(
        y, removed, height=0.65, left=selective, color=RED, hatch="///", edgecolor=WHITE, linewidth=0.4,
        label=f"Burst removed: {burst['burst_artifacts_removed']} ({burst['pct_raw_hits_removed_by_burst_filter']:.2f}%)",
    )
    ax_a.set_yticks(y, [axis.replace("_", "/") for axis in axes])
    totals = np.add(selective, removed)
    ax_a.set(xlim=(0, max(totals) * 1.04), xlabel="Active pairs (hitc ≥ 0.90)")
    ax_a.xaxis.set_major_locator(MaxNLocator(4, integer=True))
    ax_a.grid(axis="x")
    _heading(ax_a, "A", "Cytotoxicity-burst filter", pad=42)
    _note(
        ax_a,
        f"Raw active: {burst['active_raw_hitc90']} pairs\n"
        f"Human: {species['n_selective_human']} · QC pass: {qc['n_selective_hits']}\n"
        f"Default bound: {defaults['pct_of_selective_hits']:.2f}% · Discordant SPID: {replicate['n_discordant_spid']}",
    )
    _legend_below(ax_a, offset=31)

    min_ac50: dict[tuple[str, str], float] = {}
    ice_x: list[float] = []
    ice_y: list[float] = []
    seen_ice: set[tuple[str, str]] = set()
    csv_path = repo / "data" / "curated" / "toxcast_v43_selective_ac50.csv"
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            if row["is_selective_z3"] == "True" and row["ac50_um"]:
                value = float(row["ac50_um"])
                if value > 0:
                    key = (row["short_name"], row["receptor_axis"])
                    min_ac50[key] = min(value, min_ac50.get(key, value))
            pair = (row["dtxsid"], row["aeid"])
            if (
                pair not in seen_ice and row["is_active_raw"] == "True" and row["ice_v42_call"] == "Active"
                and row["ac50_um"] and row["ice_v42_ac50_um"]
            ):
                v43, v42 = float(row["ac50_um"]), float(row["ice_v42_ac50_um"])
                if v43 > 0 and v42 > 0:
                    seen_ice.add(pair)
                    ice_x.append(math.log10(v42))
                    ice_y.append(math.log10(v43))

    col_axes = ["ESR1", "ESR2", "AR", "PPARG", "PXR_CAR", "NFE2L2", "PPARA", "AHR", "THR"]
    chemicals = sorted(
        (c for c in toxcast["by_chemical"] if c["n_assays_tested"] > 0 and c["n_selective_z3"] > 0),
        key=lambda c: (list(FAMILY_LABEL).index(c["family"]), -c["n_selective_axes"], c["short_name"]),
    )
    potency = np.array([
        [-math.log10(min_ac50.get((c["short_name"], axis), math.nan)) for axis in col_axes]
        for c in chemicals
    ])
    blues = ListedColormap(plt.get_cmap("Blues")(np.linspace(0.20, 0.92, 256))).with_extremes(bad=WHITE)
    _heatmap(
        ax_b, potency, blues, r"$-\log_{10}$(min. AC$_{50}$ [µM])",
        vmin=math.floor(np.nanmin(potency)), vmax=math.ceil(np.nanmax(potency)),
        ticks=[-3, -2, -1, 0, 1], bar_height=0.46,
    )
    for i, (prev, current) in enumerate(zip(chemicals, chemicals[1:]), start=1):
        if prev["family"] != current["family"]:
            ax_b.axhline(i - 0.5, color=SECONDARY, linewidth=0.55)
    default_names = set(defaults["chemicals"])
    ax_b.set_xticks(range(len(col_axes)), [axis.replace("_", "/") for axis in col_axes], rotation=55, ha="right")
    ax_b.set_yticks(range(len(chemicals)), [
        c["short_name"] + ("*" if c["short_name"] in default_names else "") for c in chemicals
    ])
    _heading(ax_b, "B", "Selective potency", pad=42)
    _note(ax_b, "Minimum AC50 by receptor/stress axis\n* Default cytotoxicity bound: 1,000 µM\nBlank: no selective pair")

    ice = toxcast["ice_v42_concordance"]
    limits = (min(-2.6, min(ice_x + ice_y) - 0.1), max(2.7, max(ice_x + ice_y) + 0.1))
    ax_c.plot(limits, limits, color="#666666", ls=":", lw=0.7)
    ax_c.scatter(ice_x, ice_y, s=11, alpha=0.64, color=GREEN, edgecolor="none")
    ax_c.set(
        xlim=limits, ylim=limits,
        xlabel=r"NTP ICE v4.2 $\log_{10}$(AC$_{50}$ [µM])",
        ylabel=r"ToxCast v4.3 $\log_{10}$(AC$_{50}$ [µM])",
    )
    ax_c.set_aspect("equal", adjustable="box", anchor="NW")
    ax_c.xaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax_c.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    _heading(ax_c, "C", "Cross-version concordance", pad=41)
    _note(
        ax_c,
        f"Binary overlap: {ice['overlapping_pairs_with_binary_call']:,} pairs\n"
        f"Agreement: {ice['percent_agreement']:.2f}% · κ = {ice['cohens_kappa']:.4f}\n"
        f"Active pairs: {ice['concordant_active_ac50_pairs']} · Spearman ρ = {ice['log10_ac50_spearman_rho']:.4f}",
    )
    return _finish(fig, repo, "Fig3")


def _make_fig4(repo: Path, d2: dict) -> dict[str, Any]:
    """[R] CTD degree-bias audit and GSE144775 spheroid contrasts."""
    fig = _page(6.9)
    gs = fig.add_gridspec(2, 2, width_ratios=[0.87, 1.3], height_ratios=[0.90, 1.06])
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])

    ctd = d2["ctd_human_9606"]
    diag = ctd["permutation_diagnostics"]
    genes = sorted(ctd["all_panel_16_genes"], key=lambda gene: gene["perm_z"])
    y = np.arange(len(genes))
    naive = [-math.log10(max(g["q_bh_hypergeom"], 1e-35)) for g in genes]
    perm = [-math.log10(max(g["q_bh_perm"], 1e-4)) for g in genes]
    n_naive = sum(g["sig_hypergeom_fdr05"] for g in genes)
    n_perm = sum(g["sig_perm_fdr05"] for g in genes)
    ax_a.hlines(y, perm, naive, color=SLATE, lw=0.7)
    ax_a.scatter(naive, y, color=RED, s=21, marker="o", label=f"Hypergeometric ({n_naive}/{len(genes)})", zorder=3)
    ax_a.scatter(perm, y, color=BLUE, s=21, marker="s", label=f"Curveball ({n_perm}/{len(genes)})", zorder=3)
    _reference(ax_a, -math.log10(0.05), label="q = 0.05")
    ax_a.set_yticks(y, [f"{g['gene_symbol']} ({g['k_observed_of_34']}/34)" for g in genes])
    ax_a.set(xlim=(-0.5, max(naive) + 1.1), ylim=(-0.5, len(genes) - 0.5), xlabel=r"$-\log_{10}$(BH q)")
    ax_a.xaxis.set_major_locator(MaxNLocator(4, integer=True))
    ax_a.grid(axis="x")
    hif = next(g for g in genes if g["gene_symbol"] == "HIF1A")
    glycolytic = [g for g in genes if g["pathway_module"] != "nuclear_hypoxia"]
    n_gly = sum(g["sig_perm_fdr05"] for g in glycolytic)
    _heading(ax_a, "A", "CTD human enrichment", pad=51)
    _note(
        ax_a,
        f"Curveball, {diag['n_permutations']:,} permutations\n"
        f"ESS = {diag['ess']:,.1f}\n"
        f"HIF1A depletion: z = {hif['perm_z']:.2f}\n"
        f"Glycolytic/chromatin: {n_gly}/{len(glycolytic)} significant",
    )
    _legend_below(ax_a, offset=31)

    families = list(FAMILY_LABEL)
    gene_order = [
        "PPARG", "ESR1", "ESR2", "AR", "THRA", "THRB", "AHR", "ARNT", "HIF1A",
        "PFKFB3", "HK2", "LDHA", "SLC16A1", "EP300", "HDAC1", "HDAC3",
    ]
    tests = ctd["family_x_gene_80_tests"]
    lookup = {(rec["family"], rec["gene_symbol"]): rec for rec in tests}
    tests_by_cell = [[lookup[family, gene] for gene in gene_order] for family in families]
    z_mat = np.array([[rec["perm_z"] for rec in row] for row in tests_by_cell])
    z_max = math.ceil(np.abs(z_mat).max())
    mesh = _heatmap(ax_b, z_mat, _diverging_map(), "Curveball z", vmin=-z_max, vmax=z_max, ticks=[-z_max, 0, z_max])
    ax_b.axvline(8.5, color=INK, linewidth=0.7)
    for i, row in enumerate(tests_by_cell):
        for j, rec in enumerate(row):
            mark = "*" if rec["sig_perm_fdr05"] else ("·" if rec["sig_hypergeom_fdr05"] else "")
            if mark:
                ax_b.text(j, i, mark, ha="center", va="center", fontsize=9, color=_cell_ink(mesh, z_mat[i, j]))
    ax_b.set_xticks(range(len(gene_order)), gene_order, rotation=90)
    ax_b.set_yticks(range(len(families)), [FAMILY_LABEL[family] for family in families])
    sig_naive = sum(rec["sig_hypergeom_fdr05"] for rec in tests)
    sig_perm = sum(rec["sig_perm_fdr05"] for rec in tests)
    _heading(ax_b, "B", "Family × gene permutations", pad=51)
    _note(
        ax_b, f"Naive: {sig_naive}/{len(tests)} · Curveball: {sig_perm}/{len(tests)}\n"
        "* Significant after Curveball\n· Naive only (BH q < 0.05)",
    )

    gse = d2["geo_transcriptomics"]["gse144775_3d_liver_spheroids_empirical"]
    conditions = [(ch, day) for ch in ("PFOA", "PFOS") for day in ("D1", "D4", "D10", "D14")]
    geo_genes = ["PPARG", "THRB", "ESR1", "ESR2", "AR", "AHR", "ARNT", "HIF1A", "LDHA", "EP300"]
    contrast = {(rec["chemical"], rec["day"], rec["gene_symbol"]): rec for rec in gse["all_contrasts"]}
    contrast_by_cell = [[contrast[ch, day, gene] for gene in geo_genes] for ch, day in conditions]
    fc = np.array([[rec["log2_fc_top_vs_dmso"] for rec in row] for row in contrast_by_cell])
    fc_max = math.ceil(np.abs(fc).max() * 2) / 2
    mesh = _heatmap(ax_c, fc, _diverging_map(), r"$\log_2$ fold change", vmin=-fc_max, vmax=fc_max, ticks=[-fc_max, 0, fc_max])
    ax_c.axhline(3.5, color=INK, linewidth=0.7)
    for i, row in enumerate(contrast_by_cell):
        for j, rec in enumerate(row):
            mark = ("*" if rec["sig_welch_fdr05"] else "") + ("ρ" if rec["sig_spearman_fdr05"] else "")
            if mark:
                ax_c.text(j, i, mark, ha="center", va="center", fontsize=8, color=_cell_ink(mesh, fc[i, j]))
    concentrations = gse["top_concentrations_by_chemical_day"]
    ax_c.set_xticks(range(len(geo_genes)), geo_genes, rotation=90)
    ax_c.set_yticks(range(len(conditions)), [
        f"{ch} {day} ({concentrations[ch][day]['top_concentration_um']:.0f})" for ch, day in conditions
    ])
    welch = gse["n_sig_welch_top_fdr05"]
    spearman = gse["n_sig_spearman_dose_fdr05"]
    overlap = gse["n_welch_fdr_hits_with_spearman_fdr_lt_005"]
    _heading(ax_c, "C", "GSE144775 liver spheroids", pad=32)
    _note(ax_c, f"* Welch: {welch} · ρ Spearman: {spearman} · Overlap: {overlap}/{welch}\nTop dose in parentheses (µM)")
    return _finish(fig, repo, "Fig4")



def _ber_interval(ax, y, quantiles, style, *, label=None):
    marker, color = style
    ax.hlines(y, quantiles["p05"], quantiles["p95"], color=color, linewidth=0.8)
    ax.hlines(y, quantiles["p25"], quantiles["p75"], color=color, linewidth=2.5)
    ax.plot(
        quantiles["p50"], y, marker, markersize=4.5, markerfacecolor=WHITE,
        markeredgecolor=color, markeredgewidth=0.9, linestyle="none", label=label, zorder=3,
    )


def _make_fig5(repo: Path, d3: dict) -> dict[str, Any]:
    """[R] Regulatory tier exceedance, chemical shares and BER percentiles."""
    fig = _page(8.85)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.34, 0.69, 1.06])
    pool = d3["pooled_2015_2018"]
    reg = pool["regulatory_risk"]
    auth = reg["tier0_authoritative_only"]
    conservative = reg["tier0_full20_conservative_screening"]
    systemic = reg["tier0_full20_systemic_calibrated"]
    legacy_organ = reg["mhi_by_target_organ_legacy"]
    current_organ = reg["mhi_by_target_organ_current"]
    scenarios = [
        ("Auth.-16 (ATSDR)", auth["legacy_atsdr2021"], auth["current"]),
        ("Auth.-16 (EPA 2016)", auth["legacy_epa2016_pfas_2e5"], None),
        ("Full-20 conservative", conservative["legacy"], conservative["current"]),
        ("Full-20 systemic", systemic["legacy"], systemic["current"]),
        *[
            (label, legacy_organ[key], current_organ[key])
            for key, label in [
                ("endocrine_thyroid", "mHI thyroid"),
                ("metabolic", "mHI metabolic"),
                ("metabolic_excl_chlorpyrifos_ache", "mHI metabolic −CPF"),
                ("immune", "mHI immune"),
                ("hepatic", "mHI hepatic"),
                ("neurological", "mHI neurological"),
            ]
        ],
    ]
    y = np.arange(len(scenarios))[::-1]
    a_legacy, a_current = [fig.add_subplot(gs[0, i]) for i in range(2)]
    for ax, column, heading in [(a_legacy, 1, "Legacy"), (a_current, 2, "Current")]:
        ys, blocks = zip(*[(pos, row[column]) for pos, row in zip(y, scenarios, strict=True) if row[column] is not None])
        single = [rec["pct_any_single_hq_ge_1"] for rec in blocks]
        hidden = [rec["pct_hidden_mixture_exceedance"] for rec in blocks]
        ax.barh(ys, single, height=0.64, color=BLUE, label="At least one HQ ≥ 1")
        ax.barh(
            ys, hidden, height=0.64, left=single, color=OCHRE, hatch="///", edgecolor=WHITE, linewidth=0.4,
            label="HI ≥ 1, all HQ < 1",
        )
        for pos, rec in zip(ys, blocks, strict=True):
            value = rec["pct_hi_ge_1"]
            ax.annotate(f"{value:.2f}", (value, pos), xytext=(3, 0), textcoords="offset points", va="center", fontsize=7)
        ax.axhline(y[3] - 0.5, color=SECONDARY, linewidth=0.45, linestyle=":")
        ax.set(xlim=(0, 117), ylim=(-0.5, len(y) - 0.5))
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.grid(axis="x")
        ax.set_title(heading, loc="left")
    a_legacy.set_yticks(y, [name for name, _, _ in scenarios])
    a_current.set_yticks([])
    a_current.set_xlabel("Survey-weighted exceedance (%)")
    _heading(a_legacy, "A", "HI and mHI exceedance", pad=23)
    _legend_below(a_legacy, ncols=2, offset=20)

    ax_b = fig.add_subplot(gs[1, :])
    driver_styles = [
        ("PFHxS", BLUE, None), ("BPA", RED, None), ("BP3", OCHRE, None), ("PFOS", SLATE, None),
        ("Chlorpyrifos", GREEN, None), ("PFOA", BLUE, "///"), ("DEHP", RED, "..."), ("PFNA", SLATE, "xxx"),
    ]
    share_blocks = [
        ("Current\nAuth.-16", auth["current"]),
        ("Legacy\nFull-20 cons.", conservative["legacy"]),
        ("ATSDR 2021\nAuth.-16", auth["legacy_atsdr2021"]),
        ("Legacy\nFull-20 sys.", systemic["legacy"]),
        ("EPA 2016\nAuth.-16", auth["legacy_epa2016_pfas_2e5"]),
    ]
    shares = [block["mean_weighted_hi_share_top8"] for _, block in share_blocks]
    x = np.arange(len(share_blocks))
    bottom = np.zeros(len(share_blocks))
    for key, color, hatch in driver_styles:
        values = np.array([100 * share.get(key, 0.0) for share in shares])
        ax_b.bar(x, values, width=0.65, bottom=bottom, color=color, label=key, edgecolor=WHITE, lw=0.4, hatch=hatch)
        for i, value in enumerate(values):
            if value >= 17 and hatch is None:
                ax_b.text(
                    i, bottom[i] + value / 2, f"{value:.1f}%", ha="center", va="center", fontsize=7,
                    color=INK if color in (OCHRE, SLATE) else WHITE,
                )
        bottom += values
    ax_b.bar(x, np.maximum(0, 100 - bottom), width=0.65, bottom=bottom, color=WHITE, label="Other", edgecolor=SLATE, lw=0.4)
    ax_b.set_xticks(x, [label for label, _ in share_blocks])
    ax_b.set(ylim=(0, 100), ylabel=r"Weighted HI$_{\rm reg}$ share (%)")
    ax_b.set_yticks([0, 50, 100])
    ax_b.grid(axis="y")
    _heading(ax_b, "B", "Chemical contributions")
    _legend_below(ax_b, ncols=5, offset=30)

    ax_c = fig.add_subplot(gs[2, 0])
    ax_d = fig.add_subplot(gs[2, 1])
    ab = pool["ablations"]
    prim = pool["bioactivity_primary_selective_fup"]
    armitage = pool["bioactivity_armitage_free_media"]
    ionized = pool["bioactivity_ionized_tox21_1536well"]
    floor = ab["A2_no_albumin_binding_fup_1"]
    unfloored = ab["A2b_unfloored_fup_no_binding"]
    ber = [
        ("Leave BP3 out", pool["bioactivity_leave_bp3_out"], DISCOVERY),
        ("Primary HT-TK", prim, DISCOVERY),
        ("A1 ARNT on", ab["A1_arnt_competition_ON"], DISCOVERY),
        ("A3a Raw burst", ab["A3_unfiltered_cytotox_burst_fup"], DISCOVERY),
        ("BP3 Fᵤₑ = 0.01", pool["bioactivity_bp3_conservative_fue001"], DISCOVERY),
        ("Armitage", armitage, ("s", GREEN)),
        ("Ionized Tox21", ionized, ("^", OCHRE)),
        ("A2 Floored", floor, ("D", RED)),
        ("A3b Raw, fᵤₚ = 1", ab["A3_unfiltered_cytotox_burst_no_fup"], ("D", RED)),
        ("A2b Unfloored", unfloored, ("D", RED)),
    ]
    _reference(ax_c, 100, linestyle="--", label="BER = 100")
    _reference(ax_c, 1_000, label="BER = 1,000")
    y = np.arange(len(ber))[::-1]
    for row, (_, record, style) in zip(y, ber, strict=True):
        q = record["global_min_ber"]
        _ber_interval(ax_c, row, q, style)
        ax_c.annotate(
            f"{q['p50']:,.1f}", (1, row), xycoords=ax_c.get_yaxis_transform(),
            xytext=(5, 0), textcoords="offset points", va="center", fontsize=7, color=SECONDARY,
        )
    ax_c.annotate(
        "Median", (1, 1), xycoords="axes fraction", xytext=(5, 6), textcoords="offset points",
        fontsize=7, annotation_clip=False, color=SECONDARY,
    )
    ax_c.set_yticks(y, [label for label, _, _ in ber])
    _log_axis(ax_c, [10, 100, 1_000, 10_000])
    all_q = [rec["global_min_ber"] for _, rec, _ in ber]
    ax_c.set(xlim=(min(q["p05"] for q in all_q) * 0.83, max(q["p95"] for q in all_q) * 1.17))
    ax_c.set(ylim=(-0.5, len(ber) - 0.5), xlabel="Global minimum BER")
    ax_c.grid(axis="x")
    _heading(ax_c, "C", "BER sensitivity", pad=43)
    median = prim["global_min_ber"]["p50"]
    drop = median / floor["global_min_ber"]["p50"]
    drop_u = median / unfloored["global_min_ber"]["p50"]
    arnt = ab["A1_arnt_competition_ON"]["per_receptor_axis"]["AHR"]["arnt_hif_frac_delta_p50"]
    inversions = pool["a3_monotonicity_check"]["n_participant_ber_inversions"]
    _note(ax_c, f"A1 Δ = {_scientific(arnt)}\nA3a: {inversions} BER inversions\nA2: {drop:.1f}× drop · A2b: {drop_u:.1f}×")
    _legend_below(ax_c, ncols=2, offset=32)

    primary_axis = prim["per_receptor_axis"]
    receptors = sorted(primary_axis, key=lambda key: primary_axis[key]["min_ber"]["p50"])
    variants = [
        (0.26, prim, DISCOVERY, "Primary HT-TK"),
        (0, armitage, ("s", GREEN), "Armitage 96-well"),
        (-0.26, ionized, ("^", OCHRE), "Ionized Tox21 1536-well"),
    ]
    _reference(ax_d, 100, linestyle="--")
    _reference(ax_d, 1_000)
    d_min, d_max = 100.0, 1_000.0
    for i, axis in enumerate(receptors):
        for dy, source, style, label in variants:
            q = source["per_receptor_axis"][axis]["min_ber"]
            _ber_interval(ax_d, i + dy, q, style, label=label if i == 0 else None)
            d_min, d_max = min(d_min, q["p05"]), max(d_max, q["p95"])
    ax_d.set_yticks(range(len(receptors)), [
        f"{axis.replace('_', '/')} ({primary_axis[axis]['n_active_chemicals']})" for axis in receptors
    ])
    _log_axis(ax_d, [10**i for i in range(math.ceil(math.log10(d_min)), math.floor(math.log10(d_max)) + 1)])
    ax_d.set(
        xlim=(d_min * 0.76, d_max * 1.32), ylim=(-0.56, len(receptors) - 0.44),
        xlabel="Receptor-axis minimum BER",
    )
    ax_d.grid(axis="x")
    _heading(ax_d, "D", "BER by receptor axis", pad=43)
    _note(ax_d, "Median, P25–P75 and P05–P95\nAxis labels show analyte counts")
    _legend_below(ax_d, offset=32)
    return _finish(fig, repo, "Fig5")


def _make_figs1(repo: Path, d1: dict, v1: dict) -> dict[str, Any]:
    """[R] Core analyte correlation and single-chemical slope concordance."""
    fig = _page(8.74)
    gs = fig.add_gridspec(3, 3, height_ratios=[3.65, 1, 1])
    ax_a = fig.add_subplot(gs[0, :])
    correlation = d1["spearman_correlation_core"]
    analytes = correlation["analytes"]
    families = d1["family_map"]
    _heatmap(
        ax_a, np.array(correlation["matrix"], dtype=float), _diverging_map(), "Spearman ρ",
        vmin=-1, vmax=1, ticks=[-1, 0, 1],
    )
    for i, (prev, current) in enumerate(zip(analytes, analytes[1:]), start=1):
        if families[prev] != families[current]:
            ax_a.axhline(i - 0.5, color=INK, lw=0.55)
            ax_a.axvline(i - 0.5, color=INK, lw=0.55)
    ax_a.set_xticks(range(len(analytes)), analytes, rotation=90)
    ax_a.set_yticks(range(len(analytes)), analytes)
    _heading(ax_a, "A", "Core exposure correlations", pad=21)
    _note(ax_a, f"[I] O'Brien standardization · n = {d1['attrition']['adults_complete_core_panel']:,}")

    classes = {"PFAS": "o", "Phenols": "s", "Phthalates": "D", "Pesticides": "^"}
    for i, outcome in enumerate(OUTCOMES):
        ax = fig.add_subplot(gs[1 + i // 3, i % 3])
        scores = [
            {rec["chemical"]: rec["beta_log2"] for rec in result["primary_outcomes"][outcome]["single_chemical_svyglm"]}
            for result in (d1, v1)
        ]
        limit = max(abs(x) for cycle in scores for x in cycle.values()) * 1.15
        ax.plot([-limit, limit], [-limit, limit], color="#666666", ls=":", lw=0.7)
        ax.axhline(0, color=GUIDE, lw=0.4)
        _reference(ax, 0, zorder=0)
        for family, marker in classes.items():
            chemicals = [ch for ch in sorted(scores[0]) if families[ch] == family]
            ax.scatter(
                [scores[0][ch] for ch in chemicals], [scores[1][ch] for ch in chemicals],
                s=14, marker=marker, color=FAMILY_COLORS[family], edgecolor=WHITE, lw=0.3, zorder=3,
            )
        cc = v1["primary_outcomes"][outcome]["single_chemical_concordance_I_vs_J"]
        ax.set(xlim=(-limit, limit), ylim=(-limit, limit))
        ax.xaxis.set_major_locator(MaxNLocator(3, symmetric=True, prune="both"))
        ax.yaxis.set_major_locator(MaxNLocator(3, symmetric=True, prune="both"))
        ax.set_title(SHORT_OUTCOME[outcome], loc="left", pad=17)
        _note(ax, f"r = {cc['pearson_r']:.2f} · ρ = {cc['spearman_rho']:.2f} · sign {cc['sign_agreement_frac']:.0%}", pad=5)
        if i == 0:
            _heading(ax, "B", "Slope concordance", pad=37)
        if i % 3 == 0:
            ax.set_ylabel("β [J]")
        if i >= 2:
            ax.set_xlabel("β [I] per log₂")

    ax_leg = fig.add_subplot(gs[2, 2])
    ax_leg.set_axis_off()
    ax_leg.legend(
        handles=[
            Line2D([], [], marker=marker, color=FAMILY_COLORS[family], linestyle="none", markersize=4.5, label=family)
            for family, marker in classes.items()
        ],
        loc="center left", title="Chemical class", title_fontsize=8.5,
    )
    return _finish(fig, repo, "FigS1")


def _make_figs2(repo: Path, d1: dict, v1: dict) -> dict[str, Any]:
    """[R] Specification sensitivity and opposing partial mixture effects."""
    fig = _page(6.7)
    gs = fig.add_gridspec(3, 4, height_ratios=[0.025, 1.54, 1])
    header = fig.add_subplot(gs[0, :])
    header.set_axis_off()
    _heading(header, "A", "Specification sensitivity")
    specs = [
        ("primary", "Primary (O'Brien)"),
        ("barr_2005_log_ucr", "Barr 2005 log(UCr)"),
        ("censored_mi_m20", "Censored MI (m = 20)"),
        ("parsimonious_covariates", "Parsimonious (9 cov.)"),
        ("categorical_covariates", "Categorical covariates"),
        ("no_bmi", "Without BMI (refit)"),
        ("excl_tcs_26_analytes", "Excl. TCS (26 chem.)"),
        ("med_excluded", "Excl. outcome Rx"),
        ("egfr_ge_60", "eGFR ≥ 60"),
        ("female_only", "Female only"),
        ("male_only", "Male only"),
        ("ext_glyphosate", "1A-ext (+glyphosate)"),
    ]
    medications = {
        "log_hscrp": "med_systemic_steroid_rx",
        "log_homair": "med_antidiabetic_or_insulin_rx",
        "log_alt": "med_statin_or_lipid_rx",
        "log_ggt": "med_statin_or_lipid_rx",
    }

    def get_spec(src, outcome, key, is_validation):
        primary = src["primary_outcomes"][outcome]
        if key == "primary":
            return _estimate(primary["qgcomp_refit" if is_validation else "qgcomp"])
        if key == "ext_glyphosate":
            q = src["extension_7panel_1A_ext"]["qgcomp_by_outcome"].get(outcome)
            return _estimate(q) if q else None
        if key == "med_excluded":
            sensitivity = primary["sensitivities"].get(medications[outcome], {})
            q = sensitivity.get("excluded") if sensitivity.get("available") else None
            return _estimate(q) if q else None
        q = primary["sensitivities"].get(key, {})
        if "psi" in q:
            return _estimate(q)
        if "beta" in q:
            return q["beta"], q["ci_low"], q["ci_high"]
        return None

    estimates = {
        (outcome, key): (get_spec(d1, outcome, key, False), get_spec(v1, outcome, key, True))
        for outcome in LOG_OUTCOMES for key, _ in specs
    }
    max_whisker = max(abs(end) for pair in estimates.values() for q in pair if q for end in q[1:])
    limit = max(0.85, math.ceil(max_whisker * 1.035 * 20) / 20)

    y = np.arange(len(specs))[::-1]
    for i, outcome in enumerate(LOG_OUTCOMES):
        ax = fig.add_subplot(gs[1, i])
        _reference(ax, 0)
        for row, (key, _) in zip(y, specs, strict=True):
            for q, offset, style in zip(estimates[outcome, key], (0.23, -0.23), (DISCOVERY, VALIDATION), strict=True):
                if q is not None:
                    _forest_point(ax, row + offset, q, style)
        ax.set(xlim=(-limit, limit), ylim=(-0.52, len(specs) - 0.48))
        ax.set_yticks(y, [label for _, label in specs] if i == 0 else [""] * len(specs))
        ax.tick_params(axis="y", left=i == 0)
        ax.xaxis.set_major_locator(MaxNLocator(3, symmetric=True, prune="both"))
        ax.set_title(SHORT_OUTCOME[outcome], loc="left")
        ax.grid(axis="x")
        if i == 0:
            handles = [
                Line2D([], [], marker=marker, color=color, linestyle="none", markersize=4.8, label=label)
                for (marker, color), label in [(DISCOVERY, "[I] Discovery"), (VALIDATION, "[J] Validation")]
            ]
            _legend_below(ax, handles=handles, offset=20)
        if i == 2:
            ax.set_xlabel("qgcomp ψ (95% CI)")

    ax_b = fig.add_subplot(gs[2, :])
    rows = [
        (f"{SHORT_OUTCOME[oid]} {label}", d["primary_outcomes"][oid][model])
        for oid in LOG_OUTCOMES
        for label, d, model in (("[I]", d1, "qgcomp"), ("[J]", v1, "qgcomp_refit"))
    ]
    yb = np.arange(len(rows))[::-1]
    pos = [q["pos_psi"] for _, q in rows]
    neg = [q["neg_psi"] for _, q in rows]
    net = [q["psi"] for _, q in rows]
    _reference(ax_b, 0)
    bars = ax_b.barh(yb, pos, height=0.57, color=RED, hatch="///", edgecolor=WHITE, lw=0.4, label="Positive partial")
    ax_b.bar_label(bars, fmt="%+.2f", padding=3, fontsize=7)
    bars = ax_b.barh(yb, neg, height=0.57, color=BLUE, label="Negative partial")
    ax_b.bar_label(bars, fmt="%+.2f", padding=3, fontsize=7)
    ax_b.scatter(net, yb, color=WHITE, edgecolor=INK, linewidth=0.85, marker="D", s=24, zorder=4, label="Net ψ")
    bound = max(max(pos), -min(neg)) * 1.17
    ax_b.set(xlim=(-bound, bound), xlabel="Partial and net qgcomp ψ (log units)")
    ax_b.set_yticks(yb, [label for label, _ in rows])
    ax_b.grid(axis="x")
    _heading(ax_b, "B", "Opposing partial effects")
    _legend_below(ax_b, ncols=3, offset=31)
    return _finish(fig, repo, "FigS2")



def _make_figs3(repo: Path, d3: dict) -> dict[str, Any]:
    """[R] Global sensitivity, Radau mass balance and held-out discrimination."""
    fig = _page(7.0)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1])
    ax_a, ax_b, ax_c, ax_d = [fig.add_subplot(slot) for slot in gs]
    gsa = d3["global_sensitivity_analysis"]
    names = {
        "ac50_mult": "AC50 multiplier",
        "armitage_f_free_mult": "Armitage free fraction",
        "ce_24h_g_day": "24 h UCr excretion",
        "clint_bp3": "CLint (BP3)",
        "clint_bpa": "CLint (BPA)",
        "endo_ratio": "Endogenous ratio",
        "f_up_bpa": "fup (BPA)",
        "f_up_pfhxs": "fup (PFHxS)",
        "f_up_pfoa": "fup (PFOA)",
        "fue_bp3_sys": "fue,sys (BP3)",
        "fue_bpa": "fue (BPA)",
        "fue_dehp": "fue (DEHP)",
        "t_half_pfhxs_yr": "Half-life (PFHxS)",
        "t_half_pfoa_yr": "Half-life (PFOA)",
        "vd_pfoa_mL_kg": "Vd (PFOA)",
    }
    sobol = gsa["sobol"]["log10_HI_internal_CA"]
    parameters = sorted(sobol, key=lambda key: sobol[key]["ST"])
    y = np.arange(len(parameters))
    low, high = 0.0, 0.0
    w = 0.34
    for offset, key, color, hatch, label in [
        (w / 2, "ST", BLUE, None, "Total order"),
        (-w / 2, "S1", SLATE, "///", "First order"),
    ]:
        vals = np.array([sobol[param][key] for param in parameters])
        ci = np.array([sobol[param][key + "_conf"] for param in parameters])
        ax_a.barh(
            y + offset, vals, w, xerr=ci, color=color, hatch=hatch, edgecolor=WHITE if hatch else "none",
            linewidth=0.4, error_kw={"elinewidth": 0.75, "capsize": 0, "ecolor": INK}, label=label,
        )
        low, high = min(low, min(vals - ci)), max(high, max(vals + ci))
    _reference(ax_a, 0)
    ax_a.set_yticks(y, [names[p] for p in parameters])
    ax_a.set(xlim=(low - 0.015, high + 0.025), xlabel="Sobol index (95% CI)")
    ax_a.xaxis.set_major_locator(MaxNLocator(4))
    ax_a.grid(axis="x")
    _heading(ax_a, "A", "Sobol variance decomposition", pad=21)
    _note(ax_a, rf"$\log_{{10}}$(HI$_{{\rm internal,CA}}$) · N = {gsa['sobol_base_N']:,}")
    _legend_below(ax_a, ncols=2, offset=31)

    internal = gsa["lhs_prcc"]["log10_HI_internal_CA"]
    regulatory = gsa["lhs_prcc"]["log10_HI_reg"]
    parameters = sorted(internal, key=lambda key: max(abs(internal[key]["prcc"]), abs(regulatory[key]["prcc"])))
    y = np.arange(len(parameters))
    _reference(ax_b, 0)
    ax_b.barh(y + w / 2, [internal[key]["prcc"] for key in parameters], w, color=GREEN, label=r"HI$_{\rm internal,CA}$")
    ax_b.barh(
        y - w / 2, [regulatory[key]["prcc"] for key in parameters], w, color=RED, hatch="///",
        edgecolor=WHITE, lw=0.4, label=r"HI$_{\rm reg}$",
    )
    ax_b.set_yticks(y, [names[p] for p in parameters])
    ax_b.set(xlim=(-1.04, 1.04), xlabel=f"Partial rank correlation (N = {gsa['lhs_prcc_N']:,})")
    ax_b.set_xticks([-1, -0.5, 0, 0.5, 1])
    ax_b.grid(axis="x")
    sob_reg = gsa["sobol"]["log10_HI_reg"]
    _heading(ax_b, "B", "LHS–PRCC", pad=21)
    _note(ax_b, rf"HI$_{{\rm reg}}$ Sobol S$_{{\rm T}}$: PFHxS half-life {sob_reg['t_half_pfhxs_yr']['ST']:.3f}")
    _legend_below(ax_b, ncols=2, offset=31)

    ode = d3["ode_pbtk_radau_verification"]
    errors = {ch: rec["ode_simulation"]["max_rel_mass_balance_error"] for ch, rec in ode.items()}
    chemicals = sorted(errors, key=errors.get)
    min_error, max_error = min(errors.values()), max(errors.values())
    y = np.arange(len(chemicals))
    lower = 10**math.floor(math.log10(min_error) - 0.15)
    ax_c.barh(y, [errors[ch] - lower for ch in chemicals], left=lower, color=BLUE, height=0.55)
    _reference(ax_c, 1e-10, linestyle="--", label=r"Tolerance $10^{-10}$")
    _log_axis(ax_c, [10**i for i in range(math.ceil(math.log10(lower)), -9, 2)])
    ax_c.set(xlim=(lower, 3e-10), xlabel="Maximum relative mass-balance error")
    ax_c.set_yticks(y, chemicals)
    ax_c.grid(axis="x")
    n_pass = sum(rec["mass_balance_pass_1e_10"] for rec in ode.values())
    _heading(ax_c, "C", "Radau ODE mass balance", pad=21)
    _note(ax_c, f"{n_pass}/{len(ode)} pass · Maximum {_scientific(max_error)}")
    _legend_below(ax_c, offset=31)

    clinical = d3["clinical_explanatory_comparison_validation_J"]
    fdr = clinical["continuous_bh_fdr_summary"]
    auc = clinical["binary_roc_auc"]
    metrics = [
        ("log10_hi_reg_cur", r"HI$_{\rm reg}$ current"),
        ("log10_hi_reg_leg", r"HI$_{\rm reg}$ legacy"),
        ("log10_hi_int_ca", r"HI$_{\rm internal,CA}$"),
        ("log10_hi_int_armitage", r"HI$_{\rm int}$ Armitage"),
        ("log10_hi_int_raw_burst", r"HI$_{\rm int}$ raw burst"),
        ("e_ia_global", r"Global E$_{\rm IA}$ (Bliss)"),
    ]
    y = np.arange(len(metrics))[::-1]
    ymax = 0.5
    series = [
        ("homair_ge_2_5", 0.19, BLUE, None, "HOMA-IR ≥ 2.5"),
        ("hscrp_gt_3_mg_L", -0.19, OCHRE, "///", "hs-CRP > 3 mg/L"),
    ]
    values = []
    for key, offset, color, hatch, label in series:
        vals = [auc[key][metric]["weighted_auc_unadjusted"] for metric, _ in metrics]
        ns = [auc[key][metric]["n"] for metric, _ in metrics]
        ax_d.barh(
            y + offset, vals, height=0.34, color=color, hatch=hatch, edgecolor=WHITE if hatch else "none",
            lw=0.4, label=f"{label} ({min(ns):,}–{max(ns):,})",
        )
        ymax = max(ymax, max(vals))
        values.append((offset, vals))
    _reference(ax_d, 0.50, linestyle="--", label="AUC = 0.50", zorder=2.5)
    for offset, vals in values:
        for row, value in zip(y + offset, vals, strict=True):
            ax_d.text(ymax + 0.024, row, f"{value:.3f}", va="center", ha="left", fontsize=7)
    ax_d.set_yticks(y, [name for _, name in metrics])
    ax_d.set(xlim=(0, ymax + 0.17), xlabel="Survey-weighted ROC-AUC")
    ax_d.set_xticks([0, 0.25, 0.50])
    ax_d.grid(axis="x")
    _heading(ax_d, "D", "Validation [J] ROC-AUC", pad=21)
    _note(ax_d, f"Continuous endpoints: {fdr['n_fdr_lt_005']}/{fdr['m_total']} BH q < 0.05")
    _legend_below(ax_d, offset=31)
    return _finish(fig, repo, "FigS3")


def build_graphical_abstract(repo: Path, d1: dict, v1: dict, p1: dict, d2: dict, d3: dict) -> dict[str, Any]:
    """[R] Three evidence streams and their principal checks."""
    fig = _page(2.42)
    ax = fig.add_subplot()
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    n_core = len(d1["spearman_correlation_core"]["analytes"])
    ax.text(0.005, 0.94, f"Environmental mixtures across {n_core} core analytes", fontsize=9, va="center")

    tox = d2["toxcast_v43"]
    burst = tox["burst_filter_impact"]
    ctd = d2["ctd_human_9606"]
    genes, tests = ctd["all_panel_16_genes"], ctd["family_x_gene_80_tests"]
    naive_genes, perm_genes = (sum(g[key] for g in genes) for key in ("sig_hypergeom_fdr05", "sig_perm_fdr05"))
    naive_tests, perm_tests = (sum(g[key] for g in tests) for key in ("sig_hypergeom_fdr05", "sig_perm_fdr05"))
    bioactivity = (
        f"ToxCast: {burst['active_raw_hitc90']} → {burst['selective_z3_primary']} selective pairs\n"
        f"CTD genes: {naive_genes}/{len(genes)} → {perm_genes}/{len(genes)}\n"
        f"Family × gene: {naive_tests}/{len(tests)} → {perm_tests}/{len(tests)}"
    )

    pool = d3["pooled_2015_2018"]
    auth = pool["regulatory_risk"]["tier0_authoritative_only"]
    primary = pool["bioactivity_primary_selective_fup"]["global_min_ber"]["p50"]
    ab = pool["ablations"]
    a2 = ab["A2_no_albumin_binding_fup_1"]["global_min_ber"]["p50"]
    a2b = ab["A2b_unfloored_fup_no_binding"]["global_min_ber"]["p50"]
    kinetic = (
        f"HI ≥ 1: current {auth['current']['pct_hi_ge_1']:.0f}%\n"
        f"ATSDR 2021: {auth['legacy_atsdr2021']['pct_hi_ge_1']:.1f}%\n"
        f"Median BER: {primary:,.1f}\n"
        f"A2: {a2:.1f} · A2b: {a2b:.1f}"
    )

    val = v1["primary_outcomes"]
    same = sum(val[o]["same_sign_psi"] for o in OUTCOMES)
    n_sig = sum(val[o]["qgcomp_refit"]["q_bh_primary5"] < 0.05 for o in OUTCOMES)
    pfas = p1["cohort_1D_2021_2023_pfas"]["outcomes"]["non_hdl"]["qgcomp"]
    thyroid = p1["cohort_1C_2011_2012_thyroid"]["outcomes"]
    population = (
        f"[J]: {same}/5 same sign, {n_sig}/5 q < 0.05\n"
        f"1D Non-HDL: {pfas['psi']:+.4f} mg/dL\n"
        f"1C FT4: {thyroid['ft4']['qgcomp']['psi']:+.4f} ng/dL\n"
        f"1C FT3:FT4: {thyroid['ft3_ft4_ratio']['qgcomp']['psi']:+.4f}"
    )
    _module(ax, 0.005, 0.04, 0.296, 0.78, "EXP-2  Bioassay audit", bioactivity, GREEN)
    _module(ax, 0.352, 0.04, 0.296, 0.78, "EXP-3  Toxicokinetics", kinetic, RED)
    _module(ax, 0.699, 0.04, 0.296, 0.78, "EXP-1  NHANES", population, BLUE)
    _arrow(ax, 0.301, 0.43, 0.352, 0.43)
    _arrow(ax, 0.699, 0.43, 0.648, 0.43)
    return _finish(fig, repo, "Graphical_Abstract")

def build_all_figures(repo: Path, *, only: set[str] | None = None) -> list[dict[str, Any]]:
    """Build publication figures (Fig1-5, FigS1-3, Graphical_Abstract) at 600 DPI (PNG + PDF)."""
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
        ("Graphical_Abstract", lambda: build_graphical_abstract(repo, d1, v1, p1, d2, d3)),
    ]
    if only is not None:
        unknown = only - {name for name, _ in builders}
        if unknown:
            raise ValueError(f"Unknown figure name(s): {sorted(unknown)}")
    return [fn() for name, fn in builders if only is None or name in only]
