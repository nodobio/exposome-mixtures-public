"""Publication plotting style and clean-room figure serialization helpers.

Uses an accessible Okabe-Ito colorblind-safe palette on a pure ``#FFFFFF``
background with deterministic PNG (``600 DPI`` pHYs chunk, minimal metadata)
and vectorial PDF (no CreationDate or local filesystem paths) outputs.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure

# Okabe-Ito colorblind-safe palette (public academic standard)
OKABE_ITO: dict[str, str] = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "yellow": "#F0E442",
    "charcoal": "#222222",
    "slate": "#555555",
    "gray": "#8C8C8C",
    "lightgray": "#D9D9D9",
    "pale": "#F2F4F7",
}

FAMILY_COLORS: dict[str, str] = {
    "PFAS": OKABE_ITO["blue"],
    "Phenols": OKABE_ITO["vermilion"],
    "phenols_uv": OKABE_ITO["vermilion"],
    "parabens": OKABE_ITO["orange"],
    "Phthalates": OKABE_ITO["purple"],
    "phthalates": OKABE_ITO["purple"],
    "Pesticides": OKABE_ITO["green"],
    "pesticides": OKABE_ITO["green"],
}

TARGET_DPI: int = 600


def apply_pub_style() -> None:
    """Configure Matplotlib rcParams for crisp 600 DPI publication graphics."""
    mpl.use("Agg")
    mpl.rcParams.update(
        {
            "figure.facecolor": "#FFFFFF",
            "axes.facecolor": "#FFFFFF",
            "savefig.facecolor": "#FFFFFF",
            "savefig.edgecolor": "#FFFFFF",
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 8.0,
            "axes.titlesize": 9.0,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.0,
            "axes.labelcolor": "#1A1A1A",
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.75,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 7.2,
            "ytick.labelsize": 7.2,
            "xtick.color": "#1A1A1A",
            "ytick.color": "#1A1A1A",
            "xtick.major.width": 0.65,
            "ytick.major.width": 0.65,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "legend.fontsize": 7.0,
            "legend.frameon": True,
            "legend.framealpha": 0.92,
            "legend.edgecolor": "#CCCCCC",
            "legend.facecolor": "#FFFFFF",
            "grid.color": "#E2E6EA",
            "grid.linewidth": 0.5,
            "grid.linestyle": "-",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "figure.dpi": 150,
            "savefig.dpi": TARGET_DPI,
        }
    )


def save_pub_figure(
    fig: Figure,
    out_stem: Path,
    *,
    pad_inches: float = 0.08,
    bbox_inches: str | None = "tight",
) -> tuple[Path, Path]:
    """Save a Matplotlib figure as both 600 DPI PNG and clean vectorial PDF."""
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    png_path = out_stem.with_suffix(".png")
    pdf_path = out_stem.with_suffix(".pdf")
    save_kw: dict[str, object] = {
        "facecolor": "#FFFFFF",
        "edgecolor": "#FFFFFF",
        "bbox_inches": bbox_inches,
    }
    if bbox_inches is not None:
        save_kw["pad_inches"] = pad_inches
    fig.savefig(
        png_path,
        format="png",
        dpi=TARGET_DPI,
        metadata={},
        **save_kw,
    )
    fig.savefig(
        pdf_path,
        format="pdf",
        metadata={
            "Author": "Jorge Luis Estrada-Cendón",
            "Creator": "Matplotlib",
            "Producer": "Matplotlib",
            "CreationDate": None,
        },
        **save_kw,
    )
    return png_path, pdf_path


def add_panel_label(ax: mpl.axes.Axes, label: str, x: float = -0.10, y: float = 1.06) -> None:
    """Place a bold uppercase panel tag outside the upper-left corner of an axes."""
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        fontsize=10.5,
        fontweight="bold",
        color="#111111",
        va="bottom",
        ha="left",
    )
