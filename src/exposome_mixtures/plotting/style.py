"""[R] Double-column publication style and deterministic figure export."""

from __future__ import annotations

from io import BytesIO
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from PIL import Image, PngImagePlugin

# Keep the public Okabe-Ito palette available to plotting callers.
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

WHITE = "#FFFFFF"
INK = "#1A1A1A"
SECONDARY = "#555555"
GUIDE = "#E2E4E8"
BLUE = "#1F4E79"
RED = "#A63A3A"
GREEN = "#2E6B5E"
OCHRE = "#B07D2B"
SLATE = "#7A869A"

FAMILY_COLORS: dict[str, str] = {
    "PFAS": BLUE,
    "Phenols": RED,
    "phenols_uv": RED,
    "parabens": OCHRE,
    "Phthalates": SLATE,
    "phthalates": SLATE,
    "Pesticides": GREEN,
    "pesticides": GREEN,
}

TARGET_DPI: int = 600
DOUBLE_COLUMN_IN = 174 / 25.4
AUTHOR = "Jorge Luis Estrada-Cendón"


def apply_pub_style() -> None:
    """[R] Configure a white artboard and a single editorial type scale."""
    mpl.use("Agg")
    mpl.rcParams.update(
        {
            "figure.facecolor": WHITE,
            "axes.facecolor": WHITE,
            "savefig.facecolor": WHITE,
            "savefig.edgecolor": WHITE,
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 8.0,
            "text.color": INK,
            "axes.titlesize": 8.5,
            "axes.titleweight": "regular",
            "axes.labelsize": 8.5,
            "axes.labelcolor": INK,
            "axes.edgecolor": "#222222",
            "axes.linewidth": 0.7,
            "axes.axisbelow": True,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "xtick.color": INK,
            "ytick.color": INK,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "legend.fontsize": 7.5,
            "legend.frameon": False,
            "legend.borderaxespad": 0.0,
            "legend.handlelength": 1.55,
            "legend.handletextpad": 0.5,
            "legend.columnspacing": 0.9,
            "grid.color": GUIDE,
            "grid.linewidth": 0.4,
            "grid.linestyle": "-",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "mathtext.fontset": "dejavusans",
            "figure.dpi": 144,
            "savefig.dpi": TARGET_DPI,
        }
    )


def save_pub_figure(
    fig: Figure,
    out_stem: Path,
    *,
    pad_inches: float = 0.06,
    bbox_inches: str | None = "tight",
) -> tuple[Path, Path]:
    """[R] Export the same artboard as 600 DPI RGB PNG and a vector PDF."""
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    png_path = out_stem.with_suffix(".png")
    pdf_path = out_stem.with_suffix(".pdf")
    save_kw: dict[str, object] = {
        "facecolor": WHITE,
        "edgecolor": WHITE,
        "bbox_inches": bbox_inches,
    }
    artboard = None
    if bbox_inches is not None:
        save_kw["pad_inches"] = pad_inches
    layout = fig.get_layout_engine()
    if bbox_inches == "tight" and fig.get_figwidth() == DOUBLE_COLUMN_IN:
        # Keep the 174 mm trim size after tight cropping and padding.
        x_pad = pad_inches / fig.get_figwidth()
        y_pad = pad_inches / fig.get_figheight()
        artboard = fig.add_artist(
            Rectangle(
                (x_pad, y_pad), 1 - 2 * x_pad, 1 - 2 * y_pad,
                transform=fig.transFigure, fill=False, linewidth=0, edgecolor="none",
            )
        )
    try:
        if layout is not None:
            fig.canvas.draw()
            fig.set_layout_engine("none")
        png_info = PngImagePlugin.PngInfo()
        png_info.add_text("Author", AUTHOR)
        with BytesIO() as buffer:
            fig.savefig(buffer, format="png", dpi=TARGET_DPI, metadata={"Software": None}, **save_kw)
            with Image.open(buffer) as im:
                im.convert("RGB").save(
                    png_path, dpi=(TARGET_DPI, TARGET_DPI), pnginfo=png_info, optimize=True,
                )
        fig.savefig(
            pdf_path,
            format="pdf",
            metadata={"Author": AUTHOR, "Creator": None, "Producer": None, "CreationDate": None},
            **save_kw,
        )
    finally:
        if layout is not None:
            fig.set_layout_engine(layout)
        if artboard is not None:
            artboard.remove()
    return png_path, pdf_path


def add_panel_label(
    ax: mpl.axes.Axes, label: str, x: float = 0.0, y: float = 1.0, *, pad: float = 7,
) -> None:
    """[R] Place an uppercase panel letter above the plotting area."""
    ax.annotate(
        label,
        xy=(x, y),
        xycoords="axes fraction",
        xytext=(0, pad),
        textcoords="offset points",
        annotation_clip=False,
        fontsize=11,
        fontweight="bold",
        color="#111111",
        va="baseline",
        ha="left",
    )
