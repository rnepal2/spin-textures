"""A single palette for the dark Research page and dark/light offline exports."""
import json
from pathlib import Path

_SOURCE = Path(__file__).resolve().parents[2] / "frontend/src/data/researchTheme.json"


def palette(theme="dark"):
    """Return a copy of the named palette, with signed spin and route tokens."""
    return json.loads(_SOURCE.read_text(encoding="utf-8"))[theme]


def apply_mpl(theme="dark"):
    """Set coherent plot canvas, text, fonts, and export defaults."""
    import matplotlib as mpl

    c = palette(theme)
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "figure.facecolor": c["bg"],
        "axes.facecolor": c["bg"],
        "savefig.facecolor": c["bg"],
        "axes.edgecolor": c["axis"],
        "axes.labelcolor": c["ink"],
        "text.color": c["ink"],
        "xtick.color": c["muted"],
        "ytick.color": c["muted"],
        "grid.color": c["grid"],
        "legend.frameon": False,
    })
    return c
