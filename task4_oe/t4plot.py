"""Shared figure style for Task 4 figures (validated categorical palette, recessive axes)."""
import matplotlib as mpl
import matplotlib.pyplot as plt

# Categorical slots 1-4 of the reference palette (validated: CVD/normal-vision pass on white;
# three slots < 3:1 contrast, so every series is direct-labelled).
SUB_COL = {"Pvalb": "#257de0", "Sst": "#f47230", "Vip": "#00b894", "Lamp5": "#f2a600"}
TEXT = "#191919"
TEXT2 = "#666666"
MOUSE_GRAY = "#b8b8b8"
GRID = "#e6e6e6"

COND_SHORT = {"T3_A": "T3\nA", "T4_A": "T4\nA", "T5_A": "T5\nA", "OPHYS1_A_familiar": "O1\nA fam",
              "OPHYS4_B_novel": "O4\nB novel", "OPHYS4_B_second": "O4\nB 2nd", "OPHYS6_B_repeat": "O6\nB rep"}


def style():
    mpl.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2, "ytick.color": TEXT2,
        "axes.titlesize": 10, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.titleweight": "bold", "axes.titlecolor": TEXT, "font.size": 9,
        "lines.linewidth": 1.6, "legend.frameon": False, "legend.fontsize": 8,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    })


def label_end(ax, x, y, text, color, dx=0.02, **kw):
    """Direct label at the right end of a line, in text ink with a colour swatch."""
    ax.annotate(f"■ {text}", xy=(x, y), xytext=(4, 0), textcoords="offset points",
                va="center", fontsize=8, color=TEXT, **kw)
    ax.annotate("■", xy=(x, y), xytext=(4, 0), textcoords="offset points",
                va="center", fontsize=8, color=color, **kw)


def label_ends(ax, x, items, min_gap=0.07):
    """Direct labels at line ends, spread vertically so they never overlap.
    items: list of (text, y, color). min_gap is a fraction of the y-axis range."""
    lo, hi = ax.get_ylim()
    gap = (hi - lo) * min_gap
    items = sorted(items, key=lambda it: it[1])
    ys = []
    for _, y, _ in items:
        ys.append(max(y, ys[-1] + gap) if ys else y)
    for (text, _, color), y in zip(items, ys):
        ax.annotate(f"■ {text}", xy=(x, y), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=8, color=TEXT, annotation_clip=False)
        ax.annotate("■", xy=(x, y), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=8, color=color, annotation_clip=False)
