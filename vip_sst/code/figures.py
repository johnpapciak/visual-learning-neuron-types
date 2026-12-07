"""Make the report's figures from the results tables (run the analysis scripts first).

Each figure is saved as figures/figN_<name>.png (300 dpi, for slides) and .pdf (vector, for print).
Colors follow the cell type everywhere: Sst blue, Vip orange, Pvalb aqua, Lamp5 yellow, excitatory violet.
Shaded bands and error bars are the standard error across mice; thin gray lines or small dots are single mice.

Usage: python vip_sst/code/figures.py [fig1 fig2 ...]   (default: all)
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

from common import FIGURES, RESULTS, STEP  # noqa: E402

COLOR = {"Sst": "#2a78d6", "Vip": "#eb6834", "Pvalb": "#1baf7a", "Lamp5": "#eda100", "Exc": "#6250d6"}
INK, INK2, MUTED, AXIS, GRID, SHADE = "#0b0b0b", "#52514e", "#898781", "#c3c2b7", "#e1e0d9", "#f0efec"
WIDE = 7.0                                    # inches, a two-column journal figure
SCALE = 1e3                                   # event traces are plotted in units of 10^-3

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.labelsize": 8, "axes.labelcolor": INK, "axes.edgecolor": AXIS,
    "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False, "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5, "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK2,
    "ytick.labelcolor": INK2, "lines.linewidth": 1.5, "lines.solid_capstyle": "round", "legend.frameon": False,
    "legend.fontsize": 7.5, "figure.facecolor": "white", "savefig.dpi": 300, "savefig.facecolor": "white",
    "pdf.fonttype": 42, "svg.fonttype": "none", "text.color": INK,
})


def panel_label(ax, letter: str, x: float = -0.12, y: float = 1.06) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def zero_line(ax) -> None:
    ax.axhline(0, color=AXIS, lw=0.8, zorder=0)


def save(fig, name: str) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES / f"{name}.{ext}", bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print("wrote", FIGURES / f"{name}.png")


def time_ticks(ax) -> None:
    ax.set_xticks(np.arange(-1.5, 2.26, 0.75))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace("-", "\u2212")))


def sem(x) -> float:
    x = pd.Series(x).dropna()
    return x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan


# ---------------------------------------------------------------- Figure 1: task and stages (no data)
def fig1() -> None:
    fig = plt.figure(figsize=(WIDE, 2.55))
    ax = fig.add_axes([0.02, 0.50, 0.96, 0.42])
    panel_label(ax, "a", x=0.0, y=1.02)
    ax.set_title("     Change-detection task: images flash every 0.75 s", pad=6)
    slots = ["A1", "A1", "A1", None, "A1", "A1", "A2", "A2", "A2"]   # None = skipped; first A2 = change
    n = len(slots)
    ax.add_patch(Rectangle((0, 0), n * 0.75, 1, color=SHADE, lw=0, zorder=0))
    for i, img in enumerate(slots):
        x = i * 0.75
        if img is None:
            ax.add_patch(Rectangle((x, 0.12), 0.25, 0.76, fill=False, ec=INK2, ls=(0, (2, 1.5)), lw=0.9))
            ax.text(x + 0.125, 1.08, "skipped\nimage", ha="center", va="bottom", fontsize=7, color=INK2)
            continue
        change = i == 6
        ax.add_patch(Rectangle((x, 0.12), 0.25, 0.76, color=INK if not change else INK2, lw=0))
        ax.text(x + 0.125, 0.5, img, ha="center", va="center", fontsize=6.5, color="white", fontweight="bold")
        if change:
            ax.text(x + 0.125, 1.08, "image change:\nlick for reward", ha="center", va="bottom", fontsize=7,
                    color=INK2)
    # scale bracket over the second slot
    ax.annotate("", xy=(0.75, -0.12), xytext=(1.5, -0.12),
                arrowprops=dict(arrowstyle="|-|", color=MUTED, lw=0.8, mutation_scale=2.5))
    ax.text(0.75, -0.24, "one slot, 0.75 s: image 0.25 s + gray screen 0.5 s", ha="left", va="top", fontsize=7,
            color=INK2, transform=ax.transData)
    ax.text(n * 0.75 + 0.08, 0.5, "...", va="center", fontsize=9, color=INK2)
    ax.set_xlim(-0.05, n * 0.75 + 0.4)
    ax.set_ylim(-0.75, 1.65)
    ax.axis("off")

    ax = fig.add_axes([0.02, 0.0, 0.96, 0.36])
    panel_label(ax, "b", x=0.0, y=1.0)
    ax.set_title("     Learning stages, all imaged (6 mice, 65 sessions)", pad=4)
    boxes = [("Early training", "image set A"), ("Late training", "image set A"), ("Familiar", "image set A"),
             ("First session", "new image set B"), ("Later sessions", "image set B")]
    w, gap = 1.62, 0.33
    for i, (top, bottom) in enumerate(boxes):
        x = i * (w + gap)
        ax.add_patch(Rectangle((x, 0), w, 1, fc="white", ec=AXIS, lw=0.8))
        ax.text(x + w / 2, 0.64, top, ha="center", va="center", fontsize=7.5, fontweight="bold")
        ax.text(x + w / 2, 0.3, bottom, ha="center", va="center", fontsize=7, color=INK2)
        if i < len(boxes) - 1:
            ax.add_patch(FancyArrowPatch((x + w + 0.04, 0.5), (x + w + gap - 0.04, 0.5), arrowstyle="-|>",
                                         mutation_scale=7, color=MUTED, lw=0.8))
    x0, x1 = 2 * (w + gap), 4 * (w + gap) + w
    ax.plot([x0, x1], [-0.14, -0.14], color=MUTED, lw=0.8)
    ax.text((x0 + x1) / 2, -0.22, "skipped images occur in these sessions (about 4% of images)", ha="center",
            va="top", fontsize=7, color=INK2)
    ax.set_xlim(-0.05, 5 * (w + gap))
    ax.set_ylim(-0.5, 1.15)
    ax.axis("off")
    save(fig, "fig1_task")


# ---------------------------------------------------------------- Figure 2: traces, familiar vs new images
CONDITIONS = [("familiar_A", "Familiar images (A)", "-", 0.16), ("novel_B_first", "New images (B, first session)",
                                                                  (0, (3, 1.6)), 0.10)]


def shade_images(ax, skipped: bool) -> None:
    for on in np.arange(-1.5, 2.26, 0.75):
        if skipped and abs(on) < 1e-9:
            ax.add_patch(Rectangle((0, 0), 0.25, 1, transform=ax.get_xaxis_transform(), fill=False, ec=MUTED,
                                   ls=(0, (2, 1.5)), lw=0.8, zorder=0))
        else:
            ax.axvspan(on, on + 0.25, color=SHADE, lw=0, zorder=0)


def fig2() -> None:
    tr = pd.read_csv(RESULTS / "responses_traces.csv", dtype={"mouse": str})
    tr = tr[tr["signal"] == "events"]
    fig, axes = plt.subplots(2, 2, figsize=(WIDE, 4.3), sharex=True, gridspec_kw={"hspace": 0.42, "wspace": 0.3})
    columns = [("shown", "image shown at 0 s", "Events (\u00d710\u207b\u00b3)"),
               ("skip_minus_shown", "skipped minus shown image", "Skipped \u2212 shown (\u00d710\u207b\u00b3)")]
    for r, sub in enumerate(["Vip", "Sst"]):
        for c, (event, title, ylabel) in enumerate(columns):
            ax = axes[r, c]
            shade_images(ax, skipped=event != "shown")
            zero_line(ax)
            for stage, _, ls, alpha in CONDITIONS:
                d = tr[(tr["subclass"] == sub) & (tr["event"] == event) & (tr["stage"] == stage)]
                g = (d.set_index("t_start")["value"] * SCALE).groupby(level=0)
                t = g.mean().index.to_numpy() + STEP / 2
                m, e = g.mean().to_numpy(), g.apply(sem).to_numpy()
                ax.fill_between(t, m - e, m + e, color=COLOR[sub], alpha=alpha, lw=0)
                ax.plot(t, m, color=COLOR[sub], ls=ls)
            ax.set_xlim(-1.5, 2.25)
            time_ticks(ax)
            ax.set_title(f"{sub}, {title}")
            ax.set_ylabel(ylabel)
            if r == 1:
                ax.set_xlabel("Time from image onset (s)")
    note = dict(fontsize=6.5, color=INK2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
    axes[0, 0].set_ylim(-4.6, 7.2)
    axes[0, 0].annotate("ramp before each expected image", xy=(-0.06, 3.4), xytext=(-0.55, 6.3), va="center", **note)
    axes[0, 1].annotate("Vip keeps rising\nthrough the skip", xy=(0.45, 16.5), xytext=(0.9, 13), va="center", **note)
    axes[1, 1].annotate("no image, so no\nimage response", xy=(0.2, -28), xytext=(0.55, -22), va="center", **note)
    for ax, letter in zip(axes.flat, "abcd"):
        panel_label(ax, letter, x=-0.16)
    handles = [plt.Line2D([], [], color=INK2, ls=ls, lw=1.5) for _, _, ls, _ in CONDITIONS]
    fig.legend(handles, [lab for _, lab, _, _ in CONDITIONS], loc="upper center", ncol=2,
               bbox_to_anchor=(0.5, 1.02), handlelength=2.6)
    save(fig, "fig2_traces")


# ---------------------------------------------------------------- Figure 3: measures across stages
STAGE_TICKS = {"imagesA_early": "Early\ntraining", "imagesA_late": "Late\ntraining", "familiar_A": "Familiar\nA",
               "novel_B_first": "First\nB", "novel_B_repeat": "Later\nB"}
MEASURES = [  # measure, title, the stage contrasts to mark (as tested in responses.py)
    ("ramp", "Pre-image ramp", [("imagesA_early", "imagesA_late"), ("imagesA_late", "novel_B_first"),
                                ("novel_B_first", "novel_B_repeat")]),
    ("image_resp", "Image response", [("imagesA_late", "novel_B_first"), ("novel_B_first", "novel_B_repeat")]),
    ("skip_excess", "Skipped-image excess", [("familiar_A", "novel_B_first"), ("novel_B_first", "novel_B_repeat")]),
]


def fmt_p(p: float) -> str:
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}" if p < 0.1 else f"p = {p:.2f}"


def contrast_label(t: pd.Series) -> str:
    """'up 6/6, p = 0.007' style label: arrow for the direction, mice that moved that way."""
    if t["p"] >= 0.05:
        return "n.s."
    up = t["mean"] > 0
    k = int(t["n_pos"]) if up else int(t["n_mice"] - t["n_pos"])
    arrow = "\u2191" if up else "\u2193"
    return f"{arrow} {k}/{int(t['n_mice'])}, {fmt_p(t['p'])}"


def bracket(ax, x0: float, x1: float, y: float, h: float, text: str) -> None:
    ax.plot([x0, x0, x1, x1], [y - h, y, y, y - h], color=MUTED, lw=0.7, clip_on=False)
    ax.text((x0 + x1) / 2, y + h * 0.4, text, ha="center", va="bottom", fontsize=6.5, color=INK2)


def stage_axis(ax, present: list[str]) -> None:
    ax.set_xticks(range(len(present)), [STAGE_TICKS[s] for s in present], fontsize=7)
    ax.set_xlim(-0.45, len(present) - 0.55)


def per_mouse_panel(ax, wide: pd.DataFrame, color: str) -> None:
    """Thin gray line per mouse across columns, colored mean +- SEM on top."""
    x = np.arange(wide.shape[1])
    for _, row in wide.iterrows():              # NaN (a stage the mouse lacks) breaks the line
        ax.plot(x, row.to_numpy(), color=MUTED, lw=0.6, alpha=0.55, marker="o", ms=2, zorder=1)
    ax.errorbar(x, wide.mean().to_numpy(), yerr=wide.apply(sem).to_numpy(), color=color, lw=1.8, marker="o",
                ms=5, mec="white", mew=1, capsize=0, zorder=3)


def fig3() -> None:
    me = pd.read_csv(RESULTS / "responses_measures.csv", dtype={"mouse": str})
    te = pd.read_csv(RESULTS / "responses_tests.csv")
    me, te = me[me["signal"] == "events"], te[(te["signal"] == "events") & (te["test"] == "contrast")]
    stages = list(STAGE_TICKS)
    fig, axes = plt.subplots(3, 2, figsize=(WIDE, 6.6), gridspec_kw={"hspace": 0.75, "wspace": 0.25})
    for r, (measure, title, marks) in enumerate(MEASURES):
        for c, sub in enumerate(["Vip", "Sst"]):
            ax = axes[r, c]
            d = me[(me["subclass"] == sub) & (me["measure"] == measure)]
            present = [s for s in stages if s in set(d["stage"])]
            wide = d.pivot_table(index="mouse", columns="stage", values="value")[present] * SCALE
            zero_line(ax)
            per_mouse_panel(ax, wide, COLOR[sub])
            stage_axis(ax, present)
            ax.set_title(f"{sub}: {title.lower()}")
            ax.set_ylabel("Events (\u00d710\u207b\u00b3)" if c == 0 else "")
            lo, hi = min(0, np.nanmin(wide.to_numpy())), np.nanmax(wide.to_numpy())
            span = hi - lo
            for k, (a, b) in enumerate(sorted(marks, key=lambda ab: present.index(ab[1]) - present.index(ab[0]))):
                t = te[(te["subclass"] == sub) & (te["measure"] == measure) & (te["stage"] == f"{a} -> {b}")]
                if len(t):
                    bracket(ax, present.index(a) + 0.06, present.index(b) - 0.06, hi + span * (0.14 + 0.27 * k),
                            span * 0.04, contrast_label(t.iloc[0]))
            ax.set_ylim(lo - span * 0.08, hi + span * (0.14 + 0.27 * len(marks)))
    for ax, letter in zip(axes.flat, "abcdef"):
        panel_label(ax, letter, x=-0.13)
    save(fig, "fig3_learning")


# ---------------------------------------------------------------- Figure 5: disinhibition tests
def dots(ax, x: float, v, color: str, width: float = 0.22, log: bool = False) -> None:
    """Single mice as small dots, mean +- SEM as a bar with a large dot. log: v holds natural-log ratios and is
    drawn as folds, so the large dot is the geometric mean and the bar the SEM of the logs."""
    v = pd.Series(v).dropna().to_numpy()
    mid, lo, hi = v.mean(), v.mean() - sem(v), v.mean() + sem(v)
    if log:
        v, mid, lo, hi = np.exp(v), np.exp(mid), np.exp(lo), np.exp(hi)
    jitter = np.linspace(-width / 2, width / 2, len(v)) if len(v) > 1 else np.zeros(1)
    ax.scatter(x + jitter, v, s=9, color=MUTED, alpha=0.8, lw=0, zorder=2)
    ax.errorbar(x, mid, yerr=[[mid - lo], [hi - mid]], color=color, marker="o", ms=6, mec="white", mew=1, lw=1.8,
                capsize=0, zorder=3)


def fig5() -> None:
    pairs = pd.read_csv(RESULTS / "coupling_pairs.csv", dtype={"mouse": str})
    tests = pd.read_csv(RESULTS / "coupling_tests.csv")
    cells = pd.read_csv(RESULTS / "coupling_cells.csv", dtype={"mouse": str})
    beh = pd.read_csv(RESULTS / "behavior_mice.csv", dtype={"mouse": str})
    fig = plt.figure(figsize=(WIDE, 5.0))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1], hspace=0.62, wspace=0.32)

    # (a) Sst's coupling with each type, both signals: per-mouse lines across partners
    ax = fig.add_subplot(gs[0, 0])
    partners = ["Pvalb", "Lamp5", "Vip"]
    for k, signal in enumerate(["dff", "events"]):
        d = pairs[(pairs["signal"] == signal) & (pairs["condition"] == "all")]
        wide = d.pivot_table(index="mouse", columns="pair", values="r")[[f"{p}-Sst" for p in partners]]
        x = np.arange(3) + 4 * k
        for _, row in wide.iterrows():
            ax.plot(x, row.to_numpy(), color=MUTED, lw=0.6, alpha=0.6, zorder=1)
        for i, p in enumerate(partners):
            ax.errorbar(x[i], wide[f"{p}-Sst"].mean(), yerr=sem(wide[f"{p}-Sst"]), color=COLOR[p], marker="o", ms=6,
                        mec="white", mew=1, lw=1.8, capsize=0, zorder=3)
        ax.text(x[1], 0.78, {"dff": "dF/F", "events": "Events"}[signal], ha="center", fontsize=7.5, color=INK2)
    zero_line(ax)
    ax.set_xticks([0, 1, 2, 4, 5, 6], partners * 2)
    ax.set_ylim(-0.42, 0.85)
    ax.set_ylabel("Correlation with Sst (r)")
    ax.set_title("Sst's coupling with each type")

    # (b) Vip-Sst coupling, still versus running
    ax = fig.add_subplot(gs[0, 1])
    for k, signal in enumerate(["dff", "events"]):
        d = pairs[(pairs["signal"] == signal) & (pairs["pair"] == "Vip-Sst")]
        wide = d.pivot_table(index="mouse", columns="condition", values="r")[["still", "running"]]
        x = np.array([0, 1]) + 2.6 * k
        for _, row in wide.iterrows():
            ax.plot(x, row.to_numpy(), color=MUTED, lw=0.6, alpha=0.6, zorder=1)
        ax.errorbar(x, wide.mean().to_numpy(), yerr=wide.apply(sem).to_numpy(), color=COLOR["Vip"], marker="o",
                    ms=6, mec="white", mew=1, lw=1.8, capsize=0, zorder=3)
        ax.text(x.mean(), 0.62, {"dff": "dF/F", "events": "Events"}[signal], ha="center", fontsize=7.5, color=INK2)
    zero_line(ax)
    ax.set_xticks([0, 1, 2.6, 3.6], ["Still", "Running"] * 2)
    ax.set_xlim(-0.5, 4.1)
    ax.set_ylim(-0.5, 0.7)
    ax.set_ylabel("Vip\u2013Sst correlation (r)")
    ax.set_title("Vip\u2013Sst coupling by state")

    # (c) single cells: each cell's coupling with the Vip population
    ax = fig.add_subplot(gs[1, 0])
    bins = np.linspace(-0.7, 0.8, 31)
    for sub in ["Pvalb", "Sst"]:
        r = cells.loc[cells["subclass"] == sub, "r_vip"]
        w = np.full(len(r), 1 / len(r))
        ax.hist(r, bins=bins, weights=w, histtype="stepfilled", color=COLOR[sub], alpha=0.18, lw=0)
        ax.hist(r, bins=bins, weights=w, histtype="step", color=COLOR[sub], lw=1.4)
        n_anti = int((cells.loc[cells["subclass"] == sub, "call"] == "anti").sum())
        label = f"{sub} cells: {n_anti} of {len(r)} anticorrelated"
        ax.plot([], [], color=COLOR[sub], lw=1.4, label=label)
    ax.axvline(0, color=AXIS, lw=0.8, zorder=0)
    ax.set_xlabel("Single cell's correlation with the Vip population (r)")
    ax.set_ylabel("Fraction of cells")
    ax.set_ylim(0, 0.24)
    ax.legend(loc="upper left", handlelength=1.6, fontsize=7)
    ax.set_title("Single cells")

    # (d) before image changes the mouse detects
    ax = fig.add_subplot(gs[1, 1])
    for i, (ct, color) in enumerate([("Vip", COLOR["Vip"]), ("Sst", COLOR["Sst"]), ("Vip - Sst", INK2)]):
        dots(ax, i, beh.loc[beh["cell_type"] == ct, "value"], color)
    zero_line(ax)
    ax.set_xticks(range(3), ["Vip", "Sst", "Vip \u2212 Sst"])
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylabel("Hit \u2212 miss (SD)")
    ax.set_title("Before detected image changes")
    for ax, letter in zip(fig.axes, "abcd"):
        panel_label(ax, letter, x=-0.16 if letter in "ac" else -0.22)
    save(fig, "fig5_disinhibition")


# ---------------------------------------------------------------- Figure 6: running, gray screen versus task
def fig6() -> None:
    mice = pd.read_csv(RESULTS / "running_mice.csv", dtype={"mouse": str})
    tests = pd.read_csv(RESULTS / "running_tests.csv")
    mice = mice[(mice["signal"] == "dff") & (mice["measure"] == "r_speed")]
    fig, axes = plt.subplots(1, 4, figsize=(WIDE, 2.5), sharey=True, gridspec_kw={"wspace": 0.12})
    for ax, sub in zip(axes, ["Vip", "Sst", "Pvalb", "Lamp5"]):
        wide = mice[mice["subject"] == sub].pivot_table(index="mouse", columns="period", values="r")[["gray", "task"]]
        for _, row in wide.iterrows():
            ax.plot([0, 1], row.to_numpy(), color=MUTED, lw=0.6, alpha=0.6, zorder=1)
        ax.errorbar([0, 1], wide.mean().to_numpy(), yerr=wide.apply(sem).to_numpy(), color=COLOR[sub], marker="o",
                    ms=6, mec="white", mew=1, lw=1.8, capsize=0, zorder=3)
        t = tests[(tests["signal"] == "dff") & (tests["period"] == "task - gray") & (tests["measure"] == "r_speed")
                  & (tests["subject"] == sub)].iloc[0]
        bracket(ax, 0.05, 0.95, 0.78, 0.025, contrast_label(t))
        zero_line(ax)
        ax.set_xticks([0, 1], ["Gray\nscreen", "Images\non"])
        ax.set_xlim(-0.4, 1.4)
        ax.set_ylim(-0.42, 0.92)
        ax.set_title(sub, loc="center")
    axes[0].set_ylabel("Correlation with running speed (r)")
    for ax, letter in zip(axes, "abcd"):
        panel_label(ax, letter, x=-0.12 if letter == "a" else -0.04)
    save(fig, "fig6_running")


# ---------------------------------------------------------------- Figure 4: novelty in Allen Visual Behavior
ORDERS = [("A first", "A first\n(B new)"), ("B first", "B first\n(A new)")]


def group_label(t: pd.Series) -> str:
    up = t["mean"] > 0
    k = int(t["n_pos"]) if up else int(t["n_mice"] - t["n_pos"])
    return f"{k}/{int(t['n_mice'])} {'up' if up else 'down'}\n{fmt_p(t['p'])}"


def fig4() -> None:
    mice = pd.read_csv(RESULTS / "visual_behavior_mice.csv", dtype={"mouse": str})
    tests = pd.read_csv(RESULTS / "visual_behavior_tests.csv")
    panels = [("Vip", "image_response", "Vip: image response"), ("Sst", "image_response", "Sst: image response"),
              ("Vip", "skip_excess", "Vip: skipped-image excess")]
    fig, axes = plt.subplots(1, 3, figsize=(WIDE, 2.7), gridspec_kw={"wspace": 0.5})
    for ax, (line, measure, title) in zip(axes, panels):
        vals = []
        for i, (order, _) in enumerate(ORDERS):
            v = mice[(mice["line"] == line) & (mice["measure"] == measure) & (mice["signal"] == "events")
                     & (mice["order"] == order)]["value"] * SCALE
            dots(ax, i, v, COLOR[line])
            vals.append(v)
        zero_line(ax)
        lo = min(0, min(v.min() for v in vals))
        hi = max(0, max(v.max() for v in vals))
        span = hi - lo
        for i, (order, _) in enumerate(ORDERS):
            t = tests[(tests["line"] == line) & (tests["measure"] == measure) & (tests["signal"] == "events")
                      & (tests["order"] == order)].iloc[0]
            ax.text(i, hi + span * 0.1, group_label(t), ha="center", va="bottom", fontsize=6.5, color=INK2)
        ax.set_ylim(lo - span * 0.1, hi + span * 0.5)
        ax.set_xticks(range(2), [lab for _, lab in ORDERS], fontsize=7)
        ax.set_xlim(-0.7, 1.7)
        ax.set_title(title)
    axes[0].set_ylabel("New \u2212 familiar (events, \u00d710\u207b\u00b3)")
    for ax, letter in zip(axes, "abc"):
        panel_label(ax, letter, x=-0.3)
    save(fig, "fig4_novelty")


# ---------------------------------------------------------------- Figure 7: comparisons with NEMO
def mean_band(ax, wide: pd.DataFrame, x, color: str, ls="-", label: str | None = None) -> None:
    m, e = wide.mean().to_numpy(), wide.apply(sem).to_numpy()
    ax.fill_between(x, m - e, m + e, color=color, alpha=0.15, lw=0)
    ax.plot(x, m, color=color, ls=ls, label=label)


def nemo_timing(ax_data, ax_model) -> None:
    """Top: Vip's familiar-image trace over one slot (data). Bottom: in NEMO's visual area, the share of the next
    image's assembly that is active at each step of the slot, before a repeated image; one line per simulated
    condition. Dark: conditions in which every image keeps its own stable assembly. Faint: all others (the images'
    assemblies overlap or merge, with a clock or with no inhibition at all, or the patterns do not repeat); in most
    of them part of the pattern stays active through the gap."""
    tr = pd.read_csv(RESULTS / "responses_traces.csv", dtype={"mouse": str})
    d = tr[(tr["signal"] == "events") & (tr["subclass"] == "Vip") & (tr["event"] == "shown")
           & (tr["stage"] == "familiar_A") & (tr["t_start"] >= -0.75) & (tr["t_start"] < 0.75)]
    wide = (d.pivot_table(index="mouse", columns="t_start", values="value") * SCALE)
    ax_data.axvspan(0, 0.25, color=SHADE, lw=0, zorder=0)
    ax_data.axvspan(0.75, 0.9, color=SHADE, lw=0, zorder=0)
    mean_band(ax_data, wide, wide.columns.to_numpy() + 0.75 + STEP / 2, COLOR["Vip"])
    ax_data.set_ylabel("Vip, data\n(\u00d710\u207b\u00b3)")
    ax_data.tick_params(labelbottom=False)
    ax_data.text(0.02, 0.95, "ramps before the next image", transform=ax_data.transAxes, fontsize=6.5, color=INK2,
                 va="top")

    key = ["family", "clock", "route", "schedule", "noise", "beta", "gain", "pool", "gray"]
    families = ["stimulus_only", "clock", "weak_clock"]            # the visual area without and with a clock input
    gap = pd.read_csv(RESULTS / "nemo_gap.csv")
    g = gap[(gap["area"] == "v1") & (gap["kind"] == "steady") & gap["family"].isin(families)
            & (gap["route"] == "v1") & (gap["clock"] != "none")    # "none" repeats the stimulus-only runs
            & ~gap["schedule"].str.endswith("gate")].copy()        # gated schedules silence the area in the gap
    runs = pd.read_csv(RESULTS / "nemo_runs.csv")
    runs = runs[runs["family"].isin(families) & (runs["measure"] == "v1_image_asm_pairwise_overlap")].copy()
    for table in (g, runs):
        table["pool"] = table["pool"].astype(float)
        table["gray"] = table["gray"].astype(str) == "True"
    shared = runs.groupby(key)["value"].mean().rename("shared").reset_index()   # 0: an assembly per image; 1: merged
    g = g.merge(shared, on=key, how="left", validate="many_to_one")
    ax_model.axvspan(0, 0.25, color=SHADE, lw=0, zorder=0)
    ax_model.axvspan(0.75, 0.9, color=SHADE, lw=0, zorder=0)
    n = n_own = 0
    for _, c in g.groupby(key, sort=False):
        c = c.sort_values("step")
        own = c["shared"].iloc[0] < 0.1 and c.loc[c["step"].between(6, 11), "mean"].mean() > 0.9
        ax_model.plot(c["t_s"], c["mean"], color=INK2 if own else MUTED, lw=1.1 if own else 0.5,
                      alpha=1.0 if own else 0.4, zorder=3 if own else 2)
        n, n_own = n + 1, n_own + own
    ax_model.set_ylabel("NEMO, overlap\nwith next image")
    ax_model.set_ylim(-0.05, 1.5)
    ax_model.set_yticks([0, 0.5, 1])
    ax_model.set_xlabel("Time from image onset (s)")
    ax_model.text(0.98, 0.97, f"{n} conditions; none rises before the next image\n"
                  f"dark ({n_own}): each image keeps its own assembly", transform=ax_model.transAxes,
                  fontsize=6.5, color=INK2, va="top", ha="right", linespacing=1.25)
    for ax in (ax_data, ax_model):
        ax.set_xlim(0, 0.9)
        ax.set_xticks([0, 0.25, 0.5, 0.75])
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))


def fig7() -> None:
    vb = pd.read_csv(RESULTS / "visual_behavior_mice.csv", dtype={"mouse": str})
    curves = pd.read_csv(RESULTS / "patterns_curves.csv", dtype={"mouse": str})
    timing = (RESULTS / "nemo_gap.csv").exists()
    fig = plt.figure(figsize=(WIDE, 5.4 if timing else 2.7))
    gs = fig.add_gridspec(2 if timing else 1, 2 if timing else 3, hspace=0.62, wspace=0.34 if timing else 0.62)
    cells = [gs[0, 0], gs[0, 1], gs[1, 0], gs[1, 1]] if timing else [gs[0, 0], gs[0, 1], gs[0, 2]]

    # (a) cap on active cells: excitatory active fraction, new / familiar images
    ax = fig.add_subplot(cells[0])
    for i, (order, lab) in enumerate(ORDERS):
        v = vb[(vb["line"] == "Exc") & (vb["measure"] == "active_fraction") & (vb["order"] == order)]["value"]
        dots(ax, i, v, COLOR["Exc"], width=0.4, log=True)
    ax.set_yscale("log")
    ax.axhline(1, color=AXIS, lw=0.8, zorder=0)
    ax.set_yticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
    ax.minorticks_off()
    ax.set_xticks(range(2), [lab for _, lab in ORDERS], fontsize=7)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel("Active excitatory cells,\nnew / familiar (fold)")
    ax.set_title("More cells respond to new images")
    axes = [ax]

    # (b) recall of the skipped image
    ax = fig.add_subplot(cells[1])
    ax.axvspan(0, 0.25, color=SHADE, lw=0, zorder=0)
    for analysis, ls in [("recall_shown", "-"), ("recall", (0, (3, 1.6)))]:
        d = curves[(curves["analysis"] == analysis) & (curves["condition"] == "familiar")]
        wide = d.pivot_table(index="mouse", columns="x", values="value")
        mean_band(ax, wide, wide.columns.to_numpy() + STEP / 2, INK2, ls)
    zero_line(ax)
    ax.set_xlim(-0.75, 0.75)
    ax.set_xticks([-0.75, 0, 0.75])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace("-", "\u2212")))
    ax.set_xlabel("Time from the expected image (s)")
    ax.set_ylabel("Decoding of that image\n(above chance)")
    ax.set_ylim(-0.1, 0.58)
    ax.text(0.3, 0.42, "image\nshown", fontsize=7, color=INK2)
    ax.text(-0.2, -0.075, "image skipped", fontsize=7, color=INK2)
    ax.set_title("No replay at skipped images")
    axes.append(ax)

    # (c) settling of new-image patterns
    ax = fig.add_subplot(cells[2])
    for cond, ls, label in [("novel", "-", "New images,\nfirst session"), ("control", (0, (3, 1.6)),
                                                                          "Images\nalready seen")]:
        d = curves[(curves["analysis"] == "settling") & (curves["signal"] == "events") & (curves["condition"] == cond)]
        wide = d.pivot_table(index="mouse", columns="bin", values="value")
        x = d.groupby("bin")["x"].mean().to_numpy()
        mean_band(ax, wide, x, INK2, ls, label)
    ax.set_xscale("log")
    ax.set_xticks([10, 30, 100, 300], ["10", "30", "100", "300"])
    ax.minorticks_off()
    ax.set_xlabel("Times the image was shown")
    ax.set_ylabel("Similarity to the next\nday's pattern (r)")
    ax.legend(loc="lower right", handlelength=2.4, fontsize=6.5)
    ax.set_title("New-image patterns settle")
    axes.append(ax)

    # (d) timing: Vip's ramp in the data, none in NEMO (two stacked axes)
    if timing:
        sub = cells[3].subgridspec(2, 1, hspace=0.15)
        ax_data, ax_model = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
        nemo_timing(ax_data, ax_model)
        ax_data.set_title("No ramp in our NEMO simulations")
        axes.append(ax_data)
    for ax, letter in zip(axes, "abcd"):
        panel_label(ax, letter, x=-0.28 if not timing else -0.2, y=1.12 if letter == "d" else 1.06)
    save(fig, "fig7_nemo")


FIGS = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig5": fig5, "fig6": fig6, "fig7": fig7}

if __name__ == "__main__":
    for name in sys.argv[1:] or FIGS:
        FIGS[name]()
