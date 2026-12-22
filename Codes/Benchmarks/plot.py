#!/usr/bin/env python3
"""Render the two paper figures from the published single-call measurements."""
import argparse
import csv
import os
from pathlib import Path

os.environ.setdefault("SOURCE_DATE_EPOCH", "0")
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, NullLocator

ROOT = Path(__file__).resolve().parents[2]
# Match the serif/Computer Modern figures of the Poisson manuscripts.
STYLE = {
    "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 10,
    "legend.fontsize": 9, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "mathtext.fontset": "cm", "font.family": "serif",
    "font.serif": ["Computer Modern Roman"], "text.usetex": True,
    "text.latex.preamble": r"\usepackage{amsmath}",
    "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "svg.fonttype": "path", "svg.hashsalt": "prism-installed-comparison",
}
SERIES = [
    ("median", "Median", "#15568D", "-", "o"),
    ("slowest5", r"Slowest $5\%$", "#B94D24", (0, (4, 2)), "s"),
    ("slowest1", r"Slowest $1\%$", "#087A68", (0, (2, 1, 1, 1)), "^"),
]


def read(file):
    with file.open(newline="", encoding="utf-8") as stream:
        return [r for r in csv.DictReader(stream) if r["method"] == "Prism"]


def paired_times(data):
    """Compare the two measured times on identical scales, one point per setting."""
    settings = read(data / "installed.csv")
    if len({r["group"] for r in settings}) != 89 or len(settings) != 89:
        raise ValueError("expected all 89 settings, once per panel")
    special = np.array([r["generator"] in {"sd", "sdp"} for r in settings])
    rest = np.array([r["restricted"] == "1" for r in settings])
    split = ~(special | rest)
    if (sum(rest), sum(split), sum(special)) != (71, 11, 7):
        raise ValueError("check the three setting classes")
    groups = [
        (rest, "Other inputs", "#165A91", "o", 15),
        (split, "Prescribed splitting", "#BE501A", "^", 23),
        (special, "Radical sums", "#00816B", "s", 17),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(6.50, 3.45))
    fig.subplots_adjust(left=.091, right=.979, top=.904, bottom=.166, wspace=.24)
    limits = (1.e-3, 2.5e3)
    ticks = [10.**k for k in range(-3, 4)]
    labels = [r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$", r"$1$", r"$10$", r"$10^2$", r"$10^3$"]
    for ax, key, title in zip(axes, ("median", "slowest1"),
                              ("(a) Median", r"(b) Mean of the slowest $1\%$")):
        x = np.array([float(r[key + "_prism_ms"]) for r in settings])
        y = np.array([float(r[key + "_flint_ms"]) for r in settings])
        if min(x.min(), y.min()) <= limits[0] or max(x.max(), y.max()) >= limits[1]:
            raise ValueError("a setting falls outside the axes")
        ax.set(xscale="log", yscale="log", xlim=limits, ylim=limits, aspect="equal")
        ax.set_axisbelow(True)
        ax.grid(True, color="#D9DFE3", linewidth=.45)
        ax.tick_params(which="major", direction="out", pad=2.1, length=2.8)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_minor_locator(NullLocator())
            axis.set_ticks(ticks, labels=labels)
        for ratio, ls in ((1, "-"), (10, (0, (4, 2))), (100, (0, (1.3, 1.8)))):
            ax.plot([limits[0], limits[1]/ratio], [limits[0]*ratio, limits[1]],
                    color="#384957" if ratio == 1 else "#647686",
                    lw=.85, ls=ls, zorder=1)
        for mask, name, color, marker, size in groups:
            ax.scatter(x[mask], y[mask], s=size, marker=marker, color=color, label=name,
                       edgecolor="white", linewidth=.39, zorder=3, alpha=.93)
        ax.text(.803, .753, "Equal time", transform=ax.transAxes, rotation=45,
                ha="center", va="center", color="#374552", fontsize=8.3)
        ax.set_xlabel("Prism time (ms)", labelpad=3)
        ax.set_title(title, pad=6)
    axes[0].set_ylabel("FLINT time (ms)", labelpad=2)
    axes[0].legend(loc="lower right", frameon=False, fontsize=8.4, handlelength=.9,
                   handletextpad=.38, labelspacing=.25, borderaxespad=.24)
    for ratio, ls, label in ((10, (0, (4, 2)), r"$10\times$"),
                             (100, (0, (1.3, 1.8)), r"$100\times$")):
        axes[1].plot([], [], ls=ls, label=label, color="#41586C", lw=.95)
    axes[1].legend(handles=axes[1].lines[-2:], loc="lower right", frameon=False,
                   handlelength=2.2, labelspacing=.3, handletextpad=.55, borderaxespad=.4)
    return fig


def figure(data):
    settings = read(data / "installed.csv")
    losses = read(data / "losses.csv")
    if len(settings) != 89 or sum(int(x["losses"]) for x in settings) != len(losses):
        raise ValueError("unexpected comparison coverage")
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.50, 3.10))
    fig.subplots_adjust(left=.084, right=.976, bottom=.195, top=.875, wspace=.34)
    for ax in (left, right):
        ax.set_xscale("log")
        ax.xaxis.set_minor_locator(NullLocator())
        ax.grid(True, alpha=.26, linewidth=.6)
        ax.set_axisbelow(True)
        ax.tick_params(axis="both", direction="out", pad=3, length=3)

    # The value at a jump includes ties at the threshold. Place the
    # symbols on the corresponding side of the step.
    for key, title, color, line, mark in SERIES:
        speed = np.array([float(x[key + "_speedup"]) for x in settings])
        if not (np.min(speed) > .96 and np.max(speed) < 1650):
            raise ValueError("redraw threshold axes")
        thresholds = np.unique(np.r_[.96, speed, 1650.])
        counts = [int(np.sum(speed >= s)) for s in thresholds]
        left.step(thresholds, counts, where="pre", lw=1.25, color=color, ls=line)
        indices = [12, 33, 52, 66, 76, 82]
        level = thresholds[indices]
        left.plot(level, [counts[i] for i in indices], ls="none", marker=mark,
                  color=color, ms=3.4, mec="white", mew=.35)
        left.plot([], [], ls=line, color=color, marker=mark, ms=3.6, lw=1.15, label=title)
    left.set_xlim(.96, 1650)
    left.set_ylim(-2, 93)
    left.set_yticks([0, 20, 40, 60, 80])
    left.xaxis.set_major_locator(FixedLocator([1, 3, 10, 30, 100, 300, 1000]))
    left.set_xticklabels([r"$1$", r"$3$", r"$10$", r"$30$", r"$100$", r"$300$", r"$10^3$"])
    left.set_title(r"(a) Speedups by setting", pad=6)
    left.set_xlabel(r"Speedup threshold $s$")
    left.set_ylabel(r"Number of settings")
    left.legend(loc="upper right", frameon=False, handlelength=1.7, handletextpad=.55,
                borderaxespad=.35, labelspacing=.34)

    delta = np.array([int(x["extra_ns"]) for x in losses])
    base = np.array([int(x["flint_ns"]) for x in losses])
    if min(delta) <= 0 or min(base) <= 0:
        raise ValueError("nonpositive timing or excess")
    # With logarithmic scales neither the very small differences nor
    # the large relative excesses on very short calls need clipping.
    relative = 100 * delta / base
    right.set_yscale("log")
    right.yaxis.set_minor_locator(NullLocator())
    for axis, set_lim, values, ref in ((right.xaxis, right.set_xlim, delta / 1000, 1000),
                                       (right.yaxis, right.set_ylim, relative, 100)):
        lo = min(values.min(), ref) / 1.35
        hi = max(values.max(), ref) * 1.55
        powers = range(int(np.ceil(np.log10(lo))), int(np.floor(np.log10(hi))) + 1)
        set_lim(lo, hi)
        axis.set_major_locator(FixedLocator([10.**k for k in powers]))
        axis.set_ticklabels([rf"$10^{{{k}}}$" if k not in (0, 1) else f"{10**k}"
                             for k in powers])
    right.axvline(1000, lw=.85, color=".45", ls="--")
    right.axhline(100, lw=.85, color=".45", ls="--")
    right.scatter(delta / 1000, relative, marker="o", s=14, facecolor="#226898",
                  edgecolor="white", linewidth=.37, alpha=.86, zorder=3)
    right.set_title(r"(b) Slower calls to Prism", pad=6)
    right.set_xlabel(r"Excess time $(\mu\mathrm{s})$")
    right.set_ylabel(r"Relative excess $(\%)$")
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT / "Report/data")
    p.add_argument("--out", type=Path, default=ROOT / "Paper/figures")
    p.add_argument("--png", type=Path, help="PNG file for the threshold plot, with the time comparison alongside it")
    a = p.parse_args()
    with plt.rc_context(STYLE):
        a.out.mkdir(exist_ok=True, parents=True)
        if a.png:
            a.png.parent.mkdir(exist_ok=True, parents=True)
        for name, draw in [("prism-times", paired_times), ("prism", figure)]:
            fig = draw(a.data)
            fig.canvas.draw()
            if not all(t.get_usetex() for t in fig.findobj(mpl.text.Text) if t.get_text()):
                raise ValueError("all text must be set by LaTeX")
            fig.savefig(a.out / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
            if a.png:
                target = a.png if name == "prism" else a.png.with_name(a.png.stem + "-times.png")
                fig.savefig(target, dpi=400)
            plt.close(fig)


if __name__ == "__main__":
    main()
