"""Matplotlib figures for the book. Needs the ``book`` extra."""

import matplotlib.pyplot as plt
import numpy as np

INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE = "#257de0", "#f47230"


def style(ax, title, xlabel, ylabel=""):
    ax.set_title(title, loc="left", color=INK, fontsize=12, fontweight="bold", pad=10)
    ax.set_xlabel(xlabel, color=MUTED)
    ax.set_ylabel(ylabel, color=MUTED)
    ax.tick_params(colors=MUTED, length=0)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    return ax


def fit_figure(r, title, xlabel="Muon-pair mass (GeV)", labels=()):
    """Data with Poisson errors, fitted model and background. ``labels``: (x, text) pairs."""
    fig, ax = plt.subplots(figsize=(8, 4.4), dpi=110)
    x = 0.5 * (r.edges[1:] + r.edges[:-1])
    width = 1000 * (r.edges[1] - r.edges[0])
    ax.errorbar(
        x, r.counts, np.sqrt(r.counts), fmt="o", ms=3.2, lw=0.8, color=INK, label="CMS data"
    )
    ax.plot(x, r.model, color=BLUE, lw=2, label="Fit")
    ax.plot(x, r.background, color=ORANGE, lw=2, ls="--", label="Background")
    style(ax, title, xlabel, f"Events per {width:.0f} MeV")
    ax.set_ylim(0, 1.12 * r.counts.max() + np.sqrt(r.counts.max()))
    for xpos, text in labels:
        top = r.counts[np.abs(x - xpos) < 4 * width / 1000].max()
        y = top + np.sqrt(top) + 0.03 * r.counts.max()
        ax.text(xpos, y, text, ha="center", color=INK)
    ax.legend(frameon=False, labelcolor=INK)
    fig.tight_layout()
    return fig


def threshold_figure(pentaquarks, averages):
    """Measured mass minus the mass of the nearest baryon-meson pair."""
    fig, ax = plt.subplots(figsize=(8, 3.6), dpi=110)
    for i, (p, a) in enumerate(zip(pentaquarks, averages, strict=True)):
        d = a.mean - p.threshold
        if len(p.measurements) == 1:
            err = [[p.measurements[0].dn], [p.measurements[0].up]]
        else:
            err = a.error
        ax.errorbar(d, i, xerr=err, fmt="o", ms=8, lw=2, color=BLUE)
    style(
        ax, "Five pentaquarks, measured from their nearest threshold", "Mass minus threshold (MeV)"
    )
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks(range(len(pentaquarks)), [p.name for p in pentaquarks], color=INK)
    ax.set_ylim(len(pentaquarks) - 0.5, -0.8)
    ax.text(0.6, -0.55, "threshold", color=MUTED, fontsize=9)
    fig.tight_layout()
    return fig
