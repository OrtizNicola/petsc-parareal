"""Plot the output of compare.sh.

Usage: python3 plot_results.py results/shaheen_np64.txt [figures]
"""

import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

log = Path(sys.argv[1]).read_text()
outdir = Path(sys.argv[2] if len(sys.argv) > 2 else "figures")
outdir.mkdir(exist_ok=True)

rp = [float(x) for x in re.findall(r"residual norm (\S+)", log)]
rb = [float(x) for x in re.findall(r"\|\| r_\d+ \|\| = (\S+),", log)]
nsteps = re.search(r"Begin simulation, (\d+) time steps", log)
errs = {}
for a, b, v in re.findall(r"\|(\w+)\s*- (\w+)\| / \|serial\| = (\S+)", log):
    errs[f"{a} vs {b}"] = float(v)

BLUE, ORANGE = "#2a78d6", "#eb6834"
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "font.size": 11,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
})
title = "1D heat equation, " + (f"{nsteps.group(1)} fine steps" if nsteps else "")

# 1. Convergence history
fig, ax = plt.subplots(figsize=(7, 4.2))
ax.semilogy(range(len(rb)), rb, color=ORANGE, lw=2, label="XBraid (2 levels, F-relaxation)")
ax.semilogy(range(len(rp)), rp, ls="none", marker="o", ms=8, mfc="none", mew=2, color=BLUE, label="PETSc Parareal (ex54)")
ax.axhline(1e-10, color=INK2, lw=1, ls="--")
ax.text(0, 6e-11, "tol = 1e-10", ha="left", va="top", color=INK2, fontsize=10)
ax.set_xlabel("Parareal iteration")
ax.set_ylabel("residual norm")
ax.set_title(f"Convergence: PETSc vs XBraid\n{title}", loc="left", fontsize=12)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(outdir / "convergence.png", dpi=160)

# 2. Final solution differences
labels = list(errs)
vals = [errs[k] for k in labels]
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.set_xscale("log")
ax.set_xlim(1e-16, 1e-8)
y = range(len(labels))
ax.hlines(y, 1e-16, vals, color=GRID, lw=2, zorder=1)
ax.scatter(vals, y, s=90, c=BLUE, edgecolors=SURFACE, linewidths=2, zorder=3)
for yi, v in zip(y, vals):
    ax.text(v * 1.8, yi, f"{v:.1e}", va="center", color=INK, fontsize=10)
ax.axvline(2.2e-16, color=INK2, lw=1, ls=":")
ax.text(2.6e-16, len(labels) - 0.55, "machine eps", color=INK2, fontsize=9, va="center")
ax.set_yticks(list(y), labels)
ax.set_xlim(1e-16, 1e-8)
ax.set_ylim(-0.6, len(labels) - 0.3)
ax.invert_yaxis()
ax.grid(axis="y", visible=False)
ax.set_xlabel("relative difference at final time,  |u - v| / |u_serial|")
ax.set_title("Final solution vs serial fine solve", loc="left", fontsize=12)
fig.tight_layout()
fig.savefig(outdir / "final_error.png", dpi=160)
print("wrote", outdir / "convergence.png", outdir / "final_error.png")
