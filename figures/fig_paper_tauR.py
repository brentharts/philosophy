#!/usr/bin/env python3
"""Paper figure: the simulated glitch scaled to Vela, from a patch to the whole crust, and how robust the whole-crust
time is.

Reads calculations/glitch_rd_tau.csv (models/glitch_rd.py) and calculations/glitch_bridge_*.csv
(models/glitch_bridge.py); writes papers/dead_stars/fig_tau_patch.png.
"""
from pathlib import Path
import sys as _sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

_sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import GRID, SERIES, TEXT, TEXT2, figure  # noqa: E402

root = Path(__file__).resolve().parent.parent
calc = root / "calculations"
old = pd.read_csv(calc / "glitch_rd_tau.csv")
emb = pd.read_csv(calc / "glitch_bridge_embedded.csv")
runs = pd.read_csv(calc / "glitch_bridge_runs.csv")
merge = pd.read_csv(calc / "glitch_bridge_merge.csv")

fig, _ = figure(w=11.0, h=4.6)
fig.clf()
ax = fig.add_axes([0.07, 0.13, 0.50, 0.77])
bx = fig.add_axes([0.73, 0.13, 0.25, 0.77])
for a in (ax, bx):
    a.tick_params(length=0)

# (a) patch size ------------------------------------------------------------------------------------
g = emb.groupby("rho_m")
R = g.size().index.values
for col, c, lab in (("tau_coherent_peak", SERIES[1], "coherent, embedded (densest cell to rms)"),):
    lo = np.minimum(g["tau_coherent_peak"].min(), g["tau_coherent_rms"].min())
    hi = np.maximum(g["tau_coherent_peak"].max(), g["tau_coherent_rms"].max())
    ax.fill_between(R, lo, hi, color=c, alpha=0.25, lw=0)
    ax.plot(R, np.sqrt(lo * hi), color=c, lw=2, label=lab)
ax.plot(R, g["tau_per_core"].mean(), color=SERIES[0], lw=2, label="per core: every vortex moved past its spacing")
s = old[old.reservoir == "I_s/I = 1.4%"].groupby("R_m")["tau_coarse"]
ax.plot(s.median().index, s.median().values, color=TEXT2, lw=1.2, ls=(0, (4, 3)),
        label="self-similar: the whole pattern shrunk into the patch")
star = runs[(runs.run == "64x128") & (runs.geometry == "slab")]
ax.errorbar([1.2e4], [np.sqrt(star.tau.min() * star.tau.max())],
            yerr=[[np.sqrt(star.tau.min() * star.tau.max()) - star.tau.min()],
                  [star.tau.max() - np.sqrt(star.tau.min() * star.tau.max())]],
            fmt="o", color=SERIES[1], ms=5, capsize=3)
ax.text(1.2e4 / 1.6, star.tau.max() * 30, "whole\ncrust", fontsize=8, color=TEXT2, ha="right")
cell = 2 * 12e3 / 64
ax.axvspan(cell / 2, 1.2e4 / 1.2, color="#f3f3f3", lw=0, zorder=0)
ax.text(cell / 1.6, 1e-2, "resolved by\nthe model", fontsize=7.5, color=TEXT2)
for y, lab in ((0.025, "25 ms: Orch OR"), (5.39e-44, "Planck time")):
    ax.axhline(y, color="#cfcfcf", lw=1, zorder=0)
    ax.text(1.5e2, y * 4, lab, fontsize=8, color=TEXT2, ha="right")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(1e-4, 3e4); ax.set_ylim(1e-46, 1e3)
ax.set_xlabel("radius of the crust patch considered (m)")
ax.set_ylabel("ħ/E$_G$ (s)")
ax.set_title("(a) A simulated glitch, scaled to Vela 2016", loc="left", fontweight="bold", fontsize=11)
ax.legend(frameon=False, fontsize=8, loc="lower left")

# (b) robustness of the whole-crust time ------------------------------------------------------------
rows = []
sl = runs[runs.geometry == "slab"]
for lab, sub in (("64×128 (paper)", sl[sl.run == "64x128"]),
                 ("64×128, other seed", sl[sl.run == "64x128, seed 7"]),
                 ("32×64", sl[sl.run == "32x64"]),
                 ("128×256", sl[sl.run == "128x256"]),
                 ("crust shell, not slab", runs[(runs.run == "64x128") & (runs.geometry == "shell")])):
    if len(sub):
        rows.append((lab, sub.tau.min(), sub.tau.max(), SERIES[1] if "paper" in lab else SERIES[0]))
for fr, sub in merge.groupby("fr"):
    rows.append((f"cells merged {fr}×{2 * fr}", sub.tau.min(), sub.tau.max(), SERIES[2]))
for i, (lab, lo, hi, c) in enumerate(rows[::-1]):
    bx.plot([lo, hi], [i, i], color=c, lw=5, solid_capstyle="butt")
bx.set_yticks(range(len(rows)))
bx.set_yticklabels([r[0] for r in rows[::-1]], fontsize=8)
bx.set_xscale("log")
bx.set_xlim(1e-30, 1e-25)
bx.grid(axis="y", visible=False)
bx.set_xlabel("ħ/E$_G$ of the whole crust (s)")
bx.set_title("(b) Grid, seed, geometry", loc="left", fontweight="bold", fontsize=11)

out = root / "papers/dead_stars/fig_tau_patch.png"
fig.savefig(out)
print("wrote", out.relative_to(root))
