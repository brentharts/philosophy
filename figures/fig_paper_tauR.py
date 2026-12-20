#!/usr/bin/env python3
"""Paper figure: reduction time of the simulated vortex redistribution, scaled to Vela, against patch size.

Reads calculations/glitch_rd_tau.csv (models/glitch_rd.py); writes papers/dead_stars/fig_tau_patch.png.
"""
from pathlib import Path
import numpy as np
import pandas as pd

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure

root = Path(__file__).resolve().parent.parent
t = pd.read_csv(root / "calculations/glitch_rd_tau.csv")
fig, ax = figure(w=7.4, h=4.6)
for kind, col, lab in (("tau_coarse", SERIES[1], "coherent redistribution (coarse-grained)"),
                       ("tau_fine", SERIES[0], "each moved core against its old place")):
    g = t.groupby("R_m")[kind]
    R = g.min().index.values
    ax.fill_between(R, g.min().values, g.max().values, color=col, alpha=0.22, lw=0)
    ax.plot(R, np.sqrt(g.min().values * g.max().values), color=col, lw=2, label=lab)
for y, lab in ((0.025, "25 ms: Orch OR"), (5.39e-44, "Planck time")):
    ax.axhline(y, color="#cfcfcf", lw=1, zorder=0)
    ax.text(5e2, y * 4, lab, fontsize=8, color=TEXT2, ha="right")
dv = 3.75e-5
ax.axvspan(1e-5, dv, color="#eeeeee", lw=0, zorder=0)
ax.text(1.15e-5, 1e-40, "below one\nvortex\nspacing", fontsize=7.5, color=TEXT2)
ax.axvline(1.2e4, color=TEXT2, lw=0.8, ls=(0, (2, 2)))
ax.text(1.2e4 / 1.4, 3e-8, "whole crust", rotation=90, fontsize=8, color=TEXT2, ha="right")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(1e-5, 3e4); ax.set_ylim(1e-46, 1e3)
ax.set_xlabel("radius of the crust patch considered, R (m)")
ax.set_ylabel("ħ/E$_G$ (s)")
ax.set_title("A simulated glitch, scaled to Vela 2016", loc="left", fontweight="bold")
ax.legend(frameon=False, fontsize=8.5, loc="lower left", bbox_to_anchor=(0.06, 0.12))
fig.tight_layout()
out = root / "papers/dead_stars/fig_tau_patch.png"; fig.savefig(out); print("wrote", out.relative_to(root))
