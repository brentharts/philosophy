#!/usr/bin/env python3
"""Paper figure: Diosi-Penrose reduction times from the end of inflation to the present (Table 1 as a ladder).

Values from models/census_or.py, models/glitch_or.py and models/glitch_rd.py; writes papers/dead_stars/fig_ladder.png.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure

root = Path(__file__).resolve().parent.parent
yr = 3.15576e7
tau = pd.read_csv(root / "calculations/glitch_rd_tau.csv")
star = tau[tau.R_m == 1.2e4]["tau_total"]
# (label, tau at a = 1 fm, tau at a = 0.54 A or None when the same, colour)
rows = [
    ("end of inflation: Zizzi's register at step 10⁹", 5.4e-35, None, 4),
    ("a Vela glitch against no glitch (simulated, scaled)", (star.min(), star.max()), None, 1),
    ("1 nm of strange matter displaced by 1 pm", 1.1e-9, None, 3),
    ("Orch OR: 2×10¹⁰ tubulins", 0.025, None, 6),
    ("270 m of one vortex hopping one pinning site", 0.025, 2.8e5, 0),
    ("70 nm dust grain displaced as a whole", 5.75e4, 3.11e9, 2),
    ("zero-point breathing mode of the nugget", 17 * yr, None, 3),
    ("1 nm of vortex: one tunnelling hop", 210 * yr, 2.4e9 * yr, 0),
    ("one nucleon separated from its copy", 3.2e7 * yr, 1.7e12 * yr, 5),
]
fig, ax = figure(w=8.4, h=4.6)
for y, (lab, t1, t2, ci) in enumerate(rows[::-1]):
    col = SERIES[ci]
    if isinstance(t1, tuple):
        ax.plot(t1, [y, y], color=col, lw=6, solid_capstyle="round")
        x0 = t1[1]
    else:
        ax.plot([t1], [y], "o", color=col, ms=8, zorder=3)
        x0 = t1
    if t2 is not None:
        ax.plot([t1, t2], [y, y], color=col, lw=1.2, ls=(0, (2, 2)))
        ax.plot([t2], [y], "o", mfc="white", mec=col, mew=2, ms=8, zorder=3)
        x0 = t2
    ax.text(x0 * 30, y, lab, va="center", fontsize=8.5, color=TEXT)
for x, lab in ((5.39e-44, "Planck time"), (0.025, "25 ms"), (4.35e17, "age of the universe")):
    ax.axvline(x, color="#cfcfcf", lw=1, zorder=0)
    ax.text(x, len(rows) - 0.35, lab, ha="center", fontsize=8, color=TEXT2)
ax.set_xscale("log"); ax.set_xlim(1e-45, 1e40); ax.set_ylim(-0.7, len(rows) - 0.1)
ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_xlabel("Diósi–Penrose reduction time ħ/E$_G$ (s)")
ax.set_title("From before the hot Big Bang to the dead stars", loc="left", fontweight="bold")
ax.plot([], [], "o", color=TEXT2, label="a = 1 fm, or independent of a")
ax.plot([], [], "o", mfc="white", mec=TEXT2, mew=2, label="a = 0.54 Å")
ax.legend(frameon=False, fontsize=8, loc="upper right")
fig.tight_layout()
out = root / "papers/dead_stars/fig_ladder.png"; fig.savefig(out); print("wrote", out.relative_to(root))
