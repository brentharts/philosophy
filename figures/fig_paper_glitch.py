#!/usr/bin/env python3
"""Paper figure: Diosi-Penrose reduction time against the length of vortex line displaced coherently.

Reads calculations/glitch_or_tau.csv and glitch_or_marks.csv (models/glitch_or.py); writes papers/dead_stars/fig_glitch.png.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure

root = Path(__file__).resolve().parent.parent
t = pd.read_csv(root / "calculations/glitch_or_tau.csv")
m = pd.read_csv(root / "calculations/glitch_or_marks.csv").iloc[0]
L = t["L_m"].values

fig, ax = figure(w=7.6, h=5.0)
# horizontal references
refs = [(m["t_P"], "Planck time"), (m["t_hop"], "one vortex crosses one pinning site"),
        (m["t_gamma"], "25 ms: the gamma period of Orch OR"), (m["t_rise"], "12.6 s: Vela glitch rise, upper limit"),
        (4.35e17, "age of the universe")]
for y, lab in refs:
    ax.axhline(y, color="#d9d9d9", lw=1, zorder=0)
    below = lab.startswith("25 ms") or lab.startswith("Planck")
    ax.text(5e16 if lab.startswith("Planck") else 2e21, y / 2.2 if below else y * 1.8, lab, ha="right",
            va="top" if below else "bottom", fontsize=8, color=TEXT2)
# bands
specs = [("hop_a = 1 fm", SERIES[0], "one site hop (50 fm), a = 1 fm"),
         ("hop_a = 0.54 A", SERIES[3], "one site hop, a = 0.54 Å"),
         ("glitch_a = 1 fm", SERIES[1], "array moved past its spacing (glitch), either a")]
for key, col, lab in specs:
    ax.fill_between(L, t[f"{key}_hi"], t[f"{key}_lo"], color=col, alpha=0.18, lw=0)
    ax.plot(L, t[f"{key}_mid"], color=col, lw=2, label=lab)
# glitch range and the gamma length
ax.axvspan(m["L_glitch_lo"], m["L_glitch_hi"], color=SERIES[1], alpha=0.08, lw=0)
ax.text(np.sqrt(m["L_glitch_lo"] * m["L_glitch_hi"]), 1e-32, "line moved in a\nVela glitch", ha="center", fontsize=8.5, color=SERIES[1])
ax.plot([m["L_gamma"]], [m["t_gamma"]], "o", ms=7, mfc="white", mew=2, color=SERIES[0], zorder=5)
ax.annotate(f"{round(m['L_gamma'], -1):.0f} m of one vortex", (m["L_gamma"], m["t_gamma"]), xytext=(-8, -22), textcoords="offset points",
            ha="right", fontsize=8.5, color=SERIES[0])
ax.plot([1e-9], [np.interp(np.log10(1e-9), np.log10(L), t["hop_a = 1 fm_mid"])], "o", ms=6, color=SERIES[0], zorder=5)
ax.annotate("1 nm: one tunnelling event", (1e-9, np.interp(np.log10(1e-9), np.log10(L), t["hop_a = 1 fm_mid"])),
            xytext=(8, 4), textcoords="offset points", fontsize=8.5, color=SERIES[0])
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(1e-12, 3e21); ax.set_ylim(1e-46, 1e26)
ax.set_xlabel("length of vortex line displaced coherently (m)")
ax.set_ylabel("Diósi–Penrose reduction time ħ/E$_G$ (s)")
ax.legend(frameon=False, fontsize=8.5, loc="lower left")
ax.set_title("When gravity could decide a vortex's position", loc="left", fontweight="bold")
fig.tight_layout()
out = root / "papers/dead_stars/fig_glitch.png"
fig.savefig(out); print("wrote", out.relative_to(root))
