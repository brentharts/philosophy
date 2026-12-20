#!/usr/bin/env python3
"""Paper figure: superfluid-crust lag in the two-field glitch model, two regimes, with the vortex redistribution.

Reads calculations/glitch_rd_lag_*.csv, glitch_rd_pattern.csv, glitch_rd_maps.npz (models/glitch_rd.py);
writes papers/dead_stars/fig_regimes.png.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure

root = Path(__file__).resolve().parent.parent
pat = pd.read_csv(root / "calculations/glitch_rd_pattern.csv")
mp = np.load(root / "calculations/glitch_rd_maps.npz")
r, phi = mp["r"], mp["phi"]
dr, dphi = r[1] - r[0], phi[1] - phi[0]
re = np.append(r - dr / 2, r[-1] + dr / 2)
pe = np.append(phi - dphi / 2, phi[-1] + dphi / 2)
RE, PE = np.meshgrid(re, pe, indexing="ij")
X, Y = RE * np.cos(PE), RE * np.sin(PE)

figure()
plt.close(plt.gcf())
fig = plt.figure(figsize=(9.6, 6.4), dpi=150)
gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.25], hspace=0.75, wspace=0.08)
for row, (name, lab, col) in enumerate((("default", "default parameters", SERIES[0]),
                                        ("regime2", "regime II: half the exchange rate, slower diffusion of pinned vorticity", SERIES[1]))):
    ax = fig.add_subplot(gs[row, :])
    lag = pd.read_csv(root / f"calculations/glitch_rd_lag_{name}.csv")
    ax.plot(lag["t"], lag["lag"], color=col, lw=1.2)
    for _, g in pat[pat.run == name].iterrows():
        ax.axvline(g["t_start"], color=TEXT2, lw=0.8, ls=(0, (2, 2)))
    ax.set_ylabel("lag Ω$_s$ − Ω$_c$")
    ax.set_title(lab, loc="left", fontsize=9.5, fontweight="bold")
    ax.set_xlim(0, 1500); ax.tick_params(length=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(True, color="#ececec", lw=0.8)
    if row == 1:
        ax.set_xlabel("time (1/Ω$_0$)")
d0 = pat[pat.run == "default"].reset_index()
for k in range(4):
    ax = fig.add_subplot(gs[2, k])
    dw = mp[f"dw{k+1}"]
    v = np.abs(dw).max()
    ax.pcolormesh(X, Y, dw, cmap="RdBu_r", norm=TwoSlopeNorm(0, -v, v), shading="flat", rasterized=True)
    ax.set_aspect("equal"); ax.set_axis_off()
    ax.set_title(f"glitch {k+1}: C$_J$ = {d0.loc[k, 'C_J']:.2f}\n{100*d0.loc[k, 'f_unpinned']:.0f}% unpinned",
                 fontsize=8.5)
fig.text(0.5, 0.015, "change in vortex density across each default glitch: red, vortices arrive; blue, vortices leave",
         ha="center", fontsize=8.5, color=TEXT2)
out = root / "papers/dead_stars/fig_regimes.png"; fig.savefig(out, bbox_inches="tight"); print("wrote", out.relative_to(root))
