#!/usr/bin/env python3
"""What an X-ray reads of a register: boundary bits against area, and Porod's tail against the perimeter.

Reads calculations/tile_register_outline.csv and tile_register_porod.csv (from models/tile_register.py); tilings chapter.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure, save

root = __file__.rsplit("/figures/", 1)[0]
o = pd.read_csv(root + "/calculations/tile_register_outline.csv")
pr = pd.read_csv(root + "/calculations/tile_register_porod.csv")

fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.3), dpi=150)
figure()  # style only
plt.close(plt.gcf())
fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.3), dpi=150)
for a in (ax, bx):
    a.tick_params(length=0)

t = o["tiles"].astype(float).values
bits = o["boundary_bits"].values / np.log(2)
m = ~np.isnan(t)
D = np.log(2 + 5**0.5) / np.log((4 + 15**0.5) ** 0.5)
x = np.logspace(0, 4.7, 50)
ax.plot(x, bits[m][3] * (x / t[m][3]) ** 1.0, color=TEXT2, lw=1, ls=(0, (1, 2)))
ax.plot(x, bits[m][3] * (x / t[m][3]) ** 0.5, color=TEXT2, lw=1, ls=(0, (1, 2)))
ax.plot(x, bits[m][3] * (x / t[m][3]) ** (D / 2), color=SERIES[0], lw=1.2, ls=(0, (4, 2)))
ax.plot(t[m], bits[m], "o", color=SERIES[0], mfc="white", mew=2, ms=7)
for lv, tt, bb in zip(o["level"][m], t[m], bits[m]):
    ax.annotate(f"level {lv}", (tt, bb), xytext=(6, -11), textcoords="offset points", fontsize=8, color=TEXT2)
ax.text(2.2e3, 3.5e4, "volume law, slope 1", fontsize=8.5, color=TEXT2, rotation=37)
ax.text(2.2e3, 2.6e2, "area law of a smooth boundary, slope ½", fontsize=8.5, color=TEXT2, rotation=20)
ax.text(2.5e2, 8, f"boundary bits of the Spectre patch:\nslope D/2 = {D/2:.3f}, D = ln(2+√5)/ln√(4+√15)", fontsize=8.5, color=SERIES[0])
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(0.7, 1e5); ax.set_ylim(5, 1e5)
ax.set_xlabel("tiles in the patch"); ax.set_ylabel("free bits under the Gauss law, B − 1")
ax.set_title("Readable bits grow as (area)^0.70", loc="left", fontweight="bold")

def run(y, w=21):
    return pd.Series(y).rolling(w, center=True, min_periods=5).mean().values
bx.plot(pr["k"], pr["straight"], color=SERIES[0], lw=0.8, alpha=0.45)
bx.plot(pr["k"], pr["curved"], color=SERIES[1], lw=0.8, alpha=0.45)
bx.plot(pr["k"], run(pr["straight"]), color=SERIES[0], lw=2.2, label="straight tile, k³⟨|F|²⟩ (running mean)")
bx.plot(pr["k"], run(pr["curved"]), color=SERIES[1], lw=2.2, label="curved tile")
bx.axhline(2 * pr["P_straight"][0], color=SERIES[0], lw=1, ls=(0, (4, 2)))
bx.axhline(2 * pr["P_curved"][0], color=SERIES[1], lw=1, ls=(0, (4, 2)))
bx.text(44.5, 2 * pr["P_straight"][0] - 2.4, f"2P = {2*pr['P_straight'][0]:.1f} (straight)", ha="right", fontsize=8.5, color=SERIES[0], bbox=dict(fc="white", ec="none", pad=1))
bx.text(44.5, 2 * pr["P_curved"][0] + 1.0, f"2P = {2*pr['P_curved'][0]:.1f} (curved)", ha="right", fontsize=8.5, color=SERIES[1], bbox=dict(fc="white", ec="none", pad=1))
bx.set_ylim(10, 60); bx.set_xlim(4, 45)
bx.set_xlabel("|k|"); bx.set_ylabel("angular mean of k³ |F(k)|²")
bx.set_title("Porod's law: the tail is the perimeter", loc="left", fontweight="bold")
bx.legend(frameon=False, fontsize=8.5, loc="upper right")
for a in (ax, bx):
    a.grid(True, color="#e6e6e6", lw=0.8); a.spines[["top", "right"]].set_visible(False)
    for sp_ in ("left", "bottom"): a.spines[sp_].set_color("#e6e6e6")
save(fig, "tile_register.png", "models/tile_register.py with the code of github.com/brentharts/spectre-monotile-py. What an observer outside a register can read of it is its boundary.")
