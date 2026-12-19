#!/usr/bin/env python3
"""The folds of the form factor: the 'brain' in the diffraction of one Spectre tile, and the statistics of its zeros.

Reads calculations/tile_register_field.npz, _vortices.csv and _spacing.csv (from models/tile_register.py).
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure, save

root = __file__.rsplit("/figures/", 1)[0]
z = np.load(root + "/calculations/tile_register_field.npz")
v = pd.read_csv(root + "/calculations/tile_register_vortices.csv")
s = pd.read_csv(root + "/calculations/tile_register_spacing.csv")
axis, logI = z["axis"], z["logI"]

fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.6), dpi=150, gridspec_kw=dict(width_ratios=[1.05, 1]))
im = ax.imshow(logI, extent=(axis[0], axis[-1], axis[0], axis[-1]), origin="lower", cmap="magma", vmin=-4, vmax=1.5)
plus, minus = v[v["charge"] > 0], v[v["charge"] < 0]
ax.plot(plus["kx"], plus["ky"], "o", ms=3.2, color="#5ad1ff", mec="white", mew=0.4, label="zero of F, charge +1")
ax.plot(minus["kx"], minus["ky"], "o", ms=3.2, color="#b8ff5a", mec="white", mew=0.4, label="charge −1")
ax.set_xlabel("k_x"); ax.set_ylabel("k_y")
ax.set_title("log |F(k)|² of one Spectre tile, and its zeros", loc="left", fontweight="bold")
ax.legend(frameon=False, fontsize=8, loc="lower left", labelcolor="white")
ax.tick_params(length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02); cb.set_label("log₁₀ |F|²", fontsize=8.5); cb.ax.tick_params(length=0, labelsize=8)

w = s["s"][1] - s["s"][0]
bx.bar(s["s"] - w / 4, s["same_sign"], width=w / 2, color=SERIES[0], alpha=0.9, label="nearest of the same charge")
bx.bar(s["s"] + w / 4, s["opposite_sign"], width=w / 2, color=SERIES[1], alpha=0.9, label="nearest of the opposite charge")
xs = np.linspace(0, 3, 200)
bx.plot(xs, (np.pi / 2) * xs * np.exp(-np.pi * xs**2 / 4), color=TEXT, lw=1.4, ls=(0, (4, 2)), label="Poisson process in the plane")
bx.set_xlabel("nearest-neighbour spacing, unit mean"); bx.set_ylabel("density")
bx.set_title("Same charges repel, opposite charges pair", loc="left", fontweight="bold")
bx.legend(frameon=False, fontsize=8.5)
bx.set_xlim(0, 3); bx.set_ylim(0, 2.4)
bx.grid(True, color="#e6e6e6", lw=0.8); bx.spines[["top", "right"]].set_visible(False); bx.tick_params(length=0)
for sp_ in ("left", "bottom"): bx.spines[sp_].set_color("#e6e6e6")
save(fig, "tile_vortices.png", "models/tile_register.py. The folds are valleys between isolated zeros of an entire function; the resemblance to a cortex is a resemblance, the repulsion is computed.")
