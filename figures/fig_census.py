#!/usr/bin/env python3
"""The census of objective reduction: reductions per second by population, against every human brain.

Reads calculations/census_populations.csv (from models/census_or.py); see chapter 'Where It Is Happening Now'.
"""
import numpy as np
import pandas as pd

import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure, save

d = pd.read_csv(__file__.rsplit("/figures/", 1)[0] + "/calculations/census_populations.csv")
human = float(d.loc[d["population"].str.startswith("all human"), "total"].iloc[0])

rows = [  # (label, csv key, colour index, hatch)
    ("all human\nbrains", "all human brains, 40 Hz", 0, None),
    ("neutron stars\n1 hop in 10⁶", "neutron stars, one vortex hop in 10^6 a reduction", 1, "//"),
    ("neutron stars\nevery hop", "neutron stars, every vortex hop a reduction", 1, None),
    ("cold grains\na = 0.54 Å", "dark-cloud carbon grains, a = 0.54 A", 2, "//"),
    ("cold grains\na = 1 fm", "dark-cloud carbon grains, a = 1 fm", 2, None),
    ("CFL nuggets\n(if stable)", "0.1 nm CFL nuggets, if strange matter is stable", 3, "//"),
    ("closure chapter's\nmind (fiction)", "the closure chapter's mind: 10^14 patches at 10^21 Hz", 6, None),
]
fig, ax = figure(w=8.4, h=4.8)
xs = np.arange(len(rows))
for x, (label, key, ci, hatch) in zip(xs, rows):
    tot = float(d.loc[d["population"] == key, "total"].iloc[0])
    ax.bar(x, tot, width=0.68, color=SERIES[ci], alpha=0.55 if hatch else 0.95, hatch=hatch, edgecolor=SERIES[ci], linewidth=1.2)
    exp = int(np.floor(np.log10(tot)))
    ax.text(x, tot * 2.2, f"10$^{{{exp}}}$", ha="center", va="bottom", fontsize=9, color=TEXT)
ax.set_yscale("log")
ax.set_ylim(1e10, 1e63)
ax.set_xticks(xs)
ax.set_xticklabels([r[0] for r in rows], fontsize=8)
ax.axhline(human, color=TEXT2, lw=1, ls=(0, (3, 3)))
ax.text(0.5, human * 3.0e3, "humanity: 3×10¹¹ per second", fontsize=8.5, color=TEXT2, ha="left")
ax.set_ylabel("reductions per second, observable universe")
ax.set_title("Where objective reduction is happening now")
save(fig, "census.png", "Hatched bars: the reading less favourable to the population. models/census_or.py; the nuggets exist only if strange matter is stable.")
