#!/usr/bin/env python3
"""Paper figure: reductions per second in the observable universe against all human brains.

Reads calculations/census_populations.csv (models/census_or.py) and glitch_or_census.csv (models/glitch_or.py);
writes papers/dead_stars/fig_census.png.
"""
from pathlib import Path
import numpy as np
import pandas as pd

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure

root = Path(__file__).resolve().parent.parent
cp = pd.read_csv(root / "calculations/census_populations.csv").set_index("population")
c, c_lo, c_hi = cp["total"], cp["total_lo"], cp["total_hi"]
g = pd.read_csv(root / "calculations/glitch_or_census.csv").set_index("population")["total"]
human = g["all human brains, 40 Hz"]
rows = [("all human\nbrains, 40 Hz", human, 0, None),
        ("dead stars,\ncreep floor\na = 0.54 Å", g["dead stars, creep floor, a = 0.54 A"], 1, "//"),
        ("dead stars,\ncreep floor\na = 1 fm\n(no dynamics)", g["dead stars, creep floor, a = 1 fm"], 1, None),
        ("cold dust\ngrains\na = 0.54 Å\n(ceiling)", c["dark-cloud carbon grains, a = 0.54 A"], 2, "//"),
        ("cold dust\ngrains\na = 1 fm\n(no dynamics)", c["dark-cloud carbon grains, a = 1 fm"], 2, None),
        ("strange-matter\nnuggets\n(if stable)", c["0.1 nm CFL nuggets, if strange matter is stable"], 3, "//")]
fig, ax = figure(w=7.6, h=4.6)
for x, (lab, tot, ci, hatch) in enumerate(rows):
    ax.bar(x, tot, width=0.66, color=SERIES[ci], alpha=0.55 if hatch else 0.95, hatch=hatch, edgecolor=SERIES[ci], lw=1.2)
    key = {3: "dark-cloud carbon grains, a = 0.54 A", 4: "dark-cloud carbon grains, a = 1 fm",
           5: "0.1 nm CFL nuggets, if strange matter is stable"}.get(x)
    top = tot
    if key:
        ax.errorbar(x, tot, yerr=[[tot - c_lo[key]], [c_hi[key] - tot]], fmt="none", ecolor=TEXT2, elinewidth=1.2, capsize=4)
        top = c_hi[key]
    ax.text(x, top * 3, f"10$^{{{int(np.floor(np.log10(tot)))}}}$", ha="center", va="bottom", fontsize=9, color=TEXT)
ax.set_yscale("log"); ax.set_ylim(1e10, 1e66)
ax.set_xticks(range(len(rows))); ax.set_xticklabels([r[0] for r in rows], fontsize=8)
ax.axhline(human, color=TEXT2, lw=1, ls=(0, (3, 3)))
ax.set_ylabel("reductions per second, observable universe")
ax.set_title("Where objective reduction is happening now", loc="left", fontweight="bold")
fig.tight_layout()
out = root / "papers/dead_stars/fig_census.png"
fig.savefig(out); print("wrote", out.relative_to(root))
