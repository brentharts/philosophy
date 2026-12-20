#!/usr/bin/env python3
"""The ribbon's own unit: three growth rates in one tiling, and one bit in a window along a ribbon.

Reads calculations/ribbon_word_growth.csv and ribbon_word_windows.csv (from models/ribbon_word.py); tilings chapter.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from style import SERIES, TEXT, TEXT2, figure, save

root = __file__.rsplit("/figures/", 1)[0]
g = pd.read_csv(root + "/calculations/ribbon_word_growth.csv")
w = pd.read_csv(root + "/calculations/ribbon_word_windows.csv")

figure()
plt.close(plt.gcf())
fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.3), dpi=150)
for a in (ax, bx):
    a.tick_params(length=0)

lv = g["level"].values
lam = (4 + 15 ** 0.5) ** 0.5
series = [("Mystics of the patch, ×(4+√15) per level", g["mystics"].values, SERIES[0]),
          ("outline edges, ×(2+√5) per level", g["outline_edges"].values, SERIES[1]),
          ("longest ribbon, ×(√2+√3) per level", g["longest_chain"].values, SERIES[2])]
for i, (lab, y, c) in enumerate(series):
    m = ~np.isnan(y.astype(float))
    ax.plot(lv[m], y[m], "o-", color=c, mfc="white", mew=2, ms=6, lw=1.4)
    if i == 1:
        ax.annotate(lab, (lv[m][0], y[m][0]), xytext=(8, 5), textcoords="offset points", fontsize=8.5, color=c, ha="left", va="bottom")
    else:
        ax.annotate(lab, (lv[m][-1], y[m][-1]), xytext=(-4, 8), textcoords="offset points", fontsize=8.5, color=c, ha="right")
ax.set_yscale("log")
ax.set_xlabel("level of the supertile"); ax.set_ylabel("count")
ax.set_title("Three growth rates, three quadratic fields")
ax.text(5.55, 5, "area: 4+√15, unit of ℤ[√15]\noutline: 2+√5, unit of ℤ[√5]\nribbon: (√2+√3)² = 5+2√6, unit of ℤ[√6]\n"
        "a ribbon is a curve of dimension\nln(√2+√3)/ln√(4+√15) = 1.11", fontsize=8.5, color=TEXT2, va="bottom")
ax.set_ylim(3.5, 6e6)

bx.plot(w["L"], w["volume"], color=TEXT2, lw=1, ls=(0, (1, 2)))
bx.plot(w["L"], w["independent"], "o", color=SERIES[3], ms=3.5, mec="none", alpha=0.9)
bx.plot(w["L"], w["fibonacci"], "s", color=SERIES[0], ms=3.5, mec="none", alpha=0.9)
bx.plot(w["L"], w["ribbon"], "o", color=SERIES[2], mfc="white", mew=1.6, ms=5)
bx.axhline(0.25, color=TEXT2, lw=1, ls=(0, (4, 2)))
bx.set_xscale("log"); bx.set_yscale("log")
bx.set_xlabel("window length L (letters)"); bx.set_ylabel("variance of the number of turns")
bx.set_title("One bit in a window along a ribbon")
bx.text(1.3, 120, "independent letters, Lα(1−α)", fontsize=8.5, color=SERIES[3])
bx.text(1.3, 0.3, "bound ¼: two values, one bit", fontsize=8.5, color=TEXT2)
bx.text(1.3, 0.035, "ribbon word, 2939 letters (every L: two values)", fontsize=8.5, color=SERIES[2])
bx.text(1.3, 0.018, "Fibonacci chain", fontsize=8.5, color=SERIES[0])
bx.set_ylim(0.008, 400)

save(fig, "ribbon_word.png",
     note="models/ribbon_word.py on the results of github.com/brentharts/qwla (Stages 10h–10j): the turn sequence of a phason ribbon is a Sturmian word of slope 2 − 2√6/3.")
