#!/usr/bin/env python3
"""What an objective reduction would look like inside a neutron star, at four scales.

(a) The star, side view, to scale: a 12 km star whose inner crust (11-12 km) pins the vortex lines that thread it
    along the rotation axis. Only a few of the 3x10^17 lines are drawn.
(b) The equatorial plane during a glitch: the change in vortex density across the 2016 Vela glitch, from the
    two-field simulation (vo_vela, default parameters, glitch 1) mapped onto the star. The star in superposition of
    "glitch" and "no glitch" differs by this whole pattern, and it would reduce in ~1e-28 s.
(c) A millimetre of the crust: the vortex lattice (spacing d_v = 38 um) before and after the glitch, every line
    shifted by a fraction of the spacing. 2,200 lines, each 1 km long.
(d) 300 femtometres: the nuclei of the inner-crust lattice (spacing 50 fm) and one vortex core (xi = 10 fm) pinned on
    a nucleus, with the alternative of a creep hop to the next site. Superfluid density tanh^2(r/xi); the mass deficit
    is ~1% of it, because normal matter fills the core.

The times are computed here from models/glitch_or.py (line energy, Penrose's convention, f = 1e-2) and read from
calculations/glitch_bridge_runs.csv (whole crust). Writes figures/ns_or_scales.png and
papers/dead_stars/fig_ns_or_scales.png.

    VO_RUNS=../vo_runs python3 figures/fig_ns_or_scales.py
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Circle, ConnectionPatch, Rectangle, Wedge

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "figures"))
sys.path.insert(0, str(ROOT / "models"))
from style import GRID, SERIES, TEXT, TEXT2, figure  # noqa: E402
import glitch_or as gor  # noqa: E402

RUNS = Path(os.environ.get("VO_RUNS", ROOT.parent / "vo_runs"))
BLUE, ORANGE, GREEN = SERIES[0], SERIES[1], SERIES[2]

hbar = gor.hbar
d_v = gor.d_v(gor.Om_v)
n_v = 2 * gor.Om_v / gor.kappa
ell, xi = gor.ell, gor.xi


def tau_line(b, L, a):
    return hbar / (gor.E_per_length(b, a) * L)


def fmt_t(t):
    if t < 1e-3:
        m, e = f"{t:.0e}".split("e")
        return rf"{m}$\times10^{{{int(e)}}}$ s"
    if t < 1:
        return f"{1e3 * t:.0f} ms"
    if t < 3 * 86400:
        return f"{t / 3600:.0f} h" if t > 3600 else f"{t:.0f} s"
    if t < 3e7:
        return f"{t / 86400:.0f} days"
    return f"{t / 3.156e7:.0f} yr"


tau_hop_270 = {a: tau_line(ell, 270.0, a) for a in (1e-15, 0.54e-10)}
tau_hop_nm = {a: tau_line(ell, 1e-9, a) for a in (1e-15, 0.54e-10)}
N_mm = n_v * np.pi * (1e-3) ** 2                         # lines in a patch of radius 1 mm
tau_mm = tau_line(d_v, gor.dR, 1e-15) / N_mm
runs = pd.read_csv(ROOT / "calculations" / "glitch_bridge_runs.csv")
star = runs[(runs.run == "64x128") & (runs.geometry == "slab")]
tau_star_lo, tau_star_hi = star.tau.min(), star.tau.max()

fig, _ = figure(w=12.0, h=10.0)
fig.clf()
axA = fig.add_axes([0.04, 0.53, 0.42, 0.42])
axB = fig.add_axes([0.50, 0.53, 0.42, 0.42])
axC = fig.add_axes([0.04, 0.05, 0.42, 0.42])
axD = fig.add_axes([0.50, 0.05, 0.42, 0.42])
for ax in (axA, axB, axC, axD):
    ax.set_aspect("equal")
    ax.grid(False)
    ax.tick_params(length=0)


def title(ax, s):
    ax.set_title(s, loc="left", fontweight="bold", fontsize=11.5)


# (a) the star --------------------------------------------------------------------------------------------
R, Rin = 12.0, 11.0
axA.add_patch(Circle((0, 0), R, color="#f7e3cf", lw=0))
axA.add_patch(Circle((0, 0), Rin, color="#eef2f7", lw=0))
axA.add_patch(Circle((0, 0), R, fill=False, color=TEXT2, lw=1))
axA.add_patch(Circle((0, 0), Rin, fill=False, color=TEXT2, lw=0.6, ls=(0, (3, 2))))
for s in np.linspace(-11.85, 11.85, 33):
    zo = np.sqrt(R**2 - s**2)
    if abs(s) < Rin:
        zi = np.sqrt(Rin**2 - s**2)
        axA.plot([s, s], [-zi, zi], color="#b7c3d1", lw=0.6)
        for z0, z1 in ((zi, zo), (-zo, -zi)):
            axA.plot([s, s], [z0, z1], color=ORANGE, lw=2.2, solid_capstyle="butt")
    else:
        axA.plot([s, s], [-zo, zo], color=ORANGE, lw=2.2, solid_capstyle="butt")
axA.annotate("", xy=(0, 14.6), xytext=(0, -14.6), arrowprops=dict(arrowstyle="-|>", color=TEXT, lw=1))
axA.text(0.4, 14.2, "Ω", fontsize=12)
axA.text(-15.6, 10.6, "inner crust, 11–12 km:\nnuclei pin the vortex lines", fontsize=8.5, color="#a0521b")
axA.text(-15.6, -13.6, "core: lines run free\nthrough the superfluid", fontsize=8.5, color="#5d6d80")
axA.text(15.6, -14.9, "3×10¹⁷ vortex lines, 33 drawn", fontsize=8, color=TEXT2, ha="right")
axA.plot([11.45], [0.0], "s", ms=6, mfc="none", mec=TEXT, mew=1.2)
axA.text(10.9, 0.9, "zoom: (c), (d)", fontsize=7.5, color=TEXT2, ha="right", va="bottom")
axA.set_xlim(-16, 16); axA.set_ylim(-15.5, 15.5)
axA.set_xticks([-12, -6, 0, 6, 12]); axA.set_yticks([])
axA.set_xlabel("km")
title(axA, "(a) A neutron star, to scale")

# (b) the glitch -----------------------------------------------------------------------------------------
d = np.load(RUNS / "results" / "glitch_rd_default_nr64.npz")
st = d["snap_t"]
i0, i1 = int(np.searchsorted(st, 462.0)), int(np.searchsorted(st, 492.0))
w = lambda i: d["snap_w_pin"][i] + d["snap_w_free"][i]        # noqa: E731
dw = (w(i1) - w(i0)).astype(float)
dn = dw * gor.Om_v / gor.kappa * (gor.glitch["I_s/I = 1.4%"]["dOm_s"] / gor.Om_v) / 0.0400   # per m^2, Vela scale
r_e = np.linspace(0, 1, dw.shape[0] + 1) * R
p_e = np.linspace(0, 2 * np.pi, dw.shape[1] + 1)
P, Rr = np.meshgrid(p_e, r_e)
dn = 1e3 * dn / n_v                                            # per mille of the lattice density
lim = np.percentile(np.abs(dn), 99)
pc = axB.pcolormesh(Rr * np.cos(P), Rr * np.sin(P), dn, cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim),
                    shading="flat", rasterized=True)
axB.add_patch(Circle((0, 0), R, fill=False, color=TEXT2, lw=1))
axB.add_patch(Circle((0, 0), Rin, fill=False, color=TEXT2, lw=0.6, ls=(0, (3, 2))))
cb = fig.colorbar(pc, cax=fig.add_axes([0.925, 0.60, 0.012, 0.28]))
cb.set_label("change in vortex density (‰ of the 7×10⁸ m⁻² lattice)", fontsize=8.5)
cb.ax.tick_params(labelsize=7.5, length=0)
cb.outline.set_visible(False)
axB.text(0, -14.4, "red: vortices arrive    blue: vortices leave", ha="center", fontsize=8.5, color=TEXT2)
axB.text(0, 13.3, "|no glitch⟩ + |this pattern⟩ reduces in " + fmt_t(tau_star_lo) + " to " + fmt_t(tau_star_hi),
         fontsize=9, color=TEXT, ha="center")
axB.set_xlim(-14.5, 14.5); axB.set_ylim(-15.5, 14.8)
axB.set_xticks([-12, 0, 12]); axB.set_yticks([])
axB.set_xlabel("km (equatorial plane, seen along Ω)")
title(axB, "(b) The 2016 Vela glitch, simulated")

# (c) a millimetre --------------------------------------------------------------------------------------
rng = np.random.default_rng(3)
half = 0.22e-3
nx = int(2 * half / d_v) + 4
ii, jj = np.meshgrid(np.arange(-nx, nx), np.arange(-nx, nx))
x = (ii + 0.5 * (jj % 2)) * d_v
y = jj * d_v * np.sqrt(3) / 2
x, y = x.ravel(), y.ravel()
shift = np.array([0.42, 0.17]) * d_v
xa, ya = x + shift[0] + rng.normal(0, 0.04 * d_v, x.size), y + shift[1] + rng.normal(0, 0.04 * d_v, x.size)
inb = (np.abs(x) < half) & (np.abs(y) < half)
ina = (np.abs(xa) < half) & (np.abs(ya) < half)
k = 1e6
axC.scatter(k * x[inb], k * y[inb], s=38, color=BLUE, lw=0, label="|no glitch⟩: lines before")
axC.scatter(k * xa[ina], k * ya[ina], s=46, facecolor="none", edgecolor=ORANGE, lw=1.3, label="|glitch⟩: lines after")
axC.add_patch(Rectangle((-6, -6), 12, 12, fill=False, color=TEXT, lw=1.2))
axC.annotate("", xy=(k * shift[0] + 2, k * shift[1] + 1), xytext=(2, 1),
             arrowprops=dict(arrowstyle="-|>", color=TEXT, lw=1, shrinkA=0, shrinkB=0))
axC.legend(frameon=True, framealpha=0.92, edgecolor="none", fontsize=8.5, loc="upper left", handletextpad=0.2)
axC.text(-215, -212, "The glitch carries every line 0.1–0.6 m outward, thousands of\nspacings; what is left in any window is a shift by a fraction\n"
         "of the 38 µm spacing. A 1 mm patch holds %s lines, each\n1 km long: on its own it reduces in %s."
         % (f"{round(N_mm, -2):,.0f}", fmt_t(tau_mm)), fontsize=8.5, color=TEXT,
         bbox=dict(facecolor="white", edgecolor="none", alpha=0.92, pad=3))
axC.set_xlim(-220, 220); axC.set_ylim(-220, 220)
axC.set_xticks([-200, -100, 0, 100, 200]); axC.set_yticks([])
axC.set_xlabel("µm")
title(axC, "(c) 0.4 mm of crust, during the glitch")

# (d) 300 femtometres -----------------------------------------------------------------------------------
half_d = 80e-15
g = np.linspace(-half_d, half_d, 600)
X, Y = np.meshgrid(g, g)
here, there = np.array([0.0, 0.0]), np.array([ell, 0.0])
rho_here = np.tanh(np.hypot(X - here[0], Y - here[1]) / xi) ** 2
rho_there = np.tanh(np.hypot(X - there[0], Y - there[1]) / xi) ** 2
kf = 1e15
axD.imshow(rho_here, extent=[-80, 80, -80, 80], origin="lower", cmap="Blues_r", vmin=0, vmax=1.25, alpha=0.9)
axD.contour(kf * X, kf * Y, rho_there, levels=[0.25, 0.6], colors=[ORANGE], linewidths=[1.4, 0.9],
            linestyles=["-", (0, (3, 2))])
for i in range(-3, 4):
    for j in range(-3, 4):
        c = np.array([i * ell + (ell / 2 if j % 2 else 0), j * ell * np.sqrt(3) / 2])
        if np.all(np.abs(c) < 90e-15):
            axD.add_patch(Circle(kf * c, 6.5, color="#7a4a2b", lw=0, alpha=0.55))
axD.annotate("", xy=(kf * ell - 9, 0), xytext=(9, 0),
             arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.6, shrinkA=0, shrinkB=0))
axD.text(kf * ell / 2, 4, "hop, 50 fm", ha="center", fontsize=8.5, color=ORANGE, fontweight="bold")
axD.text(0, -17, "|pinned here⟩", ha="center", fontsize=8.5, color=BLUE, fontweight="bold")
axD.text(kf * ell, 15, "|pinned there⟩", ha="center", fontsize=8.5, color=ORANGE, fontweight="bold")
axD.text(-77, 77,
         "A creep hop along a length L of the line reduces in\n"
         "   L = 1 nm:   %s (a = 1 fm), %s yr (a = 0.54 Å)\n"
         "   L = 270 m:  %s (a = 1 fm), %s (a = 0.54 Å)"
         % (fmt_t(tau_hop_nm[1e-15]), r"2$\times10^{9}$" if 1.5e9 < tau_hop_nm[0.54e-10] / 3.156e7 < 2.5e9 else "?",
            fmt_t(tau_hop_270[1e-15]), fmt_t(tau_hop_270[0.54e-10])),
         fontsize=8.5, va="top", color=TEXT, bbox=dict(facecolor="white", edgecolor="none", alpha=0.88, pad=3))
axD.text(77, -77, "brown: nuclei of the crust lattice; blue: superfluid density,\nwith a vortex core of radius ξ = 10 fm",
         fontsize=7.5, color=TEXT2, ha="right", va="bottom",
         bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=2))
axD.set_xlim(-80, 80); axD.set_ylim(-80, 80)
axD.set_xticks([-50, 0, 50]); axD.set_yticks([])
axD.set_xlabel("fm")
title(axD, "(d) 160 femtometres: one vortex, one hop")

# zoom connectors --------------------------------------------------------------------------------------
for (xa_, ya_, ax1), (xb_, yb_, ax2) in (((11.45, 0.0, axA), (-220, 220, axC)),
                                        ((6, 6, axC), (-80, 80, axD))):
    fig.add_artist(ConnectionPatch((xa_, ya_), (xb_, yb_), "data", "data", axesA=ax1, axesB=ax2, color=TEXT2,
                                   lw=0.7, ls=(0, (2, 2))))

out = ROOT / "figures" / "ns_or_scales.png"
fig.savefig(out)
shutil.copy(out, ROOT / "papers" / "dead_stars" / "fig_ns_or_scales.png")
print("wrote", out.relative_to(ROOT), "and papers/dead_stars/fig_ns_or_scales.png")
print(f"whole crust {tau_star_lo:.1e}-{tau_star_hi:.1e} s; mm patch {N_mm:.0f} lines {tau_mm:.1e} s; "
      f"hop 1 nm {tau_hop_nm}; 270 m {tau_hop_270}")
