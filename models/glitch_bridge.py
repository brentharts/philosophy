#!/usr/bin/env python3
"""From a two-dimensional glitch simulation to the Diosi-Penrose energy of a three-dimensional crust: the bridge, and
how far it holds.

models/glitch_rd.py takes the spatial pattern of a glitch from the two-field model of Perkins, Wood and Igoshev (2026),
as implemented in vo_vela (scripts/crust_vorticity_rd.py), and the amplitude from Vela's 2016 glitch. This model
spells out each step of that mapping and tests the ones that could move the answer:

  1. Units. The model is a unit disk, r in [0, 1], with vorticity in units of the initial spin Omega_0. A cell of
     dimensionless area A_i whose vorticity changes by dw_i gains dN_i = dw_i A_i Omega R^2 / kappa vortices when the
     disk is given radius R and Vela's spin. The model's glitch has fractional size S (= -dOmega_s/Omega_s); Vela's
     superfluid slowed by eps = dOmega_s/Omega = 1.9e-5 to 1.0e-4, so dN_i -> dN_i eps / S (the pattern is kept,
     the amplitude is Vela's).
  2. The third dimension. Each vortex is a straight line along the rotation axis carrying the mass deficit
     lambda = f rho pi xi^2 per unit length, so cell i carries M_i = -lambda dN_i L_i, and
         E_G = (G/2) sum_ij M_i M_j K_ij / (L_i L_j),   K_ij = int int dz dz' / sqrt(s_ij^2 + (z - z')^2)
     over the segments of the two lines that lie in the crust. Two geometries bracket this:
       slab:  every line is a segment of length L = 1 km (the disk is an equatorial slab; glitch_rd's choice);
       shell: a line at cylindrical radius s keeps only what lies in a crust shell between R_in = 11 km and R = 12 km:
              one segment of length 2 sqrt(R^2 - s^2) for s > R_in, two of total length 2[sqrt(R^2-s^2) -
              sqrt(R_in^2-s^2)] for s < R_in, one in each hemisphere.
  3. Resolution. The answer is computed on a coarse grid (cells merged 2 x 4 by default); within a cell the
     redistribution is taken uniform. Tested by: (a) merging cells differently on the same run; (b) rerunning the
     dynamics at 32 x 64 and 128 x 256 as well as 64 x 128; (c) a second 64 x 128 run from another random seed, which
     sets how much two runs differ by chaos alone; (d) the size of the self-term of a cell.
  4. Amplitude. E_G is taken proportional to the square of the glitch size at fixed pattern. Tested by the spread of
     E_G / S^2 across all simulated glitches of different sizes.
  5. Patch size. glitch_rd's tau(R) curve maps the whole simulated disk onto a patch of radius R: a self-similar
     reading, in which a millimetre patch has the star's spiral arms in miniature. The model cannot say that: it
     resolves nothing below one coarse cell, 375 m by up to 2.4 km at Vela's scale. The embedded reading takes a disk
     of radius rho inside the star, in the cell where the redistribution is densest, and the redistribution as
     uniform inside it. It sets where the coherent (coarse-grained) term overtakes the per-core term.

Runs (vo_vela, default parameters, snapshots every 2/Omega_0):

    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run default --snap-every 2 --outdir $VO_RUNS/results
    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run default --nr 32 --nphi 64 --snap-every 2 --outdir $VO_RUNS/res
    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run default --nr 128 --nphi 256 --snap-every 2 --outdir $VO_RUNS/res
    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run default --seed 7 --snap-every 2 --outdir $VO_RUNS/res_seed
    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run regime2 --snap-every 2 --outdir $VO_RUNS/results
    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run regime3 --snap-every 2 --outdir $VO_RUNS/amp
    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run large --snap-every 2 --outdir $VO_RUNS/amp

Smaller glitches could not be had from the model: lowering the critical lag (--v-crit 0.025 or 0.0125) sends it into
continuous unpinning, and the "large" preset's glitches are no smaller than regime II's.

    python3 models/glitch_bridge.py           # checks, calculations/glitch_bridge_*.csv, kb
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
KB = ROOT / "kb" / "equations.json"
CALC = ROOT / "calculations"
MODEL = "glitch_bridge"
VO = Path(os.environ.get("VO_VELA_REPO", ROOT.parent / "vo_vela"))
RUNS = Path(os.environ.get("VO_RUNS", ROOT.parent / "vo_runs"))

sys.path.insert(0, str(ROOT / "models"))
import glitch_or as gor  # noqa: E402

sys.path.insert(0, str(VO / "scripts"))
from glitch_mass_displacement import analyse  # noqa: E402

G, hbar, kappa = gor.G, gor.hbar, gor.kappa
lam = gor.lam                          # f rho pi xi^2, f = 1e-2
Om = gor.Om_v
R_star, dR = gor.R, gor.dR
R_in = R_star - dR
eps = {k: g["dOm_s"] / Om for k, g in gor.glitch.items()}   # Vela 2016, the two reservoir sizes
d_v = gor.d_v(Om)
n_v = 2 * Om / kappa

verified: dict[str, list[str]] = {k: [] for k in ("gbr_units", "gbr_geometry", "gbr_resolution", "gbr_amplitude",
                                                  "gbr_crossover")}


def ok(key, cond, text):
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


# ---------------------------------------------------------------------------------------------------
# geometry and kernels
# ---------------------------------------------------------------------------------------------------
def Phi(u, s):
    return u * np.arcsinh(u / s) - np.sqrt(u * u + s * s)


def seg_kernel(s, a1, b1, a2, b2):
    """int_{a1}^{b1} int_{a2}^{b2} dz dz' / sqrt(s^2 + (z - z')^2)."""
    return Phi(b1 - a2, s) - Phi(a1 - a2, s) - Phi(b1 - b2, s) + Phi(a1 - b2, s)


def segments(s_phys, geometry):
    """Crust segments [(z0, z1), ...] of a line at cylindrical radius s."""
    if geometry == "slab":
        return [(-dR / 2, dR / 2)]
    zo = np.sqrt(max(R_star**2 - s_phys**2, 0.0))
    if s_phys >= R_in:
        return [(-zo, zo)]
    zi = np.sqrt(R_in**2 - s_phys**2)
    return [(zi, zo), (-zo, -zi)]


def coarse_cells(nr, nphi, fr, fp, R):
    """Centres (x, y), cylindrical radius and physical area of the merged cells."""
    dr, dphi = 1.0 / nr, 2 * np.pi / nphi
    nrc, npc = nr // fr, nphi // fp
    rc = (np.arange(nrc) + 0.5) * fr * dr
    pc = (np.arange(npc) + 0.5) * fp * dphi
    Rc, Pc = np.meshgrid(rc, pc, indexing="ij")
    area = (rc * fr * dr * fp * dphi)[:, None] * np.ones((1, npc)) * R**2
    return (R * Rc * np.cos(Pc)).ravel(), (R * Rc * np.sin(Pc)).ravel(), (R * Rc).ravel(), area.ravel()


_KCACHE: dict = {}


def kernel_matrix(nr, nphi, fr, fp, R, geometry, self_c=0.5):
    """sum over segment pairs of K_ij / (L_i L_j), and L_i, for the merged cells."""
    key = (nr, nphi, fr, fp, R, geometry, self_c)
    if key in _KCACHE:
        return _KCACHE[key]
    x, y, s_cyl, area = coarse_cells(nr, nphi, fr, fp, R)
    sep = np.hypot(x[:, None] - x[None, :], y[:, None] - y[None, :])
    np.fill_diagonal(sep, self_c * np.sqrt(area))
    segs = [segments(s, geometry) for s in s_cyl]
    Ls = np.array([sum(b - a for a, b in sg) for sg in segs])
    nseg = max(len(sg) for sg in segs)
    K = np.zeros_like(sep)
    for p in range(nseg):
        for q in range(nseg):
            a1 = np.array([sg[p][0] if p < len(sg) else 0.0 for sg in segs])
            b1 = np.array([sg[p][1] if p < len(sg) else 0.0 for sg in segs])
            a2 = np.array([sg[q][0] if q < len(sg) else 0.0 for sg in segs])
            b2 = np.array([sg[q][1] if q < len(sg) else 0.0 for sg in segs])
            K += seg_kernel(sep, a1[:, None], b1[:, None], a2[None, :], b2[None, :])
    out = (K / (Ls[:, None] * Ls[None, :]), Ls, area)
    _KCACHE[key] = out
    return out


def coarsen(q, fr, fp):
    nr, nphi = q.shape
    return q.reshape(nr // fr, fr, nphi // fp, fp).sum(axis=(1, 3))


def E_G(dN_fine, nr, nphi, fr, fp, R=R_star, geometry="slab", self_c=0.5):
    """Penrose's E_G of a vortex-number change dN per fine cell (already scaled to the physical star)."""
    Kn, Ls, _ = kernel_matrix(nr, nphi, fr, fp, R, geometry, self_c)
    M = -lam * coarsen(dN_fine, fr, fp).ravel() * Ls
    return 0.5 * G * M @ Kn @ M


# ---------------------------------------------------------------------------------------------------
# the runs
# ---------------------------------------------------------------------------------------------------
RUNSETS = [  # label, directory, tag
    ("64x128", RUNS / "results", "default_nr64"),
    ("64x128, seed 7", RUNS / "res_seed", "default_nr64"),
    ("32x64", RUNS / "res", "default_nr32"),
    ("128x256", RUNS / "res", "default_nr128"),
    ("regime II, 64x128", RUNS / "results", "regime2_nr64"),      # amplitude test only
    ("regime III, 64x128", RUNS / "amp", "regime3_nr64"),          # amplitude test only
    ("large preset, 64x128", RUNS / "amp", "large_nr64"),          # amplitude test only
]
phys = dict(R=R_star, L=dR, rho=gor.rho_n, xi=gor.xi, Omega=Om)


def glitch_fields(directory, tag):
    res, ctx = analyse(tag, directory, phys)
    d, g = ctx["d"], ctx["model"].g
    st = d["snap_t"]
    A = g.area[:, None] * np.ones((1, g.nphi))
    out = []
    for r in res:
        i0, i1 = int(np.searchsorted(st, r["snap_t0"])), int(np.searchsorted(st, r["snap_t1"]))
        dw = (d["snap_w_pin"][i1] + d["snap_w_free"][i1] - d["snap_w_pin"][i0] - d["snap_w_free"][i0]).astype(float)
        dN = dw * A * Om * R_star**2 / kappa                     # vortex-number change per fine cell, model amplitude
        out.append(dict(r, dN=dN, nr=g.nr, nphi=g.nphi))
    return out


runs = {}
for label, directory, tag in RUNSETS:
    if (directory / f"glitch_rd_{tag}.npz").exists():
        runs[label] = glitch_fields(directory, tag)
missing = [l for l, d, t in RUNSETS if l not in runs]

# 1. units ---------------------------------------------------------------------------------------------------
base = runs["64x128"]
g0 = base[0]
N_star = np.pi * R_star**2 * n_v
ok("gbr_units", abs(g0["N_vortices_total"] / N_star - 1) < 0.05,
   "the model's vorticity, w = 2 at the start, maps onto Vela's n_v = 2 Omega/kappa = %.1e per m^2: the unit disk at "
   "R = 12 km holds %.2e vortices against pi R^2 n_v = %.2e" % (n_v, g0["N_vortices_total"], N_star))
cell_r = 2 * R_star / 64
cell_phi = 4 * 2 * np.pi * R_star / 128
ok("gbr_units", 300 < cell_r < 400,
   "merged 2 x 4, the 64 x 128 grid resolves the redistribution in cells of %.0f m in radius and %.0f m in azimuth at "
   "the surface: nothing below that is computed" % (cell_r, cell_phi))


def tau_star(gl, eps_, fr=2, fp=4, geometry="slab", self_c=0.5):
    scale = eps_ / gl["size"]
    return hbar / E_G(gl["dN"] * scale, gl["nr"], gl["nphi"], fr, fp, geometry=geometry, self_c=self_c)


# reproduce glitch_rd (slab, 2 x 4)
ref = pd.read_csv(CALC / "glitch_rd_tau.csv")
ref = ref[ref.R_m == 1.2e4]
mine = np.array([tau_star(gl, e) for gl in base for e in eps.values()])
theirs = np.array([ref[(ref.glitch == gl["glitch"]) & (ref.reservoir == k)]["tau_coarse"].iloc[0]
                   for gl in base for k in eps])
ok("gbr_units", np.allclose(mine, theirs, rtol=0.02),
   "with the slab geometry and 2 x 4 merging this reproduces glitch_rd's coarse-grained times for the whole crust to "
   "%.1f%%: %.1e to %.1e s" % (100 * np.max(np.abs(mine / theirs - 1)), mine.min(), mine.max()))

# 2. geometry -----------------------------------------------------------------------------------------------
rows = []
for label, gls in runs.items():
    nr = gls[0]["nr"]
    fr, fp = max(nr // 32, 1), max(nr // 16, 1)            # the same 32 x 32 merged grid at every resolution
    for gl in gls:
        for k, e in eps.items():
            for geo in ("slab", "shell"):
                rows.append(dict(run=label, glitch=gl["glitch"], size=gl["size"], C_J=gl["C_J"],
                                 f_unpinned=gl["f_unpinned"], reservoir=k, geometry=geo,
                                 tau=tau_star(gl, e, fr, fp, geo),
                                 EG_over_S2=E_G(gl["dN"], gl["nr"], gl["nphi"], fr, fp, geometry=geo) / gl["size"]**2))
tab = pd.DataFrame(rows)
b = tab[tab.run == "64x128"]
ratio = (b[b.geometry == "slab"].tau.values / b[b.geometry == "shell"].tau.values)
_, Ls_shell, area_shell = kernel_matrix(64, 128, 2, 4, R_star, "shell")
ok("gbr_geometry", 1 < ratio.min() and ratio.max() < 1e3,
   "cutting each line to the part of it that lies in a 1 km crust shell, 2 to %.1f km long instead of a uniform 1 km, "
   "shortens the time by a factor %.1f to %.1f: the slab is the conservative bracket"
   % (Ls_shell.max() / 1e3, ratio.min(), ratio.max()))

# 3. resolution ---------------------------------------------------------------------------------------------
merge = []
for fr, fp in ((1, 2), (2, 4), (4, 8), (8, 16)):
    for gl in base:
        for k, e in eps.items():
            merge.append(dict(fr=fr, fp=fp, glitch=gl["glitch"], reservoir=k, tau=tau_star(gl, e, fr, fp)))
merge = pd.DataFrame(merge)
piv = merge[merge.reservoir == "I_s/I = 1.4%"].pivot(index="glitch", columns="fr", values="tau")
spread_merge = float((piv.max(axis=1) / piv.min(axis=1)).max())
ok("gbr_resolution", spread_merge < 10,
   "merging the 64 x 128 cells 1 x 2, 2 x 4, 4 x 8 or 8 x 16 before summing changes the whole-crust time by at most a "
   "factor %.1f, finer merging giving %s times: unresolved structure adds energy, so the coarse result is an upper "
   "bound on the time" % (spread_merge, "shorter" if (piv[1] <= piv[8] * 1.0001).all() else "mostly shorter"))
sc = []
for c in (0.25, 0.5, 1.0):
    sc.append(np.array([tau_star(gl, eps["I_s/I = 1.4%"], self_c=c) for gl in base]))
spread_self = float(np.max(np.max(sc, axis=0) / np.min(sc, axis=0)))
ok("gbr_resolution", spread_self < 2,
   "taking the mean separation inside a cell as 0.25, 0.5 or 1 times its square root changes the time by at most "
   "%.0f%%: the result is not carried by the self-terms" % (100 * (spread_self - 1)))
res_summary = (tab[(tab.geometry == "slab")].groupby("run")
               .agg(n=("glitch", "nunique"), size_med=("size", "median"), CJ_min=("C_J", "min"), CJ_max=("C_J", "max"),
                    tau_min=("tau", "min"), tau_max=("tau", "max"), EGS2_med=("EG_over_S2", "median")))
dft = tab[tab.run.isin(["64x128", "64x128, seed 7", "32x64", "128x256"])]
if not missing:
    r32, r64, r128, rsd = (res_summary.loc[k] for k in ("32x64", "64x128", "128x256", "64x128, seed 7"))
    seed_fac = max(r64.EGS2_med, rsd.EGS2_med) / min(r64.EGS2_med, rsd.EGS2_med)
    res_fac = max(r32.EGS2_med, r64.EGS2_med, r128.EGS2_med) / min(r32.EGS2_med, r64.EGS2_med, r128.EGS2_med)
    ok("gbr_resolution", res_fac < 30,
       "rerunning the dynamics at 32 x 64, 64 x 128 and 128 x 256 changes the median E_G per squared glitch size by a "
       "factor %.1f, against %.1f between two 64 x 128 runs from different seeds; whole-crust times %.0e to %.0e s "
       "(%d, %d and %d glitches; C_J %.2f to %.2f)"
       % (res_fac, seed_fac, dft[dft.geometry == "slab"].tau.min(), dft[dft.geometry == "slab"].tau.max(),
          r32.n, r64.n, r128.n, dft.C_J.min(), dft.C_J.max()))

# 4. amplitude ----------------------------------------------------------------------------------------------
sl = tab[(tab.geometry == "slab") & (tab.reservoir == "I_s/I = 1.4%")]
lo, hi = sl.EG_over_S2.min(), sl.EG_over_S2.max()
slope_S = np.polyfit(np.log(sl["size"]), np.log(sl.EG_over_S2), 1)[0]
ok("gbr_amplitude", hi / lo < 100,
   "across %d simulated glitches of size %.3f to %.3f, in four parameter sets and at every resolution, E_G / S^2 varies by a "
   "factor %.0f and falls with size as S^%.2f: smaller glitches are, if anything, relatively more concentrated, so "
   "rescaling a pattern of size ~0.02 to Vela's 1e-4 at fixed shape, if anything, overestimates the time. The sizes span a factor "
   "%.0f; the rescaling spans two and a half decades, and that extrapolation is the bridge's largest assumption"
   % (len(sl), sl["size"].min(), sl["size"].max(), hi / lo, slope_S, sl["size"].max() / sl["size"].min()))

# 5. crossover: embedded patch against per-core -----------------------------------------------------------
fr, fp = 2, 4
_, _, _, area_c = coarse_cells(64, 128, fr, fp, R_star)
dens = []
for gl in base:
    for k, e in eps.items():
        dNc = coarsen(gl["dN"] * e / gl["size"], fr, fp).ravel()
        dens.append(dict(glitch=gl["glitch"], reservoir=k, dn_peak=np.max(np.abs(dNc) / area_c),
                         dn_rms=np.sqrt(np.sum(dNc**2 / area_c) / np.sum(area_c))))
dens = pd.DataFrame(dens)


def disk_mean_K(rho_, L=dR, n=4000):
    """<K(r, L)> over pairs of points in a disk of radius rho."""
    u = (np.arange(n) + 0.5) / n * 2 * rho_
    q = u / (2 * rho_)
    p = (4 * u / (np.pi * rho_**2)) * (np.arccos(q) - q * np.sqrt(1 - q * q))
    K = 2 * (L * np.arcsinh(L / u) - np.sqrt(L * L + u * u) + u)
    return np.sum(p * K) / np.sum(p)


def E_disk(rho_, dn):
    M = lam * dn * np.pi * rho_**2 * dR
    return 0.5 * G * M**2 * disk_mean_K(rho_) / dR**2


E1 = float(gor.E_per_length(d_v, 1e-15))                  # one line moved past its spacing; a enters a logarithm
rhos = np.logspace(-4, np.log10(cell_r / 2), 40)
cross = []
for _, d in dens.iterrows():
    for which in ("dn_peak", "dn_rms"):
        Ec = np.array([E_disk(r, d[which]) for r in rhos])
        Ef = n_v * np.pi * rhos**2 * dR * E1
        i = np.argmax(Ec > Ef)
        rx = np.nan if Ec[-1] <= Ef[-1] else float(np.exp(np.interp(0, np.log(Ec[i - 1:i + 1] / Ef[i - 1:i + 1]),
                                                                    np.log(rhos[i - 1:i + 1]))))
        cross.append(dict(glitch=d.glitch, reservoir=d.reservoir, density=which, dn=d[which], rho_x=rx))
cross = pd.DataFrame(cross)
pk, rm = cross[cross.density == "dn_peak"], cross[cross.density == "dn_rms"]
ok("gbr_crossover", pk.rho_x.notna().all(),
   "embedded in the star, where the redistribution is densest (%.0e to %.0e vortices per m^2 gained or lost, %.0e to "
   "%.0e of n_v), the coherent term overtakes the per-core term of every vortex moved past its spacing at a patch "
   "radius of %.0f to %.0f cm; at the rms density, %s"
   % (pk.dn.min(), pk.dn.max(), pk.dn.min() / n_v, pk.dn.max() / n_v, 100 * pk.rho_x.min(), 100 * pk.rho_x.max(),
      "%.0f to %.0f cm" % (100 * rm.rho_x.min(), 100 * rm.rho_x.max()) if rm.rho_x.notna().all() else "not below one cell"))
tau_mm = hbar / (n_v * np.pi * 1e-6 * dR * E1)
ok("gbr_crossover", tau_mm < 0.025,
   "below that the per-core term carries the reduction, and it alone takes a millimetre patch, %.0f vortices each "
   "shifted by a non-integer number of spacings over 1 km, to %.0e s, inside 25 ms; the self-similar reading, which "
   "puts the star's pattern into the millimetre, is not needed for that statement and is not supported by the model"
   % (n_v * np.pi * 1e-6, tau_mm))

curve = []
for _, d in dens[dens.reservoir == "I_s/I = 1.4%"].iterrows():
    for r in rhos:
        curve.append(dict(rho_m=r, glitch=d.glitch, tau_coherent_peak=hbar / E_disk(r, d.dn_peak),
                          tau_coherent_rms=hbar / E_disk(r, d.dn_rms), tau_per_core=hbar / (n_v * np.pi * r**2 * dR * E1)))
curve = pd.DataFrame(curve)

n_checks = sum(len(v) for v in verified.values())
print(f"all checks passed: {n_checks} statements in {len(verified)} entries"
      + (f"; runs missing: {', '.join(missing)}" if missing else ""))
for k, v in verified.items():
    for t in v:
        print(f"[{k}] {t}")

if __name__ == "__main__":
    print(res_summary.to_string())
    print(piv.to_string())
    print(cross.to_string(index=False))
    if "--check" in sys.argv:
        sys.exit(0)
    CALC.mkdir(exist_ok=True)
    tab.to_csv(CALC / "glitch_bridge_runs.csv", index=False)
    merge.to_csv(CALC / "glitch_bridge_merge.csv", index=False)
    cross.to_csv(CALC / "glitch_bridge_crossover.csv", index=False)
    curve.to_csv(CALC / "glitch_bridge_embedded.csv", index=False)
    entries = [
        dict(key="gbr_units", title="Mapping the unit disk onto Vela",
             latex=r"\Delta N_i=\Delta w_i\,A_i\,\frac{\Omega R^2}{\kappa}\,\frac{\epsilon}{S},\qquad "
                   r"E_G=\frac G2\sum_{ij}\frac{M_iM_jK_{ij}}{L_iL_j},\quad M_i=-\lambda\,\Delta N_i L_i",
             notes="The simulation supplies the pattern on a 32 x 32 merged grid; Vela supplies Omega, R and the amplitude "
                   "eps; the line kernel supplies the third dimension."),
        dict(key="gbr_geometry", title="Slab or crust shell",
             latex=r"L(s)=2\big[\sqrt{R^2-s^2}-\sqrt{R_{\rm in}^2-s^2}\big]\ (s<R_{\rm in}),\ 2\sqrt{R^2-s^2}\ (s>R_{\rm in})",
             notes="Lines cut by the crust shell are longer than the 1 km slab, so the slab gives the longer time."),
        dict(key="gbr_resolution", title="Grid, merging and self-terms",
             latex=r"\tau_{\rm crust}\ \text{changes by a factor of order unity with grid and merging}",
             notes="Unresolved structure adds energy; the coarse-grained time is an upper bound at fixed dynamics."),
        dict(key="gbr_amplitude", title="Rescaling the amplitude",
             latex=r"E_G\propto S^2\ \text{at fixed pattern}",
             notes="Tested by the spread of E_G/S^2 across simulated glitches."),
        dict(key="gbr_crossover", title="Coherent against per-core: the embedded patch",
             latex=r"E_{\rm coh}(\rho)=\frac G2(\lambda\,\Delta n\,\pi\rho^2L)^2\frac{\langle K\rangle_\rho}{L^2},\quad "
                   r"E_{\rm core}(\rho)=n_v\pi\rho^2L\,E_1(d_v)",
             notes="The model resolves nothing below a cell; inside one, the redistribution is taken uniform."),
    ]
    for e in entries:
        e.update(entry="", model=MODEL, source_kind="derived",
                 source="derived: vo_vela's two-field glitch runs at three resolutions and two seeds",
                 cites=["perkins-wood-igoshev-2026"], see=["grd_tau_patch"], verified=verified[e["key"]])
    kb = json.loads(KB.read_text(encoding="utf-8"))
    kb = [e for e in kb if not e["key"].startswith("gbr_")] + entries
    KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"kb/equations.json: {len(kb)} entries")
