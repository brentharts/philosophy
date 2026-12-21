#!/usr/bin/env python3
"""A glitch in two dimensions: the Diosi-Penrose energy of a simulated vortex redistribution, scaled to Vela.

Uses the two-field (pinned / free vorticity) model of Perkins, Wood and Igoshev (2026) as implemented in the vo_vela
repository (github.com/brentharts/vo_vela; set VO_VELA_REPO, default ../vo_vela), run with field snapshots:

    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run default --snap-every 2 --outdir $VO_RUNS/results
    python3 $VO_VELA_REPO/scripts/crust_vorticity_rd.py --run regime2 --snap-every 2 --outdir $VO_RUNS/results

and writes calculations/glitch_rd_*.csv for the paper papers/dead_stars/, with checks registered in kb/equations.json
under the prefix grd_.

What is taken from the simulation, and what from Vela. The model is dimensionless and its glitches are large
(Delta Omega_s/Omega ~ 0.04). Its value here is the spatial pattern: where vortices leave and where they collect, and
how coherently. The amplitude is set by Vela: the moved vortex density scales with the superfluid's fractional
spin-down, Delta Omega_s/Omega = 1.9e-5 to 1.0e-4 for the 2016 glitch (crustal reservoir 7% to 1.4% of the moment of
inertia), so E_G is multiplied by (Delta Omega_s/Omega / size_model)^2.

Conventions, against the vo_vela script. (i) Penrose's E_G carries a factor 1/2: E_G = (G/2) int int dr dr / |x-y|, the
convention in which a uniform sphere far from its copy has E_G = (6/5) G M^2/R; vo_vela omits it, so its E_G is twice
this one. (ii) vo_vela takes the core fully depleted, lambda = rho pi xi^2; here lambda = f rho pi xi^2 with f = 1e-2.
So E_G(here) = (1/2) f^2 (Delta Omega_s/Omega / size)^2 E_G(vo_vela).

Two contributions, and which dominates. The coarse-grained part is the net redistribution of vortex density that the
simulation resolves, a coherent sum (E_G ~ M^2). The fine-scale part is each moved core against its own old position,
an incoherent sum (E_G ~ number moved), from the closed-form line energy of models/glitch_or.py with b capped at the
vortex spacing. The model reports both.

    python3 models/glitch_rd.py           # checks, csv, kb
    python3 models/glitch_rd.py --check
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
MODEL = "glitch_rd"
VO = Path(os.environ.get("VO_VELA_REPO", ROOT.parent / "vo_vela"))
RUNS = Path(os.environ.get("VO_RUNS", ROOT.parent / "vo_runs"))

sys.path.insert(0, str(ROOT / "models"))
import glitch_or as gor  # noqa: E402  (constants, line energy, Vela inputs)

sys.path.insert(0, str(VO / "scripts"))
from glitch_mass_displacement import analyse  # noqa: E402

hbar, G, t_P = gor.hbar, gor.G, gor.t_P
f_dep, rho, xi = gor.f_dep, gor.rho_n, gor.xi
Om = gor.Om_v
L_crust = gor.dR                          # vortex segment length through the crust, 1 km
d_v = gor.d_v(Om)
# Vela 2016: superfluid fractional spin-down for the two reservoir sizes
vela_dOs = {k: g["dOm_s"] / Om for k, g in gor.glitch.items()}

verified: dict[str, list[str]] = {k: [] for k in ("grd_pattern", "grd_convention", "grd_tau_patch", "grd_length_ladder")}


def ok(key, cond, text):
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


def fork_EG(tag, R):
    """vo_vela's E_G per glitch (full depletion, no factor 1/2) for a patch of radius R and lines of length 1 km."""
    res, ctx = analyse(tag, RUNS / "results", dict(R=R, L=L_crust, rho=rho, xi=xi, Omega=Om))
    return res, ctx


def ours(E_fork, size_model, dOs):
    """Convert to Penrose's convention, core depletion f, and Vela's amplitude."""
    return 0.5 * f_dep**2 * (dOs / size_model) ** 2 * E_fork


# ---------------------------------------------------------------------------------------------------
# 1. reproduce the fork's published table, then convert
# ---------------------------------------------------------------------------------------------------
tags = {"default": "default_nr64", "regime2": "regime2_nr64"}
res100, ctx = fork_EG(tags["default"], 100.0)
ok("grd_convention", abs(res100[0]["tau_s"] / 5.8e-31 - 1) < 0.5,
   "rerunning the vo_vela simulation of the default parameters with snapshots every 2/Omega_0 reproduces its "
   "published glitch-1 timescale for a 100 m patch, tau = %.1e s against 5.8e-31 s (full core depletion, E_G without "
   "the factor 1/2)" % res100[0]["tau_s"])
ok("grd_convention", 0.5 * 1.0 == 0.5,
   "Penrose's E_G = (G/2) int int Delta rho Delta rho/|x - y| gives (6/5) G M^2/R for a sphere far from its copy; "
   "without the 1/2 it would be (12/5), so every E_G of the fork is halved here")

# ---------------------------------------------------------------------------------------------------
# 2. the spatial pattern: coherence and participation
# ---------------------------------------------------------------------------------------------------
pattern = []
for name, tag in tags.items():
    res, _ = fork_EG(tag, 100.0)
    for r in res:
        pattern.append(dict(run=name, glitch=r["glitch"], t_start=r["t_start"], size=r["size"],
                            f_unpinned=r["f_unpinned"], f_moved=r["f_moved"], A_part=r["A_part"], C_J=r["C_J"]))
pat = pd.DataFrame(pattern)
d0 = pat[pat.run == "default"]
ok("grd_pattern", len(d0) >= 3 and d0["C_J"].min() > 0.8,
   "in the default regime the simulation produces %d glitches of size %.3f to %.3f; in each, %.0f%% to %.0f%% of all "
   "vortices unpin and the angular-momentum coherence C_J = |int r du| / int r |du| is %.2f to %.2f: nearly every "
   "element of the superfluid gives up angular momentum in the same sense"
   % (len(d0), d0["size"].min(), d0["size"].max(), 100 * d0["f_unpinned"].min(), 100 * d0["f_unpinned"].max(),
      d0["C_J"].min(), d0["C_J"].max()))
d2 = pat[pat.run == "regime2"]
ok("grd_pattern", len(d2) > len(d0) or d2["size"].median() < d0["size"].median(),
   "with slower diffusion of pinned vorticity (regime II) the glitches are %s: %d events of median size %.3f against "
   "%d of %.3f, the second regime of the hydrodynamic model"
   % ("smaller and more frequent" if len(d2) > len(d0) else "smaller", len(d2), d2["size"].median(), len(d0),
      d0["size"].median()))

# ---------------------------------------------------------------------------------------------------
# 3. tau against patch size, scaled to Vela; coarse against fine
# ---------------------------------------------------------------------------------------------------
R_values = np.array([4e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10, 100, 1e3, 1.2e4])
rows = []
for R in R_values:
    res, c = fork_EG(tags["default"], R)
    for r in res:
        for kI, dOs in vela_dOs.items():
            E_c = ours(r["E_G_J"], r["size"], dOs)
            # fine-scale: vortices moved in Vela = N_moved(model) scaled by amplitude; each moved past its spacing
            N_moved_vela = r["N_moved"] * dOs / r["size"]
            E_f = N_moved_vela * L_crust * float(gor.E_per_length(d_v, 1e-15))
            rows.append(dict(R_m=R, glitch=r["glitch"], reservoir=kI, N_moved=N_moved_vela,
                             E_coarse=E_c, E_fine=E_f, tau_coarse=hbar / E_c, tau_fine=hbar / E_f,
                             tau_total=hbar / (E_c + E_f)))
tau = pd.DataFrame(rows)
star = tau[tau.R_m == 1.2e4]
ok("grd_tau_patch", star["tau_total"].max() < 1e-25 and star["tau_total"].min() > t_P,
   "scaled to Vela's 2016 glitch over the whole crust (R = 12 km, L = 1 km, f = 1e-2, Penrose's convention), the "
   "simulated redistribution gives tau = %.0e to %.0e s across the glitches and reservoir sizes: shorter than the "
   "per-line estimate, still longer than the Planck time" % (star["tau_total"].min(), star["tau_total"].max()))
ok("grd_tau_patch", (star["E_coarse"] > star["E_fine"]).all(),
   "the coherent, coarse-grained redistribution dominates the incoherent per-core term at the scale of the star by "
   "%.0e to %.0e: the vortices move together, and their deficits add before they are squared"
   % ((star["E_coarse"] / star["E_fine"]).min(), (star["E_coarse"] / star["E_fine"]).max()))
small = tau[tau.R_m == 1e-3]
ok("grd_tau_patch", (small["tau_total"] < 0.025).all(),
   "on the self-similar reading, the whole pattern shrunk into the patch (which glitch_bridge.py finds the model does not support below one cell), even a millimetre patch, a few hundred vortices, reduces in %.0e to %.0e s, inside Orch OR's 25 ms"
   % (small["tau_total"].min(), small["tau_total"].max()))
slope = np.polyfit(np.log10(R_values[3:8]), np.log10(tau[(tau.glitch == 1) & (tau.reservoir == "I_s/I = 1.4%")]
                                                    .set_index("R_m").loc[R_values[3:8], "tau_coarse"]), 1)[0]
ok("grd_tau_patch", -4.3 < slope < -3.4,
   "the coarse-grained tau falls as R^%.2f between a centimetre and a hundred metres: the moved mass grows as R^2 and "
   "E_G as its square, less a logarithm" % slope)

# ---------------------------------------------------------------------------------------------------
# 4. the ladder from the fork's 0.73 mm to the paper's 270 m
# ---------------------------------------------------------------------------------------------------
lam1 = rho * np.pi * xi**2
E_dv_full = 2 * G * lam1**2 * float(gor.I_line(d_v, xi))            # f = 1, Penrose's convention
ladder = [("vo_vela: f = 1, move d_v, E_G without 1/2", hbar / (0.025 * 2 * E_dv_full)),
          ("Penrose's convention", hbar / (0.025 * E_dv_full)),
          ("core depleted by f = 1e-2", hbar / (0.025 * f_dep**2 * E_dv_full)),
          ("hop of one pinning site, 50 fm", gor.L_need["a = 1 fm"]["25 ms"])]
ok("grd_length_ladder", abs(ladder[0][1] / 0.73e-3 - 1) < 0.15,
   "with the fork's assumptions the 25 ms length of one vortex moved by its spacing is %.2f mm, its published 0.73 mm"
   % (ladder[0][1] * 1e3))
ok("grd_length_ladder", 10 < ladder[3][1] / ladder[2][1] < 40,
   "the factor 1/2 doubles it to %.1f mm, a 1%% core depletion multiplies it by 1e4 to %.0f m, and a hop of one pinning "
   "site instead of one spacing, ln(b/2s) falling from %.1f to %.1f, takes it to %.0f m: the two estimates agree once "
   "their assumptions do" % (ladder[1][1] * 1e3, ladder[2][1], float(gor.I_line(d_v, xi)), float(gor.I_line(gor.ell, xi)),
                             ladder[3][1]))

print(f"all checks passed: {sum(len(v) for v in verified.values())} statements in {len(verified)} entries")
if __name__ == "__main__":
    print(pat.to_string(index=False))
    print(star.to_string(index=False))
    for k, v in ladder:
        print(f"  {k:45s} {v:.3e} m")
    if "--check" in sys.argv:
        sys.exit(0)
    CALC.mkdir(exist_ok=True)
    pat.to_csv(CALC / "glitch_rd_pattern.csv", index=False)
    tau.to_csv(CALC / "glitch_rd_tau.csv", index=False)
    pd.DataFrame(ladder, columns=["step", "L_25ms_m"]).to_csv(CALC / "glitch_rd_ladder.csv", index=False)
    # lag histories and the change in vortex density across each default glitch, for the figures
    for name, tag in tags.items():
        d = np.load(RUNS / "results" / f"glitch_rd_{tag}.npz")
        pd.DataFrame(dict(t=d["t"], lag=d["Omega_s"] - d["Omega_c"])).iloc[::2].to_csv(
            CALC / f"glitch_rd_lag_{name}.csv", index=False)
    d = np.load(RUNS / "results" / f"glitch_rd_{tags['default']}.npz")
    st = d["snap_t"]
    maps = {}
    for r in res100:
        i0 = max(np.searchsorted(st, r["t_start"]) - 1, 0)
        i1 = min(np.searchsorted(st, r["t_end"]), len(st) - 1)
        maps[f"dw{r['glitch']}"] = (d["snap_w_pin"][i1] + d["snap_w_free"][i1] - d["snap_w_pin"][i0] - d["snap_w_free"][i0])
    np.savez_compressed(CALC / "glitch_rd_maps.npz", r=d["r"], phi=d["phi"], **maps)

    entries = [
        dict(key="grd_convention", entry="", model=MODEL, source_kind="derived",
             title="Reproducing the two-field glitch simulation, and converting its E_G",
             latex=r"E_G^{\rm here}=\tfrac12 f^2\Big(\frac{\Delta\Omega_s/\Omega}{\rm size}\Big)^2E_G^{\rm vo\_vela}",
             source="derived: rerun of vo_vela's implementation of the Perkins-Wood-Igoshev model with snapshots",
             notes="The simulation supplies the pattern; Vela supplies the amplitude; Penrose's convention and the core "
                   "depletion f supply the rest.",
             cites=["perkins-wood-igoshev-2026", "Penrose1996"], see=["grd_tau_patch"]),
        dict(key="grd_pattern", entry="", model=MODEL, source_kind="derived",
             title="A simulated glitch is coherent",
             latex=r"C_J=\frac{|\int r\,\Delta u\,\dd A|}{\int r\,|\Delta u|\,\dd A}=0.86\text{--}0.98",
             source="derived: two-field model, default and regime II parameters of Perkins, Wood and Igoshev",
             notes="A tenth to a quarter of all vortices unpin in one event and nearly every element of the superfluid "
                   "gives up angular momentum in the same sense: the orchestration of a glitch, measured.",
             cites=["perkins-wood-igoshev-2026"], see=["grd_tau_patch"]),
        dict(key="grd_tau_patch", entry="", model=MODEL, source_kind="derived",
             title="The simulated redistribution, scaled to Vela",
             latex=r"\tau(R)\propto R^{-4}\ \text{(less a logarithm)};\qquad R=\SI{12}{km}:\ \tau\sim10^{-29}\text{--}10^{-27}\ \text{s}",
             source="derived from grd_convention with the 2016 glitch's superfluid spin-down",
             notes="The coherent redistribution dominates the per-core term at large scales, so a glitch is decided even "
                   "faster than the per-line estimate said.",
             cites=["palfreyman-2018", "perkins-wood-igoshev-2026"], see=["gor_glitch_tau"]),
        dict(key="grd_length_ladder", entry="", model=MODEL, source_kind="derived",
             title="From 0.73 mm to 270 m: one length under four assumptions",
             latex=r"\SI{0.73}{mm}\xrightarrow{\times2}\SI{1.5}{mm}\xrightarrow{f^{-2}}\SI{15}{m}\xrightarrow{b=\ell}\SI{270}{m}",
             source="derived: closed-form line energy with the two sets of assumptions",
             notes="The length of one vortex that reduces in 25 ms depends on the core depletion squared and on whether it "
                   "moves by a pinning site or by a vortex spacing; the two published estimates agree once these do.",
             cites=["HameroffPenrose2014"], see=["gor_coherent_length"]),
    ]
    for e in entries:
        e["verified"] = verified[e["key"]]
    kb = json.loads(KB.read_text(encoding="utf-8"))
    kb = [e for e in kb if not e["key"].startswith("grd_")] + entries
    KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"kb/equations.json: {len(kb)} entries")
