#!/usr/bin/env python3
"""What an X-ray reads of a register: the outline of a Spectre patch, Porod's tail, and the folds of a form factor.

Checks for the tilings chapter (chapters/tilings.tex) and the rigidity remark of the substrate chapter; registers
its equations in kb/equations.json under the prefix tr_, and writes calculations/tile_register_*.csv for
figures/fig_tile_register.py and figures/fig_tile_vortices.py.

Two things are computed, both with the code of the Spectre repository (github.com/brentharts/spectre-monotile-py,
set SPECTRE_REPO or clone it beside this one).

1. The boundary of a patch. Under the Gauss law of the tilings chapter the free bits of a region are those on its
   boundary, 2^(|dR|-1) configurations. The number of outline edges B_n of the level-n Spectre patch is 14, 46, 182,
   758, 3198, 13534, 57318 (the repository's exact counts) and obeys the integer recurrence
       B(n+3) = 5 B(n+2) - 3 B(n+1) - B(n),   (x - 1)(x^2 - 4x - 1),
   so it grows by 2 + sqrt 5 per level while the area grows by 4 + sqrt 15: the readable bits of a patch scale as
   (area)^(D/2) with D = ln(2 + sqrt 5)/ln sqrt(4 + sqrt 15) = 1.399, between the area law of a smooth boundary
   (exponent 1/2) and a volume law (exponent 1). Porod's law says the high-k tail of the diffraction, k^3 <|F|^2>,
   tends to twice the perimeter: the tail of the diffraction pattern is a count of the boundary, which is what an
   observer outside the register can read of it.

2. The folds. The form factor F(k) of one tile is an entire function of k; its modulus has valleys that fold like a
   cortex (figures/spectre_diffract.png of the repository). The valleys are not zeros: a complex function on the plane
   vanishes at isolated points, the phase vortices, and the valleys run between them. The model finds the vortices,
   checks the net charge is zero, and asks the question the substrate chapter asked of the Riemann zeros: do they
   repel? The nearest-neighbour spacing of the vortices, scaled to unit mean, is compared with the distribution of a
   Poisson process in the plane (Rayleigh), and the sign of each vortex is compared with its neighbour's. Opposite
   signs neighbour each other more often than chance, as for the vortices of a random wave (Berry and Dennis 2000).

    python3 models/tile_register.py           # run the checks, write the csv, update the kb
    python3 models/tile_register.py --check   # run the checks only
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
KB = ROOT / "kb" / "equations.json"
CALC = ROOT / "calculations"
MODEL = "tile_register"
SPECTRE = Path(os.environ.get("SPECTRE_REPO", ROOT.parent / "spectre-monotile-py"))

verified: dict[str, list[str]] = {k: [] for k in ("tr_outline_recurrence", "tr_boundary_scaling", "tr_porod", "tr_vortices")}


def ok(key: str, cond: bool, text: str) -> None:
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


# ---------------------------------------------------------------------------------------------------
# 1. the outline recurrence, symbolically
# ---------------------------------------------------------------------------------------------------
B = [14, 46, 182, 758, 3198, 13534, 57318]            # outline edges of the level-0..6 patch (spectre_fractal.py)
x = sp.symbols("x")
char = sp.expand((x - 1) * (x**2 - 4 * x - 1))
ok("tr_outline_recurrence", char == x**3 - 5 * x**2 + 3 * x + 1,
   "the characteristic polynomial (x - 1)(x^2 - 4x - 1) is x^3 - 5x^2 + 3x + 1, i.e. B(n+3) = 5B(n+2) - 3B(n+1) - B(n)")
ok("tr_outline_recurrence", all(5 * B[i + 2] - 3 * B[i + 1] - B[i] == B[i + 3] for i in range(4)),
   "the recurrence holds for all four equations the seven exact counts 14, 46, 182, 758, 3198, 13534, 57318 give "
   "(three fit it, the fourth, level 6, is the repository's independent 80-second count)")
growth = 2 + sp.sqrt(5)
ok("tr_outline_recurrence", sp.simplify(char.subs(x, growth)) == 0 and sp.simplify(char.subs(x, 1)) == 0,
   "its roots are 1, 2 + sqrt 5 and 2 - sqrt 5; the outline grows by 2 + sqrt 5 = %.4f per level" % float(growth))
lam = 4 + sp.sqrt(15)
D = sp.log(growth) / sp.log(sp.sqrt(lam))
ok("tr_boundary_scaling", abs(float(D) - 1.3993) < 1e-4,
   "the area grows by 4 + sqrt 15 per level (the inflation factor, the fundamental unit of Z[sqrt 15]), so the outline "
   "has box dimension D = ln(2 + sqrt 5)/ln sqrt(4 + sqrt 15) = %.4f" % float(D))
# bits on the boundary versus area: S = (B - 1) ln 2 against A ~ lambda^n
levels = np.arange(7)
S_bits = (np.array(B) - 1) * np.log(2)
A_rel = float(lam) ** levels
slope = np.polyfit(np.log(A_rel[2:]), np.log(S_bits[2:]), 1)[0]
ok("tr_boundary_scaling", abs(slope - float(D) / 2) < 0.01,
   "the Gauss-law bits on the boundary, (B_n - 1) ln 2, grow as (area)^%.3f, i.e. D/2 = %.3f: faster than the area law "
   "of a smooth boundary (1/2) and slower than a volume law (1)" % (slope, float(D) / 2))
tiles = None

# ---------------------------------------------------------------------------------------------------
# 2. the repository's code: Porod's tail and the vortices
# ---------------------------------------------------------------------------------------------------
have_repo = (SPECTRE / "spectre_diffract.py").exists()
if have_repo:
    sys.path.insert(0, str(SPECTRE))
    import spectre_diffract as sd      # noqa: E402
    import spectre_fractal as sf       # noqa: E402
    import spectre_operator as so      # noqa: E402

    # Porod: angular mean of k^3 |F|^2 over a band of radii against 2 P for the straight and the curved tile
    radii = np.linspace(20.0, 44.0, 25)
    radii_fig = np.linspace(4.0, 45.0, 165)
    porod, porod_curves = {}, {}
    for name, curves in (("straight", 0.0), ("curved", 1.0)):
        P = so.perimeter(1.0, 1.0, curves, 0.5)
        tail = sd.porod_constant(radii, 1.0, 1.0, curves, 0.5).mean()
        porod[name] = (P, tail)
        porod_curves[name] = sd.porod_constant(radii_fig, 1.0, 1.0, curves, 0.5)
    ok("tr_porod", all(abs(t / (2 * P) - 1) < 0.08 for P, t in porod.values()),
       "the angular mean of k^3 |F|^2 for |k| in [20, 44] is %.2f for the straight tile (2P = %.2f) and %.2f for the "
       "curved one (2P = %.2f): the tail of the diffraction measures the perimeter, and tells the two tiles apart"
       % (porod["straight"][1], 2 * porod["straight"][0], porod["curved"][1], 2 * porod["curved"][0]))

    import spectre_patch as spx    # noqa: E402
    tiles = [spx.SpectrePatch(n).n_tiles for n in range(6)]
    ok("tr_boundary_scaling", all(abs(tiles[n + 1] / tiles[n] - float(lam)) < 1.0 for n in range(2, 5)) and (B[5] - 1) / tiles[5] < 0.5,
       "the patches have %s tiles at levels 0 to 5, a ratio tending to 4 + sqrt 15 = %.3f; at level 5, %d boundary bits for "
       "%d tiles, so %.0f%% of the register is unreadable from outside, and the fraction falls as (area)^(D/2 - 1)"
       % (tiles, float(lam), B[5] - 1, tiles[5], 100 * (1 - (B[5] - 1) / tiles[5])))

    # vortices of the form factor of one curved tile
    axis, F = sf.tile_field(extent=10.0, n=401)
    pos, q = sf.phase_vortices(F, axis)
    area_k = (axis[-1] - axis[0]) ** 2
    ok("tr_vortices", int(q.sum()) == 0 and len(q) > 50,
       "on [-10, 10]^2 in k the form factor of the curved tile has %d phase vortices, %d of charge +1 and %d of -1, "
       "net charge 0, %.2f per unit area of k" % (len(q), (q > 0).sum(), (q < 0).sum(), len(q) / area_k))
    # nearest neighbours: all, same sign, opposite sign
    from scipy.spatial import cKDTree
    def nn(P):
        d, j = cKDTree(P).query(P, k=2)
        return d[:, 1], j[:, 1]
    nn_d, nn_j = nn(pos)
    plus, minus = pos[q > 0], pos[q < 0]
    d_same = np.concatenate([nn(plus)[0], nn(minus)[0]])
    d_opp = np.concatenate([cKDTree(minus).query(plus)[0], cKDTree(plus).query(minus)[0]])
    opp = (q != q[nn_j]).mean()
    var_rayleigh = 4 / np.pi - 1          # unit-mean nearest-neighbour spacing of a Poisson process in the plane
    s_all, s_same, s_opp = nn_d / nn_d.mean(), d_same / d_same.mean(), d_opp / d_opp.mean()
    hist, edges = np.histogram(s_same, bins=np.linspace(0, 3, 16), density=True)
    mid = 0.5 * (edges[1:] + edges[:-1])
    rayleigh = (np.pi / 2) * mid * np.exp(-np.pi * mid**2 / 4)
    ok("tr_vortices", opp > 0.6 and d_opp.mean() < 0.7 * d_same.mean(),
       "the nearest neighbour of a vortex has the opposite charge %.0f%% of the time (chance: 50%%), at a mean distance "
       "%.2f against %.2f to the nearest of the same charge: the folds run between tight pairs of opposite sign, as for "
       "the phase singularities of a random wave" % (100 * opp, d_opp.mean(), d_same.mean()))
    ok("tr_vortices", s_same.var() < 0.25 * var_rayleigh and (s_same < 0.3).mean() == 0,
       "vortices of the same charge repel: their unit-mean spacings have variance %.3f against %.3f for a Poisson process "
       "in the plane and none closer than 0.3 of the mean, a rigidity of the kind the substrate chapter found for the "
       "Riemann zeros; opposite charges attract (variance %.3f, %.0f%% of spacings below 0.3)"
       % (s_same.var(), var_rayleigh, s_opp.var(), 100 * (s_opp < 0.3).mean()))
    inner = np.ones(len(q), bool)
else:
    print(f"note: {SPECTRE} not found; Porod and vortex checks skipped (set SPECTRE_REPO)", file=sys.stderr)

print(f"all checks passed: {sum(len(v) for v in verified.values())} statements in {len(verified)} entries")
if "--check" in sys.argv:
    sys.exit(0)

CALC.mkdir(exist_ok=True)
pd.DataFrame(dict(level=levels, outline_edges=B, boundary_bits=S_bits, area_rel=A_rel,
                  tiles=(tiles + [None]) if tiles else [None] * 7)).to_csv(
    CALC / "tile_register_outline.csv", index=False)
if have_repo:
    pd.DataFrame(dict(kx=pos[:, 0], ky=pos[:, 1], charge=q, nn_distance=nn_d, inner=inner)).to_csv(
        CALC / "tile_register_vortices.csv", index=False)
    hist_o, _ = np.histogram(s_opp, bins=edges, density=True)
    pd.DataFrame(dict(s=mid, same_sign=hist, opposite_sign=hist_o, rayleigh=rayleigh)).to_csv(CALC / "tile_register_spacing.csv", index=False)
    pd.DataFrame(dict(k=radii_fig, straight=porod_curves["straight"], curved=porod_curves["curved"],
                      P_straight=porod["straight"][0], P_curved=porod["curved"][0])).to_csv(CALC / "tile_register_porod.csv", index=False)
    np.savez_compressed(CALC / "tile_register_field.npz", axis=axis, logI=np.log10(np.abs(F) ** 2 + 1e-12))

entries = [
    dict(key="tr_outline_recurrence", entry="", model=MODEL, source_kind="derived",
         title="The outline of a Spectre patch grows by 2 + sqrt 5 per level",
         latex=r"B_{n+3}=5B_{n+2}-3B_{n+1}-B_n,\quad (x-1)(x^2-4x-1),\qquad B_n=14,46,182,758,3198,13534,57318",
         source="derived: exact outline-edge counts of the level-0..6 patches from spectre-monotile-py (spectre_fractal.py); recurrence checked symbolically",
         notes="Three counts fit the recurrence and the fourth, the level-6 count computed independently, confirms it. "
               "The growth rate 2 + sqrt 5 is a unit of Z[sqrt 5]; the area's growth rate 4 + sqrt 15 is a unit of "
               "Z[sqrt 15]. Both are the integer recurrences the substrate chapter set beside the explicit formula.",
         cites=["hr-gauging-monotile", "smith-spectre"], see=["tr_boundary_scaling"]),
    dict(key="tr_boundary_scaling", entry="", model=MODEL, source_kind="derived",
         title="The readable bits of a patch grow as (area)^0.70",
         latex=r"S(R)\le(B_n-1)\ln2\propto A_n^{D/2},\qquad D=\frac{\ln(2+\sqrt5)}{\ln\sqrt{4+\sqrt{15}}}=1.3993",
         source="derived: the Gauss-law count of the tilings chapter applied to the outline counts",
         notes="Under the Gauss law the free bits of a region are those on its boundary. For a Spectre patch the boundary "
               "is fractal, so the readable bits grow faster than the area law of a smooth boundary and slower than a "
               "volume law: at level 5, 13,533 bits for some thirty thousand tiles, more than half the register unreadable from "
               "outside. This is the tilings' version of the self-horizon chapter's bound, with a number for the exponent.",
         cites=["hr-gauging-monotile"], see=["tr_outline_recurrence", "tr_porod", "slf_boundary_bound"]),
    dict(key="tr_porod", entry="", model=MODEL, source_kind="textbook",
         title="Porod's law: the tail of the diffraction is the perimeter",
         latex=r"\lim_{k\to\infty}k^3\,\langle|F(\mathbf k)|^2\rangle_{\theta}=2P:\quad 28.0\ \text{(straight tile)},\ 33.2\ \text{(curved)}",
         source="textbook: Porod (1951); computed with the form factor of spectre-monotile-py",
         notes="What a diffraction experiment reads of a tile at large k is its perimeter, and of a patch its outline: the "
               "boundary, which is also where the register's free bits are. The two tiles, which tile the plane the same "
               "way, are told apart by their tails.",
         cites=["porod-1951"], see=["tr_boundary_scaling"]),
    dict(key="tr_vortices", entry="", model=MODEL, source_kind="derived",
         title="The folds of the form factor: phase vortices that repel and alternate in sign",
         latex=r"F(\mathbf k)=\int_{\rm tile}\ee^{\ii\mathbf k\cdot\mathbf x}\,\dd^2x:\quad \sum_j q_j=0,\quad "
               r"\mathrm{Var}(s_{\rm same})\ll\tfrac4\pi-1,\quad P(q_{\rm nn}=-q)>\tfrac12",
         source="derived: phase winding on a grid (spectre_fractal.py), nearest-neighbour statistics against a Poisson process in the plane",
         notes="The brain-like folds of the tile's diffraction pattern are valleys between isolated zeros of a complex entire "
               "function, with net charge zero. Zeros of the same charge repel, with spacings far more even than chance; "
               "zeros of opposite charge pair up, as for the phase singularities of random waves. The substrate chapter read the "
               "Riemann zeros as a mind's organs kept apart by repulsion; the resemblance of the picture to a cortex is "
               "only a resemblance, but the repulsion is computed.",
         cites=["berry-dennis-2000"], see=["tr_porod"]),
]
for e in entries:
    e["verified"] = verified[e["key"]]
kb = json.loads(KB.read_text(encoding="utf-8"))
kb = [e for e in kb if not e["key"].startswith("tr_")] + entries
KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(f"kb/equations.json: {len(kb)} entries")
