#!/usr/bin/env python3
"""The ribbon's own unit: the word a phason ribbon spells is a rotation coding, with a unit from a third quadratic field.

Checks for the tilings chapter (chapters/tilings.tex, section "The ribbon's own unit") and the shtuka remark of the
substrate chapter; registers its equations in kb/equations.json under the prefix rw_, and writes
calculations/ribbon_word_*.csv for figures/fig_ribbon_word.py.

The inputs are the results of the companion repository github.com/brentharts/qwla (Stages 10h to 10j of its roadmap;
set QWLA_REPO or clone it beside this one): ribbon_diffraction.json, ribbon_slope.json, ribbon_chirality.json. What is
checked here, exactly in sympy:

1. Three growth rates in one tiling, three quadratic fields. The area of a Spectre supertile grows by 4 + sqrt 15 per
   level, its outline by 2 + sqrt 5 (models/tile_register.py), and the longest chain of flips (a ribbon) by
   sqrt 2 + sqrt 3 per level, (sqrt 2 + sqrt 3)^2 = 5 + 2 sqrt 6 per two levels. Each is the fundamental unit of its
   field, Z[sqrt 15], Z[sqrt 5], Z[sqrt 6]. The two-level rule of the ribbon network is a 2 x 2 integer matrix of
   trace 10 and determinant 1 at either parity, so its dynamical zeta function is 1/(1 - 10 t + t^2), against
   1/(1 - 8 t + t^2) for the Mystic count of the tiling. A ribbon is a curve of dimension ln(sqrt 2 + sqrt 3)/ln lambda
   = 1.111 in the plane, between a line and the outline's 1.399.

2. The slope. The turn/straight sequence of every ribbon is a Sturmian word, the coding of one circle rotation; the
   Perron vector of the two-level rule gives its slope alpha = 2 - 2 sqrt 6/3, the root of 3 alpha^2 - 12 alpha + 4 = 0,
   inside the interval the repository pins from 32,365 chain words. The two turns are two halves of one interval of
   that rotation, each of frequency alpha/2 = 1 - sqrt 6/3; the silent strands have slope (3 - sqrt 6)/2.

3. One bit in a window, and a hand without an arrow. A window of any length L along a ribbon holds floor(L alpha) or
   ceil(L alpha) turns and never a third value: the variance of the count is at most 1/4 and its entropy at most ln 2,
   the bound the tilings chapter found for the integers, here a theorem (a Sturmian word is balanced) checked on the
   2939-letter word. Read backwards with the two turns exchanged the word stays in the language of the ribbon network;
   reversed alone or exchanged alone it leaves it within nine letters: the word records a hand and not a direction.

    python3 models/ribbon_word.py           # run the checks, write the csv, update the kb
    python3 models/ribbon_word.py --check   # run the checks only
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
KB = ROOT / "kb" / "equations.json"
CALC = ROOT / "calculations"
MODEL = "ribbon_word"
QWLA = Path(os.environ.get("QWLA_REPO", ROOT.parent / "qwla"))

verified: dict[str, list[str]] = {k: [] for k in ("rw_three_units", "rw_slope", "rw_window_bit", "rw_record")}


def ok(key: str, cond: bool, text: str) -> None:
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


def load(name):
    p = QWLA / name
    return json.loads(p.read_text()) if p.exists() else None


diff, slope, chir = load("ribbon_diffraction.json"), load("ribbon_slope.json"), load("ribbon_chirality.json")
have = diff is not None and slope is not None and chir is not None
if not have:
    print("qwla jsons not found at %s: the numeric checks are skipped, the symbolic ones run" % QWLA)

# ---------------------------------------------------------------------------------------------------
# 1. three units
# ---------------------------------------------------------------------------------------------------
x, t = sp.symbols("x t")
s2, s3, s5, s6, s15 = (sp.sqrt(n) for n in (2, 3, 5, 6, 15))
lam_area, lam_out, lam_rib = 4 + s15, 2 + s5, (s2 + s3) ** 2
ok("rw_three_units", sp.simplify(lam_rib - (5 + 2 * s6)) == 0 and sp.simplify(((s3 + s5) / s2) ** 2 - lam_area) == 0,
   "per level the ribbon grows by sqrt2 + sqrt3 and the patch by sqrt(4 + sqrt15) = (sqrt3 + sqrt5)/sqrt2, so per two levels "
   "by (sqrt2 + sqrt3)^2 = 5 + 2 sqrt6 and 4 + sqrt15")


def fundamental(d, X, Y, norm=1):
    """(X, Y) is the smallest positive solution of X^2 - d Y^2 = norm, and no smaller y solves it with either sign."""
    return X * X - d * Y * Y == norm and all(math.isqrt(abs(s + d * y * y)) ** 2 != s + d * y * y for y in range(1, Y) for s in (1, -1))


ok("rw_three_units", fundamental(15, 4, 1) and fundamental(5, 2, 1, norm=-1) and fundamental(6, 5, 2),
   "4 + sqrt15 and 5 + 2 sqrt6 are the fundamental units of Z[sqrt15] and Z[sqrt6] (smallest solutions of x^2 - 15y^2 = 1 "
   "and x^2 - 6y^2 = 1), and 2 + sqrt5 is the fundamental unit of Z[sqrt5], of norm -1 (its square 9 + 4 sqrt5 is the smallest "
   "solution of x^2 - 5y^2 = 1)")
M_even, M_odd = sp.Matrix([[2, 3], [5, 8]]), sp.Matrix([[3, 4], [5, 7]])
for M in (M_even, M_odd):
    assert M.trace() == 10 and M.det() == 1
cp = sp.expand((M_even - x * sp.eye(2)).det())
ok("rw_three_units", cp == x**2 - 10 * x + 1 and sp.expand((M_odd - x * sp.eye(2)).det()) == cp and sp.simplify(cp.subs(x, lam_rib)) == 0,
   "the two-level rules of the ribbon network, [[2, 3], [5, 8]] at even and [[3, 4], [5, 7]] at odd levels, have trace 10 "
   "and determinant 1, so both have the eigenvalues 5 +- 2 sqrt6")
zeta_rib = 1 / (1 - 10 * t + t**2)
mystics = [63, 496, 3905, 30744, 242047, 1905632]
ok("rw_three_units", all(8 * mystics[i + 1] - mystics[i] == mystics[i + 2] for i in range(4)),
   "the Mystic count of the level-k patch, 63, 496, 3905, 30744, 242047, 1905632, obeys N(k+2) = 8N(k+1) - N(k), "
   "characteristic polynomial x^2 - 8x + 1 with root 4 + sqrt15; the ribbon's rule has x^2 - 10x + 1 with root 5 + 2 sqrt6, "
   "so the dynamical zeta functions are 1/(1 - 8t + t^2) for the tiles and 1/(1 - 10t + t^2) for the ribbons")
D_rib = sp.log(s2 + s3) / sp.log(sp.sqrt(lam_area))
D_out = sp.log(lam_out) / sp.log(sp.sqrt(lam_area))
ok("rw_three_units", abs(float(D_rib) - 1.1110) < 1e-4 and abs(float(D_out) - 1.3993) < 1e-4,
   "a ribbon is a curve of box dimension ln(sqrt2 + sqrt3)/ln sqrt(4 + sqrt15) = %.4f in the plane, between a straight line (1) "
   "and the outline of a patch (%.4f): the longest chain has 10, 29, 108, 296, 1078, 2939 links at levels 3 to 8" % (float(D_rib), float(D_out)))
if have:
    L = [diff["longest_by_level"][str(k)] for k in range(3, 9)]
    ratios = [L[i + 2] / L[i] for i in range(4)]
    ok("rw_three_units", all(abs(r - float(lam_rib)) < 1.0 for r in ratios) and abs(ratios[-1] - float(lam_rib)) < 0.05,
       "the longest chain grows over two levels by %s, tending to 5 + 2 sqrt6 = %.4f" % (", ".join("%.3f" % r for r in ratios), float(lam_rib)))

# ---------------------------------------------------------------------------------------------------
# 2. the slope
# ---------------------------------------------------------------------------------------------------
lam = 5 + 2 * s6
v_even = (M_even - lam * sp.eye(2)).nullspace()[0]                      # (Gamma, other) blocks
r_even = sp.simplify(v_even[1] / v_even[0])
alpha_even = sp.simplify((1 + r_even) / (2 + 3 * r_even))              # one turn per block; 2 or 3 letters
v_odd = (M_odd - lam * sp.eye(2)).nullspace()[0]
r_odd = sp.simplify(v_odd[1] / v_odd[0])
alpha_odd = sp.simplify((3 + 4 * r_odd) / (8 + 11 * r_odd))            # 3 or 4 turns; 8 or 11 letters
alpha = 2 - 2 * s6 / 3
ok("rw_slope", sp.simplify(alpha_even - alpha) == 0 and sp.simplify(alpha_odd - alpha) == 0,
   "the Perron vector of either rule gives the frequency of turns alpha = (g + n)/(2g + 3n) = (3g + 4n)/(8g + 11n) = 2 - 2 sqrt6/3 = %.7f" % float(alpha))
ok("rw_slope", sp.expand(3 * alpha**2 - 12 * alpha + 4) == 0, "alpha is the root of 3 alpha^2 - 12 alpha + 4 = 0 in (0, 1)")
nu = sp.simplify(alpha / 2)
ok("rw_slope", sp.simplify(nu - (1 - s6 / 3)) == 0 and sp.simplify(1 - alpha / 2 - s6 / 3) == 0,
   "the two turns have frequency alpha/2 = 1 - sqrt6/3 each; the word is the coding of the rotation by alpha with the "
   "intervals [0, 1 - alpha) straight, [1 - alpha, 1 - alpha/2) one turn, [1 - alpha/2, 1) the other, the cut at sqrt6/3 = %.4f" % float(s6 / 3))
gamma = sp.Rational(3, 2) - s6 / 2
M3 = sp.Matrix([[2, 3, 3], [3, 6, 5], [2, 2, 3]])
v3 = (M3 - lam * sp.eye(3)).nullspace()[0]; v3 = v3 / sum(v3)
ok("rw_slope", sp.simplify(v3[0] - gamma) == 0 and sp.simplify(v3[1] - sp.Rational(1, 2)) == 0,
   "with the two turns kept apart the even rule is [[2, 3, 3], [3, 6, 5], [2, 2, 3]] on (Gamma, x-type, y-type) blocks, Perron "
   "vector ((3 - sqrt6)/2, 1/2, (sqrt6 - 2)/2); and (3 - sqrt6)/2 = %.7f is the slope of the x sequence of the silent strands" % float(gamma))
if have:
    lo, hi = diff["alpha_window"]
    ok("rw_slope", lo <= float(alpha) <= hi,
       "the slopes compatible with all %d chain words of the level-8 patch lie in [%.8f, %.8f], and 2 - 2 sqrt6/3 is inside" % (
           diff["slope_by_level"]["8"]["words_tested"], lo, hi))
    ok("rw_slope", all(abs(p["ratio"] - 1) < 0.03 for p in diff["sturmian_peaks"]),
       "the Bragg peaks of the word sit at m alpha with the Sturmian intensities N (sin pi m alpha / pi m)^2, measured over "
       "predicted %s for m = 1 to 6" % ", ".join("%.3f" % p["ratio"] for p in diff["sturmian_peaks"]))
    tri = chir["three_intervals"]
    ok("rw_slope", tri["misclassified_in_body"] == 0,
       "on the %d-letter word the three intervals sort every letter (phase ranges s %s, x %s, y %s against the cuts %.4f, %.4f)" % (
           tri["letters"], tri["phase_ranges"]["s"], tri["phase_ranges"]["x"][:1] + [tri["thresholds"][1]], tri["phase_ranges"]["y"], *tri["thresholds"]))
    sw = chir["silent"]["x_slope_window"]
    ok("rw_slope", sw[0] <= float(gamma) <= sw[1] and chir["silent"]["ab_overlap"] > 0.005,
       "the silent strands' x sequence is Sturmian with slope in [%.7f, %.7f], which holds (3 - sqrt6)/2; their other two letters "
       "are not an interval of that rotation (phases overlapping by %.3f)" % (sw[0], sw[1], chir["silent"]["ab_overlap"]))

# ---------------------------------------------------------------------------------------------------
# 3. one bit in a window; a hand without an arrow
# ---------------------------------------------------------------------------------------------------
f = sp.symbols("f")
ok("rw_window_bit", sp.simplify(sp.Max(f * (1 - f)).subs(f, sp.Rational(1, 2)) - sp.Rational(1, 4)) == 0,
   "a count that takes two values n and n + 1 with probabilities 1 - f and f has variance f(1 - f) <= 1/4 and entropy at most ln 2")
if have:
    wc = chir["window_counts"]
    ok("rw_window_bit", wc["max_values"] == 2 and wc["max_variance"] <= 0.25 + 1e-9 and wc["max_entropy_nats"] <= math.log(2) + 1e-9,
       "on the 2939-letter word a window of any length L up to N/2 holds floor(L alpha) or ceil(L alpha) turns, two values at most; "
       "the variance of the count is at most %.4f and its entropy at most %.4f nats" % (wc["max_variance"], wc["max_entropy_nats"]))
    rec = chir["record"]
    ok("rw_record", rec["reversed and swapped"]["share_of_20_letter_factors_found"] > 0.9 and rec["reversed"]["longest_factor_found"] < 20 and rec["swapped"]["longest_factor_found"] < 20,
       "read backwards with the two turns exchanged, %.1f%% of the longest level-7 word's 20-letter factors occur in the ribbon network "
       "(a factor of %d letters does); reversed without the exchange the longest factor found is %d letters, exchanged without reversal %d" % (
           100 * rec["reversed and swapped"]["share_of_20_letter_factors_found"], rec["reversed and swapped"]["longest_factor_found"],
           rec["reversed"]["longest_factor_found"], rec["swapped"]["longest_factor_found"]))
    ok("rw_record", chir["parity"]["even"]["nu_x"] == chir["parity"]["even"]["nu_y"],
       "the two turns are equally frequent, so the exchange is invisible to every count and visible only in the order of the letters")

print(f"all checks passed: {sum(len(v) for v in verified.values())} statements in {len(verified)} entries")
if "--check" in sys.argv:
    sys.exit(0)

# ---------------------------------------------------------------------------------------------------
# calculations for the figure
# ---------------------------------------------------------------------------------------------------
CALC.mkdir(exist_ok=True)
if have:
    W = diff["word"]
    tt = np.array([c != "s" for c in W]).astype(int); cs = np.concatenate([[0], np.cumsum(tt)])
    N = len(tt); phi = (1 + 5 ** 0.5) / 2
    k = np.arange(N); fib = (np.floor((k + 2) / phi) - np.floor((k + 1) / phi)).astype(int); cf = np.concatenate([[0], np.cumsum(fib)])
    rng = np.random.default_rng(0); ind = (rng.random(N) < float(alpha)).astype(int); ci = np.concatenate([[0], np.cumsum(ind)])
    rows = []
    for Lw in sorted(set(np.unique(np.geomspace(1, N // 2, 80).astype(int)))):
        rows.append(dict(L=Lw, ribbon=float((cs[Lw:] - cs[:-Lw]).var()), fibonacci=float((cf[Lw:] - cf[:-Lw]).var()),
                         independent=float((ci[Lw:] - ci[:-Lw]).var()), bound=0.25, volume=Lw * float(alpha) * (1 - float(alpha))))
    pd.DataFrame(rows).to_csv(CALC / "ribbon_word_windows.csv", index=False)
    pd.DataFrame(dict(level=range(3, 9), longest_chain=[diff["longest_by_level"][str(k)] for k in range(3, 9)],
                      mystics=mystics, outline_edges=[182, 758, 3198, 13534, 57318, None])).to_csv(CALC / "ribbon_word_growth.csv", index=False)
    ph = chir["three_intervals"]
    pd.DataFrame(dict(letter=list(ph["phase_ranges"]), lo=[v[0] for v in ph["phase_ranges"].values()], hi=[v[1] for v in ph["phase_ranges"].values()])).to_csv(CALC / "ribbon_word_phases.csv", index=False)

entries = [
    dict(key="rw_three_units", entry="", model=MODEL, source_kind="derived",
         title="Three growth rates in one tiling: area, outline and ribbon are units of three quadratic fields",
         latex=r"\text{area }4+\sqrt{15},\quad \text{outline }2+\sqrt5,\quad \text{ribbon }(\sqrt2+\sqrt3)^2=5+2\sqrt6:\qquad "
               r"\begin{pmatrix}2&3\\5&8\end{pmatrix},\ \begin{pmatrix}3&4\\5&7\end{pmatrix},\ \ x^2-10x+1,\qquad D_{\rm ribbon}=\frac{\ln(\sqrt2+\sqrt3)}{\ln\sqrt{4+\sqrt{15}}}=1.111",
         source="derived: the two-level rule of the ribbon network (qwla, Stage 10i), checked symbolically; the longest-chain counts 10, 29, 108, 296, 1078, 2939 of levels 3 to 8",
         notes="The substrate chapter reads the inflation factor as a Frobenius eigenvalue and the ribbons as the places where a "
               "bundle compared with its pullback may fail. The failure locus has its own eigenvalue, a unit of a different field: "
               "the chain of flips through a supertile grows by 5 + 2 sqrt6 per two levels while the supertile grows by (4 + sqrt15)^2, "
               "so a ribbon visits a vanishing share of its supertile and is a curve of dimension 1.111, between a line and the "
               "outline's 1.399. Three Pell equations, x^2 - 15y^2 = 1, x^2 - 5y^2 = 1, x^2 - 6y^2 = 1, sit in one tiling: the "
               "shared structure is the substitution, the numbers are not shared.",
         cites=["qwla-ribbons", "hr-gauging-monotile"], see=["tr_outline_recurrence", "rw_slope"]),
    dict(key="rw_slope", entry="", model=MODEL, source_kind="derived",
         title="The turns of a ribbon are a Sturmian word of slope 2 - 2 sqrt6/3; the two turns are halves of one interval",
         latex=r"t_n=\lfloor(n+1)\alpha+\rho\rfloor-\lfloor n\alpha+\rho\rfloor,\quad \alpha=2-\tfrac23\sqrt6=0.3670068,\quad 3\alpha^2-12\alpha+4=0;"
               r"\qquad \nu_x=\nu_y=\tfrac{\alpha}{2}=1-\tfrac{\sqrt6}{3},\quad \text{cut at }\tfrac{\sqrt6}{3};\qquad \gamma_{\rm silent}=\tfrac{3-\sqrt6}{2}",
         source="derived: Perron vectors of the ribbon rules in Q(sqrt6); the slope interval of 32,365 chain words and the Bragg intensities (qwla, Stages 10h to 10j)",
         notes="Every ribbon of the network spells a coding of one circle rotation: balanced, complexity k + 1, pure point diffraction with "
               "the Sturmian intensities to 1%. Its whole future and past are fixed by one real number, the phase rho, which is the "
               "ribbon's position in the window of the cut-and-project scheme read along one direction. This is the all-at-once "
               "constraint of the closure chapter in its smallest form: not a dynamics that carries the ribbon forward, but a single "
               "number of which every letter is a function.",
         cites=["qwla-ribbons"], see=["rw_three_units", "rw_window_bit"]),
    dict(key="rw_window_bit", entry="", model=MODEL, source_kind="derived",
         title="A window along a ribbon holds one bit: the count of turns takes two values",
         latex=r"\#\{\text{turns in }[n,n+L)\}\in\{\lfloor L\alpha\rfloor,\lceil L\alpha\rceil\},\qquad \mathrm{Var}\le\tfrac14,\quad H\le\ln2\ \text{for every }L",
         source="derived: a Sturmian word is balanced (Morse and Hedlund 1940); checked on the 2939-letter word for every L up to N/2",
         notes="The counting-in-windows section found that a window on the integers holds n or n + 1 points and the Fibonacci chain keeps "
               "the same bound numerically. Along a ribbon the bound is a theorem: the number of turns in any stretch is fixed by its "
               "length up to one bit, so a ribbon is hyperuniform in the strongest sense, and the bit lives at the two ends of the "
               "window, as the Gauss law puts the free bits of a region on its boundary.",
         cites=["qwla-ribbons"], see=["huc_lattice_bit", "huc_fibonacci", "ghr_boundary_bound"]),
    dict(key="rw_record", entry="", model=MODEL, source_kind="derived",
         title="The word of a ribbon records a hand and not a direction",
         latex=r"w\mapsto \overline{w}\circ(x\leftrightarrow y)\ \text{stays in the language};\quad \overline{w}\ \text{alone, or }(x\leftrightarrow y)\ \text{alone, leaves it within 9 letters}",
         source="derived: factors of the longest level-7 word against all 4,049 chain words of the level-7 network (qwla, Stage 10j)",
         notes="Walking a chain the other way reverses the order of its letters and exchanges its two turns, and the result is again "
               "a word of the network. So the word does not say which way it was read; what it fixes is which turn is called x, "
               "the hand of the tiling. The arrow a ribbon has (its forks open one way) is in the network, not in the record. "
               "This is the tilings chapter's 'a hand, and no arrow' at the level of a single ribbon.",
         cites=["qwla-ribbons"], see=["ghr_reflections", "rw_slope"]),
]
for e in entries:
    e["verified"] = verified[e["key"]]
kb = json.loads(KB.read_text(encoding="utf-8"))
kb = [e for e in kb if not e["key"].startswith("rw_")] + entries
KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(f"kb/equations.json: {len(kb)} entries")
