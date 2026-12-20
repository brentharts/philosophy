#!/usr/bin/env python3
"""What neutron-star heating says about the two smearing lengths.

In Diosi's dynamical form of the DP model (Markovian, non-dissipative) every nucleon is heated at a rate
P = G hbar m N / (8 sqrt(pi) r_c^3) (Tilloy and Stace 2019, Eq. 11), so the heating per unit mass goes as r_c^-3, and
an isolated star radiating it as a black body settles at T_eq proportional to P^(1/4), i.e. to r_c^(-3/4). Tilloy and
Stace balance this against the coldest observed neutron star, about 0.28 MK, and find r_c >~ 1e-13 m, which excludes
a regulator of the size of a nucleon. Here the same scaling is applied to the two readings the paper carries.

The bound is on the dynamical model. Penrose's criterion tau = hbar/E_G alone specifies no dynamics and so no heating;
the reading a = 1 fm survives only in that form.

    python3 models/collapse_heating.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
KB = ROOT / "kb" / "equations.json"
MODEL = "collapse_heating"

r_bound = 1e-13          # m, Tilloy & Stace 2019, from the coldest observed neutron star
T_bound = 0.28e6         # K, the temperature that bound uses
a_GS = 0.54e-10          # m, Gran Sasso lower bound (Donadi et al. 2021)
a_P = 1e-15              # m, Penrose's nucleon-scale smearing

verified: dict[str, list[str]] = {"hcol_two_readings": []}


def ok(key, cond, text):
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


def heat_ratio(a):
    return (r_bound / a) ** 3


def T_eq(a):
    return T_bound * heat_ratio(a) ** 0.25


ok("hcol_two_readings", a_GS > r_bound > a_P,
   "the neutron-star heating bound r_c >~ 1e-13 m lies between the two readings: it excludes a = 1 fm in Diosi's "
   "dynamical model, as the Gran Sasso bound a >= 0.54 A already does, and is weaker than Gran Sasso by %.0f times"
   % (a_GS / r_bound))
ok("hcol_two_readings", heat_ratio(a_GS) < 1e-7 and 1e3 < T_eq(a_GS) < 1e4,
   "at a = 0.54 A the collapse heating is %.0e of what the coldest neutron star allows; radiated as a black body it would "
   "hold an otherwise cold old neutron star at about %.0f K, far below any observed surface temperature"
   % (heat_ratio(a_GS), T_eq(a_GS)))
ok("hcol_two_readings", T_eq(a_P) > 3e6,
   "at a = 1 fm it is %.0e times that allowance, and the same balance gives %.0e K: old neutron stars would glow at "
   "millions of kelvin" % (heat_ratio(a_P), T_eq(a_P)))

print(f"all checks passed: {sum(len(v) for v in verified.values())} statements")
for t in verified["hcol_two_readings"]:
    print(" ", t)
if __name__ == "__main__" and "--check" not in sys.argv:
    entry = dict(key="hcol_two_readings", entry="", model=MODEL, source_kind="derived",
                 title="Neutron-star heating and the two smearing lengths",
                 latex=r"P\propto a^{-3},\quad T_{\rm eq}\propto a^{-3/4};\quad a\gtrsim10^{-13}\,\mathrm{m}",
                 source="derived: the scaling of Tilloy and Stace (2019) applied to a = 1 fm and a = 0.54 A",
                 notes="Excludes Penrose's a = 1 fm in the dynamical DP model; leaves the Gran Sasso reading untouched by "
                       "eight orders of magnitude in heating.",
                 cites=["TilloyStace2019"], see=[], verified=verified["hcol_two_readings"])
    kb = json.loads(KB.read_text(encoding="utf-8"))
    kb = [e for e in kb if e["key"] != "hcol_two_readings"] + [entry]
    KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"kb/equations.json: {len(kb)} entries")
