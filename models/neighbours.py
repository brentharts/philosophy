#!/usr/bin/env python3
"""Introductions between neighbours: how much a nameless proposal gives away, and how far small rooms go.

Checks for the chapter "Back to Stockton" (chapters/neighbours.tex); registers its equations in kb/equations.json.

    python3 models/neighbours.py           # run the checks, update the kb
    python3 models/neighbours.py --check   # run the checks only
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
KB = ROOT / "kb" / "equations.json"
MODEL = "neighbours"
verified: dict[str, list[str]] = {k: [] for k in ("nbr_anonymous", "nbr_rooms")}


def ok(key: str, cond: bool, text: str) -> None:
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


lg = math.log2
# ---------------------------------------------------------------------------
# 1. A proposal carries no name. How many people could have sent it?
#    Assumed fields: category (2), two-hour slot in a week (7 days x 7 slots), neighbourhood (20), one interest (30).
#    Upper bound: every value equally likely and independent of the others.
# ---------------------------------------------------------------------------
CITY, PILOT = 320_000, 100
cat, slot, area, tag = 2, 49, 20, 30
need = lg(CITY)
ok("nbr_anonymous", 18.2 < need < 18.4, f"to single out one of {CITY:,} people takes {need:.1f} bits; one of {PILOT} takes {lg(PILOT):.1f}")
full = lg(cat * slot * area * tag)
left = CITY / (cat * slot * area * tag)
ok("nbr_anonymous", 15 < full < 17 and 5 < left < 6,
   f"category, two-hour slot, neighbourhood and one interest together carry up to {full:.1f} bits, so in a city of {CITY:,} "
   f"between five and six people on average fit a proposal that names nobody")
ok("nbr_anonymous", 2 * full > need and CITY / (cat * slot * area * tag) ** 2 < 1e-4,
   f"two such proposals known to come from the same box carry up to {2*full:.1f} bits, more than enough to single out one person")
lean = lg(cat * slot)
ok("nbr_anonymous", CITY / (cat * slot) > 3000 and lean > lg(PILOT) - 0.1 and PILOT / (cat * slot) < 1.1,
   f"category and slot alone carry {lean:.1f} bits: in the city more than three thousand people fit, but in a pilot of {PILOT} only about one does")
ok("nbr_anonymous", PILOT / cat == 50, f"in a pilot of {PILOT} a proposal that says only the category leaves fifty people it could be")

# ---------------------------------------------------------------------------
# 2. Rooms of three to eight
# ---------------------------------------------------------------------------
pairs = lambda k: k * (k - 1) // 2
ok("nbr_rooms", pairs(3) == 3 and pairs(8) == 28 and pairs(100) == 4950,
   "a room of three makes 3 pairs, a room of eight 28; a hundred households contain 4,950 pairs")
sat = math.ceil(150 / 7)
ok("nbr_rooms", sat == 22, f"someone who meets seven new people each time has met 150, Dunbar's figure, after {sat} rooms, less than half a year of Saturdays")
# a row of n houses has n-1 shared fences; it is one connected group only when every fence has an opening
n = 20
ok("nbr_rooms", abs(0.9 ** (n - 1) - 0.135) < 1e-3 and n - 1 == 19,
   f"a row of {n} houses has {n-1} shared fences, and if each has an opening with probability 0.9 the whole row is connected only 14 per "
   f"cent of the time: a block is finished fence by fence, not on average")

entries = [
    dict(key="nbr_anonymous", entry="", model=MODEL, source_kind="derived",
         title="How many people could have sent a proposal that names nobody",
         latex=r"\langle\text{senders}\rangle\ \ge\ \frac{N}{\prod_i|A_i|},\qquad "
               r"\text{one person singled out when}\ \sum_i\log_2|A_i|\ \ge\ \log_2N",
         source="derived: the leak bound of the box chapter applied to the fields of a message",
         notes="The field sizes are assumptions (2 categories, 49 two-hour slots, 20 neighbourhoods, 30 interests), taken uniform and "
               "independent. Real interests are not uniform, so a rare one gives away more than the average and a common one less.",
         cites=["cover-thomas"], see=["box_leak"]),
    dict(key="nbr_rooms", entry="", model=MODEL, source_kind="derived",
         title="Rooms of three to eight",
         latex=r"\text{pairs}(k)=\tfrac12k(k-1),\qquad \text{rooms to meet }M\ge\lceil M/(k-1)\rceil,\qquad P(\text{row connected})=p^{\,n-1}",
         source="derived: counting pairs, and a row of n houses joined through n-1 fences",
         notes="Meeting someone is not knowing them; the count says how fast acquaintance could grow, not that it would.",
         cites=["dunbar-1993"], see=[]),
]
for e in entries:
    e["verified"] = verified[e["key"]]
print(f"all checks passed: {sum(len(v) for v in verified.values())} statements in {len(entries)} entries")
if "--check" in sys.argv:
    for k, v in verified.items():
        print(k, *v, sep="\n  - ")
    sys.exit(0)
kb = json.loads(KB.read_text(encoding="utf-8"))
kb = [e for e in kb if not e["key"].startswith("nbr_")] + entries
KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(f"kb/equations.json: {len(kb)} entries")
