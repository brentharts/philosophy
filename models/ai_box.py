#!/usr/bin/env python3
"""A process in a box: what a boundary lets out, what an exam question measures, and which way a language model is fitted.

Checks for the chapter "It Thinks, in a Box" (chapters/ai_box.tex); registers its equations in kb/equations.json.

    python3 models/ai_box.py           # run the checks, update the kb
    python3 models/ai_box.py --check   # run the checks only
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
KB = ROOT / "kb" / "equations.json"
MODEL = "ai_box"
R = sp.Rational
verified: dict[str, list[str]] = {k: [] for k in ("box_leak", "box_exam", "box_two_ways")}


def ok(key: str, cond: bool, text: str) -> None:
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


def bits(joint: dict) -> float:
    """Mutual information in bits of a joint distribution {(a, b): p}."""
    pa, pb = {}, {}
    for (a, b), p in joint.items():
        pa[a] = pa.get(a, 0) + p
        pb[b] = pb.get(b, 0) + p
    return sum(float(p) * math.log2(float(p / (pa[a] * pb[b]))) for (a, b), p in joint.items() if p)


# ---------------------------------------------------------------------------
# 1. What a box can leak: every program that turns a two-bit secret into one symbol of an alphabet A
# ---------------------------------------------------------------------------
secrets = range(4)
for A in (1, 2, 3):
    best = max(bits({(s, f[s]): R(1, 4) for s in secrets}) for f in itertools.product(range(A), repeat=4))
    ok("box_leak", best <= math.log2(A) + 1e-12,
       f"of the {A**4} possible programs that turn a two-bit secret into one of {A} possible messages, the leakiest gives away "
       f"{best:.3g} bit(s), not more than log2({A}) = {math.log2(A):.3g}")
two = max(bits({(s, (f[s], g[s])): R(1, 4) for s in secrets})
          for f in itertools.product(range(2), repeat=4) for g in itertools.product(range(2), repeat=4))
ok("box_leak", abs(two - 2) < 1e-12, "two yes-or-no messages are enough to give away the whole two-bit secret: the bound adds up")
# one word only, but the watcher sees in which of T slots it was said: the alphabet is T, not 1
ok("box_leak", abs(max(bits({(s, f[s]): R(1, 4) for s in secrets}) for f in itertools.product(range(4), repeat=4)) - 2) < 1e-12,
   "a box allowed a single word leaks the whole secret if the outside can see in which of four minutes it was said: "
   "timing is part of the alphabet (Lampson's covert channel)")
ok("box_leak", abs(math.log2(60) - 5.907) < 1e-3, "one word, timed to the minute within an hour, carries up to 5.9 bits")

# ---------------------------------------------------------------------------
# 2. A question whose answer is known. K: the student knows it (probability k). R: the reply is right.
#    A student who does not know guesses right with probability g; with probability a the reply comes from a
#    machine that is always right.
# ---------------------------------------------------------------------------
def exam(k, g, a) -> float:
    gg = a + (1 - a) * g
    return bits({("knows", "right"): k, ("not", "right"): (1 - k) * gg, ("not", "wrong"): (1 - k) * (1 - gg)})


# (i) nothing about the answer: the teacher holds a definite answer, so it has no entropy left to reduce
ok("box_exam", all(abs(bits({("42", r): p for r, p in d.items()})) < 1e-12
                   for d in ({"right": R(1, 2), "wrong": R(1, 2)}, {"right": R(9, 10), "wrong": R(1, 10)})),
   "given that the teacher already knows the answer, the reply carries zero bits about it, whatever the student says")
e0, e4 = exam(R(1, 2), 0, 0), exam(R(1, 2), R(1, 4), 0)
ok("box_exam", abs(e0 - 1) < 1e-12 and 0 < e4 < 1,
   f"about the student it carries at most one bit: 1 bit if half the class knows and nobody can guess, {e4:.2f} bits with four choices")
seq = [exam(R(1, 2), R(1, 4), R(i, 10)) for i in range(11)]
ok("box_exam", all(x > y for x, y in zip(seq, seq[1:])) and abs(seq[-1]) < 1e-12,
   f"when a share a of the replies comes from a machine that is always right the measurement fades, {seq[0]:.2f}, {seq[5]:.2f}, "
   f"{seq[9]:.3f} bits at a = 0, 1/2, 9/10, and is exactly zero at a = 1: the reply no longer depends on the student")

# ---------------------------------------------------------------------------
# 3. Which way a language model is fitted. p: what people say. q: what the model says.
#    Training minimises the cross-entropy -sum p ln q = H(p) + D(p||q).
# ---------------------------------------------------------------------------
def kl(p, q):
    return sp.oo if any(a and not b for a, b in zip(p, q)) else sum(a * sp.log(a / b) for a, b in zip(p, q) if a)


p = [R(1, 2), R(1, 4), R(1, 4), 0]                 # the fourth sentence is one nobody would say
q = [R(1, 4), R(1, 4), R(1, 4), R(1, 4)]
cross = -sum(a * sp.log(b) for a, b in zip(p, q) if a)
ent = -sum(a * sp.log(a) for a in p if a)
ok("box_two_ways", sp.simplify(cross - ent - kl(p, q)) == 0,
   "the training loss is the entropy of what people say plus D(people||model), so lowering the loss lowers that divergence")
ok("box_two_ways", kl(p, [R(1, 2), R(1, 2), 0, 0]) == sp.oo,
   "a model that gives probability zero to something people do say has infinite loss")
eps = sp.symbols("epsilon", positive=True)
qe = [(1 - eps) * x for x in p[:3]] + [eps]
de = sum(a * sp.log(a / b) for a, b in zip(p, qe) if a)
ok("box_two_ways", sp.simplify(sp.expand_log(de + sp.log(1 - eps), force=True)) == 0 and kl([x.subs(eps, R(1, 100)) for x in qe], p) == sp.oo,
   "a model that gives probability epsilon to something nobody says pays only -ln(1 - epsilon), about epsilon, while its own "
   "divergence from people, D(model||people), is infinite: the loss hardly notices")

# ---------------------------------------------------------------------------
entries = [
    dict(key="box_leak", entry="", model=MODEL, source_kind="derived",
         title="What a box can leak",
         latex=r"I(\text{inside};\text{outside})\ \le\ n\,\ln|A|,\qquad |A|=1\ \Rightarrow\ I=0",
         source="derived: the boundary bound of the self-horizon chapter, applied to a program that may send n symbols of an alphabet A",
         notes="The alphabet is everything the outside can distinguish, including when a message arrives. The bound limits how much "
               "leaves the box and says nothing about whether what leaves is true or well meant.",
         cites=["lampson-1973", "cover-thomas"], see=["slf_boundary_bound"]),
    dict(key="box_exam", entry="", model=MODEL, source_kind="derived",
         title="What a question with a known answer measures",
         latex=r"I(\text{answer};\text{reply}\,|\,\text{answer known})=0,\qquad I(\text{student};\text{reply})\ \le\ \ln2,"
               r"\qquad I(\text{student};\text{reply})\to0\ \text{as}\ a\to1",
         source="derived: mutual information of a right-or-wrong reply, with a the share of replies written by a machine",
         notes="A toy: one question, one bit of knowledge, a machine that is never wrong. It says what the reply tells the teacher. "
               "It does not say what answering does for the student, which is a question for experiment.",
         cites=["cover-thomas"], see=["box_leak"]),
    dict(key="box_two_ways", entry="", model=MODEL, source_kind="textbook",
         title="A language model is fitted to people, in one direction",
         latex=r"-\sum_xp(x)\ln q(x)=H(p)+D(p\,\|\,q),\qquad D(p\|q)=-\ln(1-\epsilon)\ \text{while}\ D(q\|p)=\infty",
         source="textbook: cross-entropy; the example puts weight epsilon on a sentence nobody would say",
         notes="p is the distribution of what people say and q the model's. This describes the pretraining objective only; later "
               "training on human preferences changes q and is not in the model.",
         cites=["cover-thomas"], see=["slf_kl_asymmetry"]),
]
for e in entries:
    e["verified"] = verified[e["key"]]
print(f"all checks passed: {sum(len(v) for v in verified.values())} statements in {len(entries)} entries")
if "--check" in sys.argv:
    for k, v in verified.items():
        print(k, *v, sep="\n  - ")
    sys.exit(0)
kb = json.loads(KB.read_text(encoding="utf-8"))
kb = [e for e in kb if not e["key"].startswith("box_")] + entries
KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(f"kb/equations.json: {len(kb)} entries")
