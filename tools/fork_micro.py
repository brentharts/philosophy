#!/usr/bin/env python3
"""Fork the tiny edition into the micro edition: chapters/X_tiny.tex -> chapters/X_micro.tex.

A one-time starting point, like tools/fork_alt.py and tools/fork_tiny.py. The _micro files are edited by hand
afterwards, so the script refuses to overwrite one that exists unless --force is given.

    tools/fork_micro.py            # write the _micro files that do not exist yet
    tools/fork_micro.py --force    # rewrite all of them (hand edits are lost)
    tools/fork_micro.py --plan     # print the plan with word counts and write nothing

The micro edition is for the reader who is not an expert in mathematics or physics, and it is at most a hundred
pages. The fork works on whole units: a unit is the text under one \\section, \\subsection or \\paragraph heading,
or one paragraph of a chapter's opening. PLAN gives each unit one of three fates:

    keep   stays in the main text (the default for anything PLAN does not name)
    small  stays, set in \\footnotesize inside a `technical' environment: the working, which the reader may skip
    drop   goes; the tiny, concise and full editions have it

Every proof goes. A California passage is never set small: it is lifted out of a small unit and kept, and one
in a dropped unit is kept if PLAN says ("keep-california"). References to labels the cut removed are left for
the hand edit, except a parenthesis that held nothing else, which goes with them; the script lists what is left.
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
CH = ROOT / "chapters"

# Chapter -> list of (heading text or "@intro:N" for the N-th opening paragraph, fate). First match wins; a
# heading is matched by substring.
PLAN = {
    "stockton": [],
    "self_horizon": [
        ("@intro:0", "drop"),
        ("What a boundary can hold", "small"),
        ("What I dropped", "drop"),
    ],
    "orientation": [],
    "bigbangless": [],
    "hidden_premise": [
        ("A state is what can be told apart", "small"),
        ("Tilings as state spaces", "small"),
    ],
    "hidden_substrate": [
        ("The proof, the shtuka and the tile", "drop"),
        ("Zizzi's register", "small"),
    ],
    "hidden_closure": [
        ("ER = EPR and the entanglement budget", "small"),
        ("Old holes and friends", "drop"),
        ("Why a boundary, and what a mind inside can read", "small"),
        ("Counting Big-Wow frames", "drop"),
        ("Near-copies cannot come from recurrence", "drop"),
        ("Two kinds of flipped tile", "small"),
        ("The entropy of the register, through two lenses", "drop"),
        ("Time as entanglement", "small"),
        ("Two-boundary precedents", "small"),
        ("Cost in Bell terms", "drop"),
        ("What can be copied across a collapse", "small"),
        ("Freedom within constraint", "drop"),
        ("Five questions, answered once", "keep-california"),
        ("Open problems", "small"),
    ],
    "constraints": [
        ("Determinism beyond time evolution", "small"),
        ("Where a count and a constraint part", "drop"),
    ],
    "barbour": [
        ("An arrow with no special past", "small"),
    ],
    "nariai": [
        ("Two horizons, one horizon", "small"),
        ("Gravity from a divergence", "drop"),
        ("Squeezed states", "drop"),
        ("What is not derived", "small"),
        ("A third kind of law", "small"),
    ],
    "relational": [
        ("@intro:0", "drop"),
        ("A state is what can be told apart", "small"),
        ("Labels.", "drop"),
        ("A reference is not described relative to itself", "small"),
        ("Frames, clocks and what is predicted", "drop"),
        ("What is predicted.", "drop"),
        ("A state that does not evolve.", "small"),
        ("A superposition relative to a frame.", "drop"),
        ("Friends and black holes.", "drop"),
        ("Two observers, one system", "small"),
    ],
    "taxonomy": [
        ("A taxonomy: statistical independence", "small"),
        ("All at once, made concrete", "small"),
    ],
    "transactions": [
        ("What is derived and what is assumed", "small"),
        ("The detector array, read as absorbers", "drop"),
        ("The problem in the counting principle", "small"),
    ],
    "cost": [],
    "objective_reduction": [
        ("A collapse with a clock, and a count that leaks", "small"),
        ("Offer and confirmation", "small"),
        ("had already found", "small"),
    ],
    "cell": [
        ("The physics under it", "small"),
        ("Topological protection", "small"),
        ("The calculation", "small"),
        ("The superquantum claim", "small"),
    ],
    "census": [
        ("A glitch, decided", "small"),
        ("A floor, on a condition", "small"),
    ],
    "ai_box": [
        ("Software since 1969", "small"),
    ],
    "register": [
        ("@intro:0", "drop"),
        ("A register that grows, and what can be copied", "small"),
        ("No cloning, and the way out", "small"),
    ],
    "shrinking_register": [
        ("@intro:0", "drop"),
        ("Real spectra without Hermiticity", "drop"),
        ("Pseudo-Hermiticity", "drop"),
        ("Loss that is real", "small"),
        ("Nothing is lost, and what that costs", "small"),
    ],
    "rational": [
        ("@intro:0", "drop"),
        ("Against the continuum: rational states", "small"),
        ("An orbit that closes", "drop"),
    ],
    "somos": [
        ("@intro:0", "drop"),
        ("A global guarantee with no local check", "small"),
        ("An integer sequence that knows a curve", "drop"),
        ("A register of fixed width", "drop"),
        ("A law no step generates", "small"),
    ],
    "tilings": [
        ("Curvature that moves", "drop"),
        ("Three dimensions: one direction per block", "drop"),
        ("From bits to spins", "drop"),
        ("Hinges that move", "drop"),
        ("Counting in windows", "small"),
        ("Three connections, with a warning", "drop"),
        ("What a ribbon spells", "small"),
    ],
    "synthesis": [
        ("The ledger", "small"),
        ("Reading path", "drop"),
        ("Projects", "drop"),
    ],
    "foundation": [],
    "sources": [],
}

HEAD = re.compile(r"^\\(section|subsection|paragraph)\*?\{", re.M)
CALI = re.compile(r"\\begin\{california\}.*?\\end\{california\}\n?", re.S)
PROOF = re.compile(r"\\begin\{proof\}.*?\\end\{proof\}\n?", re.S)


def heading_end(s: str, start: int) -> int:
    """Index just past the heading line that begins at `start` (its title braces may nest)."""
    i = s.index("{", start)
    depth = 0
    while True:
        depth += {"{": 1, "}": -1}.get(s[i], 0)
        i += 1
        if depth == 0:
            break
    nl = s.find("\n", i)
    return len(s) if nl < 0 else nl + 1


def units(src: str):
    """Yield (key, heading, body). The opening is split into paragraphs keyed @intro:N."""
    marks = [m.start() for m in HEAD.finditer(src)]
    intro = src[: marks[0]] if marks else src
    comments = "".join(l for l in intro.splitlines(True) if l.startswith("%"))
    text = "".join(l for l in intro.splitlines(True) if not l.startswith("%"))
    yield ("@comments", "", comments)
    for n, para in enumerate(p for p in re.split(r"\n\s*\n", text) if p.strip()):
        yield (f"@intro:{n}", "", para.strip() + "\n\n")
    for a, b in zip(marks, marks[1:] + [len(src)]):
        e = heading_end(src, a)
        yield (src[a:e], src[a:e], src[e:b])


def fate(chapter: str, key: str) -> str:
    for needle, f in PLAN.get(chapter, []):
        if needle in key:
            return f
    return "keep"


def small(body: str) -> str:
    """Set a unit's body small, lifting any California passage out of it."""
    passages = CALI.findall(body)
    body = CALI.sub("", body).strip()
    out = "\\begin{technical}\n" + body + "\n\\end{technical}\n\n" if body else ""
    return out + "".join(p + "\n" for p in passages)


def fork(chapter: str, src: str):
    out, stats = [], {"keep": 0, "small": 0, "drop": 0}
    for key, heading, body in units(src):
        f = "keep" if key == "@comments" else fate(chapter, key)
        body = PROOF.sub("", body)
        stats["drop" if f == "keep-california" else f] += len(body.split())
        if f == "keep":
            out.append(heading + body)
        elif f == "small":
            out.append(heading + small(body))
        elif f == "keep-california":
            out.extend(p + "\n" for p in CALI.findall(body))
    s = "".join(out)
    s = s.replace("TINY EDITION", "MICRO EDITION").replace("(tiny edition", "(tiny and micro editions")
    return re.sub(r"\n{3,}", "\n\n", s), stats


def dead_references(texts: dict):
    """References in the forked chapters to labels that no forked chapter (or book_micro.tex) defines."""
    book = ROOT / "book" / "book_micro.tex"
    everything = "".join(texts.values()) + (book.read_text(encoding="utf-8") if book.exists() else "")
    defined = set(re.findall(r"\\label\{([^}]*)\}", everything))
    dead = {}
    for name, s in texts.items():
        for m in re.finditer(r"\\(?:eq)?ref\*?\{([^}]*)\}|\\lref\{[^}]*\}\{([^}]*)\}|\\lrange\{[^}]*\}\{([^}]*)\}\{([^}]*)\}", s):
            for lab in m.groups():
                if lab and lab not in defined:
                    dead.setdefault(name, []).append(lab)
    return defined, dead


REFWORD = r"(?:[Ss]ections?|[Tt]hes[ie]s|[Pp]ropositions?|Prop\.|[Cc]laims?|[Ee]quations?|Eq\.|[Rr]emark|Postulates?|and|to|,|;|\s|~)"


def prune_parentheses(s: str, defined: set) -> str:
    """Remove a parenthesis that holds only pointers, all of them to labels that are gone."""
    def kill(m):
        inner = m.group(1)
        labs = re.findall(r"\\(?:eq)?ref\*?\{([^}]*)\}", inner)
        rest = re.sub(r"\\(?:eq)?ref\*?\{[^}]*\}", "", inner)
        if labs and all(l not in defined for l in labs) and re.fullmatch(REFWORD + "*", rest):
            return ""
        return m.group(0)
    return re.sub(r"[ ~]?\(([^()]*\\(?:eq)?ref[^()]*)\)", kill, s)


def main() -> int:
    force, plan_only = "--force" in sys.argv, "--plan" in sys.argv
    texts, total = {}, {"keep": 0, "small": 0, "drop": 0}
    for chapter in PLAN:
        src = CH / f"{chapter}_tiny.tex"
        texts[chapter], stats = fork(chapter, src.read_text(encoding="utf-8"))
        for k in total:
            total[k] += stats[k]
        if plan_only:
            print(f"{chapter:20s} keep {stats['keep']:5d}  small {stats['small']:5d}  drop {stats['drop']:5d}")
    if plan_only:
        print(f"{'total':20s} keep {total['keep']:5d}  small {total['small']:5d}  drop {total['drop']:5d}")
        return 0
    defined, _ = dead_references(texts)
    texts = {c: prune_parentheses(s, defined) for c, s in texts.items()}
    n = 0
    for chapter, s in texts.items():
        out = CH / f"{chapter}_micro.tex"
        if out.exists() and not force:
            print(f"kept   {out.name}")
            continue
        out.write_text(s, encoding="utf-8")
        n += 1
    print(f"wrote {n} _micro files")
    _, dead = dead_references(texts)
    for chapter, labs in dead.items():
        print(f"  {chapter}_micro.tex: {len(labs)} pointers to hand-edit: {' '.join(sorted(set(labs)))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
