#!/usr/bin/env python3
"""Fork the chapters into the concise edition: chapters/X.tex -> chapters/X_alt.tex.

This is a one-time starting point. The _alt files are edited by hand afterwards, so the script refuses to
overwrite one that exists unless --force is given.

    tools/fork_alt.py            # write the _alt files that do not exist yet
    tools/fork_alt.py --force    # rewrite all of them (hand edits are lost)

What it does to each chapter:
  * the abstract becomes the chapter's opening paragraph, and the keywords line goes;
  * the [checked: Eq. ...] tags and other pointers into Appendix D (The Checked Equations) go, since the
    concise edition has no Appendix D;
  * Appendices A--C become one appendix, \\ref{app:count};
  * "the derivation" becomes "the counting principle": the concise edition states its foundation in its
    own terms (chapters/foundation_alt.tex) and credits its sources there and in the Sources notes.
The three appendix chapters (verification, counting, edges) are not forked: foundation_alt.tex replaces them.
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
CH = ROOT / "chapters"
SKIP = {"verification", "counting", "edges", "appendix_checks"}
BR = r"\{(?:[^{}]|\{[^{}]*\})*\}"                       # one brace group, nesting one deep


def fork(src: str) -> str:
    s = src
    # 1. abstract -> opening paragraph
    s = re.sub(r"\\begin\{abstract\}\n", "", s)
    s = re.sub(r"\\keywords" + BR + r"\n", "", s)
    s = re.sub(r"\\end\{abstract\}\n", "", s)
    # 2. pointers into Appendix D
    s = re.sub(r"[ ~]*\\checked" + BR, "", s)
    s = re.sub(r",\s*Eqs?\.~\\eqref\{ceq:[^}]*\}(?:\s*and~\\eqref\{ceq:[^}]*\})?\)", ")", s)
    s = re.sub(r"\s*\(Eqs?\.~\\eqref\{ceq:[^}]*\}(?:\s*and~\\eqref\{ceq:[^}]*\})?\)", "", s)
    s = re.sub(r",\s*Eq\.~\\eqref\{ceq:[^}]*\}", "", s)
    s = re.sub(r";\s*Appendix~\\ref\{app:checks\}", "", s)
    # 3. one appendix
    s = s.replace(r"Appendices~\ref{app:mechanics}--\ref{app:edges}", r"Appendix~\ref{app:count}")
    s = s.replace(r"Appendix~\ref{app:mechanics}", r"Appendix~\ref{app:count}")
    # 4. the foundation in the book's own terms
    s = s.replace("the derivation's count", "the count")
    s = s.replace("the derivation paper", "the DERIVATION-PAPER")
    s = s.replace("The derivation of mechanics", "The counting principle")
    s = re.sub(r"\b([Tt])he derivation\b", r"\1he counting principle", s)
    s = s.replace("the DERIVATION-PAPER", "the derivation paper")
    return s


def main() -> int:
    force = "--force" in sys.argv
    n = 0
    for f in sorted(CH.glob("*.tex")):
        if f.stem.endswith("_alt") or f.stem in SKIP:
            continue
        out = f.with_name(f.stem + "_alt.tex")
        if out.exists() and not force:
            print(f"kept   {out.name}")
            continue
        out.write_text(fork(f.read_text(encoding="utf-8")), encoding="utf-8")
        n += 1
    print(f"wrote {n} _alt files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
