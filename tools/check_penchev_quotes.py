#!/usr/bin/env python3
"""Check that every quotation of Penchev in chapters/*_penchev.tex is word for word in the LaTeX ports.

A quotation is the body of a \\begin{penchev}{...} ... \\end{penchev} environment. Footnotes and the
\\yc{key}{text} citation links are removed from the ports before comparing, runs of white space count as one
space, and a trailing \\omitdots (the mark for a sentence cut short) is ignored. Exit status 1 if any fails.
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PORTS = ["Vasil_Penchev/ssrn-6147368-latex.tex", "Vasil_Penchev/the-four-letter-theorem-latex.tex"]


def port_text(path: pathlib.Path) -> str:
    t = path.read_text(encoding="utf-8")
    t = re.sub(r"%\n\\footnote\{(?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*\}", "", t)
    t = re.sub(r"\\yc\{[^}]*\}\{([^}]*)\}", r"\1", t)
    return re.sub(r"\s+", " ", t)


def main() -> int:
    ports = " ".join(port_text(ROOT / p) for p in PORTS)
    bad = total = 0
    for f in sorted((ROOT / "chapters").glob("*_penchev.tex")):
        for q in re.findall(r"\\begin\{penchev\}\{[^}]*\}(.*?)\\end\{penchev\}", f.read_text(encoding="utf-8"), flags=re.S):
            q = re.sub(r"\s+", " ", q.replace("\\omitdots", "")).strip()
            total += 1
            if q not in ports:
                bad += 1
                print(f"{f.name}: not found word for word: {q[:90]}...", file=sys.stderr)
    print(f"Penchev quotations: {total - bad} of {total} match the ports")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
