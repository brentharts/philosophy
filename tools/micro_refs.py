#!/usr/bin/env python3
"""Write book/references_micro.tex: the entries of book/references.tex that the micro edition cites, in the same order.

    tools/micro_refs.py           # the micro edition: book/book_micro.tex -> book/references_micro.tex
    tools/micro_refs.py simple    # the simple edition: book/book_simple.tex -> book/references_simple.tex

The micro edition (book/book_micro.tex and chapters/*_micro.tex) cites about half of the bibliography; this keeps
the other half out of it. `make book_micro` runs it before every build, so the file is never edited by hand.
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
BOOK = ROOT / "book"


def main() -> int:
    edition = sys.argv[1] if len(sys.argv) > 1 else "micro"
    book = (BOOK / f"book_{edition}.tex").read_text(encoding="utf-8")
    text = book
    for rel in re.findall(r"\\input\{([^}]*)\}", book):
        f = (BOOK / rel).with_suffix(".tex")
        if f.exists() and f.name not in ("preamble.tex", f"references_{edition}.tex"):
            text += f.read_text(encoding="utf-8")
    text = re.sub(r"(?m)(?<!\\)%.*$", "", text)
    cited = set()
    for group in re.findall(r"\\cite[tp]?\*?(?:\[[^\]]*\])*\{([^}]*)\}", text):
        cited.update(k.strip() for k in group.split(","))
    refs = (BOOK / "references.tex").read_text(encoding="utf-8")
    start = refs.index("\\begin{thebibliography}")
    body_start = refs.index("\n", start) + 1
    end = refs.index("\\end{thebibliography}")
    entries = re.split(r"(?m)^(?=\\bibitem)", refs[body_start:end])
    kept, known = [], set()
    for e in entries:
        m = re.match(r"\\bibitem(?:\[[^\]]*\])?\{([^}]*)\}", e)
        if not m:
            continue
        known.add(m.group(1))
        if m.group(1) in cited:
            kept.append(e.strip() + "\n")
    missing = sorted(cited - known)
    out = (f"% Written by tools/micro_refs.py from references.tex: the entries the {edition} edition cites. Do not edit.\n"
           + refs[start:body_start] + "\n".join(kept) + "\\end{thebibliography}\n")
    (BOOK / f"references_{edition}.tex").write_text(out, encoding="utf-8")
    print(f"references_{edition}.tex: {len(kept)} of {len(known)} entries")
    if missing:
        print("cited but not in references.tex: " + " ".join(missing), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
