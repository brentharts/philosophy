#!/usr/bin/env python3
"""Fork the concise edition into the tiny edition: chapters/X_alt.tex -> chapters/X_tiny.tex.

A one-time starting point, like tools/fork_alt.py. The _tiny files are edited by hand afterwards, so the
script refuses to overwrite one that exists unless --force is given.

    tools/fork_tiny.py            # write the _tiny files that do not exist yet
    tools/fork_tiny.py --force    # rewrite all of them (hand edits are lost)

The tiny edition has no figures and no tables. The fork removes every figure, table and longtable
environment and every centred tabular, and leaves the sentences that pointed at them for the hand edit
(build once and read the list of undefined references).
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
CH = ROOT / "chapters"


def fork(src: str) -> str:
    s = src
    for env in ("figure", "table"):
        s = re.sub(r"\\begin\{%s\*?\}.*?\\end\{%s\*?\}\n?" % (env, env), "", s, flags=re.S)
    s = re.sub(r"\{\\footnotesize\\renewcommand\{\\arraystretch\}\{[^}]*\}\s*\\begin\{longtable\}.*?\\end\{longtable\}\}\n?",
               "", s, flags=re.S)
    s = re.sub(r"\\begin\{longtable\}.*?\\end\{longtable\}\n?", "", s, flags=re.S)
    s = re.sub(r"\\begin\{center\}(?:(?!\\end\{center\}).)*?\\begin\{tabularx?\}.*?\\end\{center\}\n?", "", s, flags=re.S)
    s = re.sub(r"\n{3,}", "\n\n", s)
    return s


def main() -> int:
    force = "--force" in sys.argv
    n = 0
    for f in sorted(CH.glob("*_alt.tex")):
        out = f.with_name(f.stem[:-4] + "_tiny.tex")
        if out.exists() and not force:
            print(f"kept   {out.name}")
            continue
        out.write_text(fork(f.read_text(encoding="utf-8")), encoding="utf-8")
        n += 1
    print(f"wrote {n} _tiny files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
