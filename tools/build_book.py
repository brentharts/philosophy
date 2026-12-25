#!/usr/bin/env python3
"""Build the book (book/book.tex) with latexmk.

The papers in this repository are chapters of one book that is compiled from
source, so cross-references (\\ref, \\cite) work between chapters. The chapter
files no longer build as standalone documents.

    tools/build_book.py                 # build book/book.pdf
    tools/build_book.py --force         # rebuild even if up to date
    tools/build_book.py --clean         # remove build files, keep the PDF
    tools/build_book.py --clean all     # remove build files and the PDF
    tools/build_book.py -v              # show the full latexmk output
    tools/build_book.py --engine xelatex
    tools/build_book.py --alt           # build book/book_alt.pdf, the concise edition (chapters/*_alt.tex sources)
    tools/build_book.py --tiny          # build book/book_tiny.pdf, the tiny edition (chapters/*_tiny.tex sources; no figures or tables)
    tools/build_book.py --micro         # build book/book_micro.pdf, the micro edition (chapters/*_micro.tex sources; at most 100 pages)
    tools/build_book.py --penchev       # build book/book_penchev.pdf, the simple edition with the Penchev chapters
    tools/build_book.py --simple        # build book/book_simple.pdf, the simple edition (chapters/*_simple.tex sources; about 60 pages, for all ages)
"""
import argparse
import shutil
import subprocess
import sys
import time
from pathlib import Path

BOOK_DIR = Path(__file__).resolve().parent.parent / "book"
BOOK_TEX = "book.tex"
TINY_TEX = "book_tiny.tex"
MICRO_TEX = "book_micro.tex"
SIMPLE_TEX = "book_simple.tex"
PENCHEV_TEX = "book_penchev.tex"
ALT_TEX = "book_alt.tex"
ENGINE_FLAGS = {"pdflatex": "-pdf", "xelatex": "-xelatex", "lualatex": "-lualatex"}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tiny", action="store_true",
                    help="build the tiny edition, book/book_tiny.tex (chapters/*_tiny.tex sources)")
    ap.add_argument("--simple", action="store_true",
                    help="build the simple edition, book/book_simple.tex (chapters/*_simple.tex sources)")
    ap.add_argument("--penchev", action="store_true",
                    help="build the Penchev edition, book/book_penchev.tex (the simple edition plus chapters/*_penchev.tex)")
    ap.add_argument("--micro", action="store_true",
                    help="build the micro edition, book/book_micro.tex (chapters/*_micro.tex sources)")
    ap.add_argument("--alt", action="store_true",
                    help="build the concise edition, book/book_alt.tex (chapters/*_alt.tex sources)")
    ap.add_argument("--engine", choices=ENGINE_FLAGS, default="pdflatex")
    ap.add_argument("--force", action="store_true", help="rebuild even if up to date (latexmk -g)")
    ap.add_argument("--clean", nargs="?", const="aux", choices=["aux", "all"],
                    help="clean instead of build: 'aux' keeps the PDF (-c), 'all' removes it too (-C)")
    ap.add_argument("--timeout", type=int, default=900, help="seconds before giving up (default 900)")
    ap.add_argument("-v", "--verbose", action="store_true", help="print the full latexmk output")
    args = ap.parse_args()

    if shutil.which("latexmk") is None:
        print("error: latexmk not found on PATH (install TeX Live / MiKTeX).", file=sys.stderr)
        return 127

    cmd = ["latexmk", ENGINE_FLAGS[args.engine]]
    if args.clean:
        cmd.append("-C" if args.clean == "all" else "-c")
    else:
        cmd += ["-interaction=nonstopmode", "-file-line-error", "-halt-on-error"]
        if args.force:
            cmd.append("-g")
    book_tex = ALT_TEX if args.alt else TINY_TEX if args.tiny else MICRO_TEX if args.micro else SIMPLE_TEX if args.simple else PENCHEV_TEX if args.penchev else BOOK_TEX
    cmd.append(book_tex)

    start = time.monotonic()
    try:
        proc = subprocess.run(cmd, cwd=BOOK_DIR, stdin=subprocess.DEVNULL,
                              capture_output=True, text=True, errors="replace",
                              timeout=args.timeout)
    except subprocess.TimeoutExpired:
        print(f"error: timed out after {args.timeout}s", file=sys.stderr)
        return 1
    log = proc.stdout + proc.stderr
    if args.verbose or proc.returncode != 0:
        print("\n".join(log.rstrip().splitlines()[None if args.verbose else -40:]))
    if proc.returncode != 0:
        print(f"\n[FAIL] {book_tex}", file=sys.stderr)
        return proc.returncode
    what = "cleaned" if args.clean else f"built {BOOK_DIR / book_tex.replace('.tex', '.pdf')}"
    print(f"[ok] {what}  ({time.monotonic() - start:.1f}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
