# Penchev: a concise combined edition

`penchev-combined.tex` joins abridged versions of the two papers ported in the parent folder:

- Part I: `../ssrn-6147368-latex.tex` (the fundamental theorem of the universe)
- Part II: `../the-four-letter-theorem-latex.tex` (the four-letter theorem; CC BY-NC-SA 4.0)

Build: `latexmk -xelatex penchev-combined` (XeLaTeX or LuaLaTeX, BibTeX, natbib/plainnat). 42 pages.

The title is that of the first paper. The front matter, abstracts, chapter notes, appendices and
references are set in `\footnotesize`; the author's running text is 11 pt.

## How it was made
- **Cut only.** Paragraphs are kept whole or omitted; none is rewritten. 165 of 350 paragraphs are kept
  (about 20,000 of 42,000 words). `selection.py` lists the kept paragraphs by their index in each port
  (indices count blank-line-separated blocks of the port's body, section headings included).
- A centred `[ ... ]` marks every omission; an italic `[Ed.: ...]` note opens each chapter.
- The corrections listed in the two `*-CHANGES.md` files carry over.

## What was added (all editorial, all in brackets)
- `\stmt{label}{name}`: 34 named, numbered statements (I.1–I.16, II.1–II.18). The names are reading aids
  written for this edition.
- `\eqmark{label}`: tags E1–E4 on key formulas left in the running text.
- `\xr{...}`: cross-links between statements, in both directions between the parts.
- `\hc{n}`: six markers H1–H6 for passages that may bear on Hartshorn (2026), collected in Appendix B.
  They were placed from that paper's abstract only.
- Appendix A: table of the labelled statements with pages and links.

## Bibliography
`penchev-combined.bib` is the union of the two ports' files (420 entries); the PDF lists only the 267
works cited in the retained text. One key differs from the ports: Part II's `detlefsen1980` (Detlefsen and
Luker) is `detlefsen1980-b`, because Part I has another Detlefsen (1980). Part II's `penchev2021jun8` is
merged into Part I's `penchev2021jun9` (the same SSRN paper).
