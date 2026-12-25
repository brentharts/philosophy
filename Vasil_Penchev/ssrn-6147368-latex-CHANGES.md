# LaTeX port of ssrn-6147368.pdf: what differs from the source

Files: `ssrn-6147368-latex.tex`, `ssrn-6147368-latex.bib`, `ssrn-6147368-latex.pdf`.
Build: `latexmk -xelatex ssrn-6147368-latex` (XeLaTeX or LuaLaTeX, BibTeX, natbib/plainnat).
The port has its own file name so that compiling it cannot overwrite the original PDF.

## Corrections to the text
- Abstract: "the Big Bing itself" -> "the Big Bang itself".
- Section I: "(things ≡ manes)" -> "(things ≡ names)".
- Footnote 1: "Wright, Weigert (2019[ 2019a)" -> "(2019; 2019a)".
- Footnote list of Gödel-related papers: bare "(1951)" between Detlefsen and Jeroslow -> "Gödel (1951)".
- "Penchev 2021 June 8" -> "2021 June 9", the date of that entry in the reference list.
- Section II heading: the capitalised "Ω" is set as ω ("ORDER TYPE ω").
- A Cyrillic "Е" used for energy in "E = h..." is set as a Latin math E.

## Typographic normalisation
- Spaced hyphens used as dashes are en dashes: "Kochen - Specker" -> "Kochen–Specker", " - " -> " – ".
- Stray spaces before punctuation and doubled spaces removed; zero-width characters removed.
- A missing space restored after an inline formula in 5 places.
- All formulas are LaTeX math. The recurring ratio is a macro, `\Hfrac` (and `\Hbr` in brackets).
- Spellings left as in the source where the intent is not certain (e.g. "spinangle", "photoeffect",
  "Lövenheim", "anti-sometric", "tape sell").

## Bibliography
- The 250 hand-formatted references are BibTeX entries, typeset by `plainnat`: the entry layout and the
  sort order (e.g. "von Neumann" under V, same-author entries oldest first) follow that style, not the source.
- Author–year mentions in the text and footnotes keep their original wording and link to the entry
  (`\yc{key}{year}`): 234 of 250 entries are linked from the text; the rest are listed through `\nocite{*}`.
- Not linked, because the reference list has no such entry: "Rathjen (2008)", "Smoot, et al (1992)".
  "Skolem (1923)" links to the 1922 congress paper (printed 1923).
- Hartshorn (2026): the source gave a preprints.org download link; the entry now carries the title as
  published and https://doi.org/10.20944/preprints202601.1726.v1.
- DOIs are printed as clickable https://doi.org/ links; Penchev's SSRN abstract pages are kept beside them.
- Entries with irregular source formatting were filled in by hand (arXiv items, proceedings, series volumes).

## Fonts
- Text is TeX Gyre Termes (Times-like). Math uses TeX Gyre Termes Math when installed, otherwise Latin
  Modern Math. The Russian reference uses FreeSerif, Liberation Serif or DejaVu Serif via `\cyr{}`.
