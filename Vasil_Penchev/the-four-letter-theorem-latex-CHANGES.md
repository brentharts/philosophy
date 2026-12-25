# LaTeX port of the-four-letter-theorem-...-universe.pdf: what differs from the source

Files: `the-four-letter-theorem-latex.tex`, `.bib`, `.pdf`.
Build: `latexmk -xelatex the-four-letter-theorem-latex` (XeLaTeX or LuaLaTeX, BibTeX, natbib/plainnat).
Source: Cambridge Open Engage preprint, doi:10.33774/coe-2026-zgxtr, licence CC BY-NC-SA 4.0.

## Front matter
- The Cambridge Open Engage footer printed on every page (DOI, ORCID, "not peer-reviewed", licence)
  appears once, as an unnumbered note on the first page.
- Section I starts on the first page after the abstract rather than on a new page.

## Corrections to the text
- Cyrillic look-alike letters inside English words (e.g. in "partial", "obedience", "Any", "one",
  "simultaneity") are Latin letters.
- "Boltzmann (1877; 1972)" -> "(1877; 1872)", the year of the entry in the reference list.
- Other spellings are left as in the source (e.g. "for-letter statement", "the the principle").

## Typographic normalisation
- Spaced hyphens used as dashes are en dashes ("Kochen - Specker" -> "Kochen–Specker").
- Stray spaces before punctuation, doubled spaces and zero-width characters removed.
- All formulas are LaTeX math; tall bars and brackets drawn from stacked glyphs are plain `|` and `[ ]`.

## Bibliography
- The 181 hand-formatted references are BibTeX entries typeset by `plainnat`; layout and sort order
  follow that style, not the source.
- Author–year mentions keep their wording and link to the entry (`\yc{key}{year}`): 175 of 181 entries
  are linked from the text, the rest are listed through `\nocite{*}`.
- "Hausdorff (1918)" links to the 1919 entry; "Noether's first theorem (1918)" links to Noether (1918).
- Slips in the reference list repaired so the entries parse: "Sekigawa, H. 2009)" -> "(2009)";
  "Chinese Journal of Physic" + "s"; a missing opening quote (Mandelbrot 1967) and closing quote
  (Hausdorff 1919); a stray "T" outside the italic title (Křížek 2024); duplicated initials
  (Goldstein, Recher); A. S. Balankin restored as third author of Samayoa et al. (2025).
- arXiv items carry `https://arxiv.org/abs/...` links; DOIs print as `https://doi.org/` links; long URLs
  broken across lines in the source are rejoined.

## Fonts
- Text is TeX Gyre Termes (Times-like). Math uses TeX Gyre Termes Math when installed, otherwise
  Latin Modern Math.
