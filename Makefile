# The Hidden State: the book in book/, built from Part II's physics sources and the chapters in chapters/
.PHONY: book book_alt book_tiny book_micro book_simple book_penchev appendix import graph stats clean figures models paper paper-figures paper-models paper-runs paper-clean paper-noclock

book: appendix
	python3 tools/build_book.py

# The concise edition: book/book_alt.tex and chapters/*_alt.tex (hand-edited forks; tools/fork_alt.py made the first cut).
# No Appendix D, Appendices A-C as one, abstracts as chapter openings.
book_alt:
	python3 tools/build_book.py --alt

# The tiny edition: book/book_tiny.tex and chapters/*_tiny.tex (hand-edited forks of the concise edition;
# tools/fork_tiny.py made the first cut). No figures, no tables, and the author's Big Bangless chapter.
book_tiny:
	python3 tools/build_book.py --tiny

# The micro edition: book/book_micro.tex and chapters/*_micro.tex (hand-edited forks of the tiny edition;
# tools/fork_micro.py made the first cut). For the reader who is not an expert in mathematics or physics, and at
# most a hundred pages: the working is in small type, and the bibliography lists only what the edition cites.
book_micro:
	python3 tools/micro_refs.py
	python3 tools/build_book.py --micro

# The simple edition: book/book_simple.tex and chapters/*_simple.tex. Written from the author's sketch and the
# micro edition, for readers of all ages: Part I for elementary school, Part II for high school, Part III for
# the advanced reader. About sixty pages at most, with figures. Tags are [FACT], [IDEA], [GUESS].
book_simple:
	python3 tools/micro_refs.py simple
	python3 tools/build_book.py --simple

# The Penchev edition: book/book_penchev.tex. The simple edition's chapters unchanged, plus chapters/*_penchev.tex:
# three new chapters (one per Part) and back-matter additions that bring in God through Vasil Penchev's two papers.
# Every quotation of Penchev is checked word for word against the LaTeX ports in Vasil_Penchev/.
book_penchev:
	python3 tools/check_penchev_quotes.py
	python3 tools/micro_refs.py penchev
	python3 tools/build_book.py --penchev

# Regenerate chapters/appendix_checks.tex from kb/equations.json (the checked equations the chapters cite)
appendix:
	python3 tools/kb_appendix.py

# Re-import the chapters adapted from ../metaphysics (set META=/path/to/clone)
META ?= ../metaphysics
import:
	python3 tools/import_metaphysics.py $(META)
	python3 tools/kb_appendix.py

# The book as a graph (tools/book_graph.py): JSON, Graphviz and a PDF map in build/graph/
graph:
	mkdir -p build/graph
	python3 tools/book_graph.py --json build/graph/graph.json --dot build/graph/graph.dot --md build/graph/book_map.md --pdf build/graph

# Redraw the README figures from the book's models and tables
figures:
	python3 figures/make_all.py

# Re-run the book's own sympy models and re-register their checked equations in kb/equations.json
models:
	for m in models/*.py; do python3 $$m; done
	python3 tools/kb_appendix.py

# ---- The paper, papers/dead_stars/ -------------------------------------------------------------------------
# `make paper` builds the PDF from the committed figures and needs only TeX Live. The figure and model targets
# re-derive them; four of those read the two-field glitch simulation of vo_vela, cloned beside this repository
# (VO_VELA_REPO) and run into VO_RUNS by `make paper-runs` (about an hour on two cores, most of it the 128x256 grid).
PAPER        = papers/dead_stars
VO_VELA_REPO ?= ../vo_vela
VO_RUNS      ?= ../vo_runs
export VO_VELA_REPO VO_RUNS

paper:
	cd $(PAPER) && latexmk -pdf -interaction=nonstopmode -halt-on-error dead_stars.tex

# The philosophy-of-physics paper, papers/no_clock/ (no figures, no models; needs only TeX Live)
paper-noclock:
	cd papers/no_clock && latexmk -pdf -interaction=nonstopmode -halt-on-error no_clock.tex

# Models first (they write calculations/*.csv and kb/equations.json), then every figure the paper includes
paper-figures:
	python3 figures/fig_paper_ladder.py
	python3 figures/fig_paper_glitch.py
	python3 figures/fig_paper_regimes.py
	python3 figures/fig_paper_census.py
	python3 figures/fig_paper_tauR.py
	python3 figures/fig_ns_or_scales.py
	@if [ -f $(VO_VELA_REPO)/figures/scar_memory.png ]; then cp $(VO_VELA_REPO)/figures/scar_memory.png $(PAPER)/fig_scar_memory.png; \
	  cp $(VO_VELA_REPO)/figures/scar_memory.png figures/scar_memory.png; \
	  else echo "fig_scar_memory.png: kept (no $(VO_VELA_REPO)/figures/scar_memory.png)"; fi

paper-models:
	python3 models/census_or.py
	python3 models/glitch_or.py
	python3 models/collapse_heating.py
	python3 models/glitch_rd.py
	python3 models/glitch_bridge.py
	python3 tools/kb_appendix.py

# The simulation runs the paper analyses (vo_vela's scripts/crust_vorticity_rd.py, snapshots every 2/Omega_0)
RD = python3 $(VO_VELA_REPO)/scripts/crust_vorticity_rd.py --snap-every 2 --figdir $(VO_RUNS)
paper-runs:
	$(RD) --run default --outdir $(VO_RUNS)/results
	$(RD) --run regime2 --outdir $(VO_RUNS)/results
	$(RD) --run default --seed 7 --outdir $(VO_RUNS)/res_seed
	$(RD) --run default --nr 32 --nphi 64 --outdir $(VO_RUNS)/res
	$(RD) --run default --nr 128 --nphi 256 --outdir $(VO_RUNS)/res
	$(RD) --run regime3 --outdir $(VO_RUNS)/amp
	$(RD) --run large --outdir $(VO_RUNS)/amp

paper-clean:
	cd $(PAPER) && latexmk -c dead_stars.tex

stats:
	python3 tools/book_graph.py --stats

clean:
	python3 tools/build_book.py --clean
