## Papers
- https://www.researchsquare.com/article/rs-12216505/v1 "Proto-Experience in Dead Stars? Diósi–Penrose Bounds on Superfluid Vortices and Pulsar Glitches"
  

## The book in figures

Each figure is drawn by a script in [`figures/`](figures/) from the book's own models and tables; `python3 figures/make_all.py` regenerates them.

| | |
|:--:|:--:|
| [![The Page curve for 12 qubits](figures/page_curve.png)](figures/fig_page_curve.py) | [![Somos sequences and a 53-bit register](figures/somos_register.png)](figures/fig_somos_register.py) |
| *A register that shrinks.* Hand the qubits of a pure register to the outside one at a time: the entropy of what has left rises as if each were thermal, peaks at half, and falls to zero. Nothing is lost; it is counted from the other side of a cut. (Part V) | *Where integrality fails.* Somos-4 to -7 are integer forever by the Laurent phenomenon; Somos-8 gives seventeen integers and then 420514/7. A 64-bit float run leaves the exact sequence where the numerator passes 2⁵³, at an index the growth law predicts. (Part V) |
| [![Diósi–Penrose reduction time of a phonon condensate](figures/dp_reduction.png)](figures/fig_dp_reduction.py) | [![Riemann zero spacings against GUE](figures/riemann_gue.png)](figures/fig_riemann_gue.py) |
| *From mind to cell.* The gravitational reduction time of a phonon condensate in a microtubule lattice is 10⁵ to 10¹⁹ s; Orch OR's 25 ms is out of reach for every smearing length the Gran Sasso experiment allows. (Part IV) | *The anatomy of a mind.* The unfolded spacings of the first 400 Riemann zeros repel like the eigenvalues of a random Hermitian matrix. The zeros were proved to lie on the critical line in November 2026; the chapter says what that did to the thought experiment. (Part I) |
| [![The event horizon of the self](figures/self_horizon.png)](figures/fig_self_horizon.py) | [![The capacity ladder](figures/capacity_ladder.png)](figures/fig_capacity_ladder.py) |
| *The event horizon of the self.* A self is a distribution behind a Markov blanket. Its divergence from the world is finite while it stays inside the world's support and infinite the moment it does not; the reverse divergence is infinite already. *I am because you are*, as information theory. (Part I) | *How large can a mind become?* Bits by what a mind is made of: matter falls 18 orders short of the cosmic horizon, so the largest mind must be made of gravitational degrees of freedom, and the Nariai limit is the top rung. (Part I) |
| [![Two horizons become one](figures/nariai_horizons.png)](figures/fig_nariai_horizons.py) | [![Squeezed flux on the Nariai horizon](figures/nariai_flux.png)](figures/fig_nariai_flux.py) |
| *Gravity from a divergence.* The black-hole and cosmological horizons of Schwarzschild–de Sitter merge at the Nariai limit into one sphere of area 4π/Λ with one temperature. There the entropic derivation of the Einstein equations (Jacobson; Dorau and Much) has every term finite, and the chapter says what it still does not derive: the 1/4, and the sign of the area change. (Part II) | *Borrowing and paying back.* A squeezed excitation of the horizon violates the null energy condition in windows of boost time; weighted by the modular weight the windows sum to zero. The algebra behind the cancellation is proved in Lean; the companion repository is [NariaiRelativeEntropy](https://github.com/brentharts/NariaiRelativeEntropy). (Part II) |
| [![Where objective reduction is happening now](papers/dead_stars/fig_census.png)](figures/fig_paper_census.py) | [![What an X-ray reads of a register](figures/tile_register.png)](figures/fig_tile_register.py) |
| *Where it is happening now.* If every objective reduction is a moment of proto-experience, the count can be taken: 10¹⁹ dead neutron stars at the creep floor, cold dust grains and, if strange matter is stable, nuggets of it, against humanity's 3×10¹¹ conscious moments a second. Granted that creep stays coherent long enough, the cosmos is ahead by thirteen to forty-seven orders of magnitude; the famous thirty-three million years belongs to a nucleon, not an electron, and a phonon is light while a displacement is heavy. (Part IV) | *Counting on tilings.* Under the Gauss law a region's free bits are those on its boundary, and for a Spectre patch the boundary is fractal: the outline edges obey B(n+3) = 5B(n+2) − 3B(n+1) − B(n), so readable bits grow as (area)^0.70, between an area law and a volume law. Porod's law says the tail of the diffraction pattern is the perimeter: what an X-ray sends back from a register is exactly the count the Gauss law says is there. (Part V) |
| [![The zeros of a tile's form factor](figures/tile_vortices.png)](figures/fig_tile_vortices.py) | [![The ribbon's own unit](figures/ribbon_word.png)](figures/fig_ribbon_word.py) |
| *A substrate and its anatomy.* The diffraction of a single Spectre is folded like a cortex. The folds are valleys between the isolated zeros of an entire function; zeros of the same charge repel, far more evenly spaced than chance, and zeros of opposite charge pair, as for the phase singularities of a random wave. Same-sign repulsion is the rule the book found for the Riemann zeros; the resemblance to a brain is a resemblance. (Part I) | *The ribbon's own unit.* Every flip of a Spectre tiling is a ribbon, and the word a ribbon spells is the coding of one circle rotation, slope 2 − 2√6/3: its growth rate (√2+√3)² = 5+2√6 is a unit of ℤ[√6] where the tiles use ℤ[√15] and the outline ℤ[√5]; any window along it holds one bit; read backwards with the turns exchanged it is the same language, so the record has a hand and no direction. (Part V) |

## A result worth reading first

The book's chapter on the cell ends with a calculation that nobody had done. A phonon condensate in a microtubule lattice is a persistent superposition of very little displaced mass: in the zero-point superposition of the 0.314 THz collective mode, each nucleus moves by about 10⁻¹⁷ m. Put that into the Diósi–Penrose reduction time τ = ħ/E_G and, for a neuron's 10⁹ tubulin dimers, τ is 6 × 10⁴ s on Penrose's most aggressive smearing length (1 fm) and 10¹⁹ s, twenty times the age of the universe, on the length the Gran Sasso experiment allows (0.54 Å). The same table shows that the 25 ms Orch OR needs is unreachable even with every nucleus of those 10⁹ dimers fully separated from its copy unless the smearing length is at or below 1 fm, the version the Gran Sasso test excludes.

So the biology of the cell chapter and Penrose's gravitational argument point the same way at exactly one place: a phonon condensate is in the regime where gravitational reduction is slow, and whatever ends it is the environment, not gravity. That fits Neven et al.'s conjecture that experience accompanies the *formation* of a superposition better than Orch OR's reduction. The table is in `calculations/dp_phonon_table.csv`, the code in `calculations/dp_phonon.py` (numpy, scipy, pandas), and the discussion in the chapter *From Mind to Cell*.

## Where it is happening now

The book's newest chapter (Part IV, *Where It Is Happening Now*) takes the subtitle literally. If, as Penrose and Hameroff say, every objective reduction is a moment of proto-experience and brains only orchestrate such moments, then "where is most of the universe's experience?" is a count, and the chapter takes it. It began as a brainstorm about a lone electron in deep space and ended, after every number was recomputed in the book's own Diósi–Penrose conventions (`models/census_or.py`, 27 checks, 8 equations in Appendix D), with most of the brainstorm corrected and a census.

[![Where objective reduction is happening now](papers/dead_stars/fig_census.png)](figures/fig_paper_census.py)

What the recomputation found:

- **Whose thirty-three million years.** The figure that circulates for "a single electron held in superposition" is Penrose's figure for a *nucleon* smeared over its own radius, τ = ħ√π a/(G m²) at a = 1 fm. An electron takes (m_p/m_e)² ≈ 3.4 million times longer; at the smearing length the Gran Sasso experiment allows, even the nucleon takes a hundred ages of the universe.
- **The particle that owns the long time is the one the background leaves alone.** A free electron Thomson-scatters a CMB photon every 3,900 years and cannot last; a free proton, with the cross-section smaller by (m_e/m_p)², is struck once in thirteen billion years. No cave, no cold cavity: and nothing left to itself in the present universe is colder than 2.7 K anyway (0.1 K arrives 57 Gyr from now).
- **A crystal protects the wrong coherence.** Colour centres keep a *spin* superposition for seconds, and a spin superposition displaces no mass: E_G = 0, and gravity never acts.
- **Nuclear-density matter is the one place the Gran Sasso bound drops out.** For a uniform sphere displaced as a whole, E_G = (G M²/R)[λ²/2 − 3λ³/16 + λ⁵/160] does not depend on the smearing length, and the density enters squared: a nanometre of CFL strange matter displaced by a picometre reduces in a nanosecond on any reading of the parameter. Its zero-point breathing mode, by contrast, reduces in seventeen years. *A phonon is light; a displacement is heavy*, the result of the cell chapter again, which rules out the "strangelet as a quantum computer" picture for the same reason it ruled out Orch OR for a phonon condensate.
- **Dead stars.** The vortices of a spinning-down neutron star hop between pinning sites at a rate 2πR³|Ω̇|/(3κℓ) that is independent of the spin: 4×10²² per second for Vela, 10¹⁶ for a dead star a billion years old (the brainstorm had 10⁴–10⁶). Gravity does not end single hops: a nanometre of vortex takes two hundred years. What it can end is the creep as a whole, at least f* = (E₁H_L/ħ)^½ times a second if the creep stays coherent for 1/f*. In a dead star that is 6×10⁵ times a second at the Gran Sasso bound and 2×10⁹ at a = 1 fm. If the creep decoheres sooner, the count is zero. A glitch is decided at once, in 10⁻²⁸ s.
- **The census.** 8.2 billion people at 40 Hz make 3×10¹¹ conscious moments a second. At the creep floor, 10¹⁹ dead stars make 6×10²⁴ reductions a second at the Gran Sasso bound, and 2×10²⁸ at a = 1 fm. The 1 fm reading holds only for Penrose's criterion without Diósi's dynamics: in that dynamics, the heating it would cause rules it out against the coldest observed neutron star. The cold dust, at the measured cosmic dust density (Ω_d = 1.1×10⁻⁶), makes 2×10⁵⁶ reductions a second at a = 1 fm, with a range of two decades either way from the two fractions assumed; at the Gran Sasso bound 4×10⁵¹ is a ceiling, since the cloud's gas breaks the superpositions 3×10⁷ times faster than gravity. (Versions before v25 put 10¹⁴ nuclei in a 70 nm grain; it holds 1.2×10⁸. The per-grain times changed, the totals did not.) Strange-matter nuggets, if they exist, make 10⁵⁹ at the GWTC-3 merger rate. The cosmos is ahead by thirteen to forty-seven orders of magnitude, so the subtitle now says only that the universe is already awake in its dead stars. The thought experiment's single fictional mind, 10¹⁴ patches at 10²¹ Hz, comes to 10³⁵, seven to ten orders above every dead star together. An earlier count of every hop made the two equal, by a convention the line energy retired.
- **What the count cannot count.** Orchestration. A nugget of CFL matter is blind, its MeV gap admits nothing, so by the book's own definition of a self (a distribution behind a Markov blanket, Chapter 2) it is not one; a neutron star has a magnetosphere, a crust that quakes and a timing the universe can read. If the subtitle's waking universe is anywhere, they are in the one object in the census that has an other.

The same revision reshaped the book around its argument rather than its sources: *How to Read This Book* now comes before the thought experiment; Part IV runs brain → cell → cosmos; the two register chapters open a retitled Part V, *Registers Against the Continuum* (a register can grow, seem to shrink, be rational, fail to stay integer, be a tiling); the thought experiment's claim ledger is merged into the book's single ledger in Part VI; and every chapter's sources are collected at the back.

## The concise edition

`make book_alt` builds `book/book_alt.pdf` from `book/book_alt.tex` and the `chapters/*_alt.tex` sources: about 195 pages against 245.

- **No Appendix D.** The checked equations stay in the full edition and in `models/`; the `[checked: ...]` tags are gone from the text.
- **One appendix for the foundations.** `chapters/foundation_alt.tex`, *The Counting Principle*, replaces Appendices A-C: four statements, the four places they stop, a thesis on choice, and a section saying whose work it rests on.
- **Chapter openings, not abstracts.** Each chapter's abstract is now its first paragraph.
- **Its own vocabulary.** The running text says "the counting principle" and credits Carcassi and Aidala once in Chapter 1, once in the appendix, and in the Sources notes.

The `_alt` files are hand-edited forks. `tools/fork_alt.py` made the first cut and will not overwrite them unless given `--force`.

## The tiny edition

`make book_tiny` builds `book/book_tiny.pdf` from `book/book_tiny.tex` and the `chapters/*_tiny.tex` sources: about 155 pages, no figures and no tables.

- **Big Bangless.** A new Chapter 4 (`chapters/bigbangless_tiny.tex`, tiny edition only) states the author's own cosmology directly: a steady state in which expansion is recent and follows deciding, seen from the centre of a wavefront of complexity. It is tagged a postulate and has a section on what cuts against it. The Preface says the same up front.
- **Shortened.** Chapter 6 (the substrate) keeps the stability window, the vortex count, the speed-size ceiling and Postulate F1 and gives the rest a paragraph each; Chapter 17 (the census) goes straight to what reduces and the count; the school section of the AI chapter is a California box.
- **Tilings.** Chapter 23 (`chapters/tilings_tiny.tex`) is rewritten around *Moving Curvature on the Monotile Register*: less of the Spectre, the Pachner flip that moves curvature on the hat register, and the Chair44 register of one director per block in three dimensions.
- **Cut.** *Back to Stockton* is not in the tiny edition; it stays in the full and concise ones.
- **From the paper.** Four results of *Laws Without a Clock* are back in the tiny edition: the tree that falls unheard (Chapter 2, with the perfect glass tied to Chapter 4), Barbour's theory as a constraint theory with its grade of determinism (Chapter 9), the blanket as the answer to the epistemic-access objection (Chapter 8), and the zero capacity of the backward channel (Chapter 13).
- **Folded.** The tags and the reading order are a box in the Preface; the closure chapter's computations section is gone (the scripts are here); its twelve open problems are four; the tables of the last part are prose, a short ledger and a list.

The `_tiny` files are hand-edited forks of the `_alt` files. `tools/fork_tiny.py` made the first cut (it strips figures and tables) and will not overwrite them unless given `--force`.

## The micro edition

`make book_micro` builds `book/book_micro.pdf` from `book/book_micro.tex` and the `chapters/*_micro.tex` sources: under 100 pages, for the reader who is not an expert in mathematics or physics.

- **Small type.** The working (equations, numbers, proofs' statements, pointers into the literature) is set in `\footnotesize` inside a `technical` environment, defined in `book/book_micro.tex`. The Preface tells the reader to skip it; the argument is carried by the full-size text.
- **Cut.** Every proof. From the closure chapter: the counting of frames, the recurrence bound, the two lenses on entropy and the Bell cost. From Parts II and III: where a count and a constraint part, the derivation and the squeezed states on the Nariai horizon, frames and clocks, the detector array. From Part V: pseudo-Hermiticity, the Kasner orbit, the elliptic curve and the fixed-width register of the Somos chapter, and the tilings in three dimensions with the moving curvature. From the last chapter: the reading path and the projects.
- **Openings.** A few chapters open with a plain-language paragraph written for this edition; each is marked `% MICRO:` in its source.
- **Layout.** Parts do not take a page, the margins are one inch, the sources and the bibliography are in two columns, and `tools/micro_refs.py` writes `book/references_micro.tex` with only the entries the edition cites (the Makefile runs it before each build).

The `_micro` files are hand-edited forks of the `_tiny` files. `tools/fork_micro.py` made the first cut from a plan of what to keep, set small or drop (`tools/fork_micro.py --plan` prints it with word counts) and will not overwrite them unless given `--force`.

## The simple edition

`make book_simple` builds `book/book_simple.pdf` from `book/book_simple.tex` and the `chapters/*_simple.tex` sources: about 55 pages, for readers of all ages. It is not a fork. It is written from the author's sketch and the micro edition, and it gets harder as it goes; the line above each chapter title shows the level.

- **Part I, Start Here** (nine chapters, for everyone). Readers starting in elementary school can keep up; there are no equations. Three primer chapters come first (the four forces, the atom, and the particles the book uses, with the neutron and the neutron star). Then a particle as an ordered list of events, why order matters, keeping count, the boundary, the falling tree, and checking what people say.
- **Part II, Going Further** (eleven chapters, for high school). Barbour, Adlam and the monotiles, clocks and the light clock, bits and horizons, the perfect glass, Kastner's handshake and the zero-capacity rule, the cost of a bit, Big Bangless, objective reduction and the cell, the census of dead stars, and AI in a box.
- **Part III, The Deep End** (five chapters, for the advanced reader). The event horizon of the self, registers, the Alpha and Omega closure, gravity from a divergence, and the ledger, stated as the longer editions state them.
- **Tags and boxes.** The tags are `[FACT]`, `[IDEA]` and `[GUESS]` (the `[E]`, `[C]`, `[F]` of the other editions). `tryit` and `trymath` boxes give something to do or a short sum; `saying` passages are the California passages. All are defined in `book/book_simple.tex`, with the figures drawn in TikZ in the chapter files.
- **Back matter.** A glossary, a short page of sources, and `book/references_simple.tex`, written by `tools/micro_refs.py simple` (the Makefile runs it before each build).

## Laws Without a Clock

`make paper-noclock` builds `papers/no_clock/no_clock.pdf`, a philosophy-of-physics paper drawn from the tiny edition: Barbour's shapes against Adlam's constraints, where each leaves the observer, and how a theory with a future input closes its loops. See `papers/no_clock/README.md`.

## It thinks, in a box

A chapter on artificial intelligence closes Part IV (*It Thinks, in a Box*, `chapters/ai_box.tex`; `models/ai_box.py`, 12 checks, 3 equations in Appendix D). It condenses the containment and school arguments of the companion [Linux-Notes](https://github.com/brentharts/Linux-Notes) book and reads them in this book's terms.

- **A process has a Markov blanket, and a person can write it.** What a contained program can tell the outside is at most n ln|A|, however intelligent it is. The alphabet includes timing: one word, sent at a chosen minute of an hour, carries up to 5.9 bits.
- **The boxes leaked in 2026.** The claim that containment is enough once the public learns Linux is held against the incidents at OpenAI, Anthropic, Google, Meta and the UK AI Security Institute, and does not survive as stated. What survives: the box is necessary, teachable and not sufficient.
- **A language model is fitted to people in one direction.** Training lowers D(people‖model) and hardly notices the reverse, which is why it covers us and also invents things.
- **A question with a known answer measures the student, never the answer**, and at most one bit. When a machine writes the reply, the bit is zero.

## Back to Stockton

The last chapter (`chapters/neighbours.tex`; `models/neighbours.py`, 2 equations in Appendix D) takes *I am because you are* home. It condenses the paper *When Entry-Level Jobs Vanish* from [Linux-Notes](https://github.com/brentharts/Linux-Notes) and revises it in two places.

- **The Stockton pilot, in full.** Full-time work rose from 28 to 40 per cent in the first year; the final evaluation found no significant employment effect later, and a trial eight times larger found a small reduction.
- **A message with no name is not anonymous.** Category, hour, neighbourhood and one interest carry up to 16 bits, and one person in Stockton takes 18: five or six people fit. In a pilot of a hundred households the category and the hour are enough. The chapter adds a seventh rule.

## What an X-ray reads of a register

Two models added in v14 use the code of the companion repository [spectre-monotile-py](https://github.com/brentharts/spectre-monotile-py) (clone it beside this one, or set `SPECTRE_REPO`): `models/tile_register.py`, 10 checks, 4 equations in Appendix D.

- **The boundary is what shows.** The tilings chapter's Gauss law leaves a region 2^(|∂R|−1) free configurations, all on its boundary. For a Spectre supertile the boundary edges are 14, 46, 182, 758, 3198, 13534, 57318 (the repository's exact counts), an integer recurrence with characteristic polynomial (x − 1)(x² − 4x − 1), so the outline grows by 2 + √5 per level against 4 + √15 for the area and the readable bits go as (area)^0.70: at level 5, 13,533 bits for 34,649 tiles, three fifths of the register unreadable from outside, and the fraction grows with the patch. This is Chapter 2's bound on what a Markov blanket can share, with an exponent.
- **Porod's law is the same count read by light.** The large-k tail of the diffraction, k³⟨|F|²⟩, tends to twice the perimeter: 28.0 for the straight tile, 33.2 for the curved one, from the exact form factor along the fourteen Bézier edges. An X-ray sent at a register comes back with its boundary.
- **The brain in `spectre_diffract.png`.** The folds of |F(k)|² for one tile are valleys between phase vortices, the isolated zeros of an entire function: 124 on a 20 × 20 window, net charge zero. Same-sign zeros repel (spacing variance 0.056 against 0.273 for a Poisson process, none closer than 0.3 of the mean); opposite-sign zeros pair (the nearest neighbour has the opposite charge 94% of the time). That is the Berry–Dennis statistics of random-wave singularities, and the same rule, zeros of a rigid function do not crowd, that the substrate chapter found in the GUE repulsion of the Riemann zeros. The picture looks like a cortex; the book says that is a resemblance and computes the repulsion instead.

## A paper: pulsar glitches as mass displacements

[*Proto-Experience in Dead Stars? Diósi–Penrose Bounds on Superfluid Vortices and Pulsar Glitches*](papers/dead_stars/dead_stars.pdf) (18 pages, seven figures, self-contained, [`papers/dead_stars/`](papers/dead_stars/); `make paper` builds it) takes the book's census and its neutron-star vortices and asks what a pulsar glitch is in Penrose's currency. The numbers are in `models/glitch_or.py` (20 checks), `models/glitch_rd.py` (10 checks), `models/glitch_bridge.py` (10 checks: the mapping from the two-dimensional simulation to a three-dimensional crust, and how far it holds) and `models/collapse_heating.py` (3 checks), which analyse the two-field glitch simulation of [vo_vela](https://github.com/brentharts/vo_vela) (clone it beside this one, or set `VO_VELA_REPO` and `VO_RUNS`); checked equations are in `kb/equations.json` under `gor_`, `grd_`, `gbr_` and `hcol_`.


[![What a reduction would look like inside a neutron star, at four scales](figures/ns_or_scales.png)](figures/fig_ns_or_scales.py)

*Inside a neutron star, at four scales.* (a) A 12 km star drawn to scale. Its vortex lines run along the rotation axis and are pinned in the 1 km inner crust. (b) The simulated glitch scaled to Vela 2016. Red marks where vortices arrive, blue where they leave. A superposition of this pattern with its absence would reduce in 9×10⁻²⁹ to 4×10⁻²⁷ s. (c) A fraction of a millimetre of the lattice, before and after: every line is shifted by part of its 38 µm spacing. A 1 mm patch of crust, 2,200 lines, is decided by these shifts alone in 2×10⁻⁷ s. (d) 160 femtometres: nuclei, and one vortex core pinned on a nucleus and superposed with a creep hop to the next site. A hop along 270 m of line reduces in 25 ms at a = 1 fm, or 3 days at 0.54 Å; along 1 nm it takes 200 years.

| | |
|:--:|:--:|
| [![From before the hot Big Bang to the dead stars](papers/dead_stars/fig_ladder.png)](figures/fig_paper_ladder.py) | [![A simulated glitch, scaled to Vela 2016](papers/dead_stars/fig_tau_patch.png)](figures/fig_paper_tauR.py) |
| *The ladder.* Diósi–Penrose times from the end of inflation (5×10⁻³⁵ s) to a lone nucleon (3×10⁷ yr), on both smearing lengths. | *A glitch, decided.* The simulated redistribution scaled to Vela 2016. Embedded in the star, the coherent part overtakes the per-core part at 1–70 cm; over the whole crust it gives 10⁻²⁸ s, stable under grid, seed, geometry and cell merging (right). |

[![The two-field glitch model](papers/dead_stars/fig_regimes.png)](figures/fig_paper_regimes.py)

[![When gravity could decide a vortex's position](papers/dead_stars/fig_glitch.png)](figures/fig_paper_glitch.py)

- **A vortex is a single quantum object, and 270 m of one is enough.** The Diósi–Penrose energy of a displaced vortex line has a closed form, E_G = 2Gλ²L·½[γ + ln x + E₁(x)] with x = b²/4s², in which the smearing length enters only through s² = ξ² + a². At Penrose's nucleon-scale smearing, 270 m of one vortex hopping one 50 fm pinning site reduces in 25 ms, Orch OR's gamma period, for which Orch OR needs 2×10¹⁰ coherent tubulins.
- **A single creep hop is never ended by gravity.** A tunnelling event moves nanometres of line, which would take two centuries to reduce; at the Gran Sasso bound the hop is shorter than the smearing and is suppressed by its square. An earlier census counted each hop as a reduction; the paper and the book now count the creep as a whole instead.
- **A glitch is never in superposition.** The 2016 Vela glitch (Δν/ν = 1.431×10⁻⁶, rise under 12.6 s) moved 10¹⁷ to 10²¹ m of vortex line by far more than its 38 µm spacing. Counting each vortex separately, a superposition of "glitch" and "no glitch" would end in 3×10⁻²² to 6×10⁻¹⁸ s; adding their coherent redistribution, simulated with the Perkins–Wood–Igoshev two-field model and scaled to Vela, shortens it to 9×10⁻²⁹ to 4×10⁻²⁷ s. In the simulation 10–26% of vortices unpin per glitch with angular-momentum coherence 0.86–0.98: the orchestration of a glitch, measured; a kilometre of crust is decided within one Planck time once its alternatives differ by 0.6 pm. If the trigger is quantum, gravity decides at the trigger, and because glitch dynamics are chaotic (Perkins, Wood & Igoshev 2026) that decision sets the glitch the telescopes see.
- **From two dimensions to three.** The simulation is a unit disk; Vela is a 1 km crust on a 12 km star. A cell whose vorticity changes by Δw gains ΔN = Δw·A·ΩR²/κ vortices, rescaled by Vela's superfluid spin-down over the model's glitch size, and each carries λL of mass deficit along a straight line, so E_G = (G/2)Σ M_iM_jK_ij/(L_iL_j) with the exact kernel of two parallel segments. Cutting the lines to a crust shell instead of a 1 km slab shortens the time five- to six-fold; merging cells differently changes it by at most two; a second random seed and grids of 32×64 and 128×256 move the median by factors of 1.1 and 1.4, and all fifteen simulated glitches give 4×10⁻²⁹ to 4×10⁻²⁷ s. The weak point is the amplitude: the simulated glitches span less than a decade in size, Vela is two and a half decades smaller, and the rescaling assumes the pattern holds. Below one model cell (375 m) the redistribution is unresolved; embedded in the star, the coherent part overtakes the per-core part only above 1–70 cm, and a millimetre patch is decided by the per-core part alone, in 2×10⁻⁷ s.
- **A conditional floor.** Creep produces vortex length × hops at H_L = π²R⁴|Ω̇|/(4κℓ), so *if* the superpositions of creep stay coherent for t* = 1/f*, gravity ends them at least f* = (E₁H_L/ħ)^½ times a second; if they decohere sooner, never, and the floor is zero. Granted the coherence: 6×10⁵ a second in a dead star at the Gran Sasso bound (t* = 1.6 µs), 2×10¹³ times humanity's 3.3×10¹¹ conscious moments a second with 10¹⁹ neutron stars; 2×10⁹ a second and 6×10¹⁶ times humanity, a hundred million billion, on Penrose's own smearing.
- **Does the star remember?** Orchestration needs memory. In the simulation successive glitches are no more alike than unrelated ones, and adding crust scars (pinning weakened or hardened where vortices unpinned) changes the rhythm, toward Vela's regularity for weakened pinning, but still gives no memory of content. A dead star remembers how it glitches, not what its last glitch did (vo_vela's `PHILOSOPHY.md`).
- **The stars constrain the smearing.** In Diósi's dynamics collapse heats matter as a⁻³, and the coldest neutron star (0.28 MK) gives a ≳ 10⁻¹³ m (Tilloy & Stace 2019). That excludes Penrose's a = 1 fm, which would hold old neutron stars near 10⁷ K, and leaves the Gran Sasso a = 0.54 Å untouched: its heating would keep an old star at about 2,500 K. The paper therefore leads with 0.54 Å, and keeps 1 fm only as Penrose's criterion without Diósi's dynamics.

- **A stringy de Sitter vacuum may exist.** The ladder's first rung, Zizzi's register at the end of inflation, assumes quantum gravity has de Sitter horizons, which the swampland conjecture doubts. De Luca, Silverstein and Torroba's metastable de Sitter vacuum in M theory (arXiv:2612.30255, built with an AI model and audited by its authors) removes one reason to think that impossible. It is not inflation and not our Λ, so no rung of the ladder changes.

[![Scarred pinning: the crust remembers its rhythm, not its last glitch](papers/dead_stars/fig_scar_memory.png)](https://github.com/brentharts/vo_vela/blob/master/scripts/scar_memory.py)

- **One length under four assumptions.** vo_vela's 0.73 mm of vortex for 25 ms and the paper's 270 m are the same physics: ×2 for Penrose's factor ½ (1.5 mm), ×10⁴ for a 1% core depletion (15 m), and a 50 fm pinning-site hop instead of a 38 µm move (270 m).

## Introduction by Hocbigg

Philosophy is the systematic examination of fundamental questions concerning reality, knowledge, reason, mind, and value. Unlike disciplines that rely on empirical data collection or laboratory experimentation, philosophy operates through conceptual analysis, logical deduction, thought experiments, and disciplined argument evaluation. Studying philosophy trains you to identify unexamined assumptions, detect fallacious reasoning, and articulate complex positions with precision.

This curriculum is designed for self-directed learners starting from scratch, with no prior formal background assumed. It provides a lean, rigorous foundation covering the central historical traditions, logical tools, and systematic subfields that define an undergraduate education in philosophy. 

This core does not attempt to cover the entire discipline. Advanced subfields, specialized methodologies, and technical concentrations (such as modal logic, decision theory, philosophy of science, and critical theory) are reserved for [Advanced Topics](advanced_topics.md). To engage directly with primary source literature, refer to [Readings](extras/readings.md); to explore structured lecture series, consult [Courses](extras/courses.md); and to apply these methods through independent writing and argument analysis, visit [Projects](projects.md). The Philosophy of Physics track ends in a book kept in this repository, [*The Hidden State Has No Address, Only the Words We Left*](book/book.pdf), which opens with a relational account of the self taken to a thought experiment at cosmological scale, presents Adlam's laws as constraints, Barbour's relational universe, Kastner's transactional interpretation and Penrose and Hameroff's objective reduction, carried down to the single cell and out to a census of where reduction is happening in the universe now, then asks what a register can do without the continuum, with small computed models beside each, and sets the derivation of mechanics from experimental practice (Carcassi, Aidala and collaborators) in an appendix; see [Building the book](#building-the-book).

### Recommended Study Path

The subjects are sequenced intentionally into three progressive phases, moving from basic reasoning mechanics to historical frameworks and systematic questions:

- **Orientation and Philosophical Tools:** Begin with *Introduction to Philosophy* and *Critical Reasoning and Informal Logic*, followed by *Formal Logic*. Logic functions as the operating system of philosophy. Learning how to translate claims, test validity, and spot informal fallacies provides the analytical equipment you will need to engage with every subsequent subject.
- **Historical Foundations:** Next, study *Ancient Greek Philosophy* and *Early Modern Philosophy*. Philosophical problems rarely make sense in isolation; they are parts of an ongoing historical dialectic. Understanding Plato and Aristotle, followed by early modern debates between rationalists (Descartes, Spinoza, Leibniz) and empiricists (Locke, Berkeley, Hume) culminating in Kant, establishes the vocabulary and conceptual problems that modern philosophers still debate.
- **Systematic Core Fields:** With logical methods and historical context in place, proceed to the primary areas of systematic inquiry: *Epistemology*, *Metaphysics*, *Ethics*, *Political Philosophy*, and *Philosophy of Mind*. While these systematic fields can be studied in any order according to your intellectual focus, tackling *Epistemology* and *Metaphysics* first is advantageous, as questions of justification, truth, and ontology frequently inform positions in ethics, political philosophy, and philosophy of mind.

### Communities

- Forums:
    - [The Philosophy Forum](https://thephilosophyforum.com/)
    - [Online Philosophy Club](https://onlinephilosophyclub.com/forums/)
    - [Philosophy Now Forum](https://forum.philosophynow.org/)
    - [Able2Know Philosophy](https://able2know.org/forum/philosophy/)
- Subreddits:
    - [r/philosophy](https://www.reddit.com/r/philosophy/)
    - [r/askphilosophy](https://www.reddit.com/r/askphilosophy/)
    - [r/AcademicPhilosophy](https://www.reddit.com/r/AcademicPhilosophy/)
    - [r/historyofphilosophy](https://www.reddit.com/r/historyofphilosophy/)
    - [r/Ethics](https://www.reddit.com/r/Ethics/)
    - [r/EasternPhilosophy](https://www.reddit.com/r/EasternPhilosophy/)
- Discord servers:
    - [The Philosophy Chat](https://discord.com/invite/philosophy)
    - [The Philosophy Cafe](https://discord.com/invite/thephilosophycafe)
    - [Brainiac](https://discord.gg/brainiac)
    - [Colloquiallum](https://discord.com/invite/XRyNqtFZcq)
- Other:
    - [FediPhilosophy (Mastodon Instance)](https://fediphilosophy.org/)
    - [zirk.us (Arts & Humanities Mastodon)](https://zirk.us/)
    - [hcommons.social (Humanities Commons Mastodon)](https://hcommons.social/)
- You can also interact through [GitHub issues](https://github.com/hocbigg/philosophy/issues). If there is a problem with a course, or a change needs to be made to the curriculum, this is the place to start the conversation. Read more [here](/CONTRIBUTING.html).

## Curriculum

### Introduction to Philosophy

Surveys foundational questions regarding reality, knowledge, consciousness, personal identity, and the examined life.

[The Problems of Philosophy (Bertrand Russell / Project Gutenberg)](https://www.gutenberg.org/ebooks/5827) - A concise, public-domain foundational text focusing on the distinction between appearance and reality, the limits of knowledge, and the intrinsic value of philosophical contemplation.

[Think: A Compelling Introduction to Philosophy (Simon Blackburn / Oxford University Press)](https://books.google.com/books?isbn=9780192854216) - A modern, highly accessible thematic alternative to Russell, exploring central problems such as free will, mind-body interaction, God, and moral reasoning.

[Philosophy and the Science of Human Nature (Open Yale Courses / Tamar Szabo Gendler)](https://oyc.yale.edu/philosophy/phil-181) - A video lecture course pairing canonical philosophical texts from Plato, Aristotle, and Mill with contemporary cognitive science and psychology; ideal as a multimedia companion to either introductory book.

### Critical Reasoning and Informal Logic

Covers the identification, diagramming, and evaluation of everyday natural-language arguments, with emphasis on deductive validity, inductive strength, and common informal fallacies.

[Critical Reasoning for Beginners (University of Oxford Podcasts / Marianne Talbot)](https://podcasts.ox.ac.uk/series/critical-reasoning-beginners) - A foundational six-part audio lecture series that guides beginners through recognizing arguments, parsing premises and conclusions, and avoiding standard fallacies.

[Introduction to Philosophy: Logic (Open Textbook Library / Rebus Community)](https://open.umn.edu/opentextbooks/textbooks/937) - An open-access introductory reader that reinforces argument analysis, fallacy detection, and the transition toward formal methods; designed to be read alongside Talbot's lectures.

### Formal Logic

Introduces formal deductive systems, symbolic propositional logic, truth tables, natural deduction proofs, and basic first-order predicate calculus.

[forall x: An Introduction to Formal Logic (P.D. Magnus)](https://www.fecundity.com/logic/) - A standard open-access textbook covering truth-functional propositional logic, formal semantics, and natural deduction proofs.

[Logic I (MIT OpenCourseWare / Jack Spencer)](https://ocw.mit.edu/courses/24-241-logic-i-fall-2009/) - A complete university-level introductory formal logic course providing lecture handouts, problem sets, and exams; complements the *forall x* text with structured exercises.

### Ancient Greek Philosophy

Examines the origins of Western philosophy in classical Greece, centering on the Presocratics, Socrates, Plato, and Aristotle.

[Readings in Ancient Greek Philosophy: From Thales to Aristotle (S. Marc Cohen, Patricia Curd, & C.D.C. Reeve, eds. / Hackett Publishing)](https://books.google.com/books?isbn=9781624665325) - The canonical undergraduate survey anthology containing primary translations, introductory overviews, and explanatory notes from the Milesians through Aristotle.

[The Internet Classics Archive (MIT)](http://classics.mit.edu/) - A free public-domain collection providing direct access to Benjamin Jowett's translations of Plato's dialogues (including the *Apology*, *Crito*, *Meno*, and *Republic*) and Aristotle's major treatises; an open alternative to commercial anthologies.

[Ancient Philosophy (MIT OpenCourseWare / Sally Haslanger)](https://ocw.mit.edu/courses/24-200-ancient-philosophy-fall-2004/) - A structured course framework with syllabi, reading schedules, and lecture notes covering early Greek metaphysics, epistemology, and virtue theory.

[A History of Philosophy: Lectures 1 to 24 (Wheaton College / Arthur Holmes)](https://www.youtube.com/playlist?list=PL9GwT4_YRZdBf9nIUHs0zjrnUVl-KBNSM) - An in-depth recorded classroom lecture series tracing Western thought chronologically from Thales to Hellenistic philosophy; use as a sequential narrative lecture companion to the primary readings.

### Early Modern Philosophy

Studies the profound philosophical revolution from Descartes through Kant, focusing on the debates between rationalism and empiricism concerning knowledge, substance, and causation.

[Modern Philosophy: An Anthology of Primary Sources (Roger Ariew & Eric Watkins, eds. / Hackett Publishing)](https://books.google.com/books?isbn=9780872209787) - The standard academic collection containing the primary texts of Descartes, Spinoza, Leibniz, Locke, Berkeley, Hume, and Kant.

[Early Modern Texts (Jonathan Bennett)](https://www.earlymoderntexts.com/) - A freely accessible repository featuring modern-spelling, lightly annotated editions of essential early modern works designed to make historical syntax and terminology accessible to self-taught readers.

[General Philosophy (University of Oxford Podcasts / Peter Millican)](https://podcasts.ox.ac.uk/series/general-philosophy) - An eight-week introductory lecture series tracing modern epistemology and metaphysics through Descartes, Locke, Berkeley, and Hume.

[A History of Philosophy: Lectures 32 to 54 (Wheaton College / Arthur Holmes)](https://www.youtube.com/playlist?list=PL9GwT4_YRZdBf9nIUHs0zjrnUVl-KBNSM) - Builds on Holmes's ancient series, providing exhaustive historical lectures covering the continental rationalists, British empiricists, and the Kantian critical philosophy.

### Epistemology

Investigates the nature, sources, and scope of knowledge, justified belief, perception, skepticism, and the analysis of truth.

[Knowledge: A Very Short Introduction (Jennifer Nagel / Oxford University Press)](https://books.google.com/books?isbn=9780199661268) - A concise, lucid introduction to the foundational concepts of epistemology, including Gettier problems, skepticism, reliabilism, and contextualism.

[Theory of Knowledge (MIT OpenCourseWare / Declan Smithies)](https://ocw.mit.edu/courses/24-211-theory-of-knowledge-spring-2014/) - A structured university syllabus with reading lists, paper topics, and lecture handouts examining skepticism, perceptual justification, and responses to Moore and Descartes; best studied after reading Nagel.

### Metaphysics

Investigates the fundamental structure of reality, including existence, universals, substance, causation, time, persistence, and modal necessity.

[Metaphysics: An Introduction (Alyssa Ney / Routledge)](https://books.google.com/books?isbn=9780815350491) - A comprehensive, rigorous introductory textbook covering contemporary ontology, persistence through time, mind-body physicalism, causation, and possible worlds.

[Reality Bites: Introduction to Metaphysics (Coursera / Erasmus University Rotterdam / Tim De Mey)](https://www.coursera.org/learn/metaphysics) - A structured, free-to-audit video course that introduces core metaphysical puzzles—such as universals, substance, persistence, and composition—using intuitive analogies; ideal to take concurrently with Ney's textbook.

### Ethics

Analyzes moral theory and normativity, focusing on metaethics, the three major normative frameworks (utilitarianism, deontology, and virtue ethics), and applied ethical problems.

[The Fundamentals of Ethics (Russ Shafer-Landau / Oxford University Press)](https://books.google.com/books?isbn=9780197697474) - The most widely assigned undergraduate ethics textbook, notable for its clear reconstructive arguments evaluating hedonism, utilitarianism, Kantian ethics, social contract theory, and moral realism.

[Justice with Michael Sandel (Harvard University)](https://www.youtube.com/playlist?list=PL30C13C91CFFEFEA6) - A full-semester Harvard video course introducing moral and political philosophy by confronting students with classic dilemmas and theoretical critiques from Aristotle, Kant, and Mill; serves as an engaging audio-visual counterpart to Shafer-Landau.

### Political Philosophy

Examines the legitimacy of the state, political authority, liberty, justice, property distribution, and the rights and duties of citizens.

[An Introduction to Political Philosophy (Jonathan Wolff / Oxford University Press)](https://books.google.com/books?isbn=9780192847904) - A foundational, problem-oriented introduction organized around central questions: the state of nature, the justification of political power, the distribution of property, and the demands of democracy.

[Introduction to Political Philosophy (Open Yale Courses / Steven B. Smith)](https://oyc.yale.edu/political-science/plsc-114) - A complete university lecture series walking through seminal political treatises from Plato and Aristotle to Machiavelli, Hobbes, Locke, Rousseau, and Tocqueville; intended to be used alongside Wolff's topical text.

### Philosophy of Mind

Studies the relationship between the mental and the physical, the nature of consciousness, intentionality, functionalism, and artificial intelligence.

[Philosophy of Mind: Classical and Contemporary Readings (David J. Chalmers, ed. / Oxford University Press)](https://books.google.com/books?isbn=9780195145816) - The definitive anthology in the field, gathering essential primary texts on dualism, behaviorism, identity theory, functionalism, qualia, and the explanatory gap.

[Minds and Machines (MIT OpenCourseWare / Alex Byrne)](https://ocw.mit.edu/courses/24-09-minds-and-machines-fall-2011/) - A structured course with detailed lecture notes, study materials, and syllabi exploring the Chinese Room argument, functionalism, and physicalist theories of consciousness; works as a syllabus guide through the Chalmers reader.

[Philosophy of Mind Lectures (UC Berkeley / John Searle)](https://www.youtube.com/playlist?list=PL553DCA4DB88B0408) - An audio lecture course covering intentionality, dualism, behaviorism, and consciousness directly from one of the discipline's most influential contributors; provides an alternative, conversational lecture format to Byrne's course notes.

## Building the book

The capstone book of the Philosophy of Physics track, *The Hidden State* (formerly *Where Determinism Ends*), is compiled from source in this repository by `make book`: `book/book.tex` is the spine and `chapters/` holds the twenty-four chapters, the collected sources and the generated appendix. Appendices A to C present the *Assumptions of Physics* programme of Carcassi, Aidala and collaborators in the author's own words, crediting the ideas and citing the authors' open-access papers for the proofs; no text from their papers is reproduced.

    make book            # builds book/book.pdf with latexmk (TeX Live)
    make paper           # builds papers/dead_stars/dead_stars.pdf from the committed figures
    make paper-models    # re-runs the paper's models: calculations/*.csv, kb/equations.json, the appendix
    make paper-figures   # redraws the paper's seven figures
    make paper-runs      # the vo_vela simulations the glitch models read (about an hour on two cores)
    make stats           # the book as a graph: counts, cross-chapter links, problems found
    make graph           # JSON, Graphviz and a PDF map of the graph in build/graph/

The paper builds from the repository alone. Re-deriving it needs [vo_vela](https://github.com/brentharts/vo_vela) cloned beside this repository and its runs in `../vo_runs`. Set `VO_VELA_REPO` and `VO_RUNS` to put them elsewhere, e.g. `make paper-runs paper-models paper-figures paper VO_RUNS=/scratch/vo_runs`. `glitch_rd.py`, `glitch_bridge.py` and `fig_ns_or_scales.py` read the runs; everything else needs only the repository.

`tools/build_book.py` and `tools/book_graph.py` come from the [physics repository](https://github.com/brentharts/physics).

Three chapters of Part I are adapted by `tools/import_hidden_state.py` from the author's paper *Counting the Mind at Both Ends of Time* (`sources/the_hidden_state.tex`), with its narrative passages dropped and its bibliography merged. Seven chapters (Parts III to VI) are adapted from the hand-written sections of the [metaphysics repository](https://github.com/crustos/metaphysics) by `tools/import_metaphysics.py`, which re-points their references into this book and adds the figures; the figures in `book/figures/` and `kb/equations.json` are copied from that repository's `sympy_models/build/` (commit aaf0f37, 260 equations, 996 checks passing). `tools/kb_appendix.py` reads the chapters, finds every knowledge-base equation they point to with `\eqref{ceq:...}`, and writes `chapters/appendix_checks.tex`: the equation as registered, its source, its note, and what the sympy model verified. `make appendix` regenerates it. The models written for this book, as opposed to those imported from the metaphysics repository, are in `models/`; each runs its checks and registers its equations in `kb/equations.json` (`python3 models/<name>.py --check` runs the checks alone). `make figures` redraws the figures at the top of this page from `figures/`; `make import META=/path/to/metaphysics` re-imports the chapters. The graph reads every part, chapter, section and theorem-like statement (assumptions, theses, claims) and every `\ref` and `\cite` between them, so the links from the later chapters into Part II are checked on every build. `book/bbm.sty` is a one-line shim for a font package that is not in every TeX Live; remove it if yours has `bbm`.
