# Proto-Experience in Dead Stars?

*Diósi–Penrose Bounds on Superfluid Vortices and Pulsar Glitches*: a self-contained paper drawn from the book in this repository.

    make paper           # from the repository root: dead_stars.pdf from dead_stars.tex and the committed fig_*.png

| figure | drawn by | reads |
|---|---|---|
| `fig_ladder.png` | `figures/fig_paper_ladder.py` | `calculations/glitch_rd_tau.csv` and the line energy |
| `fig_ns_or_scales.png` | `figures/fig_ns_or_scales.py` | `models/glitch_or.py`, `calculations/glitch_bridge_runs.csv`, vo_vela runs |
| `fig_glitch.png` | `figures/fig_paper_glitch.py` | `calculations/glitch_or_tau.csv`, `calculations/glitch_or_marks.csv` |
| `fig_regimes.png` | `figures/fig_paper_regimes.py` | `calculations/glitch_rd_pattern.csv` |
| `fig_tau_patch.png` | `figures/fig_paper_tauR.py` | `calculations/glitch_rd_tau.csv`, `calculations/glitch_bridge_*.csv` |
| `fig_scar_memory.png` | vo_vela `scripts/scar_memory.py` | vo_vela scarred-pinning runs |
| `fig_census.png` | `figures/fig_paper_census.py` | `calculations/census_populations.csv`, `calculations/glitch_or_census.csv` |

`make paper-models paper-figures` regenerates the calculations and figures. The models that read the two-field glitch simulation need [vo_vela](https://github.com/brentharts/vo_vela) beside this repository and its runs (`make paper-runs`); see the root README.
