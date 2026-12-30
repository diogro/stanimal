# Analyses of the stanimal paper

The scripts in `R/` produce every analysis, figure and table of the paper that
describes stanimal. They are the long versions of what the website article
[Analyses in the paper](https://diogro.github.io/stanimal/articles/paper-analyses.html)
walks through.

Run them from this directory, so that the `R/...` paths inside them resolve:

```sh
cd examples/manuscript
Rscript R/recovery_replicates.R --reps 20 --parallel 14
```

Each script caches its fits in `$STANIMAL_MS_CACHE` (default
`~/.cache/stanimal-manuscript`) and writes its tables to `R/results/` and its
figures to `R/figures/`, neither of which is committed here.

The simulations of integrated traits have two designs. In the shared-size design
(`--design shared`, the default) `G` and `E` both have a size axis, and in the
size-in-G-only design (`--design G_only`) `E` has none. Each design has its own
cache, and the second writes its tables to `R/results/size_in_G_only/`. The scripts
that take the option are marked with † below, and the paper needs both runs:

```sh
Rscript R/prior_limits.R --design shared --reps 20 --parallel 100
Rscript R/prior_limits.R --design G_only --reps 20 --parallel 100
```

| script | what it does |
|---|---|
| `recovery_simulation.R` | the two simulated truths and one replicate's data (sourced by the others) |
| `recovery_replicates.R` | 20 replicates of each recovery scenario, four or three structures each |
| `recovery.R` | one further data set of Scenario A under five structures, including misstated residuals |
| `partial_condition.R` | condition numbers of the partial-correlation construction |
| `size_shape_mixing.R` † | integrated traits under seven combinations of prior and basis; `--n_breed` sets the sample size |
| `size_shape_figures.R` | a figure and the table of that study in the shared-size design |
| `size_shape_h2.R` | the same traits with set heritabilities of size and of shape |
| `prior_basis_replicates.R` † | LKJ on the traits and the size prior over seven scenarios, ten replicates each |
| `pooled_basis_replicates.R` † | the default prior on the same data; `--label pool05` fits it, `--collect` writes the table |
| `prior_basis_few_traits.R` † | LKJ on the traits against the default for 2 to 12 integrated traits |
| `prior_limits.R` † | six models, the size and shape scores and inverse-Wishart priors included, over 21 cases that vary heritability, sample size, trait number, integration and the shape of G and P |
| `prior_limits_figures.R` | a figure and the tables of that comparison; takes the results folder as its argument |
| `two_designs_figures.R` | Figures 1 and 2 of the paper, with both designs |
| `size_in_G_only_tables.R` | the tables of the size-in-G-only design |
| `reml_limits.R` † | when REML fails: the exact REML optimum of 10,000 simulated data sets, and ASReml-R, sommer, WOMBAT and the default prior on 440 of them |
| `reml_limits_tables.R` | the numbers and tables of that study; takes the results folder as its argument |
| `opossum.R` | trait selection and five fits to the opossum data |
| `opossum_size_shape.R` | the size and shape fits and the size-prior fits to the opossum data |
| `opossum_numbers.R`, `opossum_figures.R` | the numbers, figures and tables of the opossum example |
| `opossum_corrG_figure.R` | the figure of the genetic correlations, from the posterior means `opossum_figures.R` saves |
| `opossum_size_shape_gap.R` | the heritabilities of size and shape in the opossum fits |
| `opossum_timing16.R` | timing of the same analysis at 16 traits |
| `package_comparison.R` | the same model in stanimal, brms, MCMCglmm, BGLR, sommer, ASReml-R and WOMBAT, and stanimal's REML fit |
| `shortest_wall_time.R` | the wall times of the text, from two runs of the same fits, with the first in `R/results/first_run/` |
| `eigengap_share.R` | how often the likelihood takes its fallback route |
| `number_of_factors.R` | what `suggest_n_factors()` returns on the recovery replicates, and the prior of the communality; it fits no models |

The full studies fit several hundred models. Each script takes `--reps`,
`--iter`, `--warmup` and `--chains` for a small trial run.
