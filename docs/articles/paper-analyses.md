# Analyses in the paper

This article walks through the analyses of the paper that describes
stanimal: two simulation studies, a worked example on real data and a
comparison with other packages. The code below is the core of each
analysis. It is shown and not run here, because the full studies fit
several hundred models and take hours on many cores. The complete
scripts, with caching, parallel execution and the code for every figure
and table, are in
[`examples/manuscript/`](https://github.com/diogro/stanimal/tree/master/examples/manuscript)
in the repository.

The figures and numbers are those of the paper, from stanimal 0.10.0 and
CmdStan 2.40.0, and from stanimal 0.10.1 for the fits to size and shape
scores.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`

## Recovery of a known covariance structure

Twelve traits are simulated on a five-generation pedigree of 600
individuals, with an intercept, a sex effect and an age effect. In
Scenario A the genetic covariance is a fixed three-factor matrix with
overlapping factors. In Scenario B it has no factor structure and is
drawn anew in each replicate.

\
`n_traits`` ``<-`` ``12L`\
`traits`` ``<-`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"t%02d"``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_traits``)``)`\
\
`# Scenario A: three overlapping factors plus trait-specific variance`\
`Lambda_A`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``0``, ``n_traits``, ``3``)`\
`Lambda_A``[``1``:``6``, ``1``]``  ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.75``, ``0.70``, ``0.65``, ``0.60``, ``0.50``, ``0.40``)`\
`Lambda_A``[``4``:``9``, ``2``]``  ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.45``, ``-``0.55``, ``0.65``, ``0.70``, ``0.60``, ``-``0.50``)`\
`Lambda_A``[`[`c`](https://rdrr.io/r/base/c.html)`(``7``:``12``, ``1``:``2``)``, ``3``]`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.30``, ``0.35``, ``0.45``, ``0.50``, ``0.45``, ``0.40``, ``-``0.30``, ``0.25``)`\
`psi_A`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.30``, ``0.25``, ``0.40``, ``0.20``, ``0.35``, ``0.45``, ``0.30``, ``0.25``, ``0.50``, ``0.40``, ``0.55``,`\
`           ``0.60``)`\
`G_A`` ``<-`` ``Lambda_A`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`t`](https://rdrr.io/r/base/t.html)`(``Lambda_A``)`` ``+`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``psi_A``)`\
\
`# Scenario B: a partial-correlation G, redrawn until well enough conditioned`\
`draw_G_B`` ``<-`` ``function``(``bound`` ``=`` ``1e4``)`` ``{`\
`  ``repeat`` ``{`\
`    ``G`` ``<-`` `[`random_covariance`](https://diogro.github.io/stanimal/reference/random_covariance.md)`(``n_traits``, min_var ``=`` ``0.25``, max_var ``=`` ``0.6``,`\
`                           method ``=`` ``"partial"``, trait_names ``=`` ``traits``)`\
`    ``ev`` ``<-`` `[`eigen`](https://rdrr.io/r/base/eigen.html)`(`[`cov2cor`](https://rdrr.io/r/stats/cor.html)`(``G``)``, symmetric ``=`` ``TRUE``, only.values ``=`` ``TRUE``)``$``values`\
`    ``if`` ``(`[`max`](https://rdrr.io/r/base/Extremes.html)`(``ev``)`` ``/`` `[`min`](https://rdrr.io/r/base/Extremes.html)`(``ev``)`` ``<`` ``bound``)`` `[`return`](https://rdrr.io/r/base/function.html)`(``G``)`\
`  ``}`\
`}`

Each replicate draws its own pedigree, fixed effects, residual
covariance and data.

\
`simulate_replicate`` ``<-`` ``function``(``scenario``, ``rep``)`` ``{`\
`  `[`set.seed`](https://rdrr.io/r/base/Random.html)`(`[`switch`](https://rdrr.io/r/base/switch.html)`(``scenario``, A ``=`` ``20261200L``, B ``=`` ``20261300L``)`` ``+`` ``rep``)`\
`  ``n_gen`` ``<-`` ``5L``; ``n_breed`` ``<-`` ``120L`\
`  ``ped`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``id ``=`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_gen`` ``*`` ``n_breed``)``, sire ``=`` ``NA_integer_``,`\
`                    dam ``=`` ``NA_integer_``, sex ``=`` ``NA_character_``)`\
`  ``ped``$``sex``[`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_breed``)``]`` ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"M"``, ``"F"``)``, each ``=`` ``n_breed`` ``/`` ``2``)``)`\
`  ``for`` ``(``g`` ``in`` ``2``:``n_gen``)`` ``{`\
`    ``kids`` ``<-`` ``(``(``g`` ``-`` ``1``)`` ``*`` ``n_breed`` ``+`` ``1``)``:``(``g`` ``*`` ``n_breed``)`\
`    ``pool`` ``<-`` ``ped``[``ped``$``id`` ``<`` `[`min`](https://rdrr.io/r/base/Extremes.html)`(``kids``)``, ``]`\
`    ``ped``$``sire``[``kids``]`` ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(``pool``$``id``[``pool``$``sex`` ``==`` ``"M"``]``, ``n_breed``, ``TRUE``)`\
`    ``ped``$``dam``[``kids``]``  ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(``pool``$``id``[``pool``$``sex`` ``==`` ``"F"``]``, ``n_breed``, ``TRUE``)`\
`    ``ped``$``sex``[``kids``]``  ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"M"``, ``"F"``)``, ``n_breed``, ``TRUE``)`\
`  ``}`\
`  ``A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``ped``)`\
`  ``G`` ``<-`` ``if`` ``(``scenario`` ``==`` ``"A"``)`` ``G_A`` ``else`` ``draw_G_B``(``)`\
`  ``E`` ``<-`` `[`random_covariance`](https://diogro.github.io/stanimal/reference/random_covariance.md)`(``n_traits``, min_var ``=`` ``0.6``, max_var ``=`` ``1.0``,`\
`                         method ``=`` ``"lkj"``, lkj_prior ``=`` ``2``, trait_names ``=`` ``traits``)`\
`  ``n`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``A``)`\
`  ``X`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``Intercept ``=`` ``1``, sex ``=`` `[`rbinom`](https://rdrr.io/r/stats/Binomial.html)`(``n``, ``1``, ``0.5``)``,`\
`             age ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n``, ``3``, ``0.5``)``, ``2``)``)`\
`  ``B`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``10``, ``n_traits``)``, `[`seq`](https://rdrr.io/r/base/seq.html)`(``-``1``, ``1.5``, length.out ``=`` ``n_traits``)``,`\
`             `[`seq`](https://rdrr.io/r/base/seq.html)`(``-``0.4``, ``0.7``, length.out ``=`` ``n_traits``)``)`\
`  ``Y`` ``<-`` ``X`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``B`` ``+`\
`    `[`t`](https://rdrr.io/r/base/t.html)`(`[`chol`](https://rdrr.io/r/base/chol.html)`(``A``)``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``n_traits``)``, ``n``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``G``)`` ``+`\
`    `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``n_traits``)``, ``n``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``E``)`\
`  `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``Y``)`` ``<-`` ``traits`\
`  `[`list`](https://rdrr.io/r/base/list.html)`(``Y ``=`` ``Y``, X ``=`` ``X``, A ``=`` ``A``, G ``=`` ``G``, E ``=`` ``E``)`\
`}`

Every replicate is fitted with an unstructured `G` and with factor
models of different rank, all with an unstructured `E`. The relationship
matrix is decomposed once and reused for the fit and for the
leave-one-individual-out comparison.

\
`sim`` ``<-`` ``simulate_replicate``(``"A"``, ``1``)`\
`eig`` ``<-`` `[`eigen`](https://rdrr.io/r/base/eigen.html)`(``sim``$``A``, symmetric ``=`` ``TRUE``)`\
`eigen_A`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``Q ``=`` ``eig``$``vectors``, lambda ``=`` ``eig``$``values``)`\
\
`structures`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  ``"unstructured"`` ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``genetic_structure ``=`` ``"unstructured"``)``,`\
`  ``"factor M = 2"`` ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``genetic_structure ``=`` ``"factor"``, n_factors ``=`` ``2L``)``,`\
`  ``"factor M = 3"`` ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``genetic_structure ``=`` ``"factor"``, n_factors ``=`` ``3L``)``,`\
`  ``"factor M = 5"`` ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``genetic_structure ``=`` ``"factor"``, n_factors ``=`` ``5L``)``)`\
\
`fits`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``structures``, ``function``(``spec``)`\
`  `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``lmm_animal``, `[`c`](https://rdrr.io/r/base/c.html)`(`[`list`](https://rdrr.io/r/base/list.html)`(``sim``$``Y``, ``sim``$``X``, ``sim``$``A``, iter ``=`` ``2000``, warmup ``=`` ``1000``,`\
`                             chains ``=`` ``4``, residual_structure ``=`` ``"unstructured"``,`\
`                             eigen_A ``=`` ``eigen_A``)``, ``spec``)``)``)`\
\
`# recovery: relative mean squared error of the posterior mean`\
`relative_mse`` ``<-`` ``function``(``estimate``, ``truth``)`\
`  `[`mean`](https://rdrr.io/r/base/mean.html)`(``(``estimate`` ``-`` ``truth``)``^``2``)`` ``/`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``truth``^``2``)`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(``fits``, ``function``(``fit``)`` ``relative_mse``(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"G"``)``, ``sim``$``G``)``)`\
\
`# held-out prediction, one individual at a time`\
`loo``::`[`loo_compare`](https://mc-stan.org/loo/reference/loo_compare.html)`(`[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fits``, ``fit_loo``, eigen_A ``=`` ``eigen_A``)``)`

Over 20 replicates of each scenario, the generating number of factors
gives the lowest error in Scenario A, too many factors cost little and
too few cost more. In Scenario B a factor model with five factors
recovers the unstructured `G` about as well as the unstructured model
does.

![Relative root mean squared error of each structure in the 20
replicates of Scenario A (top) and Scenario B (bottom). Each point is
one replicate, the bar is the median, and the generating structure is in
blue.](paper-figures/recovery_replicates.png)

Relative root mean squared error of each structure in the 20 replicates
of Scenario A (top) and Scenario B (bottom). Each point is one
replicate, the bar is the median, and the generating structure is in
blue.

| Scenario | `G` | rel. MSE `G` | rel. MSE `h2` | rel. MSE corr | ranked first | \> 2 SE behind |
|----|----|---:|---:|---:|---:|---:|
| A | factor, M = 2 | 0.118 | 0.021 | 0.226 | 0.00 | 0.90 |
|  | factor, M = 3 (generating) | 0.071 | 0.015 | 0.097 | 0.85 |  |
|  | factor, M = 5 | 0.072 | 0.015 | 0.103 | 0.10 | 0.30 |
|  | unstructured | 0.084 | 0.012 | 0.129 | 0.05 | 0.45 |
| B | factor, M = 3 | 0.098 | 0.037 | 0.105 | 0.05 | 0.80 |
|  | factor, M = 5 | 0.086 | 0.028 | 0.091 | 0.05 | 0.40 |
|  | unstructured (generating) | 0.084 | 0.024 | 0.108 | 0.90 |  |

Scripts: `recovery_simulation.R`, `recovery_replicates.R`, and
`recovery.R` for the fits that misstate the residual structure.

## Size and shape on integrated traits

Morphological traits often share one size axis, so their correlations
are all large and positive. Here `G` and `E` are drawn with a prescribed
integration, the relative variance of the eigenvalues of the correlation
matrix, on the same pedigree design.

\
`level`` ``<-`` ``0.6``   ``# 0.2 or 0.6`\
`G`` ``<-`` `[`random_covariance`](https://diogro.github.io/stanimal/reference/random_covariance.md)`(``n_traits``, min_var ``=`` ``0.25``, max_var ``=`` ``0.6``,`\
`                       method ``=`` ``"factor"``, integration ``=`` ``level``,`\
`                       trait_names ``=`` ``traits``)`\
`E`` ``<-`` `[`random_covariance`](https://diogro.github.io/stanimal/reference/random_covariance.md)`(``n_traits``, min_var ``=`` ``0.6``, max_var ``=`` ``1.0``,`\
`                       method ``=`` ``"factor"``, integration ``=`` ``level``,`\
`                       trait_names ``=`` ``traits``)`

Each data set is fitted six ways. Four fits use the raw traits, and two
use size and shape scores. The fits to the scores set
`prior_basis = "traits"`, so that size and each shape axis have their
own heritability prior: the default would pool them toward a common
value and shrink a difference between size and shape.

\
`# raw traits, default priors`\
`fit_raw`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, eigen_A ``=`` ``eigen_A``)`\
`# raw traits, LKJ and beta priors on the traits themselves`\
`fit_traits`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, prior_basis ``=`` ``"traits"``, eigen_A ``=`` ``eigen_A``)`\
`# raw traits, a prior on the correlations that expects a size axis`\
`fit_size`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, correlation_prior ``=`` ``"size"``, eigen_A ``=`` ``eigen_A``)`\
`# raw traits, three factors`\
`fit_factor`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, genetic_structure ``=`` ``"factor"``, n_factors ``=`` ``3``,`\
`                         eigen_A ``=`` ``eigen_A``)`\
\
`# size and shape scores, back-transformed to the traits`\
`ss`` ``<-`` `[`size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)`(``Y``)`\
`fit_ss`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``ss``$``scores``, ``X``, ``A``, prior_basis ``=`` ``"traits"``,`\
`                     eigen_A ``=`` ``eigen_A``)`\
`fit_ss4`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``ss``$``scores``, ``X``, ``A``, prior_basis ``=`` ``"traits"``, lkj_prior ``=`` ``4``,`\
`                      eigen_A ``=`` ``eigen_A``)`\
`G_ss`` ``<-`` `[`to_draws_list`](https://diogro.github.io/stanimal/reference/to_draws_list.md)`(`[`back_transform`](https://diogro.github.io/stanimal/reference/back_transform.md)`(``fit_ss``, ``ss``)``)``$``G`

With LKJ and beta priors on the traits, the unstructured model shrinks
the heritabilities and the genetic correlations toward zero. The default
prior, on the axes of the phenotypic covariance, recovers both. The size
prior and the fits to size and shape scores also recover them, with a
larger error in `G` than the default. The fits to the scores give the
most effective draws per gradient evaluation.

![The default prior and four alternatives fitted to twelve integrated
traits, at integration 0.2 and 0.6 with 600 individuals and at 0.6 with
1,200 and 2,400. (A) Relative MSE of G. (B) Estimated over true
heritability and mean absolute genetic correlation. (C) Coverage of the
95% intervals. (D) Minimum effective sample size of G per 1,000 gradient
evaluations.](paper-figures/size_shape.png)

The default prior and four alternatives fitted to twelve integrated
traits, at integration 0.2 and 0.6 with 600 individuals and at 0.6 with
1,200 and 2,400. (A) Relative MSE of G. (B) Estimated over true
heritability and mean absolute genetic correlation. (C) Coverage of the
95% intervals. (D) Minimum effective sample size of G per 1,000 gradient
evaluations.

Scripts: `size_shape_mixing.R` (run again with `--n_breed 240` and
`--n_breed 480` for 1,200 and 2,400 individuals) and
`size_shape_figures.R`.

## Cranial traits of opossums

The package ships 35 cranial distances of 553 gray short-tailed opossums
and their genomic relationship matrix. Twelve of the distances are
chosen to avoid a dominant size axis, by a random search that favours a
wide spread of correlations and penalises a first principal component
above 30%.

\
`traits35`` ``<-`` `[`setdiff`](https://rdrr.io/r/base/sets.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``opossum``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``"id"``, ``"sex"``, ``"age"``)``)`\
`ok35`` ``<-`` `[`complete.cases`](https://rdrr.io/r/stats/complete.cases.html)`(``opossum``[``traits35``]``)`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``opossum``$``sex``)`` ``&`\
`  ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``opossum``$``age``)`\
`resid35`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``traits35``, ``function``(``trait``)`\
`  `[`residuals`](https://rdrr.io/r/stats/residuals.html)`(`[`lm`](https://rdrr.io/r/stats/lm.html)`(`[`reformulate`](https://rdrr.io/r/stats/delete.response.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"sex"``, ``"age"``)``, ``trait``)``, data ``=`` ``opossum``[``ok35``, ``]``)``)``)`\
`R35`` ``<-`` `[`cor`](https://rdrr.io/r/stats/cor.html)`(``resid35``)`\
\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``20261105``)`\
`best_score`` ``<-`` ``-``Inf`\
`for`` ``(``i`` ``in`` ``1``:``50000``)`` ``{`\
`  ``set`` ``<-`` `[`sample`](https://rdrr.io/r/base/sample.html)`(``traits35``, ``12L``)`\
`  ``ev`` ``<-`` `[`eigen`](https://rdrr.io/r/base/eigen.html)`(``R35``[``set``, ``set``]``, symmetric ``=`` ``TRUE``, only.values ``=`` ``TRUE``)``$``values`\
`  ``score`` ``<-`` `[`sd`](https://rdrr.io/r/stats/sd.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``R35``[``set``, ``set``]``[`[`lower.tri`](https://rdrr.io/r/base/lower.tri.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(``12``)``)``]``)``)`` ``-`\
`    ``2`` ``*`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(``0``, ``ev``[``1``]`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``ev``)`` ``-`` ``0.30``)`\
`  ``if`` ``(``score`` ``>`` ``best_score``)`` ``{`` ``best_score`` ``<-`` ``score``; ``traits`` ``<-`` `[`sort`](https://rdrr.io/r/base/sort.html)`(``set``)`` ``}`\
`}`

The traits are log-transformed and fitted with sex and age as fixed
effects.

\
`dat`` ``<-`` ``opossum`\
`dat``[``traits``]`` ``<-`` `[`log`](https://rdrr.io/r/base/Log.html)`(``dat``[``traits``]``)`\
`dat`` ``<-`` ``dat``[`[`complete.cases`](https://rdrr.io/r/stats/complete.cases.html)`(``dat``[``traits``]``)`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``dat``$``sex``)`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``dat``$``age``)``, ``]`\
`Y`` ``<-`` `[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(``dat``[``traits``]``)``; `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``Y``)`` ``<-`` ``dat``$``id`\
`X`` ``<-`` `[`model.matrix`](https://rdrr.io/r/stats/model.matrix.html)`(``~`` ``sex`` ``+`` ``age``, data ``=`` ``dat``)`\
`A`` ``<-`` ``opossum_grm``[``dat``$``id``, ``dat``$``id``]`\
`eig`` ``<-`` `[`eigen`](https://rdrr.io/r/base/eigen.html)`(``A``, symmetric ``=`` ``TRUE``)`\
`eigen_A`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``Q ``=`` ``eig``$``vectors``, lambda ``=`` ``eig``$``values``)`\
\
`fit`` ``<-`` ``function``(``...``)`\
`  `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``X``, ``A``, iter ``=`` ``4000``, warmup ``=`` ``2000``, chains ``=`` ``4``,`\
`             seed ``=`` ``20261106L``, eigen_A ``=`` ``eigen_A``, ``...``)`\
\
`fits`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  ``"unstructured"``      ``=`` ``fit``(``)``,`\
`  ``"LKJ(1)"``            ``=`` ``fit``(``lkj_prior ``=`` ``1``)``,`\
`  ``"LKJ on the traits"`` ``=`` ``fit``(``prior_basis ``=`` ``"traits"``)``,`\
`  ``"size prior"``        ``=`` ``fit``(``correlation_prior ``=`` ``"size"``)``,`\
`  ``"two factors"``       ``=`` ``fit``(``genetic_structure ``=`` ``"factor"``, n_factors ``=`` ``2``)``,`\
`  ``"three factors"``     ``=`` ``fit``(``genetic_structure ``=`` ``"factor"``, n_factors ``=`` ``3``)``)`\
\
`# the unstructured model on size and shape scores`\
`ss`` ``<-`` `[`size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)`(``Y``)`\
`fit_ss`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``ss``$``scores``, ``X``, ``A``, prior_basis ``=`` ``"traits"``, iter ``=`` ``4000``,`\
`                     warmup ``=`` ``2000``, chains ``=`` ``4``, seed ``=`` ``20261106L``,`\
`                     eigen_A ``=`` ``eigen_A``)`

All the fits are compared by leave-one-individual-out prediction. The
size and shape fit is moved to the scale of the traits with `transform`,
so it is compared with the others directly.

\
`loos`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fits``, ``fit_loo``, eigen_A ``=`` ``eigen_A``)`\
`loos``[[``"size and shape"``]``]`` ``<-`` `[`fit_loo`](https://diogro.github.io/stanimal/reference/fit_loo.md)`(``fit_ss``, eigen_A ``=`` ``eigen_A``, transform ``=`` ``ss``)`\
`loo``::`[`loo_compare`](https://mc-stan.org/loo/reference/loo_compare.html)`(``loos``)`

Under the default prior 18 of the 66 genetic correlations are resolved,
against 3 with the LKJ prior on the traits, 8 or 9 with a factor model
and 19 under the size prior. Prediction places the LKJ prior on the
traits last and does not separate the factor models and the size prior
from the best fit.

![Posterior mean genetic correlations of the 12 traits under the
unstructured model with the default prior (A) and with the LKJ prior on
the traits (B), two factors (C), three factors (D), size and shape
scores (E) and the size prior (F).](paper-figures/opossum_corrG.png)

Posterior mean genetic correlations of the 12 traits under the
unstructured model with the default prior (A) and with the LKJ prior on
the traits (B), two factors (C), three factors (D), size and shape
scores (E) and the size prior (F).

| `G` | mean `h2` | mean abs. genetic correlation | resolved pairs | ELPD behind best (SE) |
|----|---:|---:|---:|---:|
| unstructured | 0.172 | 0.297 | 18 | 1.0 (2.9) |
| unstructured, LKJ(1) | 0.170 | 0.306 | 17 | 4.3 (3.0) |
| unstructured, LKJ on the traits | 0.132 | 0.221 | 3 | 8.3 (5.3) |
| unstructured, size prior | 0.168 | 0.417 | 19 | 5.9 (5.3) |
| two factors | 0.142 | 0.277 | 9 | 4.4 (6.4) |
| three factors | 0.140 | 0.280 | 8 | 4.8 (6.0) |
| size and shape | 0.172 | 0.314 | 18 | 4.1 (0.9) |
| size and shape, LKJ(4) | 0.172 | 0.302 | 18 | best |

![Heritabilities of the 12 traits under six of the models, with 95%
intervals.](paper-figures/opossum_h2.png)

Heritabilities of the 12 traits under six of the models, with 95%
intervals.

Scripts: `opossum.R`, `opossum_size_shape.R`, `opossum_numbers.R` and
`opossum_figures.R`.

## Comparison with other packages

The same unstructured animal model is fitted to 20 simulated data sets
of six traits and 500 individuals with stanimal, brms, MCMCglmm, BGLR,
sommer, ASReml-R and WOMBAT. The stanimal fit is the default call.

\
`design`` ``<-`` `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``t1``, ``t2``, ``t3``, ``t4``, ``t5``, ``t6``)`` ``~`` ``sex`` ``+`` ``age``, ``dat``,`\
`                        pedigree ``=`` ``ped``)`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``, ``design``$``A``, iter ``=`` ``2000``, warmup ``=`` ``1000``,`\
`                  chains ``=`` ``4``)`

All seven packages find essentially the same `G`. The three restricted
maximum likelihood packages are the fastest, and among the four samplers
stanimal delivers the most effective draws per second, 5.8 times as many
as BGLR, 31 times as many as MCMCglmm and 177 times as many as brms.

Script: `package_comparison.R`, which also has the calls and the priors
used for the other six packages.
