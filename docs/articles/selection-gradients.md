# Reconstructing selection gradients

The response to selection is `dz = G %*% beta` (Lande 1979), so the
selection gradient behind an observed divergence is
`beta = solve(G) %*% dz`. The inverse is where the trouble starts: the
smallest eigenvalues of an estimated `G` are its noisiest and are biased
towards zero, and they dominate the inverse. Marroig, Melo & Garcia
(2012) measured the cost by simulation. They took populations whose `G`
was known, applied random gradients, and asked how well a `G` estimated
from a sample recovered each gradient from its response.

This vignette runs that test on
[`lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.md)
and
[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
with random matrices. `G` is either integrated, with a dominant size
axis, or drawn from the LKJ distribution, with no dominant axis, and the
environmental matrix `E` goes from a near copy of `G` to nearly
unrelated to it. The short version is that an unstructured `G` cannot be
inverted draw by draw at these sample sizes unless its small eigenvalues
are extended first, that a factor-analytic `G` can when `G` has a
dominant axis, and that the phenotypic matrix `P` is a good substitute
only while `E` resembles `G`. The replicate section fits 192 animal
models with 20 traits, which takes about seven hours on 30 parallel
workers running four chains each, so this vignette is precomputed.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`

## The populations

[`random_covariance()`](https://diogro.github.io/stanimal/reference/random_covariance.md)
draws `G` for 20 traits, with variances between 0.5 and 1.5. The
integrated structure is `method = "factor"` at an integration of 0.3,
that is, a relative eigenvalue variance of 0.3, and the other is
`method = "lkj"`. The correlations of `E` are a mixture of the
correlations of `G` and an independent LKJ draw, with weight `w` on the
draw, and its variances are 1.5 times those of `G`, so every
heritability is 0.4. At `w = 0` the phenotypic matrix would be
proportional to `G`, and at `w = 1` the two correlation structures would
be unrelated. We use 0.1, 0.5 and 0.9. A seed fixes `G` and the LKJ
draw, so the three values of `w` perturb the same `G` with the same
matrix.

\
`k`` ``<-`` ``20`\
`make_population`` ``<-`` ``function``(``structure``, ``w``, ``seed``)`` ``{`\
`  `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``seed``)`\
`  ``G`` ``<-`` `[`switch`](https://rdrr.io/r/base/switch.html)`(``structure``,`\
`    integrated ``=`` `[`random_covariance`](https://diogro.github.io/stanimal/reference/random_covariance.md)`(``k``, min_var ``=`` ``0.5``, max_var ``=`` ``1.5``,`\
`                                   method ``=`` ``"factor"``, integration ``=`` ``0.3``)``,`\
`    lkj ``=`` `[`random_covariance`](https://diogro.github.io/stanimal/reference/random_covariance.md)`(``k``, min_var ``=`` ``0.5``, max_var ``=`` ``1.5``, method ``=`` ``"lkj"``)``)`\
`  ``R`` ``<-`` `[`random_covariance`](https://diogro.github.io/stanimal/reference/random_covariance.md)`(``k``, method ``=`` ``"lkj"``)`\
`  ``s`` ``<-`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``1.5`` ``*`` `[`diag`](https://rdrr.io/r/base/diag.html)`(``G``)``)`\
`  ``E`` ``<-`` ``(``(``1`` ``-`` ``w``)`` ``*`` `[`cov2cor`](https://rdrr.io/r/stats/cor.html)`(``G``)`` ``+`` ``w`` ``*`` ``R``)`` ``*`` `[`outer`](https://rdrr.io/r/base/outer.html)`(``s``, ``s``)`\
`  `[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``E``)`` ``<-`` `[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``G``)`\
`  `[`list`](https://rdrr.io/r/base/list.html)`(``G ``=`` ``G``, E ``=`` ``E``)`\
`}`\
\
`structures`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"integrated"``, ``"lkj"``)`\
`weights`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``0.5``, ``0.9``)`\
[`t`](https://rdrr.io/r/base/t.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``structures``, ``function``(``s``)`` ``{`\
`  ``ev`` ``<-`` `[`eigen`](https://rdrr.io/r/base/eigen.html)`(``make_population``(``s``, ``0.5``, ``1``)``$``G``, symmetric ``=`` ``TRUE``)``$``values`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``pc1_share ``=`` ``ev``[``1``]`` ``/`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``ev``)``, condition ``=`` ``ev``[``1``]`` ``/`` ``ev``[``k``]``,`\
`    smallest ``=`` ``ev``[``k``]``)`\
`}``)``)`\
`#>            pc1_share condition   smallest`\
`#> integrated 0.5706596  53.92397 0.22332973`\
`#> lkj        0.1637013 217.85371 0.01585764`

## Gradients and responses

The gradients are random directions of unit length, and the responses
come from the true `G`. The accuracy of a reconstruction is its vector
correlation with the true gradient, that is, the cosine of the angle
between them, and its length should be 1.

\
`unit`` ``<-`` ``function``(``B``)`` `[`sweep`](https://rdrr.io/r/base/sweep.html)`(``B``, ``2``, `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`colSums`](https://rdrr.io/r/base/colSums.html)`(``B``^``2``)``)``, ``"/"``)`\
`vector_cor`` ``<-`` ``function``(``B_hat``, ``B``)`` `[`colSums`](https://rdrr.io/r/base/colSums.html)`(`[`unit`](https://rdrr.io/r/grid/unit.html)`(``B_hat``)`` ``*`` `[`unit`](https://rdrr.io/r/grid/unit.html)`(``B``)``)`\
`vector_norm`` ``<-`` ``function``(``B``)`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`colSums`](https://rdrr.io/r/base/colSums.html)`(``B``^``2``)``)`\
`accuracy`` ``<-`` ``function``(``b``)`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``vector_cor``(``b``, ``B``)``)`\
\
`n_beta`` ``<-`` ``200`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2``)`\
`B`` ``<-`` `[`unit`](https://rdrr.io/r/grid/unit.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``k`` ``*`` ``n_beta``)``, ``k``)``)`

Two numbers bound what an estimate can do. The response itself, taken as
the gradient, is the baseline that any reconstruction should beat. The
true `P` used in place of `G` is the ceiling for every estimate based on
`P`, and it falls as `E` moves away from `G`.

\
`bounds`` ``<-`` `[`expand.grid`](https://rdrr.io/r/base/expand.grid.html)`(``structure ``=`` ``structures``, w ``=`` ``weights``,`\
`                      stringsAsFactors ``=`` ``FALSE``)`\
`bounds`` ``<-`` `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``bounds``, `[`t`](https://rdrr.io/r/base/t.html)`(`[`mapply`](https://rdrr.io/r/base/mapply.html)`(``function``(``s``, ``w``)`` ``{`\
`  ``pop`` ``<-`` ``make_population``(``s``, ``w``, ``1``)`\
`  ``dz`` ``<-`` ``pop``$``G`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``B`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``response ``=`` ``accuracy``(``dz``)``, true_P ``=`` ``accuracy``(`[`solve`](https://rdrr.io/r/base/solve.html)`(``pop``$``G`` ``+`` ``pop``$``E``, ``dz``)``)``)`\
`}``, ``bounds``$``structure``, ``bounds``$``w``)``)``)`\
[`print`](https://rdrr.io/r/base/print.html)`(`[`format`](https://rdrr.io/r/base/format.html)`(``bounds``, digits ``=`` ``2``)``, row.names ``=`` ``FALSE``)`\
`#>   structure   w response true_P`\
`#>  integrated 0.1     0.50   0.99`\
`#>         lkj 0.1     0.74   0.93`\
`#>  integrated 0.5     0.50   0.92`\
`#>         lkj 0.5     0.74   0.82`\
`#>  integrated 0.9     0.50   0.80`\
`#>         lkj 0.9     0.74   0.72`

## A sample

The design is the one of the paper, families of two parents and two full
sibs. Parents are unrelated, with breeding values drawn from `N(0, G)`,
and each offspring is the mean of its parents plus a Mendelian deviation
with covariance `G / 2`. We start with 100 families, 400 individuals,
from an integrated population at `w = 0.5`.

\
`sim_families`` ``<-`` ``function``(``G``, ``E``, ``n_fam``)`` ``{`\
`  ``k`` ``<-`` `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``G``)`\
`  ``draw`` ``<-`` ``function``(``M``, ``n``, ``scale`` ``=`` ``1``)`\
`    `[`matrix`](https://rdrr.io/r/base/matrix.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``n`` ``*`` ``k``)``, ``n``)`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`chol`](https://rdrr.io/r/base/chol.html)`(``M``)`` ``*`` ``scale`\
`  ``sire`` ``<-`` ``draw``(``G``, ``n_fam``)`\
`  ``dam`` ``<-`` ``draw``(``G``, ``n_fam``)`\
`  ``a`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(``sire``, ``dam``,`\
`             ``(``sire`` ``+`` ``dam``)`` ``/`` ``2`` ``+`` ``draw``(``G``, ``n_fam``, `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``0.5``)``)``,`\
`             ``(``sire`` ``+`` ``dam``)`` ``/`` ``2`` ``+`` ``draw``(``G``, ``n_fam``, `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(``0.5``)``)``)`\
`  ``Y`` ``<-`` ``a`` ``+`` ``draw``(``E``, ``4`` ``*`` ``n_fam``)`\
`  ``fam`` ``<-`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``n_fam``)`\
`  ``id`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`paste0`](https://rdrr.io/r/base/paste.html)`(``"s"``, ``fam``)``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d"``, ``fam``)``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"a"``, ``fam``)``, `[`paste0`](https://rdrr.io/r/base/paste.html)`(``"b"``, ``fam``)``)`\
`  `[`dimnames`](https://rdrr.io/r/base/dimnames.html)`(``Y``)`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``id``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``G``)``)`\
`  ``ped`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``id ``=`` ``id``,`\
`                    sire ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``NA``, ``2`` ``*`` ``n_fam``)``, `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`paste0`](https://rdrr.io/r/base/paste.html)`(``"s"``, ``fam``)``, ``2``)``)``,`\
`                    dam ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``NA``, ``2`` ``*`` ``n_fam``)``, `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`paste0`](https://rdrr.io/r/base/paste.html)`(``"d"``, ``fam``)``, ``2``)``)``)`\
`  ``A`` ``<-`` `[`makeA`](https://diogro.github.io/stanimal/reference/makeA.md)`(``ped``)`\
`  `[`list`](https://rdrr.io/r/base/list.html)`(``Y ``=`` ``Y``, A ``=`` ``A``[``id``, ``id``]``, family ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``fam``, ``4``)``,`\
`       parent ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``TRUE``, ``FALSE``)``, each ``=`` ``2`` ``*`` ``n_fam``)``)`\
`}`\
\
`pop1`` ``<-`` ``make_population``(``"integrated"``, ``0.5``, ``1``)`\
`dz`` ``<-`` ``pop1``$``G`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``B`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`sample1`` ``<-`` ``sim_families``(``pop1``$``G``, ``pop1``$``E``, ``100``)`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``sample1``$``Y``)`\
`#> [1] 400  20`

## One fit

We fit `G` four times. The first fit is unstructured, with the default
LKJ(2) prior on the correlations, and is made on size and shape scores,
that is, the mean of the traits plus the principal components of what
remains (see
[`size_shape()`](https://diogro.github.io/stanimal/reference/size_shape.md)).
The scores are a rotation of the traits, so
[`back_transform()`](https://diogro.github.io/stanimal/reference/back_transform.md)
returns every draw of `G` on the trait scale. The second fit differs
from the first only in the prior, which is LKJ(20). The density of the
LKJ prior is the determinant of the correlation matrix raised to the
shape minus one, so a larger shape penalizes small eigenvalues more, and
it does so by shrinking every correlation toward zero. The third fit is
unstructured on the traits themselves with `correlation_prior = "size"`,
which writes each correlation matrix as one size factor plus a
remainder, and puts the LKJ(20) prior on the remainder only. The fourth
fit is factor-analytic on the traits, that is, `G` is a small number of
factors plus a diagonal matrix of trait-specific variances, with the
number of factors suggested from the phenotypes by
[`suggest_n_factors()`](https://diogro.github.io/stanimal/reference/suggest_n_factors.md).
[`lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)
gives the posterior of `P`, from the scores.

\
`ss`` ``<-`` `[`size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)`(``sample1``$``Y``)`\
`n_factors`` ``<-`` `[`as.integer`](https://rdrr.io/r/base/integer.html)`(`[`suggest_n_factors`](https://diogro.github.io/stanimal/reference/suggest_n_factors.md)`(``sample1``$``Y``)``)`\
`n_factors`\
`#> [1] 1`\
`fit_G`` ``<-`` ``function``(``Y``, ``A``, ``seed``, ``...``)`\
`  `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, A ``=`` ``A``, iter ``=`` ``1000``, chains ``=`` ``4``, cores ``=`` ``4``, refresh ``=`` ``0``,`\
`             seed ``=`` ``seed``, show_messages ``=`` ``FALSE``, ``...``)`\
`fit_all`` ``<-`` ``function``(``s``, ``ss``, ``seed``)`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  size_shape ``=`` ``fit_G``(``ss``$``scores``, ``s``$``A``, ``seed``)``,`\
`  strong_lkj ``=`` ``fit_G``(``ss``$``scores``, ``s``$``A``, ``seed``, lkj_prior ``=`` ``20``)``,`\
`  size_prior ``=`` ``fit_G``(``s``$``Y``, ``s``$``A``, ``seed``, correlation_prior ``=`` ``"size"``,`\
`                     lkj_prior ``=`` ``20``)``,`\
`  factor ``=`` ``fit_G``(``s``$``Y``, ``s``$``A``, ``seed``, genetic_structure ``=`` ``"factor"``,`\
`                 n_factors ``=`` `[`as.integer`](https://rdrr.io/r/base/integer.html)`(`[`suggest_n_factors`](https://diogro.github.io/stanimal/reference/suggest_n_factors.md)`(``s``$``Y``)``)``)``)`\
`fits`` ``<-`` ``fit_all``(``sample1``, ``ss``, ``1``)`\
`fit_P`` ``<-`` `[`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)`(``ss``$``scores``, iter ``=`` ``1000``, chains ``=`` ``4``, cores ``=`` ``4``,`\
`                     refresh ``=`` ``0``, seed ``=`` ``1``, show_messages ``=`` ``FALSE``)`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(``fits``, ``function``(``f``)`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``divergent ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``f``$``diagnostic_summary``(``quiet ``=`` ``TRUE``)``$``num_divergent``)``,`\
`    max_rhat ``=`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(``f``$``summary``(``"G"``)``$``rhat``, na.rm ``=`` ``TRUE``)``)``)`\
`#>           size_shape strong_lkj size_prior   factor`\
`#> divergent   0.000000   0.000000   0.000000 0.000000`\
`#> max_rhat    1.010916   1.006054   1.010707 1.027397`

Every posterior draw of `G` is positive definite, so every draw can be
inverted, and each one gives a draw of every gradient. `reconstruct()`
returns them as a traits by gradients by draws array. `all_draws()`
collects the draws of `G` from the four fits on the trait scale, and
adds a fifth set that needs no fit, namely the draws of the first fit
after eigenvalue extension of each one (see below).

\
`reconstruct`` ``<-`` ``function``(``M``, ``dz``)`\
`  `[`vapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`dim`](https://rdrr.io/r/base/dim.html)`(``M``)``[``3``]``)``, ``function``(``s``)`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``M``[``, , ``s``]``, ``dz``)``, ``dz``)`\
\
`extend`` ``<-`` ``function``(``G``)`` `[`suppressWarnings`](https://rdrr.io/r/base/warning.html)`(``evolqg``::`[`ExtendMatrix`](https://rdrr.io/pkg/evolqg/man/ExtendMatrix.html)`(``G``)``$``ExtMat``)`\
`labels`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``size_shape ``=`` ``"size/shape G"``, extended ``=`` ``"extended size/shape G"``,`\
`            strong_lkj ``=`` ``"strong LKJ G"``, size_prior ``=`` ``"size prior G"``,`\
`            factor ``=`` ``"factor G"``)`\
`all_draws`` ``<-`` ``function``(``fits``, ``ss``)`` ``{`\
`  ``G`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``size_shape ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`back_transform`](https://diogro.github.io/stanimal/reference/back_transform.md)`(``fits``$``size_shape``, ``ss``)``$``G``)``,`\
`            strong_lkj ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`back_transform`](https://diogro.github.io/stanimal/reference/back_transform.md)`(``fits``$``strong_lkj``, ``ss``)``$``G``)``,`\
`            size_prior ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.md)`(``fits``$``size_prior``)``$``G``)``,`\
`            factor ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.md)`(``fits``$``factor``)``$``G``)``)`\
`  ``G``$``extended`` ``<-`` `[`array`](https://rdrr.io/r/base/array.html)`(`[`apply`](https://rdrr.io/r/base/apply.html)`(``G``$``size_shape``, ``3``, ``extend``)``, `[`dim`](https://rdrr.io/r/base/dim.html)`(``G``$``size_shape``)``)`\
`  ``G``[`[`names`](https://rdrr.io/r/base/names.html)`(``labels``)``]`\
`}`\
`G_draws`` ``<-`` ``all_draws``(``fits``, ``ss``)`\
`P_draws`` ``<-`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`back_transform`](https://diogro.github.io/stanimal/reference/back_transform.md)`(``fit_P``, ``ss``)``$``P``)`\
`beta`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``G_draws``, ``reconstruct``, dz ``=`` ``dz``)`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``beta``$``size_shape``)`\
`#> [1]   20  200 2000`

Positive definite is a weak guarantee, because a draw can be invertible
and still nearly singular. The smallest eigenvalue of each draw shows
how close the draws come, next to the smallest eigenvalue of the true
`G` and of the posterior mean of `G`:

\
`min_eig`` ``<-`` ``function``(``G``)`\
`  `[`min`](https://rdrr.io/r/base/Extremes.html)`(`[`eigen`](https://rdrr.io/r/base/eigen.html)`(``G``, symmetric ``=`` ``TRUE``, only.values ``=`` ``TRUE``)``$``values``)`\
`post_mean`` ``<-`` ``function``(``b``)`` `[`rowMeans`](https://rdrr.io/r/base/colSums.html)`(``b``, dims ``=`` ``2``)`\
\
[`signif`](https://rdrr.io/r/base/Round.html)`(`[`rbind`](https://rdrr.io/r/base/cbind.html)`(`\
`  `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``G_draws``, ``function``(``g``)`\
`    `[`quantile`](https://rdrr.io/r/stats/quantile.html)`(`[`apply`](https://rdrr.io/r/base/apply.html)`(``g``, ``3``, ``min_eig``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``0.05``, ``0.5``, ``0.95``)``)``)``,`\
`  ``"posterior mean G"`` ``=`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``G_draws``, ``function``(``g``)`` ``min_eig``(``post_mean``(``g``)``)``)``,`\
`  ``"true G"`` ``=`` ``min_eig``(``pop1``$``G``)``)``, ``2``)`\
`#>                  size_shape extended strong_lkj size_prior factor`\
`#> 5%                   0.0008     0.66      0.016      0.039   0.13`\
`#> 50%                  0.0071     0.85      0.091      0.085   0.23`\
`#> 95%                  0.0220     1.00      0.130      0.130   0.31`\
`#> posterior mean G     0.2000     0.86      0.280      0.250   0.35`\
`#> true G               0.2200     0.22      0.220      0.220   0.22`

With about 40 effective observations for 20 traits, the data cannot
exclude a `G` that is close to rank deficient, and the LKJ prior does
not exclude it either, on the scores any more than on the traits. Most
unstructured draws therefore have a smallest eigenvalue far below the
true one, and the inverse of each is dominated by that direction.
Averaging the draws fills the small eigenvalues back in, and the factor
model keeps them away from zero in every draw because the trait-specific
variances are estimated from all the data. The two stronger priors raise
the smallest eigenvalue of a typical draw about tenfold, which still
leaves it at less than half the true value. Extension goes the other way
and puts the smallest eigenvalue of every draw well above the true one.

This gives two point estimates of a gradient for each set of draws,
namely the mean of its draws and the plug-in estimate, which inverts the
posterior mean of `G`. For the first fit we add the median of the draws,
element by element, which a few extreme draws cannot move. Two moment
estimates stand in for the methods that return a single matrix. The
first is the sample covariance matrix of the phenotypes. The second is
the parent-offspring estimate of `G`, twice the covariance between the
mean of the two parents and the mean of their offspring, which is
unbiased but is not guaranteed to be positive definite. Eigenvalue
extension, the noise control the paper recommends, replaces its small
eigenvalues with the last one that is still well estimated.

\
`moment_G`` ``<-`` ``function``(``s``)`` ``{`\
`  ``mid`` ``<-`` ``function``(``rows``)`` `[`rowsum`](https://rdrr.io/r/base/rowsum.html)`(``s``$``Y``[``rows``, ``]``, ``s``$``family``[``rows``]``)`` ``/`` ``2`\
`  ``C`` ``<-`` `[`cov`](https://rdrr.io/r/stats/cor.html)`(``mid``(``s``$``parent``)``, ``mid``(``!``s``$``parent``)``)`\
`  ``C`` ``+`` `[`t`](https://rdrr.io/r/base/t.html)`(``C``)`\
`}`\
\
`estimate_all`` ``<-`` ``function``(``s``, ``pop``, ``dz``, ``beta``, ``G_draws``, ``P_draws``)`` `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  `[`unlist`](https://rdrr.io/r/base/unlist.html)`(`[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``G_draws``)``, ``function``(``m``)`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`\
`    `[`list`](https://rdrr.io/r/base/list.html)`(``post_mean``(``beta``[[``m``]``]``)``, `[`solve`](https://rdrr.io/r/base/solve.html)`(``post_mean``(``G_draws``[[``m``]``]``)``, ``dz``)``)``,`\
`    `[`paste0`](https://rdrr.io/r/base/paste.html)`(``labels``[[``m``]``]``, `[`c`](https://rdrr.io/r/base/c.html)`(``", mean of draws"``, ``", plug-in"``)``)``)``)``,`\
`    recursive ``=`` ``FALSE``)``,`\
`  `[`list`](https://rdrr.io/r/base/list.html)`(``"size/shape G, median of draws"`` ``=`` `[`apply`](https://rdrr.io/r/base/apply.html)`(``beta``$``size_shape``, ``1``:``2``, ``median``)``)``,`\
`  `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  ``"parent-offspring G"`` ``=`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``moment_G``(``s``)``, ``dz``)``,`\
`  ``"parent-offspring G, extended"`` ``=`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``extend``(``moment_G``(``s``)``)``, ``dz``)``,`\
`  ``"lm_phen_cov, mean of draws"`` ``=`` ``post_mean``(``reconstruct``(``P_draws``, ``dz``)``)``,`\
`  ``"sample P"`` ``=`` `[`solve`](https://rdrr.io/r/base/solve.html)`(`[`cov`](https://rdrr.io/r/stats/cor.html)`(``s``$``Y``)``, ``dz``)``,`\
`  ``"true P"`` ``=`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``pop``$``G`` ``+`` ``pop``$``E``, ``dz``)``,`\
`  ``"response"`` ``=`` ``dz``)``)`\
\
`estimates`` ``<-`` ``estimate_all``(``sample1``, ``pop1``, ``dz``, ``beta``, ``G_draws``, ``P_draws``)`\
[`signif`](https://rdrr.io/r/base/Round.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``estimates``, ``function``(``b``)`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``accuracy ``=`` ``accuracy``(``b``)``, length ``=`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``vector_norm``(``b``)``)``)``)``)``, ``3``)`\
`#>                                      accuracy length`\
`#> size/shape G, mean of draws             0.362 71.900`\
`#> size/shape G, plug-in                   0.755  1.450`\
`#> extended size/shape G, mean of draws    0.808  0.764`\
`#> extended size/shape G, plug-in          0.820  0.680`\
`#> strong LKJ G, mean of draws             0.488  7.530`\
`#> strong LKJ G, plug-in                   0.831  1.160`\
`#> size prior G, mean of draws             0.182 34.500`\
`#> size prior G, plug-in                   0.723  1.560`\
`#> factor G, mean of draws                 0.806  1.280`\
`#> factor G, plug-in                       0.820  1.080`\
`#> size/shape G, median of draws           0.651  7.170`\
`#> parent-offspring G                      0.108 43.000`\
`#> parent-offspring G, extended            0.752  0.808`\
`#> lm_phen_cov, mean of draws              0.867  0.430`\
`#> sample P                                0.865  0.430`\
`#> true P                                  0.915  0.385`\
`#> response                                0.497  2.500`

The mean of the unstructured draws is useless, since a few nearly
singular draws set both its direction and its length. In this sample
that holds under the stronger priors as well, and the median of the
draws is more accurate than their mean but still seven times too long.
Extending each draw gives a mean as accurate as the factor fit, with
gradients that are too short, as they are for any extended matrix. `P`
is not `G`, so a gradient reconstructed from `P` has the wrong length by
construction and only its direction is meaningful, and the same holds
for the response.

The draws also give an interval for each element of each gradient, which
a single matrix cannot. Over all 4000 elements, this is the share that
falls inside its 95% interval and the median width of those intervals,
for gradients whose elements are about 0.22 in absolute value:

\
`intervals`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``beta``, ``function``(``b``)`` `[`apply`](https://rdrr.io/r/base/apply.html)`(``b``, ``1``:``2``, ``quantile``, `[`c`](https://rdrr.io/r/base/c.html)`(``0.025``, ``0.975``)``)``)`\
[`signif`](https://rdrr.io/r/base/Round.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``intervals``, ``function``(``q``)`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``coverage ``=`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``B`` ``>=`` ``q``[``1``, , ``]`` ``&`` ``B`` ``<=`` ``q``[``2``, , ``]``)``,`\
`    median_width ``=`` `[`median`](https://rdrr.io/r/stats/median.html)`(``q``[``2``, , ``]`` ``-`` ``q``[``1``, , ``]``)``)``)``, ``3``)`\
`#>              size_shape extended strong_lkj size_prior factor`\
`#> coverage            1.0    0.734      0.993      0.996  0.912`\
`#> median_width       61.5    0.355      2.920      2.170  0.549`\
\
`one`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`names`](https://rdrr.io/r/base/names.html)`(``beta``)``, ``function``(``m``)`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  model ``=`` ``labels``[[``m``]``]``, trait ``=`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`colnames`](https://rdrr.io/r/base/colnames.html)`(``sample1``$``Y``)``, `[`colnames`](https://rdrr.io/r/base/colnames.html)`(``sample1``$``Y``)``)``,`\
`  true ``=`` ``B``[``, ``1``]``, plugin ``=`` `[`solve`](https://rdrr.io/r/base/solve.html)`(``post_mean``(``G_draws``[[``m``]``]``)``, ``dz``)``[``, ``1``]``,`\
`  lower ``=`` ``intervals``[[``m``]``]``[``1``, , ``1``]``, upper ``=`` ``intervals``[[``m``]``]``[``2``, , ``1``]``)``)``)`\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``one``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``trait``)``)`` ``+`\
`  `[`geom_hline`](https://ggplot2.tidyverse.org/reference/geom_abline.html)`(``yintercept ``=`` ``0``, colour ``=`` ``"grey70"``)`` ``+`\
`  `[`geom_linerange`](https://ggplot2.tidyverse.org/reference/geom_linerange.html)`(`[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``ymin ``=`` ``lower``, ymax ``=`` ``upper``)``, colour ``=`` ``"#2e5878"``)`` ``+`\
`  `[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(`[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``y ``=`` ``plugin``, shape ``=`` ``"plug-in"``)``, colour ``=`` ``"#2e5878"``, size ``=`` ``2``)`` ``+`\
`  `[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(`[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``y ``=`` ``true``, shape ``=`` ``"true"``)``, size ``=`` ``2.5``)`` ``+`\
`  `[`facet_wrap`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)`(``~`` ``model``, scales ``=`` ``"free_y"``, ncol ``=`` ``3``)`` ``+`\
`  `[`scale_shape_manual`](https://ggplot2.tidyverse.org/reference/scale_manual.html)`(``NULL``, values ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"plug-in"`` ``=`` ``16``, true ``=`` ``4``)``)`` ``+`\
`  `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``NULL``, y ``=`` ``"selection gradient"``)`` ``+`\
`  `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`` ``+`\
`  `[`theme`](https://ggplot2.tidyverse.org/reference/theme.html)`(``axis.text.x ``=`` `[`element_text`](https://ggplot2.tidyverse.org/reference/element.html)`(``angle ``=`` ``90``, vjust ``=`` ``0.5``)``)`

![plot of chunk
one-gradient](figures/selection-gradients-one-gradient-1.png)

plot of chunk one-gradient

## Replicates

One sample says little about an estimator, so we repeat the whole
procedure for both structures, the three values of `w`, and 100 and 400
families, on four populations each. A replicate has its own `G`, shared
by the three values of `w` and the two sample sizes.

\
`run_replicate`` ``<-`` ``function``(``structure``, ``w``, ``families``, ``replicate``)`` ``{`\
`  ``pop`` ``<-`` ``make_population``(``structure``, ``w``,`\
`                         ``1000`` ``*`` `[`match`](https://rdrr.io/r/base/match.html)`(``structure``, ``structures``)`` ``+`` ``replicate``)`\
`  ``dz`` ``<-`` ``pop``$``G`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``B`\
`  `[`set.seed`](https://rdrr.io/r/base/Random.html)`(``100000`` ``*`` ``replicate`` ``+`` ``1000`` ``*`` `[`match`](https://rdrr.io/r/base/match.html)`(``structure``, ``structures``)`` ``+`\
`             ``100`` ``*`` ``w`` ``+`` ``families``)`\
`  ``s`` ``<-`` ``sim_families``(``pop``$``G``, ``pop``$``E``, ``families``)`\
`  ``ss`` ``<-`` `[`size_shape`](https://diogro.github.io/stanimal/reference/size_shape.md)`(``s``$``Y``)`\
`  ``fits`` ``<-`` ``fit_all``(``s``, ``ss``, ``replicate``)`\
`  ``fit_P`` ``<-`` `[`lm_phen_cov`](https://diogro.github.io/stanimal/reference/lm_phen_cov.md)`(``ss``$``scores``, iter ``=`` ``1000``, chains ``=`` ``4``, cores ``=`` ``4``,`\
`                       refresh ``=`` ``0``, seed ``=`` ``replicate``, show_messages ``=`` ``FALSE``)`\
`  ``G_draws`` ``<-`` ``all_draws``(``fits``, ``ss``)`\
`  ``beta`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``G_draws``, ``reconstruct``, dz ``=`` ``dz``)`\
`  ``estimates`` ``<-`` ``estimate_all``(``s``, ``pop``, ``dz``, ``beta``, ``G_draws``,`\
`                            `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`back_transform`](https://diogro.github.io/stanimal/reference/back_transform.md)`(``fit_P``, ``ss``)``$``P``)``)`\
`  ``out`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`    structure ``=`` ``structure``, w ``=`` ``w``, families ``=`` ``families``, replicate ``=`` ``replicate``,`\
`    estimate ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(``estimates``)``,`\
`    accuracy ``=`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``estimates``, ``accuracy``)``,`\
`    length ``=`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``estimates``, ``function``(``b``)`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``vector_norm``(``b``)``)``)``,`\
`    coverage ``=`` ``NA``, width ``=`` ``NA``, max_rhat ``=`` ``NA``, divergent ``=`` ``NA``,`\
`    row.names ``=`` ``NULL``)`\
`  ``for`` ``(``m`` ``in`` `[`names`](https://rdrr.io/r/base/names.html)`(``G_draws``)``)`` ``{`\
`    ``i`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(`[`paste0`](https://rdrr.io/r/base/paste.html)`(``labels``[[``m``]``]``, ``", mean of draws"``)``, ``out``$``estimate``)`\
`    ``q`` ``<-`` `[`apply`](https://rdrr.io/r/base/apply.html)`(``beta``[[``m``]``]``, ``1``:``2``, ``quantile``, `[`c`](https://rdrr.io/r/base/c.html)`(``0.025``, ``0.975``)``)`\
`    ``out``$``coverage``[``i``]`` ``<-`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``B`` ``>=`` ``q``[``1``, , ``]`` ``&`` ``B`` ``<=`` ``q``[``2``, , ``]``)`\
`    ``out``$``width``[``i``]`` ``<-`` `[`median`](https://rdrr.io/r/stats/median.html)`(``q``[``2``, , ``]`` ``-`` ``q``[``1``, , ``]``)`\
`    ``if`` ``(``!``m`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`names`](https://rdrr.io/r/base/names.html)`(``fits``)``)`` ``next`\
`    ``out``$``max_rhat``[``i``]`` ``<-`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(``fits``[[``m``]``]``$``summary``(``"G"``)``$``rhat``, na.rm ``=`` ``TRUE``)`\
`    ``out``$``divergent``[``i``]`` ``<-`\
`      `[`sum`](https://rdrr.io/r/base/sum.html)`(``fits``[[``m``]``]``$``diagnostic_summary``(``quiet ``=`` ``TRUE``)``$``num_divergent``)`\
`  ``}`\
`  ``out`\
`}`\
\
`jobs`` ``<-`` `[`expand.grid`](https://rdrr.io/r/base/expand.grid.html)`(``replicate ``=`` ``1``:``4``, w ``=`` ``weights``, structure ``=`` ``structures``,`\
`                    families ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``400``, ``100``)``, stringsAsFactors ``=`` ``FALSE``)`\
`runs`` ``<-`` ``parallel``::`[`mclapply`](https://rdrr.io/r/parallel/mclapply.html)`(`\
`  `[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``jobs``)``)``,`\
`  ``function``(``i``)`` ``run_replicate``(``jobs``$``structure``[``i``]``, ``jobs``$``w``[``i``]``, ``jobs``$``families``[``i``]``,`\
`                            ``jobs``$``replicate``[``i``]``)``,`\
`  mc.cores ``=`` `[`getOption`](https://rdrr.io/r/base/options.html)`(``"mc.cores"``, ``2L``)``, mc.preschedule ``=`` ``FALSE``)`\
[`stopifnot`](https://rdrr.io/r/base/stopifnot.html)`(`[`vapply`](https://rdrr.io/r/base/lapply.html)`(``runs``, ``is.data.frame``, ``NA``)``)`\
`results`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, ``runs``)`\
`results``$``estimate`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``results``$``estimate``, `[`unique`](https://rdrr.io/r/base/unique.html)`(``results``$``estimate``)``)`\
`results``$``design`` ``<-`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%d, w = %.1f"``, ``results``$``families``, ``results``$``w``)`

\
`conv`` ``<-`` `[`subset`](https://rdrr.io/r/base/subset.html)`(``results``, ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``max_rhat``)``)`\
`conv``$``fit`` ``<-`` `[`sub`](https://rdrr.io/r/base/grep.html)`(``", mean of draws"``, ``""``, ``conv``$``estimate``)`\
[`t`](https://rdrr.io/r/base/t.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`split`](https://rdrr.io/r/base/split.html)`(``conv``, ``conv``$``fit``)``, ``function``(``d``)`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``fits ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``d``)``, worst_rhat ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`max`](https://rdrr.io/r/base/Extremes.html)`(``d``$``max_rhat``)``, ``2``)``,`\
`    rhat_above_1.05 ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``d``$``max_rhat`` ``>`` ``1.05``)``, divergent ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``d``$``divergent``)``)``)``)`\
`#>              fits worst_rhat rhat_above_1.05 divergent`\
`#> factor G       48       1.55               3         0`\
`#> size prior G   48       1.24               7       367`\
`#> size/shape G   48       1.04               0         0`\
`#> strong LKJ G   48       1.03               0         0`

Mean accuracy of the reconstructed gradients, by number of families and
`w`, for the integrated `G` and then for the LKJ `G`:

\
`by_design`` ``<-`` ``function``(``v``, ``s``)`` `[`with`](https://rdrr.io/r/base/with.html)`(`[`subset`](https://rdrr.io/r/base/subset.html)`(``results``, ``structure`` ``==`` ``s``)``,`\
`                                 `[`tapply`](https://rdrr.io/r/base/tapply.html)`(`[`get`](https://rdrr.io/r/base/get.html)`(``v``)``, `[`list`](https://rdrr.io/r/base/list.html)`(``estimate``, ``design``)``, ``mean``)``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(``by_design``(``"accuracy"``, ``"integrated"``)``, ``2``)`\
`#>                                      100, w = 0.1 100, w = 0.5 100, w = 0.9`\
`#> size/shape G, mean of draws                  0.25         0.21         0.18`\
`#> size/shape G, plug-in                        0.70         0.76         0.76`\
`#> extended size/shape G, mean of draws         0.81         0.87         0.88`\
`#> extended size/shape G, plug-in               0.84         0.88         0.88`\
`#> strong LKJ G, mean of draws                  0.23         0.21         0.18`\
`#> strong LKJ G, plug-in                        0.78         0.80         0.79`\
`#> size prior G, mean of draws                  0.61         0.80         0.83`\
`#> size prior G, plug-in                        0.82         0.83         0.85`\
`#> factor G, mean of draws                      0.88         0.84         0.80`\
`#> factor G, plug-in                            0.89         0.85         0.81`\
`#> size/shape G, median of draws                0.55         0.63         0.52`\
`#> parent-offspring G                           0.07         0.07         0.21`\
`#> parent-offspring G, extended                 0.74         0.76         0.78`\
`#> lm_phen_cov, mean of draws                   0.93         0.88         0.79`\
`#> sample P                                     0.93         0.87         0.79`\
`#> true P                                       0.99         0.92         0.82`\
`#> response                                     0.50         0.50         0.50`\
`#>                                      400, w = 0.1 400, w = 0.5 400, w = 0.9`\
`#> size/shape G, mean of draws                  0.57         0.54         0.17`\
`#> size/shape G, plug-in                        0.76         0.81         0.74`\
`#> extended size/shape G, mean of draws         0.87         0.89         0.89`\
`#> extended size/shape G, plug-in               0.88         0.90         0.89`\
`#> strong LKJ G, mean of draws                  0.85         0.86         0.28`\
`#> strong LKJ G, plug-in                        0.88         0.89         0.85`\
`#> size prior G, mean of draws                  0.87         0.90         0.87`\
`#> size prior G, plug-in                        0.89         0.91         0.89`\
`#> factor G, mean of draws                      0.81         0.90         0.87`\
`#> factor G, plug-in                            0.90         0.90         0.88`\
`#> size/shape G, median of draws                0.64         0.66         0.52`\
`#> parent-offspring G                           0.48         0.27         0.22`\
`#> parent-offspring G, extended                 0.86         0.88         0.85`\
`#> lm_phen_cov, mean of draws                   0.98         0.90         0.81`\
`#> sample P                                     0.98         0.90         0.81`\
`#> true P                                       0.99         0.92         0.82`\
`#> response                                     0.50         0.50         0.50`\
[`round`](https://rdrr.io/r/base/Round.html)`(``by_design``(``"accuracy"``, ``"lkj"``)``, ``2``)`\
`#>                                      100, w = 0.1 100, w = 0.5 100, w = 0.9`\
`#> size/shape G, mean of draws                  0.12         0.14         0.37`\
`#> size/shape G, plug-in                        0.55         0.57         0.63`\
`#> extended size/shape G, mean of draws         0.80         0.79         0.78`\
`#> extended size/shape G, plug-in               0.80         0.79         0.78`\
`#> strong LKJ G, mean of draws                  0.14         0.12         0.37`\
`#> strong LKJ G, plug-in                        0.62         0.60         0.68`\
`#> size prior G, mean of draws                  0.32         0.56         0.67`\
`#> size prior G, plug-in                        0.64         0.72         0.73`\
`#> factor G, mean of draws                      0.46         0.59         0.63`\
`#> factor G, plug-in                            0.65         0.69         0.70`\
`#> size/shape G, median of draws                0.39         0.42         0.53`\
`#> parent-offspring G                           0.08         0.09         0.15`\
`#> parent-offspring G, extended                 0.77         0.77         0.76`\
`#> lm_phen_cov, mean of draws                   0.84         0.77         0.71`\
`#> sample P                                     0.84         0.77         0.71`\
`#> true P                                       0.92         0.81         0.73`\
`#> response                                     0.75         0.75         0.75`\
`#>                                      400, w = 0.1 400, w = 0.5 400, w = 0.9`\
`#> size/shape G, mean of draws                  0.18         0.45         0.49`\
`#> size/shape G, plug-in                        0.58         0.67         0.70`\
`#> extended size/shape G, mean of draws         0.80         0.80         0.80`\
`#> extended size/shape G, plug-in               0.80         0.79         0.80`\
`#> strong LKJ G, mean of draws                  0.39         0.75         0.78`\
`#> strong LKJ G, plug-in                        0.69         0.77         0.78`\
`#> size prior G, mean of draws                  0.74         0.77         0.79`\
`#> size prior G, plug-in                        0.78         0.79         0.80`\
`#> factor G, mean of draws                      0.55         0.67         0.73`\
`#> factor G, plug-in                            0.66         0.71         0.76`\
`#> size/shape G, median of draws                0.39         0.51         0.56`\
`#> parent-offspring G                           0.35         0.25         0.22`\
`#> parent-offspring G, extended                 0.79         0.78         0.80`\
`#> lm_phen_cov, mean of draws                   0.90         0.80         0.72`\
`#> sample P                                     0.90         0.80         0.72`\
`#> true P                                       0.92         0.81         0.73`\
`#> response                                     0.75         0.75         0.75`

\
`shown`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"extended size/shape G, mean of draws"``,`\
`           ``"strong LKJ G, mean of draws"``, ``"size prior G, mean of draws"``,`\
`           ``"factor G, plug-in"``, ``"parent-offspring G, extended"``, ``"sample P"``,`\
`           ``"response"``)`\
`curve`` ``<-`` `[`aggregate`](https://rdrr.io/r/stats/aggregate.html)`(``accuracy`` ``~`` ``estimate`` ``+`` ``w`` ``+`` ``families`` ``+`` ``structure``,`\
`                   `[`subset`](https://rdrr.io/r/base/subset.html)`(``results``, ``estimate`` `[`%in%`](https://rdrr.io/r/base/match.html)` ``shown``)``, ``mean``)`\
`curve``$``estimate`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``curve``$``estimate``, ``shown``)`\
`curve``$``families`` ``<-`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``curve``$``families``, ``"families"``)`\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``curve``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``w``, ``accuracy``, colour ``=`` ``estimate``, linetype ``=`` ``estimate``)``)`` ``+`\
`  `[`geom_line`](https://ggplot2.tidyverse.org/reference/geom_path.html)`(``)`` ``+`\
`  `[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(``size ``=`` ``1.8``)`` ``+`\
`  `[`facet_grid`](https://ggplot2.tidyverse.org/reference/facet_grid.html)`(``families`` ``~`` ``structure``)`` ``+`\
`  `[`scale_colour_manual`](https://ggplot2.tidyverse.org/reference/scale_manual.html)`(``NULL``, values ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#2e5878"``, ``"#6ea8d0"``, ``"#c44536"``,`\
`                                       ``"#2a9d8f"``, ``"#b5651d"``, ``"#7a5195"``,`\
`                                       ``"grey50"``)``)`` ``+`\
`  `[`scale_linetype_manual`](https://ggplot2.tidyverse.org/reference/scale_manual.html)`(``NULL``, values ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``, ``1``, ``1``, ``1``, ``2``)``)`` ``+`\
`  `[`guides`](https://ggplot2.tidyverse.org/reference/guides.html)`(``colour ``=`` `[`guide_legend`](https://ggplot2.tidyverse.org/reference/guide_legend.html)`(``nrow ``=`` ``3``)``)`` ``+`\
`  `[`scale_x_continuous`](https://ggplot2.tidyverse.org/reference/scale_continuous.html)`(``breaks ``=`` ``weights``)`` ``+`\
`  `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"weight of the perturbation in the correlations of E (w)"``,`\
`       y ``=`` ``"accuracy of the reconstructed gradient"``)`` ``+`\
`  `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`` ``+`\
`  `[`theme`](https://ggplot2.tidyverse.org/reference/theme.html)`(``legend.position ``=`` ``"bottom"``)`

![plot of chunk accuracy](figures/selection-gradients-accuracy-1.png)

plot of chunk accuracy

The mean length of the gradients from `G`, which should be 1:

\
`from_G`` ``<-`` `[`grep`](https://rdrr.io/r/base/grep.html)`(``" G"``, `[`levels`](https://rdrr.io/r/base/levels.html)`(``results``$``estimate``)``, value ``=`` ``TRUE``)`\
[`signif`](https://rdrr.io/r/base/Round.html)`(``by_design``(``"length"``, ``"integrated"``)``[``from_G``, ``]``, ``3``)`\
`#>                                      100, w = 0.1 100, w = 0.5 100, w = 0.9`\
`#> size/shape G, mean of draws              6530.000     2.84e+05     1.34e+05`\
`#> size/shape G, plug-in                       1.940     1.57e+00     1.64e+00`\
`#> extended size/shape G, mean of draws        0.786     6.27e-01     6.69e-01`\
`#> extended size/shape G, plug-in              0.658     5.76e-01     6.18e-01`\
`#> strong LKJ G, mean of draws              5620.000     1.35e+03     2.83e+04`\
`#> strong LKJ G, plug-in                       1.490     1.31e+00     1.39e+00`\
`#> size prior G, mean of draws                52.000     2.02e+00     2.04e+00`\
`#> size prior G, plug-in                       1.270     1.29e+00     1.33e+00`\
`#> factor G, mean of draws                     1.010     1.24e+00     1.73e+00`\
`#> factor G, plug-in                           0.914     1.06e+00     1.21e+00`\
`#> size/shape G, median of draws              13.900     1.02e+01     1.85e+01`\
`#> parent-offspring G                         12.000     1.49e+01     7.10e+00`\
`#> parent-offspring G, extended                0.898     7.46e-01     6.97e-01`\
`#>                                      400, w = 0.1 400, w = 0.5 400, w = 0.9`\
`#> size/shape G, mean of draws                 5.880       14.400     2.50e+04`\
`#> size/shape G, plug-in                       1.740        1.640     2.10e+00`\
`#> extended size/shape G, mean of draws        0.786        0.760     7.86e-01`\
`#> extended size/shape G, plug-in              0.753        0.731     7.61e-01`\
`#> strong LKJ G, mean of draws                 1.570        1.580     1.14e+03`\
`#> strong LKJ G, plug-in                       1.250        1.200     1.36e+00`\
`#> size prior G, mean of draws                 1.500        1.490     1.58e+00`\
`#> size prior G, plug-in                       1.220        1.190     1.24e+00`\
`#> factor G, mean of draws                     2.000        1.240     1.30e+00`\
`#> factor G, plug-in                           1.150        1.150     1.16e+00`\
`#> size/shape G, median of draws               3.620        4.480     1.67e+01`\
`#> parent-offspring G                          6.890        6.650     2.72e+01`\
`#> parent-offspring G, extended                0.794        0.734     7.59e-01`\
[`signif`](https://rdrr.io/r/base/Round.html)`(``by_design``(``"length"``, ``"lkj"``)``[``from_G``, ``]``, ``3``)`\
`#>                                      100, w = 0.1 100, w = 0.5 100, w = 0.9`\
`#> size/shape G, mean of draws              1.73e+05     4.07e+05      227.000`\
`#> size/shape G, plug-in                    2.48e+00     2.14e+00        1.650`\
`#> extended size/shape G, mean of draws     7.00e-01     6.69e-01        0.634`\
`#> extended size/shape G, plug-in           5.88e-01     5.84e-01        0.573`\
`#> strong LKJ G, mean of draws              2.34e+04     3.90e+04      986.000`\
`#> strong LKJ G, plug-in                    2.04e+00     1.94e+00        1.480`\
`#> size prior G, mean of draws              5.49e+02     1.12e+01        3.450`\
`#> size prior G, plug-in                    6.57e+00     2.14e+00        1.600`\
`#> factor G, mean of draws                  4.26e+01     9.64e+00        4.820`\
`#> factor G, plug-in                        3.07e+00     2.01e+00        1.660`\
`#> size/shape G, median of draws            2.47e+01     1.71e+01        7.020`\
`#> parent-offspring G                       7.84e+00     2.31e+01        6.200`\
`#> parent-offspring G, extended             5.92e-01     7.09e-01        0.819`\
`#>                                      400, w = 0.1 400, w = 0.5 400, w = 0.9`\
`#> size/shape G, mean of draws              3300.000        8.380        6.260`\
`#> size/shape G, plug-in                       2.510        1.720        1.500`\
`#> extended size/shape G, mean of draws        0.683        0.644        0.640`\
`#> extended size/shape G, plug-in              0.642        0.614        0.616`\
`#> strong LKJ G, mean of draws               825.000        1.590        1.370`\
`#> strong LKJ G, plug-in                       1.710        1.260        1.160`\
`#> size prior G, mean of draws                 2.200        1.640        1.410`\
`#> size prior G, plug-in                       1.590        1.280        1.170`\
`#> factor G, mean of draws                    15.400        3.580        2.330`\
`#> factor G, plug-in                           3.160        2.040        1.610`\
`#> size/shape G, median of draws              10.400        4.740        3.600`\
`#> parent-offspring G                          5.560       10.400       16.300`\
`#> parent-offspring G, extended                0.650        0.594        0.661`

The coverage of the 95% intervals and their median width:

\
`drawn`` ``<-`` `[`droplevels`](https://rdrr.io/r/base/droplevels.html)`(`[`subset`](https://rdrr.io/r/base/subset.html)`(``results``, ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``coverage``)``)``)`\
`cover`` ``<-`` `[`aggregate`](https://rdrr.io/r/stats/aggregate.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``coverage``, ``width``)`` ``~`` ``estimate`` ``+`` ``design`` ``+`` ``structure``,`\
`                   ``drawn``, ``mean``)`\
[`print`](https://rdrr.io/r/base/print.html)`(`[`format`](https://rdrr.io/r/base/format.html)`(``cover``[`[`order`](https://rdrr.io/r/base/order.html)`(``cover``$``structure``, ``cover``$``estimate``, ``cover``$``design``)``, ``]``,`\
`             digits ``=`` ``3``)``, row.names ``=`` ``FALSE``)`\
`#>                              estimate       design  structure coverage    width`\
`#>           size/shape G, mean of draws 100, w = 0.1 integrated    1.000  356.419`\
`#>           size/shape G, mean of draws 100, w = 0.5 integrated    1.000  721.270`\
`#>           size/shape G, mean of draws 100, w = 0.9 integrated    0.999 1441.123`\
`#>           size/shape G, mean of draws 400, w = 0.1 integrated    0.990    8.485`\
`#>           size/shape G, mean of draws 400, w = 0.5 integrated    0.997   16.972`\
`#>           size/shape G, mean of draws 400, w = 0.9 integrated    0.991  663.994`\
`#>  extended size/shape G, mean of draws 100, w = 0.1 integrated    0.714    0.404`\
`#>  extended size/shape G, mean of draws 100, w = 0.5 integrated    0.668    0.246`\
`#>  extended size/shape G, mean of draws 100, w = 0.9 integrated    0.693    0.244`\
`#>  extended size/shape G, mean of draws 400, w = 0.1 integrated    0.672    0.233`\
`#>  extended size/shape G, mean of draws 400, w = 0.5 integrated    0.687    0.219`\
`#>  extended size/shape G, mean of draws 400, w = 0.9 integrated    0.642    0.194`\
`#>           strong LKJ G, mean of draws 100, w = 0.1 integrated    0.986   44.390`\
`#>           strong LKJ G, mean of draws 100, w = 0.5 integrated    0.993   68.037`\
`#>           strong LKJ G, mean of draws 100, w = 0.9 integrated    0.988  153.683`\
`#>           strong LKJ G, mean of draws 400, w = 0.1 integrated    0.972    0.830`\
`#>           strong LKJ G, mean of draws 400, w = 0.5 integrated    0.983    0.935`\
`#>           strong LKJ G, mean of draws 400, w = 0.9 integrated    0.967   47.612`\
`#>           size prior G, mean of draws 100, w = 0.1 integrated    0.995    1.627`\
`#>           size prior G, mean of draws 100, w = 0.5 integrated    0.997    1.479`\
`#>           size prior G, mean of draws 100, w = 0.9 integrated    0.996    1.446`\
`#>           size prior G, mean of draws 400, w = 0.1 integrated    0.981    0.737`\
`#>           size prior G, mean of draws 400, w = 0.5 integrated    0.990    0.799`\
`#>           size prior G, mean of draws 400, w = 0.9 integrated    0.981    0.852`\
`#>               factor G, mean of draws 100, w = 0.1 integrated    0.875    0.356`\
`#>               factor G, mean of draws 100, w = 0.5 integrated    0.933    0.541`\
`#>               factor G, mean of draws 100, w = 0.9 integrated    0.982    1.003`\
`#>               factor G, mean of draws 400, w = 0.1 integrated    0.835    0.713`\
`#>               factor G, mean of draws 400, w = 0.5 integrated    0.922    0.413`\
`#>               factor G, mean of draws 400, w = 0.9 integrated    0.932    0.489`\
`#>           size/shape G, mean of draws 100, w = 0.1        lkj    1.000 1092.484`\
`#>           size/shape G, mean of draws 100, w = 0.5        lkj    1.000 1062.256`\
`#>           size/shape G, mean of draws 100, w = 0.9        lkj    1.000   45.462`\
`#>           size/shape G, mean of draws 400, w = 0.1        lkj    1.000  115.345`\
`#>           size/shape G, mean of draws 400, w = 0.5        lkj    1.000   18.563`\
`#>           size/shape G, mean of draws 400, w = 0.9        lkj    0.999   12.320`\
`#>  extended size/shape G, mean of draws 100, w = 0.1        lkj    0.676    0.281`\
`#>  extended size/shape G, mean of draws 100, w = 0.5        lkj    0.587    0.226`\
`#>  extended size/shape G, mean of draws 100, w = 0.9        lkj    0.491    0.182`\
`#>  extended size/shape G, mean of draws 400, w = 0.1        lkj    0.460    0.156`\
`#>  extended size/shape G, mean of draws 400, w = 0.5        lkj    0.390    0.130`\
`#>  extended size/shape G, mean of draws 400, w = 0.9        lkj    0.350    0.116`\
`#>           strong LKJ G, mean of draws 100, w = 0.1        lkj    0.981  151.787`\
`#>           strong LKJ G, mean of draws 100, w = 0.5        lkj    0.953  173.265`\
`#>           strong LKJ G, mean of draws 100, w = 0.9        lkj    0.948   63.468`\
`#>           strong LKJ G, mean of draws 400, w = 0.1        lkj    0.981   10.899`\
`#>           strong LKJ G, mean of draws 400, w = 0.5        lkj    0.958    1.025`\
`#>           strong LKJ G, mean of draws 400, w = 0.9        lkj    0.922    0.720`\
`#>           size prior G, mean of draws 100, w = 0.1        lkj    0.984   52.386`\
`#>           size prior G, mean of draws 100, w = 0.5        lkj    0.984    4.263`\
`#>           size prior G, mean of draws 100, w = 0.9        lkj    0.969    1.826`\
`#>           size prior G, mean of draws 400, w = 0.1        lkj    0.983    1.658`\
`#>           size prior G, mean of draws 400, w = 0.5        lkj    0.967    1.005`\
`#>           size prior G, mean of draws 400, w = 0.9        lkj    0.946    0.766`\
`#>               factor G, mean of draws 100, w = 0.1        lkj    0.965   12.581`\
`#>               factor G, mean of draws 100, w = 0.5        lkj    0.945    4.734`\
`#>               factor G, mean of draws 100, w = 0.9        lkj    0.935    2.328`\
`#>               factor G, mean of draws 400, w = 0.1        lkj    0.893    6.405`\
`#>               factor G, mean of draws 400, w = 0.5        lkj    0.853    2.031`\
`#>               factor G, mean of draws 400, w = 0.9        lkj    0.877    1.234`

## What to use

Do not average gradients over the draws of an unstructured `G` as they
come. With 20 traits and 100 or 400 families, some draws have
eigenvalues close to zero, so their inverses dominate the average. Under
the default prior the accuracy of that estimate was between 0.12 and
0.57, its mean length was between 6 and 400,000 times the true length,
and its 95% intervals covered the true gradient 99% to 100% of the time
only because they were between 8 and 1,400 units wide. Fitting on the
size and shape scale did not change this, and neither did taking the
median of the draws, which had accuracy 0.39 to 0.66 and gradients 4 to
25 times too long.

Extending each draw before inverting it gives the most stable point
estimate of all, and intervals that should not be used. Its accuracy was
0.81 to 0.89 for the integrated `G` and 0.78 to 0.80 for the LKJ `G`, at
or above the extended parent-offspring `G` in every design, and those
two are the only estimates from `G` that stayed above the response for
the LKJ `G`. Its gradients were 0.63 to 0.79 of the true length.
Extension removes the directions in which the draws disagree, so the
intervals are too narrow, and they covered the true gradient only 35% to
71% of the time.

A stronger LKJ prior is not enough. With `lkj_prior = 20` the plug-in
estimate improved, to 0.78 to 0.89 for the integrated `G`, but the mean
of the draws still failed in all six designs with 100 families and in
two of the six with 400, with lengths from hundreds to tens of
thousands. The LKJ density penalizes a small eigenvalue polynomially,
and that does not keep every draw away from it.

The size prior with the same LKJ shape works with 400 families and not
with 100. With 400 families the mean of its draws had accuracy 0.87 to
0.90 for the integrated `G` and 0.74 to 0.79 for the LKJ `G`, lengths of
1.4 to 2.2, and intervals 0.7 to 1.7 wide that covered the true gradient
95% to 99% of the time. With 100 families it failed for the LKJ `G` and
for the integrated `G` at `w = 0.1`. These fits were also the hardest to
sample, with an R-hat above 1.05 in 7 of 48 and 367 divergent
transitions in total, so its figures are the least certain here.

When `G` has a dominant axis, the factor-analytic fit is the one to use
with few families. For the integrated `G` its plug-in gradient had
accuracy 0.81 to 0.89 with 100 families and 0.88 to 0.90 with 400, its
length stayed between 0.91 and 1.21, and its intervals were 0.36 to 1.0
wide and covered the true gradient 84% to 98% of the time. For the LKJ
`G` it stayed near or below the accuracy of the response (0.65 to 0.76),
with gradients 1.6 to 3.2 times too long. Three of its 48 fits had an
R-hat above 1.05, the largest 1.55.

`P` is the better choice while `E` resembles `G` and the worse one when
it does not. For the integrated `G` the sample `P` reached 0.93 and 0.98
at `w = 0.1`, matched the factor fit at `w = 0.5`, and fell to 0.79 and
0.81 at `w = 0.9`, where the extended draws reached 0.88 and 0.89. The
accuracy of the true `P` falls in the same way, from 0.99 to 0.82, so a
larger sample does not repair it. In data the similarity of `E` and `G`
is unknown, and a comparison of the estimated `G` and `P` is the only
check available.

When `G` has no dominant axis there is little to gain. For the LKJ `G`
the response has a correlation of 0.75 with the gradient that produced
it, and the best estimates from `G` reached 0.80. With 20 traits and a
`G` of this kind, 400 families are not enough to gain much from
inverting `G`.

These figures come from four replicates per design, each with its own
population, so differences of a few hundredths between estimates are
within the noise. The shape of 20 is a single setting, and a fit used
for inference should be run longer than the 1,000 iterations used here.
