# Breeding values

An animal model answers “how much of the variation in this trait is
additive” and gives the covariance `G`. It does not answer “what is the
additive value of *this* opossum”, because the breeding values are
integrated out of the likelihood: that is what makes the model scale to
many individuals and many traits.
[`breeding_values()`](https://diogro.github.io/stanimal/reference/breeding_values.md)
puts them back afterwards, from the `G`, `E` and `beta` the fit already
estimated. What comes out is what a breeding program would act on: a
predicted additive value per individual, with the reliability of that
prediction.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`

## Fit

Three distances that span the skull and are not dominated by a single
axis.

\
`traits`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"IS_NSL"``, ``"NA_BR"``, ``"ZI_ZYGO"``)`\
`dat`` ``<-`` ``opossum``[`[`complete.cases`](https://rdrr.io/r/stats/complete.cases.html)`(``opossum``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"id"``, ``"sex"``, ``"age"``, ``traits``)``]``)``, ``]`\
`dat``[``traits``]`` ``<-`` `[`log`](https://rdrr.io/r/base/Log.html)`(``dat``[``traits``]``)`\
\
`design`` ``<-`` `[`suppressWarnings`](https://rdrr.io/r/base/warning.html)`(`\
`  `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``IS_NSL``, ``NA_BR``, ``ZI_ZYGO``)`` ``~`` ``sex`` ``+`` ``age``, ``dat``)``)`\
`A`` ``<-`` ``opossum_grm``[`[`rownames`](https://rdrr.io/r/base/colnames.html)`(``design``$``Y``)``, `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``design``$``Y``)``]`\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``design``$``Y``, ``design``$``X``, ``A``, lkj_prior ``=`` ``2``,`\
`                  iter ``=`` ``800``, warmup ``=`` ``400``, chains ``=`` ``2``,`\
`                  refresh ``=`` ``0``, seed ``=`` ``1``)`\
`#> Running MCMC with 2 parallel chains...`\
`#> Chain 2 finished in 7.5 seconds.`\
`#> Chain 1 finished in 8.8 seconds.`\
`#> `\
`#> Both chains finished successfully.`\
`#> Mean chain execution time: 8.1 seconds.`\
`#> Total execution time: 9.1 seconds.`

## The breeding values

The prediction is the conditional mean of the additive values given the
data, evaluated at the posterior means of `G`, `E` and `beta`. That is
empirical Bayes: the standard errors are conditional on those values and
do not carry the uncertainty in the covariance parameters.

\
`ebv`` ``<-`` `[`breeding_values`](https://diogro.github.io/stanimal/reference/breeding_values.md)`(``fit``)`\
`ebv`\
`#> <stanimal_breeding_values> 505 individual(s), 3 trait(s), empirical Bayes`\
`#> G, E and beta at their posterior means; reliability is 1 - Var(u | observed y) / (A_nn G_kk)`\
`#>  individual   trait  value    se reliability`\
`#>       K1396  IS_NSL  0.001 0.020       0.404`\
`#>       K1397  IS_NSL -0.029 0.022       0.404`\
`#>       K1408  IS_NSL  0.024 0.019       0.546`\
`#>       K1409  IS_NSL -0.016 0.022       0.549`\
`#>       K1396   NA_BR  0.010 0.025       0.467`\
`#>       K1397   NA_BR  0.043 0.027       0.465`\
`#>       K1408   NA_BR  0.045 0.024       0.607`\
`#>       K1409   NA_BR  0.056 0.027       0.610`\
`#>       K1396 ZI_ZYGO  0.002 0.018       0.488`\
`#>       K1397 ZI_ZYGO -0.019 0.020       0.486`\
`#>       K1408 ZI_ZYGO  0.001 0.017       0.626`\
`#>       K1409 ZI_ZYGO -0.014 0.019       0.629`

The reliability is the share of a trait’s additive variance the
prediction pins down. An animal with many measured relatives scores
higher than a lone one.

\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`apply`](https://rdrr.io/r/base/apply.html)`(``ebv``$``reliability``, ``2``, ``stats``::`[`quantile`](https://rdrr.io/r/stats/quantile.html)`, `[`c`](https://rdrr.io/r/base/c.html)`(``0.05``, ``0.5``, ``0.95``)``)``, ``2``)`\
`#>     IS_NSL NA_BR ZI_ZYGO`\
`#> 5%    0.39  0.44    0.46`\
`#> 50%   0.47  0.53    0.55`\
`#> 95%   0.54  0.60    0.62`

The values are on the trait’s scale, as deviations from the fixed
effects, so they can be compared with each animal’s own deviation:

\
`residual`` ``<-`` ``design``$``Y`` ``-`` ``design``$``X`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` `[`t`](https://rdrr.io/r/base/t.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"beta"``)``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(``stats``::`[`cor`](https://rdrr.io/r/stats/cor.html)`(``ebv``$``values``, ``residual``, method ``=`` ``"spearman"``)``)``, ``2``)`\
`#>  IS_NSL   NA_BR ZI_ZYGO `\
`#>    0.48    0.58    0.60`

## Ranking candidates

Ranking by breeding value and ranking by measurement do not give the
same list.

\
`first`` ``<-`` ``traits``[``1``]`\
`by_value`` ``<-`` `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``ebv``$``values``)``[`[`order`](https://rdrr.io/r/base/order.html)`(``ebv``$``values``[``, ``first``]``, decreasing ``=`` ``TRUE``)``]`\
`by_phenotype`` ``<-`` `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``residual``)``[`[`order`](https://rdrr.io/r/base/order.html)`(``residual``[``, ``first``]``, decreasing ``=`` ``TRUE``)``]`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``id ``=`` ``by_value``[``1``:``10``]``,`\
`           value ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``ebv``$``values``[``by_value``[``1``:``10``]``, ``first``]``, ``3``)``,`\
`           se ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``ebv``$``se``[``by_value``[``1``:``10``]``, ``first``]``, ``3``)``,`\
`           reliability ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``ebv``$``reliability``[``by_value``[``1``:``10``]``, ``first``]``, ``3``)``)`\
`#>          id value    se reliability`\
`#> L4741 L4741 0.051 0.022       0.400`\
`#> L6358 L6358 0.051 0.022       0.473`\
`#> L3715 L3715 0.050 0.021       0.478`\
`#> L4267 L4267 0.049 0.022       0.520`\
`#> L3777 L3777 0.049 0.021       0.427`\
`#> L5470 L5470 0.047 0.020       0.454`\
`#> L7487 L7487 0.047 0.022       0.464`\
`#> L4095 L4095 0.047 0.022       0.503`\
`#> L4089 L4089 0.046 0.021       0.460`\
`#> L5720 L5720 0.046 0.019       0.495`\
[`length`](https://rdrr.io/r/base/length.html)`(`[`intersect`](https://rdrr.io/r/base/sets.html)`(``by_value``[``1``:``10``]``, ``by_phenotype``[``1``:``10``]``)``)`\
`#> [1] 0`

Here 0 of the top ten by breeding value are also in the top ten by their
own measurement. With reliabilities around one half, an animal’s
relatives and its other traits weigh as much in the prediction as its
own record.

## Shrinkage

Every prediction sits closer to the mean than the animal’s own
deviation, and the points furthest inside the line are the ones with the
lowest reliability. Both axes are in phenotypic standard deviations,
since each log distance has its own scale.

\
`sd_P`` ``<-`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`diag`](https://rdrr.io/r/base/diag.html)`(`[`draws_mean`](https://diogro.github.io/stanimal/reference/draws_mean.md)`(``fit``, ``"P"``)``)``)`\
`plot_dat`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  trait ``=`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``traits``, each ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``residual``)``)``, levels ``=`` ``traits``)``,`\
`  measured ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`sweep`](https://rdrr.io/r/base/sweep.html)`(``residual``, ``2``, ``sd_P``, ``"/"``)``)``,`\
`  predicted ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`sweep`](https://rdrr.io/r/base/sweep.html)`(``ebv``$``values``, ``2``, ``sd_P``, ``"/"``)``)``,`\
`  reliability ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``ebv``$``reliability``)``)`\
\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``plot_dat``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``x ``=`` ``measured``, y ``=`` ``predicted``, colour ``=`` ``reliability``)``)`` ``+`\
`  `[`geom_abline`](https://ggplot2.tidyverse.org/reference/geom_abline.html)`(``slope ``=`` ``1``, intercept ``=`` ``0``, linetype ``=`` ``"dashed"``, colour ``=`` ``"grey50"``)`` ``+`\
`  `[`geom_point`](https://ggplot2.tidyverse.org/reference/geom_point.html)`(``size ``=`` ``1.2``, alpha ``=`` ``0.8``)`` ``+`\
`  `[`scale_colour_viridis_c`](https://ggplot2.tidyverse.org/reference/scale_viridis.html)`(``option ``=`` ``"magma"``, direction ``=`` ``-``1``)`` ``+`\
`  `[`facet_wrap`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)`(``~``trait``, scales ``=`` ``"free"``)`` ``+`\
`  `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"measured deviation from the fixed effects (phenotypic sds)"``,`\
`       y ``=`` ``"predicted breeding value (phenotypic sds)"``,`\
`       title ``=`` ``"Breeding values shrink the measurements toward the mean"``)`` ``+`\
`  `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`

![plot of chunk shrinkage](figures/breeding-values-shrinkage-1.png)

plot of chunk shrinkage
