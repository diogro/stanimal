# Incomplete trait records

Traits are rarely measured on everyone. Dropping the individuals with a
gap throws away the traits that *were* measured on them, and with
relatedness it is unnecessary: a missing value is informed by every
relative’s observed traits. The opossum data ship that way (11 of the
animals with a recorded sex and age have none of these four traits
measured), so the model is fitted with the gaps in place and
[`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md)
fills them from the relatives’ records.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`stanimal`](https://diogro.github.io/stanimal/)`)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`

## Data, with the gaps already in it

Four distances spanning the skull from the nasal suture to the
basicranium, positively correlated with each other (0.39 to 0.78). That
correlation is what lets a gap borrow from the other traits of the same
animal, on top of what its relatives say.

\
`traits`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"IS_NSL"``, ``"NA_BR"``, ``"ZI_ZYGO"``, ``"BA_EAM"``)`\
`dat`` ``<-`` ``opossum`\
`dat``[``traits``]`` ``<-`` `[`log`](https://rdrr.io/r/base/Log.html)`(``dat``[``traits``]``)``   ``# morphometrics are fitted on the log scale`

[`animal_design()`](https://diogro.github.io/stanimal/reference/animal_design.md)
drops the rows with a missing predictor (age), but keeps the rows whose
response has gaps.

\
`design`` ``<-`` `[`suppressWarnings`](https://rdrr.io/r/base/warning.html)`(`\
`  `[`animal_design`](https://diogro.github.io/stanimal/reference/animal_design.md)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``IS_NSL``, ``NA_BR``, ``ZI_ZYGO``, ``BA_EAM``)`` ``~`` ``sex`` ``+`` ``age``, data ``=`` ``dat``)``)`\
`Y`` ``<-`` ``design``$``Y`\
`A`` ``<-`` ``opossum_grm``[`[`rownames`](https://rdrr.io/r/base/colnames.html)`(``Y``)``, `[`rownames`](https://rdrr.io/r/base/colnames.html)`(``Y``)``]`\
[`c`](https://rdrr.io/r/base/c.html)`(``missing_entries ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``Y``)``)``, entries ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``Y``)``,`\
`  incomplete_animals ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``!`[`complete.cases`](https://rdrr.io/r/stats/complete.cases.html)`(``Y``)``)``,`\
`  complete_animals ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(`[`complete.cases`](https://rdrr.io/r/stats/complete.cases.html)`(``Y``)``)``)`\
`#>    missing_entries            entries incomplete_animals   complete_animals `\
`#>                 44               2064                 11                505`

## Fit with the gaps in place

Nothing is dropped: the gaps become parameters of the model, with a flat
prior, so the posterior over `G`, `E` and `beta` is the exact marginal
over the observed data.

\
`fit`` ``<-`` `[`lmm_animal`](https://diogro.github.io/stanimal/reference/lmm_animal.md)`(``Y``, ``design``$``X``, ``A``, lkj_prior ``=`` ``2``,`\
`                  iter ``=`` ``800``, warmup ``=`` ``400``, chains ``=`` ``2``,`\
`                  refresh ``=`` ``0``, seed ``=`` ``1``)`\
`#> Running MCMC with 2 parallel chains...`\
`#> Chain 2 finished in 42.0 seconds.`\
`#> Chain 1 finished in 46.7 seconds.`\
`#> `\
`#> Both chains finished successfully.`\
`#> Mean chain execution time: 44.4 seconds.`\
`#> Total execution time: 46.9 seconds.`\
`fit``$``summary``(`[`c`](https://rdrr.io/r/base/c.html)`(``"h2"``, ``"corrG"``)``)`\
`#> # A tibble: 20 × 10`\
`#>    variable      mean  median     sd    mad       q5   q95   rhat ess_bulk`\
`#>    <chr>        <dbl>   <dbl>  <dbl>  <dbl>    <dbl> <dbl>  <dbl>    <dbl>`\
`#>  1 h2[1]       0.111   0.109  0.0360 0.0357  0.0601  0.173  1.00     1052.`\
`#>  2 h2[2]       0.164   0.162  0.0408 0.0393  0.104   0.239  1.01     1053.`\
`#>  3 h2[3]       0.192   0.187  0.0523 0.0473  0.113   0.289  0.999    1168.`\
`#>  4 h2[4]       0.228   0.224  0.0519 0.0510  0.146   0.316  0.999    1222.`\
`#>  5 corrG[1,1]  1       1      0      0       1       1     NA          NA `\
`#>  6 corrG[2,1] -0.0498 -0.0413 0.180  0.182  -0.357   0.242  1.00     1195.`\
`#>  7 corrG[3,1]  0.348   0.357  0.196  0.197   0.00165 0.662  1.000    1152.`\
`#>  8 corrG[4,1]  0.450   0.448  0.165  0.174   0.174   0.717  1.01      650.`\
`#>  9 corrG[1,2] -0.0498 -0.0413 0.180  0.182  -0.357   0.242  1.00     1195.`\
`#> 10 corrG[2,2]  1       1      0      0       1       1     NA          NA `\
`#> 11 corrG[3,2]  0.144   0.154  0.181  0.176  -0.176   0.430  1.000    1246.`\
`#> 12 corrG[4,2]  0.146   0.149  0.165  0.165  -0.136   0.410  1.01     1180.`\
`#> 13 corrG[1,3]  0.348   0.357  0.196  0.197   0.00165 0.662  1.000    1152.`\
`#> 14 corrG[2,3]  0.144   0.154  0.181  0.176  -0.176   0.430  1.000    1246.`\
`#> 15 corrG[3,3]  1       1      0      0       1       1     NA          NA `\
`#> 16 corrG[4,3]  0.541   0.552  0.128  0.122   0.318   0.732  1.00      860.`\
`#> 17 corrG[1,4]  0.450   0.448  0.165  0.174   0.174   0.717  1.01      650.`\
`#> 18 corrG[2,4]  0.146   0.149  0.165  0.165  -0.136   0.410  1.01     1180.`\
`#> 19 corrG[3,4]  0.541   0.552  0.128  0.122   0.318   0.732  1.00      860.`\
`#> 20 corrG[4,4]  1       1      0      0       1       1     NA          NA `\
`#> # ℹ 1 more variable: ess_tail <dbl>`

## The completed data

[`imputed_data()`](https://diogro.github.io/stanimal/reference/imputed_data.md)
returns individuals by traits by draws, with the gaps filled on the
response scale. These are multiple imputations: do not collapse them to
one filled-in matrix and treat it as data.

\
`imp`` ``<-`` `[`imputed_data`](https://diogro.github.io/stanimal/reference/imputed_data.md)`(``fit``, ndraws ``=`` ``500``, seed ``=`` ``2``)`\
`imp`\
`#> <stanimal_imputation> 500 completed datasets of 516 individuals and 4 trait(s), 44 imputed value(s)`\
`#>  individual   trait  mean  q2.5 q97.5`\
`#>       K1813  IS_NSL 1.231 1.087 1.371`\
`#>       K1813   NA_BR 2.324 2.156 2.506`\
`#>       K1813 ZI_ZYGO 2.372 2.268 2.478`\
`#>       K1813  BA_EAM 2.066 1.983 2.141`\
`#>       K2355  IS_NSL 1.186 1.013 1.353`\
`#>       K2355   NA_BR 2.294 2.139 2.443`\
`#>       K2355 ZI_ZYGO 2.348 2.237 2.459`\
`#>       K2355  BA_EAM 2.056 1.984 2.125`\
`#>       K7802  IS_NSL 1.239 1.073 1.400`\
`#>       K7802   NA_BR 2.268 2.106 2.438`\
`#>       K7802 ZI_ZYGO 2.364 2.249 2.472`\
`#>       K7802  BA_EAM 2.070 1.998 2.141`\
`#>       L1497  IS_NSL 1.266 1.125 1.406`\
`#>       L1497   NA_BR 2.345 2.177 2.507`\
`#>       L1497 ZI_ZYGO 2.431 2.331 2.543`\
`#>       L1497  BA_EAM 2.093 2.022 2.167`\
`#>       L2196  IS_NSL 1.258 1.080 1.419`\
`#>       L2196   NA_BR 2.362 2.206 2.519`\
`#>       L2196 ZI_ZYGO 2.419 2.300 2.534`\
`#>       L2196  BA_EAM 2.086 2.013 2.157`\
`#>       L2820  IS_NSL 1.101 0.952 1.256`\
`#>       L2820   NA_BR 2.263 2.107 2.428`\
`#>       L2820 ZI_ZYGO 2.186 2.075 2.309`\
`#>       L2820  BA_EAM 1.976 1.906 2.050`\
`#>       L4268  IS_NSL 1.261 1.116 1.404`\
`#>       L4268   NA_BR 2.309 2.143 2.492`\
`#>       L4268 ZI_ZYGO 2.351 2.233 2.463`\
`#>       L4268  BA_EAM 2.097 2.022 2.165`\
`#>       L6009  IS_NSL 1.280 1.120 1.440`\
`#>       L6009   NA_BR 2.313 2.153 2.462`\
`#>       L6009 ZI_ZYGO 2.417 2.298 2.539`\
`#>       L6009  BA_EAM 2.096 2.024 2.169`\
`#>       L7483  IS_NSL 1.133 0.979 1.273`\
`#>       L7483   NA_BR 2.246 2.076 2.410`\
`#>       L7483 ZI_ZYGO 2.196 2.083 2.311`\
`#>       L7483  BA_EAM 2.018 1.945 2.095`\
`#>       L7492  IS_NSL 1.253 1.097 1.395`\
`#>       L7492   NA_BR 2.271 2.107 2.433`\
`#>       L7492 ZI_ZYGO 2.327 2.220 2.438`\
`#>       L7492  BA_EAM 2.063 1.990 2.140`\
`#>       L7600  IS_NSL 1.072 0.931 1.218`\
`#>       L7600   NA_BR 2.210 2.044 2.364`\
`#>       L7600 ZI_ZYGO 2.144 2.032 2.265`\
`#>       L7600  BA_EAM 1.967 1.889 2.041`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``imp``$``Y``)`\
`#> [1] 516   4 500`

What the model believes about each gap:

\
`gaps`` ``<-`` ``imp``$``gaps`\
`intervals`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`vapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``gaps``)``)``, ``function``(``i``)`` ``{`\
`  ``v`` ``<-`` ``imp``$``Y``[``gaps``$``individual``[``i``]``, ``gaps``$``trait``[``i``]``, ``]`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``mean ``=`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``v``)``, lo ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`quantile`](https://rdrr.io/r/stats/quantile.html)`(``v``, ``0.025``)``)``,`\
`    hi ``=`` `[`unname`](https://rdrr.io/r/base/unname.html)`(`[`quantile`](https://rdrr.io/r/stats/quantile.html)`(``v``, ``0.975``)``)``)`\
`}``, `[`c`](https://rdrr.io/r/base/c.html)`(``mean ``=`` ``0``, lo ``=`` ``0``, hi ``=`` ``0``)``)``)`\
`plot_dat`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  gap ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%s / %s"``, ``gaps``$``individual_label``, ``gaps``$``trait_label``)``,`\
`  trait ``=`` ``gaps``$``trait_label``,`\
`  mean ``=`` ``intervals``[``, ``"mean"``]``, lo ``=`` ``intervals``[``, ``"lo"``]``, hi ``=`` ``intervals``[``, ``"hi"``]``)`\
`plot_dat``$``gap`` ``<-`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``plot_dat``$``gap``,`\
`                       levels ``=`` `[`rev`](https://rdrr.io/r/base/rev.html)`(``plot_dat``$``gap``[`[`order`](https://rdrr.io/r/base/order.html)`(``plot_dat``$``trait``)``]``)``)`\
\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``plot_dat``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``x ``=`` ``mean``, y ``=`` ``gap``)``)`` ``+`\
`  `[`geom_pointrange`](https://ggplot2.tidyverse.org/reference/geom_linerange.html)`(`[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``xmin ``=`` ``lo``, xmax ``=`` ``hi``)``, colour ``=`` ``"grey30"``, size ``=`` ``0.2``)`` ``+`\
`  `[`facet_wrap`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)`(``~``trait``, scales ``=`` ``"free"``, nrow ``=`` ``1``)`` ``+`\
`  `[`labs`](https://ggplot2.tidyverse.org/reference/labs.html)`(``x ``=`` ``"log distance"``, y ``=`` ``NULL``,`\
`       title ``=`` ``"Imputed values for the animals with missing measurements"``,`\
`       subtitle ``=`` ``"posterior mean and 95% interval for each missing value"``)`` ``+`\
`  `[`theme_minimal`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`` ``+`\
`  `[`theme`](https://ggplot2.tidyverse.org/reference/theme.html)`(``axis.text.y ``=`` `[`element_blank`](https://ggplot2.tidyverse.org/reference/element.html)`(``)``)`

![plot of chunk plot](figures/imputation-plot-1.png)

plot of chunk plot
