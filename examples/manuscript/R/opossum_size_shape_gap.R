# Difference in heritability between size and shape in the opossum fits to the
# size and shape scores: size is the mean of the traits and shape the deviations
# from it, as in axis_h2() of R/prior_limits.R. Reads the trait-scale draws cached
# by R/opossum_size_shape.R in $STANIMAL_MS_CACHE. Prints h2_mean as well, which
# must match R/results/opossum_size_shape.csv (0.1722 for "low", the 12 traits of
# the main text, and 0.2279 for "high", the size-dominated subset); caches from
# before 2026-12-24 used the old default prior and do not.
#   Rscript R/opossum_size_shape_gap.R <cache file> ...
# Run of 2026-12-26, size - shape, posterior mean and 95% interval:
#   low   size 0.209 [0.117, 0.319]  shape 0.130 [0.093, 0.174]  0.079 [-0.015, 0.189]
#   high  size 0.234 [0.133, 0.348]  shape 0.181 [0.137, 0.234]  0.052 [-0.054, 0.165]
suppressMessages(library(posterior)); K<-12
for (f in commandArgs(TRUE)) { r <- try({ m <- unclass(as_draws_matrix(readRDS(f)$draws)); v<-colnames(m)
 g<-m[,sprintf("G[%d,%d]",1:K,1:K)];e<-m[,sprintf("E[%d,%d]",1:K,1:K)]; F<-function(q) rowSums(m[,sprintf("%s[%d,%d]",q,rep(1:K,K),rep(1:K,each=K))])
 G<-F("G");E<-F("E"); sz<-G/(G+E); shp<-(rowSums(g)-G/K)/(rowSums(g+e)-(G+E)/K)
 q<-function(x) sprintf("%.3f [%.3f, %.3f]",mean(x),quantile(x,.025),quantile(x,.975))
 cat(f,format(file.mtime(f)),"\n  h2_mean",round(mean(g/(g+e)),5),"size",q(sz),"shape",q(shp),"diff",q(sz-shp),"\n") },silent=TRUE); if(inherits(r,"try-error")) cat(f,"skipped\n") }
