# Share of retained draws at which the animal models take the eigenvalue-gap
# fallback (per-record Cholesky), recomputed from the cached fits. The Stan
# models switch when the smallest gap between consecutive eigenvalues of
# C C' = L_E^{-1} G L_E^{-T} is at most 1e-4 * max(d_K, 1). Those eigenvalues
# are invariant to per-trait rescaling, so response-scale G and E give the
# same answer as the standardized ones inside Stan. This counts retained draws,
# not leapfrog steps. Run from the repository root after R/opossum.R and
# R/recovery.R; writes R/results/eigengap_share.csv.
cache_dir <- Sys.getenv("STANIMAL_MS_CACHE", path.expand("~/.cache/stanimal-manuscript"))
gapshare <- function(Gd, Ed) {  # draws x K x K arrays
  S <- dim(Gd)[1]; out <- numeric(S); rel <- numeric(S)
  for (s in 1:S) {
    G <- Gd[s,,]; E <- Ed[s,,]
    L <- t(chol(E)); C <- forwardsolve(L, t(chol(G)))
    d <- sort(pmax(eigen(tcrossprod(C), symmetric=TRUE, only.values=TRUE)$values, 0))
    g <- min(diff(d)); out[s] <- g <= 1e-4*max(d[length(d)],1); rel[s] <- g/max(d[length(d)],1)
  }
  c(fallback_share = mean(out), min_rel_gap = min(rel), median_rel_gap = median(rel))
}
arr <- function(dm, v, K) { x <- posterior::as_draws_matrix(posterior::subset_draws(dm, v)); array(as.numeric(x), c(nrow(x), K, K)) }
rows <- list()
for (f in list.files(cache_dir, pattern = "^opossum12_.*rds$", full.names = TRUE)) {
  if (grepl("shared-size-prior", f)) next # prior removed in stanimal 0.10.0
  d <- readRDS(f)$draws
  if (!any(grepl("^G\\[", posterior::variables(d)))) next
  rows[[basename(f)]] <- gapshare(arr(d, "G", 12), arr(d, "E", 12))
}
rec_file <- list.files(cache_dir, pattern = "^recovery_fits_scenarioA_rep01_k12_.*\\.rds$",
                       full.names = TRUE)
stopifnot(length(rec_file) == 1L)
rec <- readRDS(rec_file)
for (m in names(rec))
  rows[[paste("recovery:", m)]] <- gapshare(arr(rec[[m]]$draws, "G", 12),
                                           arr(rec[[m]]$draws, "E", 12))
out <- data.frame(fit = names(rows), do.call(rbind, rows), row.names = NULL)
print(out, digits = 3)
write.csv(out, "R/results/eigengap_share.csv", row.names = FALSE)
