# Wall-clock quantities from the shorter of two runs of every fit
#
# The simulated fits with 600 individuals, the opossum fits and the package
# comparison were run twice with the same seeds under stanimal 0.10.0, on a
# shared machine (R/results/first_run/ and R/results/). The fits with 1,200 and
# 2,400 individuals, those of WOMBAT and the REML fits of stanimal were run once. The estimates of the two
# runs are identical, and only the wall time differs, with the load of the
# machine. A fit's wall time is therefore taken as the shorter of its two runs,
# and every quantity of the text that depends on a wall time is recomputed here
# from those times:
#
#   R/results/wall_time.csv   analysis, quantity, value
#
# Run from the manuscript root, after every other script:
#   Rscript R/shortest_wall_time.R

rows <- list()
put <- function(analysis, quantity, value)
  rows[[length(rows) + 1L]] <<- data.frame(analysis = analysis,
                                           quantity = quantity, value = value)
shorter <- function(file, key, time) {
  new <- read.csv(file.path("R/results", file))
  old <- read.csv(file.path("R/results/first_run", file))
  # a fit without a first run (WOMBAT, stanimal_reml) keeps its only time
  m <- merge(new, old[c(key, time)], by = key, suffixes = c("", ".first"), all.x = TRUE)
  stopifnot(nrow(m) == nrow(new))
  m[[time]] <- pmin(m[[time]], m[[paste0(time, ".first")]], na.rm = TRUE)
  m
}

## Size and shape simulation: effective sample size per second ------------------
# Minimum bulk ESS of G over the time of the slowest chain, relative to the raw
# unstructured fit of the same replicate.

for (f in c("size_shape_mixing.csv", "size_shape_mixing_n1200.csv",
            "size_shape_mixing_n2400.csv")) {
  d <- shorter(f, c("level", "rep", "arm"), "chain_time_s")
  d$ess_per_s <- d$G_min_ess_bulk / d$chain_time_s
  raw <- d[d$arm == "raw", c("level", "rep", "ess_per_s")]
  d <- merge(d, raw, by = c("level", "rep"), suffixes = c("", ".raw"))
  d$ratio <- d$ess_per_s / d$ess_per_s.raw
  n <- sub("size_shape_mixing_?n?|\\.csv", "", sub("\\.csv$", "", f))
  n <- if (nzchar(n)) n else "600"
  # the shared size prior was removed from stanimal in 0.10.0
  for (a in setdiff(unique(d$arm), c("raw", "raw shared size"))) for (l in sort(unique(d$level))) {
    x <- d$ratio[d$arm == a & d$level == l]
    put(sprintf("size_shape N=%s int=%.1f", n, l),
        sprintf("%s: median ESS per second relative to raw", a), stats::median(x))
  }
}

## Opossum: the size prior against the raw fit of the same script --------------

o <- shorter("opossum_size_shape.csv", c("subset", "fit"), "time_s")
low <- function(fit) o$time_s[o$subset == "low" & o$fit == fit]
put("opossum", "raw unstructured time_s", low("raw"))
put("opossum", "size prior time_s", low("rawsize"))
put("opossum", "size prior time ratio", low("rawsize") / low("raw"))
f12 <- shorter("opossum12_fits.csv", "fit", "time_s")
for (i in seq_len(nrow(f12)))
  put("opossum", paste(f12$fit[i], "time_s"), f12$time_s[i])

## Package comparison ----------------------------------------------------------
p <- shorter("package_comparison_replicates.csv", c("engine", "rep"), "time_s")
p$ess_per_s <- p$min_ess / p$time_s
stan <- p[p$engine == "stanimal", c("rep", "ess_per_s", "min_ess")]
p <- merge(p, stan, by = "rep", suffixes = c("", ".stanimal"))
p$speedup <- p$ess_per_s.stanimal / p$ess_per_s
p$match_min <- p$min_ess.stanimal / p$ess_per_s / 60
for (e in unique(p$engine)) {
  x <- p[p$engine == e, ]
  put("package_comparison", paste(e, "median time_s"), stats::median(x$time_s))
  if (all(is.na(x$min_ess))) next
  # replicates in which an engine returned no estimate are left out
  ok <- is.finite(x$speedup) & !is.na(x$G_relative_mse)
  put("package_comparison", paste(e, "median ESS per second"),
      stats::median(x$ess_per_s, na.rm = TRUE))
  put("package_comparison", paste(e, "stanimal speedup, median"),
      stats::median(x$speedup[ok]))
  put("package_comparison", paste(e, "stanimal speedup, min"), min(x$speedup[ok]))
  put("package_comparison", paste(e, "stanimal speedup, max"), max(x$speedup[ok]))
  put("package_comparison", paste(e, "minutes to match stanimal, median"),
      stats::median(x$match_min[ok]))
}

out <- do.call(rbind, rows)
write.csv(out, "R/results/wall_time.csv", row.names = FALSE)
print(out, digits = 4, row.names = FALSE)
