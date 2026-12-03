#!/usr/bin/env Rscript
# =============================================================================
# scripts/analysis/iter010_strata.R
#
# The stratified read of the post-z-fix benchmark.
#
#   Rscript scripts/analysis/iter010_strata.R [results/iter010_merged]
#
# FOUR NON-POOLABLE CELLS, and no pooled row anywhere in the output:
# model (sparse | sparse_inf) x annotation (annotated | unannotated). Pooling
# across either axis inverts conclusions - under sparse FB leads on AP with
# FDR < 0.01, under sparse_inf it leads on AP with FDR ~ 0.6, and a pooled row
# reports neither.
#
# THREE RULES THAT CHANGE THE NUMBERS IF BROKEN:
#
#  1. Rates are formed from POOLED COUNTS, never by averaging per-cell rates.
#     fdr = (sum nsel - sum tp) / sum nsel over the cells of a stratum. AP and
#     power are per-locus scalars and ARE averaged.
#  2. nsel TRAVELS WITH FDR (rule R1 in iter004_report.R). add_rates() sets
#     fdr = 0 when nothing is selected, so an abstaining method wins every FDR
#     comparison. Reading FDR without nsel is how `functional_beatrice` appears
#     to beat fb_xregion under sparse_inf-unannotated: FDR 0.0004 against 0.657,
#     on 4,512 selections against 44,730.
#  3. Cells where the method never produced a fit (n_failed == n_fits) are
#     dropped. funmap on the `none` arm is structurally absent, and such a cell
#     otherwise reads as FDR 0 and coverage 0 rather than as missing.
#
# CAVEATS THAT LIVE IN THE DATA, NOT IN THIS SCRIPT. See
# results/iter010_merged/PROVENANCE.md for which rows came from which run.
#   - `beatrice` is the base run's own tuned config (n_caus 10, sigma_sq 0.0899,
#     sparse_concrete 51). The re-run refitted it under FB's selected config and
#     that damaged it (sparse FDR 0.0066 -> 0.254), so those rows are NOT used.
#     The FB-over-BEATRICE gap therefore bundles config, the RSS z-fix and the
#     annotation prior - it is not a controlled ablation.
#   - `functional_beatrice` is the retired per-region arm, fitted under the
#     pre-z-fix likelihood. Present in the table, not a live comparator.
#   - `polyfun_ldsc`, `polyfun_oracle` and `sbayesrc` are the base run's
#     implementations, which do not follow their published methods.
#     polyfun_ldsc and polyfun_oracle also fail to reduce to susie on the
#     unannotated arm (+0.017 mean AP where theory says exactly 0), which
#     flatters them on the two unannotated strata.
# =============================================================================

dir <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "results/iter010_merged"
f <- file.path(dir, "combined_scenario_metrics_with_power.rds")
if (!file.exists(f))
  stop("no ", f, "\nBuild it with: Rscript scripts/analysis/iter004_add_power.R ",
       dir, call. = FALSE)
L3 <- readRDS(f)

L3 <- L3[L3$n_failed < L3$n_fits, , drop = FALSE]            # rule 3
L3$annot   <- ifelse(L3$annotation_type == "none", "unannotated", "annotated")
L3$stratum <- paste(L3$model, L3$annot)

agg <- function(d) {
  nsel <- sum(d$nsel_at_95); tp <- sum(d$tp_at_95)           # rule 1
  cb <- sum(d$c_band_lo, d$c_band_mid, d$c_band_hi, d$c_band_top)
  pb <- sum(d$sum_pip_band_lo, d$sum_pip_band_mid,
            d$sum_pip_band_hi, d$sum_pip_band_top)
  data.frame(cells = nrow(d),
             ap     = mean(d$ap, na.rm = TRUE),
             fdr95  = if (nsel > 0) (nsel - tp) / nsel else NA_real_,
             nsel95 = nsel,                                  # rule 2
             tp95   = tp,
             power  = mean(d$power, na.rm = TRUE),
             cov95  = mean(d$set_hit_95 / d$n_fits, na.rm = TRUE),
             mass   = if (cb > 0) pb / cb else NA_real_)
}

for (st in c("sparse annotated", "sparse unannotated",
             "sparse_inf annotated", "sparse_inf unannotated")) {
  d <- L3[L3$stratum == st, , drop = FALSE]
  r <- do.call(rbind, lapply(sort(unique(d$method)), function(m) {
    x <- d[d$method == m, , drop = FALSE]
    if (!nrow(x)) NULL else cbind(method = m, agg(x))
  }))
  cat("\n================ ", toupper(st), " ================\n", sep = "")
  print(r[order(-r$ap), ], row.names = FALSE, digits = 3)
}

# The RSS z-scale bug was a HIGH-PVE failure, so phi is the diagnostic axis:
# a flat profile is the fix working, a profile rising with phi is the bug.
cat("\n\n================ FDR@0.95 BY PHI (pooled counts) ================\n")
for (st in c("sparse annotated", "sparse unannotated",
             "sparse_inf annotated", "sparse_inf unannotated")) {
  cat("\n", st, "\n", sep = "")
  for (m in c("fb_xregion", "fb_pooled", "beatrice", "susie_inf")) {
    v <- vapply(sort(unique(L3$phi)), function(p) {
      x <- L3[L3$method == m & L3$stratum == st & L3$phi == p, ]
      s <- sum(x$nsel_at_95); if (s == 0) NA_real_ else (s - sum(x$tp_at_95)) / s
    }, numeric(1))
    if (all(is.na(v))) next
    cat(sprintf("  %-11s %s\n", m,
                paste(sprintf("phi=%.2f:%.3f", sort(unique(L3$phi)), v),
                      collapse = "  ")))
  }
}
