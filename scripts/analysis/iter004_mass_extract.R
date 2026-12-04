#!/usr/bin/env Rscript
# =============================================================================
# scripts/analysis/iter004_mass_extract.R
#
# Per-fit share of posterior mass that lands on causal variants, from the
# PIP tails. Feeds fig_mass_pair.R.
#
#   Rscript scripts/analysis/iter004_mass_extract.R <piptail_dir> <l1_rds> <out_rds> [methods,...]
#
#   causal mass = sum of PIPs over causal variants
#   total  mass = sum of PIPs over every variant
#
# The tails retain every causal variant whatever its PIP, so the numerator is
# exact. For the denominator, note that sum_pip_below covers ALL variants below
# the floor INCLUDING causal ones, which are separately retained in `pip`;
# adding sum(pip) + sum_pip_below would count those twice. The denominator is
# therefore sum(pip[pip >= floor]) + sum_pip_below.
#
# PROVENANCE. Promoted verbatim into the repository on 2026-12-04 from
# ~/Downloads/FB_xregion_Bioinformatics/drafts/mass_extract.R, where it was the
# only copy. It produced the published mass_iter004.rds and mass_iter008.rds and
# is needed on the cluster to reduce Iteration 010's tails, so it belongs under
# version control rather than in a downloads folder. The logic is unchanged.
# =============================================================================

.a   <- commandArgs(TRUE)
TAIL <- .a[1]
L1F  <- .a[2]
OUT  <- .a[3]
METH <- if (length(.a) >= 4) strsplit(.a[4], ",")[[1]] else
        c("susie", "finemap_inf", "beatrice", "fb_xregion")

L1 <- readRDS(L1F)
L1 <- L1[L1$method %in% METH,
         c("job_dir", "scenario_id", "region_id", "method", "S", "phi",
           "region_size", "model", "annotation_type", "failed", "bad_pip")]
L1$key <- paste(L1$job_dir, L1$scenario_id, L1$region_id, L1$method, sep = "\r")

files <- sort(list.files(TAIL, pattern = "^piptail_.*\\.rds$", full.names = TRUE))
message("tail files: ", length(files), " | methods: ", paste(METH, collapse = ", "))

acc <- vector("list", length(files))
for (i in seq_along(files)) {
  o  <- readRDS(files[i])
  tl <- o$tail
  m  <- vapply(tl, function(z) z$method, "")
  tl <- tl[m %in% METH]
  if (!length(tl)) next
  fl <- o$floor
  acc[[i]] <- data.frame(
    key = paste(o$job_dir,
                vapply(tl, function(z) as.integer(z$scenario_id), 0L),
                vapply(tl, function(z) as.integer(z$region_id),   0L),
                vapply(tl, function(z) z$method, ""), sep = "\r"),
    causal_mass = vapply(tl, function(z) sum(z$pip[z$is_causal == 1L]), 0),
    total_mass  = vapply(tl, function(z) sum(z$pip[z$pip >= fl]) + z$sum_pip_below, 0),
    n_causal    = vapply(tl, function(z) as.integer(z$n_causal), 0L),
    stringsAsFactors = FALSE)
  message("  ", basename(files[i]), ": ", nrow(acc[[i]]), " fits")
}
d <- do.call(rbind, acc)
mi <- match(d$key, L1$key)
message("unmatched fits: ", sum(is.na(mi)))
d <- d[!is.na(mi), ]; mi <- mi[!is.na(mi)]
d <- cbind(d, L1[mi, c("method", "S", "phi", "region_size", "model",
                       "annotation_type", "job_dir", "failed", "bad_pip")])
d <- d[!d$failed & !d$bad_pip & d$total_mass > 0, ]
d$share <- d$causal_mass / d$total_mass
saveRDS(d[, c("method", "model", "annotation_type", "S", "phi", "region_size",
              "job_dir", "causal_mass", "total_mass", "share")], OUT)
message("wrote ", OUT, " (", nrow(d), " fits)")
print(round(tapply(d$share, list(d$method, d$model), mean), 3))
