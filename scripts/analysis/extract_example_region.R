#!/usr/bin/env Rscript
# =============================================================================
# scripts/analysis/extract_example_region.R
#
# Pull ONE region's z-scores and causal indices out of a benchmark tree's
# sim.rds, for the end-to-end example figure (fig_example_region.R).
#
#   Rscript scripts/analysis/extract_example_region.R \
#       <bench_root> <job_label> <scenario_id> <region_id> <out_rds> [expect_causal]
#
# WHY NOT FROM THE PIP TAILS. The tails retain PIPs at or above a floor of 0.01
# plus every causal variant, which is enough for every PIP panel but not for the
# z-score row: marginal_z reports |z_j| / sum_k |z_k|, and in a 999-variant
# region every one of those falls below the floor, so no z survives there.
#
# INDEXING. extract_pip_tail.R takes scenario_id from the directory name
# (scenario_118) and indexes sim$scenarios[[scenario_id]], region
# sc$regions[[region_id]]. The same convention is used here, so ids read off a
# tail match directly with no offset.
#
# expect_causal, if given as a comma-separated list, is checked against the
# region's own truth and a mismatch is a hard error. This matters when the tree
# is a SUPPLEMENTAL re-run: those regenerate their simulations from
# seed = 1000 + row_idx, so the truth is identical only while the grid and the
# simulation path are unchanged. Passing the causal indices read off an earlier
# vintage's tail turns that assumption into a check.
# =============================================================================

.a <- commandArgs(TRUE)
if (length(.a) < 5) stop("usage: <bench_root> <job_label> <scenario_id> <region_id> <out_rds> [expect_causal]",
                         call. = FALSE)
BENCH <- .a[1]; JOB <- .a[2]
SC <- as.integer(.a[3]); RG <- as.integer(.a[4]); OUT <- .a[5]
EXPECT <- if (length(.a) >= 6 && nzchar(.a[6]))
  sort(as.integer(strsplit(.a[6], ",", fixed = TRUE)[[1]])) else NULL
stopifnot(!is.na(SC), !is.na(RG))

sim_file <- file.path(BENCH, JOB, "sim.rds")
if (!file.exists(sim_file))
  stop("no sim.rds at ", sim_file, call. = FALSE)
message("reading ", sim_file, " ...")
sim <- readRDS(sim_file)

if (SC > length(sim$scenarios))
  stop("scenario ", SC, " beyond this tree's ", length(sim$scenarios), call. = FALSE)
sc <- sim$scenarios[[SC]]
if (RG > length(sc$regions))
  stop("region ", RG, " beyond this scenario's ", length(sc$regions), call. = FALSE)
rg <- sc$regions[[RG]]

z      <- as.numeric(rg$z)
causal <- sort(as.integer(rg$truth$causal_indices))
if (!length(z)) stop("region carries no z vector", call. = FALSE)

message("variants      : ", length(z))
message("causal indices: ", paste(causal, collapse = ", "))
message("|z| at causal : ", paste(sprintf("%.1f", abs(z[causal])), collapse = ", "))
message("S / phi       : ", rg$truth$S, " / ", rg$truth$phi)

if (!is.null(EXPECT) && !identical(causal, EXPECT))
  stop("truth MISMATCH: this tree gives causal ", paste(causal, collapse = ","),
       " but ", paste(EXPECT, collapse = ","), " was expected. The simulations ",
       "are not the same region; do not use this extraction.", call. = FALSE)
if (!is.null(EXPECT)) message("truth check   : PASS (matches the expected causal set)")

saveRDS(list(z = z, causal = causal, n_variants = length(z),
             job_dir = JOB, scenario_id = SC, region_id = RG,
             S = rg$truth$S, phi = rg$truth$phi,
             bench_root = BENCH, created = Sys.time()), OUT)
message("wrote ", OUT)
