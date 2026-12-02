#!/usr/bin/env Rscript
# =============================================================================
# scripts/analysis/merge_fb_rerun.R
#
# Replace a method's rows in an existing analysis directory with the rows from a
# supplemental re-run, at every level of the aggregation ladder.
#
#   Rscript scripts/analysis/merge_fb_rerun.R <base_dir> <rerun_dir> <out_dir> [m1,m2,...]
#
# WHY A ROW SWAP IS EXACT HERE. Every level's unit of aggregation carries
# `method` in its key - L1 is one row per fit, L2 per (cell, replicate), L3 per
# cell - so no row at any level mixes two methods. Replacing one method's rows is
# therefore identical to re-collecting the whole run and re-aggregating, and
# needs no recomputation. If that ever stops being true (a metric normalised
# across methods, a rank within a cell), this script becomes wrong and the merge
# has to go back to L1.
#
# WHAT MAKES THE RE-RUN COMPARABLE. The re-run regenerates the simulations from
# `seed = 1000 + row_idx`, so the truth is only the same truth if neither the
# grid nor the simulation path moved since the base run was collected. That is
# not checked here - it cannot be, from the tables alone. VERIFY IT IN GIT:
#
#   git log --since=<base collect date> --name-only --pretty=format: -- R/
#   git log -1 --format=%ad -- scripts/hpc/generate_params_grid.R
#
# For the Iteration 004 base (collected 2026-10-12) the only R/ files touched
# were wrapper_beatrice.R and wrapper_fb_joint.R - both method wrappers, neither
# in the simulation path - and the grid generator has not changed since
# 2026-08-06. The truth is identical and the merge is sound.
#
# Everything else this script asserts rather than assumes, and it writes a
# PROVENANCE.md naming which rows came from where.
# =============================================================================

args      <- commandArgs(trailingOnly = TRUE)
base_dir  <- args[1]
rerun_dir <- args[2]
out_dir   <- args[3]
if (length(args) < 3L)
  stop("usage: merge_fb_rerun.R <base_dir> <rerun_dir> <out_dir> [methods]",
       call. = FALSE)
for (d in c(base_dir, rerun_dir))
  if (!dir.exists(d)) stop("no such directory: ", d, call. = FALSE)

LEVELS <- c("combined_fit_metrics.rds",
            "combined_replicate_metrics.rds",
            "combined_scenario_metrics.rds")
# Candidate key columns, intersected with what each level actually has.
KEY_CANDIDATES <- c("job_dir", "model", "annotation_type", "S", "phi",
                    "region_size", "method", "iter", "scenario_id",
                    "region_id", "region_idx")

# Methods to replace: given explicitly, or inferred from the re-run's L3.
METHODS <- if (length(args) >= 4L && nzchar(args[4])) {
  trimws(strsplit(args[4], ",", fixed = TRUE)[[1]])
} else {
  f <- file.path(rerun_dir, "combined_scenario_metrics.rds")
  if (!file.exists(f))
    stop("cannot infer methods: no combined_scenario_metrics.rds in ", rerun_dir,
         call. = FALSE)
  sort(unique(readRDS(f)$method))
}
message("methods to replace: ", paste(METHODS, collapse = ", "))
if (!length(METHODS)) stop("no methods to replace", call. = FALSE)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
report <- character(0)

for (lv in LEVELS) {
  fb <- file.path(base_dir, lv)
  fr <- file.path(rerun_dir, lv)
  if (!file.exists(fb)) { message("skip ", lv, ": absent from base"); next }
  if (!file.exists(fr))
    stop(lv, " is in the base but not the re-run - a partial merge would leave ",
         "some levels on the old fits and some on the new, which is worse than ",
         "not merging. Re-run Stage B.", call. = FALSE)

  old <- readRDS(fb); new <- readRDS(fr)
  message(sprintf("\n%s\n  base : %d rows x %d cols\n  rerun: %d rows x %d cols",
                  lv, nrow(old), ncol(old), nrow(new), ncol(new)))

  # --- schema -------------------------------------------------------------
  if (!identical(sort(names(old)), sort(names(new))))
    stop(lv, ": column sets differ.\n  only in base : ",
         paste(setdiff(names(old), names(new)), collapse = ", "),
         "\n  only in rerun: ",
         paste(setdiff(names(new), names(old)), collapse = ", "),
         "\nThe re-run was collected by a different pipeline. The LSR tables ",
         "come from iter004_collect.R + iter004_report.R, NOT ",
         "scripts/hpc/collect_results.R.", call. = FALSE)
  new <- new[, names(old), drop = FALSE]          # align column ORDER too

  KEY <- intersect(KEY_CANDIDATES, names(old))
  for (k in KEY)
    if (!identical(class(old[[k]]), class(new[[k]])))
      stop(lv, ": key column ", k, " has class ", paste(class(new[[k]]), collapse="/"),
           " in the re-run but ", paste(class(old[[k]]), collapse="/"),
           " in the base. A class mismatch makes the key compare unequal even ",
           "where the values agree.", call. = FALSE)

  # --- the methods must be fully present on both sides --------------------
  miss <- setdiff(METHODS, unique(old$method))
  if (length(miss))
    stop(lv, ": method(s) not in the base table: ", paste(miss, collapse = ", "),
         ". Nothing to replace - this would APPEND, silently changing the ",
         "method set.", call. = FALSE)
  miss <- setdiff(METHODS, unique(new$method))
  if (length(miss))
    stop(lv, ": method(s) not in the re-run table: ", paste(miss, collapse = ", "),
         ". Merging would delete them from the base.", call. = FALSE)

  ok <- old[old$method %in% METHODS, , drop = FALSE]
  nk <- new[new$method %in% METHODS, , drop = FALSE]
  if (nrow(ok) != nrow(nk))
    stop(lv, ": ", nrow(ok), " rows for these methods in the base but ",
         nrow(nk), " in the re-run. The grids differ - the re-run is not a ",
         "like-for-like replacement.", call. = FALSE)

  # Same CELLS, not merely the same count: a re-run that lost one (S, phi) and
  # gained another would pass a count check and corrupt the design silently.
  kb <- sort(do.call(paste, c(ok[KEY], sep = "\r")))
  kn <- sort(do.call(paste, c(nk[KEY], sep = "\r")))
  if (!identical(kb, kn)) {
    d1 <- head(setdiff(kn, kb), 3); d2 <- head(setdiff(kb, kn), 3)
    stop(lv, ": the re-run covers different cells than the base.\n  ",
         length(setdiff(kn, kb)), " only in re-run (e.g. ",
         paste(gsub("\r", "|", d1), collapse = " ; "), ")\n  ",
         length(setdiff(kb, kn)), " only in base   (e.g. ",
         paste(gsub("\r", "|", d2), collapse = " ; "), ")", call. = FALSE)
  }
  if (anyDuplicated(kn))
    stop(lv, ": duplicate keys in the re-run - ", sum(duplicated(kn)),
         " rows share a key with another. Stage A may have run twice into the ",
         "same L1 directory.", call. = FALSE)

  # --- swap ----------------------------------------------------------------
  out <- rbind(old[!old$method %in% METHODS, , drop = FALSE], nk)
  stopifnot(nrow(out) == nrow(old), identical(names(out), names(old)))
  rownames(out) <- NULL
  saveRDS(out, file.path(out_dir, lv))
  message(sprintf("  wrote %s  (%d rows: %d kept, %d replaced)", lv,
                  nrow(out), nrow(out) - nrow(nk), nrow(nk)))
  report <- c(report, sprintf("- `%s`: %d rows, %d replaced from the re-run",
                              lv, nrow(out), nrow(nk)))

  # Methods left on BASE fits, flagged every time: a retired arm whose rows are
  # still here is the easiest thing in this table to report by accident.
  stale <- setdiff(unique(out$method), METHODS)
  report <- c(report, sprintf("  still on base fits: %s",
                              paste(sort(stale), collapse = ", ")))
}

if (!length(report)) stop("nothing merged", call. = FALSE)

writeLines(c(
  "# Provenance of this analysis directory",
  "",
  sprintf("Built by `scripts/analysis/merge_fb_rerun.R` on %s.",
          format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  sprintf("- base  : `%s`", normalizePath(base_dir, mustWork = FALSE)),
  sprintf("- re-run: `%s`", normalizePath(rerun_dir, mustWork = FALSE)),
  sprintf("- methods taken from the re-run: %s", paste(METHODS, collapse = ", ")),
  "",
  "Every other method's rows are the BASE run's fits, unchanged.",
  "",
  report,
  "",
  "## Read this before reporting any number from here",
  "",
  "The two runs share a truth only because the grid and the simulation path did",
  "not move between them (see the header of merge_fb_rerun.R for the git checks).",
  "Rows not listed as replaced were fitted by the base run's code: where a",
  "method's wrapper has changed since, its numbers are NOT comparable with the",
  "replaced ones, and a retired arm's rows are still physically present here.",
  "",
  "`combined_scenario_metrics_with_power.rds` is NOT written by this script.",
  "Rebuild it in this directory before using the figure scripts:",
  "",
  sprintf("    Rscript scripts/analysis/iter004_add_power.R %s", out_dir)
), file.path(out_dir, "PROVENANCE.md"))
message("\nwrote ", file.path(out_dir, "PROVENANCE.md"))
