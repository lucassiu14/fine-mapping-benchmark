#!/usr/bin/env Rscript
# =============================================================================
# scripts/hpc/check_fb_canary.R
#
# Verify a supplemental FB re-run before committing the full 450-task array.
#
# THE ONE ASSERTION THAT MATTERS. On the `none` annotation arm both fb_xregion
# and fb_pooled take the per-region fallback by design (wrapper_fb_joint.R:409)
# and the cross-region LassoNet head never runs, so a canary on row 1 proves
# nothing about the arm the retune was for. On an ANNOTATED arm a fallback
# means the joint fit ERRORED and the record is a single-locus result wearing
# a cross-region label. So: joint_fallback must be FALSE throughout an
# annotated job, and that is checked here rather than eyeballed.
#
# Usage (OUTPUT_ROOT defaults to FMB_OUTPUT_ROOT, as the submitter sets it):
#   Rscript scripts/hpc/check_fb_canary.R
#   Rscript scripts/hpc/check_fb_canary.R job_002_sparse_anBinary_e2.7_refInsample
# =============================================================================
`%||%` <- function(a, b) if (is.null(a)) b else a

ROOT <- Sys.getenv("FMB_OUTPUT_ROOT", unset = "results/benchmark")
args <- commandArgs(trailingOnly = TRUE)
dirs <- if (length(args)) file.path(ROOT, args) else
  sort(Sys.glob(file.path(ROOT, "job_*")))
dirs <- dirs[dir.exists(dirs)]
if (!length(dirs)) stop("no job_* directories under ", ROOT)

cat("OUTPUT_ROOT:", ROOT, "\n")
bad <- 0L
for (jd in dirs) {
  lab <- basename(jd)
  scen <- sort(Sys.glob(file.path(jd, "scenario_*")))
  supp <- scen[file.exists(file.path(scen, "results_supp.rds"))]
  if (!length(supp)) next                      # not part of this re-run

  # An annotated job is one whose label is not the `none` arm. The fallback is
  # legitimate there and only there.
  annotated <- !grepl("anNone", lab, fixed = TRUE)
  tally <- list()
  nfail <- list()
  errs  <- list()
  prior <- list()        # did the ORIGINAL (pre-re-run) results also fail?
  for (sd in supp) {
    r <- tryCatch(readRDS(file.path(sd, "results_supp.rds")),
                  error = function(e) NULL)
    if (is.null(r)) { cat("  UNREADABLE:", sd, "\n"); bad <- bad + 1L; next }
    # The original results.rds sits beside it and was written by the earlier
    # full run. Comparing the two is what separates "this re-run broke it"
    # from "it was already broken", which no amount of reading the new file
    # alone can settle.
    o <- if (file.exists(file.path(sd, "results.rds")))
      tryCatch(readRDS(file.path(sd, "results.rds")), error = function(e) NULL)
    for (m in names(r)) {
      v <- r[[m]]
      if (!is.list(v) || is.null(v$results)) next
      nfail[[m]] <- (nfail[[m]] %||% 0L) + as.integer(v$n_failed %||% 0L)
      if (!is.null(o) && !is.null(o[[m]]$n_failed))
        prior[[m]] <- (prior[[m]] %||% 0L) + as.integer(o[[m]]$n_failed)
      for (fit in v$results) {
        if (!is.list(fit)) next
        if (!is.null(fit$error) && length(errs[[m]] %||% character()) < 2L)
          errs[[m]] <- unique(c(errs[[m]], substr(fit$error, 1, 300)))
        # Only the cross-region arms have a joint/fallback distinction;
        # beatrice is single-locus by construction, so labelling its fits
        # "joint" would read as a claim about it that is not being made.
        key <- if (grepl("^fb_", m))
          paste0(m, "|", if (isTRUE(fit$additional$joint_fallback))
                           "fallback" else "joint") else m
        tally[[key]] <- (tally[[key]] %||% 0L) + 1L
      }
    }
  }
  cat(sprintf("\n=== %s ===\n  %d scenario(s) with results_supp.rds  [%s arm]\n",
              lab, length(supp), if (annotated) "ANNOTATED" else "none"))
  for (k in sort(names(tally)))
    cat(sprintf("  %-28s %6d fits\n", k, tally[[k]]))
  for (m in sort(names(nfail))) if (nfail[[m]] > 0L) {
    cat(sprintf("  !! %s reported %d FAILED fit(s) (all-NA pip)\n", m, nfail[[m]]))
    if (!is.null(prior[[m]]))
      cat(sprintf("     the ORIGINAL results.rds for the same scenarios had %d - %s\n",
                  prior[[m]],
                  if (prior[[m]] > 0L) "PRE-EXISTING, not caused by this re-run"
                  else "INTRODUCED BY THIS RE-RUN"))
    else
      cat("     no original results.rds beside it, so age is undetermined\n")
    for (e in errs[[m]] %||% character()) cat(sprintf("     error: %s\n", e))
    bad <- bad + 1L
  }
  if (annotated) {
    nf <- sum(unlist(tally[grepl("\\|fallback$", names(tally))]) %||% 0L)
    if (nf > 0L) {
      cat(sprintf("  !! %d fit(s) FELL BACK on an annotated arm - the joint fit\n", nf))
      cat("     errored, so these are single-locus results labelled cross-region.\n")
      bad <- bad + 1L
    } else {
      cat("  OK: no fallbacks - the cross-region head ran on every fit.\n")
    }
  }
}
cat(if (bad) sprintf("\n%d PROBLEM(S) - do not submit the full array.\n", bad)
    else "\nAll checks passed.\n")
