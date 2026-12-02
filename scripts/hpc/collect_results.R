#!/usr/bin/env Rscript
# =============================================================================
# scripts/hpc/collect_results.R
#
# Walk results/benchmark/job_*/ and stitch the per-job evaluation.rds files
# into:
#   results/benchmark/combined_scenario_metrics.rds - PRIMARY analysis artefact.
#                                                One row per (job, S, phi,
#                                                region_size, method) scenario
#                                                cell, with AP + a full
#                                                calibration + FDR metric suite,
#                                                each computed from COUNTS pooled
#                                                over the cell's replicates.
#   results/benchmark/combined_scenario_metrics.csv - same, CSV
#   results/benchmark/combined_evaluation.rds  - long data frame (one row per
#                                                method x scenario x stratum,
#                                                incl. by_region_size)
#   results/benchmark/combined_evaluation.csv  - same, CSV
#   results/benchmark/combined_pip_calibration.rds - pooled bin counts, keyed by
#                                                (job,S,phi,region_size,method)
#   results/benchmark/combined_fdr_curves.rds  - pooled tp/fp/fn per threshold
#                                                (only if FMB_DUMP_FDR_CURVES=1)
#   results/benchmark/run_summary.csv          - per-job completion status
#
# Usage (from project root, after the array finishes):
#   Rscript scripts/hpc/collect_results.R
#   FMB_DUMP_FDR_CURVES=1 Rscript scripts/hpc/collect_results.R   # + raw curves
# =============================================================================

# Same override the worker uses (submit_benchmark_pbs.sh points this at
# scratch). Set FMB_OUTPUT_ROOT before running collect if the array wrote
# to a non-default location.
OUTPUT_ROOT <- Sys.getenv("FMB_OUTPUT_ROOT", unset = "results/benchmark")
PARAMS_CSV  <- "scripts/hpc/params_grid.csv"

if (!dir.exists(OUTPUT_ROOT)) {
  stop("No output dir at ", OUTPUT_ROOT, ". Has the array run?")
}

# Evaluations live at job_*/scenario_*/evaluation.rds (scenario-split array).
# Fall back to the older flat job_*/evaluation.rds layout if present.
eval_paths <- Sys.glob(file.path(OUTPUT_ROOT, "job_*", "scenario_*", "evaluation.rds"))
if (length(eval_paths) == 0L) {
  eval_paths <- Sys.glob(file.path(OUTPUT_ROOT, "job_*", "evaluation.rds"))
}
if (length(eval_paths) == 0L) {
  # A SUPPLEMENTAL-ONLY TREE IS NOT A FAILED RUN, AND IS NOT THIS SCRIPT'S JOB.
  # An FMB_METHODS re-run launched into a fresh output root writes only
  # evaluation_supp.rds, with no original beside it. This script treats _supp
  # strictly as an overlay on a full run, so there is nothing here for it to
  # overlay onto - and its metric set is NOT the one the LSR reports. The
  # paper's tables come from the iter004 analysis pipeline, which recomputes
  # per-region AP from the stored PIPs and keeps the replicate dimension;
  # collecting such a tree with this script instead yields a different,
  # silently incompatible schema (see scripts/analysis/iter004_collect.R).
  n_supp <- length(Sys.glob(file.path(OUTPUT_ROOT, "job_*", "scenario_*",
                                      "evaluation_supp.rds")))
  if (n_supp > 0L) {
    stop("No evaluation.rds under ", OUTPUT_ROOT, ", but ", n_supp,
         " evaluation_supp.rds found: this is a SUPPLEMENTAL-ONLY tree.\n",
         "  This script overlays _supp onto a full run and cannot collect one ",
         "on its own, and its\n  metrics are not the ones the LSR reports. Use ",
         "the iter004 analysis pipeline instead:\n\n",
         "    SOURCE=supp SKIP_COUNT=1 BENCH_ROOT=", OUTPUT_ROOT,
         " OUT_DIR=$PWD/results/<name> \\\n",
         "      bash scripts/analysis/submit_iter004_analysis.sh\n",
         call. = FALSE)
  }
  stop("No evaluation.rds found under ", OUTPUT_ROOT,
       " (looked in job_*/scenario_*/ and job_*/). Has the array run?")
}

# Supplemental re-runs (FMB_METHODS=...) write evaluation_supp.rds next to the
# original. Those methods were re-run after a wrapper fix, so they SUPERSEDE
# the stale entries in evaluation.rds for the same scenario.
supp_for <- function(eval_path) {
  sp <- file.path(dirname(eval_path), "evaluation_supp.rds")
  if (file.exists(sp)) tryCatch(readRDS(sp), error = function(e) NULL) else NULL
}
n_supp <- length(Sys.glob(file.path(OUTPUT_ROOT, "job_*", "scenario_*",
                                    "evaluation_supp.rds")))
if (n_supp > 0L) {
  cat(sprintf("Found %d supplemental evaluation(s); these override the originals.\n",
              n_supp))
}

grid <- if (file.exists(PARAMS_CSV)) {
  read.csv(PARAMS_CSV, stringsAsFactors = FALSE)
} else {
  NULL
}

cat(sprintf("Collecting %d evaluation file(s) from %s ...\n",
            length(eval_paths), OUTPUT_ROOT))

# -----------------------------------------------------------------------------
# Per-job status
# -----------------------------------------------------------------------------
status_rows <- list()
combined    <- list()

# Curve accumulators. We POOL COUNTS by (job, S, phi, region_size, method) -
# summing tp/fp/fn per threshold and n/n_causal/sum_pip per calibration bin -
# rather than averaging per-scenario RATES, which would be badly biased when
# many scenarios have tiny denominators. Counts are additive, so downstream
# analysis can pool these further to ANY coarser stratum (drop region_size, or
# collapse across enrichment) just by summing again - but never the reverse, so
# region_size is kept IN the key here (fine-mapping difficulty scales with it).
# The iterations x same-length regions within a cell are replicates, so pooling
# their counts here is the natural per-scenario unit.
fdr_acc <- new.env(hash = TRUE, parent = emptyenv())
cal_acc <- new.env(hash = TRUE, parent = emptyenv())
# AUPRC is a RANKING metric, not a rate: the correct per-cell estimate is the
# MEAN of the per-replicate (per-iteration) AUPRCs, not the AUPRC of the pooled
# ranked list. Pooling systematically under-states AUPRC (one locus's false
# positives outrank another's true positives) and gives no standard error.
# ap_acc keeps running (n, sum, sumsq) of the per-task AUPRCs per cell so we can
# emit ap_macro + ap_macro_se. (The pooled `ap` from the summed FDR counts is
# still reported as ap_micro for continuity - for rate metrics, FDR/calibration,
# pooling remains correct.)
ap_acc  <- new.env(hash = TRUE, parent = emptyenv())
THRESH  <- NULL

.acc <- function(env, key, m) {
  if (!is.null(env[[key]])) env[[key]] <- env[[key]] + m else env[[key]] <- m
}

# Average precision from a stored fdr_power_curve. The trapezoidal `auprc`
# field is an invalid PR-space interpolation (Davis & Goadrich 2006) and
# understates by ~29% at weak signal / ~0% at strong - a SIGNAL-DEPENDENT
# distortion, so it cannot be cancelled by comparison. AP is the step-function
# estimator; from this 201-threshold grid it recovers the exact ranking-based
# AP to within ~1-5%. Recomputed here so existing runs are salvaged without
# re-evaluating (evaluate.R now also stores `ap` natively for future runs).
.ap_from_curve <- function(v) {
  ap <- v$ap %||% NULL
  if (!is.null(ap) && !is.na(ap)) return(as.numeric(ap))
  cur <- v$fdr_power_curve
  if (is.null(cur) || nrow(cur) < 2L) return(NA_real_)
  o <- order(cur$recall, -cur$precision)
  sum(diff(c(0, cur$recall[o])) * cur$precision[o])
}

.metric_row <- function(v, method, stratum, stratum_value) {
  data.frame(
    method        = method,
    stratum       = stratum,
    stratum_value = stratum_value,
    ap            = .ap_from_curve(v),
    auprc         = v$auprc        %||% NA_real_,
    auroc         = v$auroc        %||% NA_real_,
    cs_size_mean  = v$cs_size_mean %||% NA_real_,
    cs_coverage   = v$cs_coverage  %||% NA_real_,
    cs_power      = v$cs_power     %||% NA_real_,
    n_fits        = v$n_fits       %||% NA_integer_,
    n_failed      = v$n_failed     %||% NA_integer_,
    stringsAsFactors = FALSE
  )
}

extract_global <- function(eval_method, method) {
  g <- eval_method$global
  if (is.null(g)) return(NULL)
  .metric_row(g, method, "global", NA_character_)
}

extract_stratum <- function(eval_method, method, stratum_name) {
  s <- eval_method[[stratum_name]]
  if (is.null(s) || length(s) == 0L) return(NULL)
  do.call(rbind, lapply(names(s), function(key) {
    v <- s[[key]]
    if (is.null(v)) return(NULL)
    .metric_row(v, method, stratum_name, key)
  }))
}

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

for (eval_path in eval_paths) {
  unit_dir_path <- dirname(eval_path)
  is_scenario_layout <- grepl("^scenario_", basename(unit_dir_path))
  job_label      <- if (is_scenario_layout) basename(dirname(unit_dir_path))
                    else                     basename(unit_dir_path)
  scenario_label <- if (is_scenario_layout) basename(unit_dir_path) else NA_character_

  evaluation <- tryCatch(readRDS(eval_path), error = function(e) NULL)
  if (is.null(evaluation)) {
    status_rows[[length(status_rows) + 1L]] <- data.frame(
      job_dir = job_label, scenario = scenario_label,
      status = "unreadable_evaluation.rds",
      runtime_sec = NA_real_, stringsAsFactors = FALSE)
    next
  }

  # Overlay supplemental (re-run) methods on top of the originals.
  supp <- supp_for(eval_path)
  if (!is.null(supp)) {
    for (sm in names(supp)) {
      em <- supp[[sm]]
      if (is.list(em) && !is.null(em[["global"]])) evaluation[[sm]] <- em
    }
  }

  status_rows[[length(status_rows) + 1L]] <- data.frame(
    job_dir = job_label, scenario = scenario_label,
    status = "ok", runtime_sec = NA_real_, stringsAsFactors = FALSE)

  for (method in names(evaluation)) {
    em <- evaluation[[method]]
    # Skip non-method metadata entries (methods_evaluated, simulation_params,
    # pip_thresholds_used). Method entries are lists with a `global` sub-list.
    if (is.null(em) || !is.list(em) || is.null(em[["global"]])) next
    rows <- list(
      extract_global(em, method),
      extract_stratum(em, method, "by_S"),
      extract_stratum(em, method, "by_phi"),
      extract_stratum(em, method, "by_p_causal"),
      extract_stratum(em, method, "by_region_size"),
      extract_stratum(em, method, "by_causal_maf"),
      extract_stratum(em, method, "by_true_annotation_type")
    )
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows) == 0L) next
    df <- do.call(rbind, rows)
    df$job_dir  <- job_label
    df$scenario <- scenario_label
    combined[[length(combined) + 1L]] <- df

    # --- accumulate curves, keyed by (job, S, phi, region_size, method) -----
    # A scenario has exactly one S and one phi, so read them off the strata.
    # region_size is a genuine axis (see evaluate.R): pull the per-region-length
    # curves from the by_region_size stratum so counts stay separable by length.
    # The 10 iterations x 2 same-length regions within a (job,S,phi,size) cell
    # are replicates; pooling their COUNTS here is the natural per-scenario unit.
    # Legacy evaluation.rds (Iteration 001) has no by_region_size -> fall back to
    # the global curve keyed region_size = "all".
    S_val   <- names(em$by_S   %||% list())[1] %||% NA_character_
    phi_val <- names(em$by_phi %||% list())[1] %||% NA_character_

    rs_strata <- em$by_region_size
    if (is.null(rs_strata) || length(rs_strata) == 0L) {
      rs_strata <- list(all = em$global)
    }
    for (rs in names(rs_strata)) {
      v   <- rs_strata[[rs]]
      if (is.null(v)) next
      key <- paste(job_label, S_val, phi_val, rs, method, sep = "|")

      cur <- v$fdr_power_curve
      if (!is.null(cur) && nrow(cur) > 0L) {
        if (is.null(THRESH)) THRESH <<- cur$threshold
        .acc(fdr_acc, key, cbind(tp = cur$tp, fp = cur$fp, fn = cur$fn))
      }
      pc <- v$pip_calibration
      if (!is.null(pc) && nrow(pc) > 0L) {
        # store sum_pip (= n * mean_pip) so mean_pip is recoverable after pooling
        sp <- ifelse(is.na(pc$mean_pip), 0, pc$mean_pip) * pc$n
        .acc(cal_acc, key, cbind(n = pc$n, n_causal = pc$n_causal, sum_pip = sp))
      }
      # macro AUPRC: accumulate this ONE task's (= one iteration's) AUPRC as a
      # replicate, so the per-cell value averages replicates instead of pooling.
      apv <- v$ap %||% NA_real_
      if (!is.na(apv))
        .acc(ap_acc, key, c(n = 1, sum = apv, sumsq = apv * apv))
    }
  }
}

# --- Materialise pooled curves ----------------------------------------------
# Keys are (job_dir | S | phi | region_size | method). region_size = "all" only
# for legacy (Iteration 001) evaluations that predate the by_region_size stratum.
.unkey <- function(keys) {
  parts <- strsplit(keys, "|", fixed = TRUE)
  data.frame(
    job_dir     = vapply(parts, `[`, character(1), 1L),
    S           = vapply(parts, `[`, character(1), 2L),
    phi         = vapply(parts, `[`, character(1), 3L),
    region_size = vapply(parts, `[`, character(1), 4L),
    method      = vapply(parts, `[`, character(1), 5L),
    stringsAsFactors = FALSE)
}

# --- Per-scenario summary from pooled counts --------------------------------
# ONE row per (job, S, phi, region_size, method) scenario cell. Every metric is
# computed from COUNTS pooled over that cell's replicates (10 iters x 2
# same-length regions), never from averaged per-replicate rates. This is the
# headline artefact for the compact-findings analysis.
.summarise_cell <- function(fdr_mat, cal_mat, thresh) {
  out <- list(ap = NA_real_, max_fdr_violation = NA_real_,
              max_fdr_violation_n20 = NA_real_, max_fdr_violation_n50 = NA_real_,
              viol_argmax_nsel = NA_integer_,
              pw_at_fdr05 = NA_real_, pw_at_fdr10 = NA_real_, pw_at_fdr20 = NA_real_,
              ece = NA_real_, ece_hi = NA_real_, n_above_pip10 = NA_integer_,
              mce = NA_real_, signed_bias = NA_real_,
              cal_slope = NA_real_, total_mass_ratio = NA_real_,
              hi_pip_reliab = NA_real_, hi_pip_n = 0L,
              n_selected_hi = NA_integer_, n_causal_total = NA_integer_)

  if (!is.null(fdr_mat)) {
    o    <- order(thresh)
    thr  <- thresh[o]
    tp   <- fdr_mat[o, "tp"]; fp <- fdr_mat[o, "fp"]; fn <- fdr_mat[o, "fn"]
    nsel <- tp + fp
    prec <- ifelse(nsel > 0, tp / nsel, 1)
    rec  <- ifelse((tp + fn) > 0, tp / (tp + fn), 0)
    fdr  <- ifelse(nsel > 0, fp / nsel, 0)
    ro   <- order(rec, -prec)
    out$ap <- sum(diff(c(0, rec[ro])) * prec[ro])
    viol <- pmax(0, fdr - (1 - thr))
    out$max_fdr_violation <- max(viol)
    # The unguarded max is taken over ALL thresholds, including the extreme tail
    # where only a handful of variants clear the cut. There FDR is a ratio with a
    # tiny denominator and a single false positive can drive it to 1.0, inflating
    # the statistic for otherwise well-behaved methods (audited: susie's 0.385 at
    # t=0.985 came from just 15 selected variants; requiring >=50 gives 0.063,
    # while genuinely broken methods such as sbayesrc are unaffected). The
    # guarded versions restrict the max to thresholds selecting at least n
    # variants and are the ones downstream analysis should prefer.
    g <- function(nmin) if (any(nsel >= nmin)) max(viol[nsel >= nmin]) else NA_real_
    out$max_fdr_violation_n20 <- g(20L)
    out$max_fdr_violation_n50 <- g(50L)
    out$viol_argmax_nsel <- as.integer(nsel[which.max(viol)])
    pw_at <- function(t) { ok <- fdr <= t; if (any(ok)) max(rec[ok]) else NA_real_ }
    out$pw_at_fdr05 <- pw_at(0.05); out$pw_at_fdr10 <- pw_at(0.10)
    out$pw_at_fdr20 <- pw_at(0.20)
    out$n_causal_total <- as.integer(max(tp + fn))
  }

  if (!is.null(cal_mat)) {
    n  <- cal_mat[, "n"]; nc <- cal_mat[, "n_causal"]; sp <- cal_mat[, "sum_pip"]
    keep <- n > 0
    if (any(keep)) {
      mp <- sp[keep] / n[keep]           # pooled mean predicted PIP per bin
      fc <- nc[keep] / n[keep]           # pooled observed frequency per bin
      w  <- n[keep] / sum(n[keep])
      out$ece         <- sum(w * abs(mp - fc))
      out$mce         <- max(abs(mp - fc))
      out$signed_bias <- sum(w * (mp - fc))     # > 0 = over-confident
      # ECE is n-weighted, and ~94% of all variant-observations sit in bin 1
      # (PIP < 0.1), so the plain ECE is overwhelmingly a statement about how
      # well NEAR-ZERO pips are calibrated. It is a weak discriminator and can
      # rank a badly-calibrated method well (audited: paintor ECE 0.009 with
      # high-PIP reliability 0.600, vs beatrice ECE 0.022 with reliability
      # 1.000). ece_hi repeats the calculation over the informative range only
      # (PIP >= 0.1, i.e. bins 2..K), renormalising the weights within it.
      idx  <- which(keep)
      hi   <- idx > 1L                      # bin 1 is [0, 0.1)
      if (any(hi) && sum(n[idx][hi]) > 0) {
        wh <- n[idx][hi] / sum(n[idx][hi])
        out$ece_hi <- sum(wh * abs(mp[hi] - fc[hi]))
        out$n_above_pip10 <- as.integer(sum(n[idx][hi]))
      } else {
        out$ece_hi <- NA_real_; out$n_above_pip10 <- 0L
      }
      fit <- tryCatch(stats::lm(fc ~ mp, weights = n[keep]), error = function(e) NULL)
      out$cal_slope <- if (is.null(fit)) NA_real_ else unname(coef(fit)[2])
      out$total_mass_ratio <- sum(sp) / max(sum(nc), 1)  # total PIP mass / #causal
      top <- nrow(cal_mat)               # highest bin = PIP in (0.9, 1]
      out$hi_pip_n      <- as.integer(cal_mat[top, "n"])
      out$hi_pip_reliab <- if (cal_mat[top, "n"] > 0)
        cal_mat[top, "n_causal"] / cal_mat[top, "n"] else NA_real_
      out$n_selected_hi <- as.integer(cal_mat[top, "n"])
    }
  }
  as.data.frame(out, stringsAsFactors = FALSE)
}

all_keys <- union(ls(fdr_acc), ls(cal_acc))
if (length(all_keys) > 0L) {
  meta <- .unkey(all_keys)
  summ <- do.call(rbind, lapply(seq_along(all_keys), function(i) {
    k <- all_keys[i]
    s <- .summarise_cell(fdr_acc[[k]], cal_acc[[k]], THRESH)
    # macro AUPRC = mean of per-replicate AUPRCs; SE across replicates.
    a  <- ap_acc[[k]]
    if (!is.null(a) && a["n"] > 0) {
      mean_ap <- a["sum"] / a["n"]
      var_ap  <- if (a["n"] > 1) (a["sumsq"] - a["sum"]^2 / a["n"]) / (a["n"] - 1) else NA_real_
      s$ap_macro    <- unname(mean_ap)
      s$ap_macro_se <- unname(if (is.na(var_ap)) NA_real_ else sqrt(max(var_ap, 0)) / sqrt(a["n"]))
      s$ap_n        <- as.integer(a["n"])
    } else { s$ap_macro <- NA_real_; s$ap_macro_se <- NA_real_; s$ap_n <- 0L }
    s$ap_micro <- s$ap            # the pooled AUPRC, kept for reference
    s$ap       <- s$ap_macro      # `ap` is the corrected (macro) AUPRC
    cbind(meta[i, , drop = FALSE], s, row.names = NULL)
  }))
  # Attach readable scenario params from the grid.
  if (!is.null(grid)) {
    grid$job_dir <- sprintf("job_%03d_%s", grid$job_id, grid$label)
    join_cols <- intersect(
      c("job_dir", "model", "p_causal", "annotation_type", "annotation_correlation",
        "enrichment_fold", "n_ref", "n_annotations"), names(grid))
    summ <- merge(summ, grid[, join_cols], by = "job_dir", all.x = TRUE, sort = FALSE)
  }
  saveRDS(summ, file.path(OUTPUT_ROOT, "combined_scenario_metrics.rds"))
  write.csv(summ, file.path(OUTPUT_ROOT, "combined_scenario_metrics.csv"),
            row.names = FALSE)
  cat(sprintf("  combined_scenario_metrics.rds (%d scenario-cells x method)\n",
              nrow(summ)))
}

# Calibration bin counts kept at (job,S,phi,region_size,method) granularity so
# any calibration metric can be recomputed later by pooling counts.
cal_keys <- ls(cal_acc)
if (length(cal_keys) > 0L) {
  meta <- .unkey(cal_keys)
  cal_long <- do.call(rbind, lapply(seq_along(cal_keys), function(i) {
    m <- cal_acc[[cal_keys[i]]]
    data.frame(meta[i, , drop = FALSE], row.names = NULL,
               bin = seq_len(nrow(m)), n = m[, "n"], n_causal = m[, "n_causal"],
               sum_pip = m[, "sum_pip"], stringsAsFactors = FALSE)
  }))
  cal_long$mean_pip    <- ifelse(cal_long$n > 0, cal_long$sum_pip / cal_long$n, NA_real_)
  cal_long$frac_causal <- ifelse(cal_long$n > 0, cal_long$n_causal / cal_long$n, NA_real_)
  saveRDS(cal_long, file.path(OUTPUT_ROOT, "combined_pip_calibration.rds"))
  cat(sprintf("  combined_pip_calibration.rds  (%d rows, pooled counts)\n",
              nrow(cal_long)))
}

# Full FDR threshold curves are large at region_size granularity (~200k cells x
# 201 thresholds). The scenario summary already carries every FDR metric, so the
# raw curves are dumped only on request (FMB_DUMP_FDR_CURVES=1) for deep dives.
if (nzchar(Sys.getenv("FMB_DUMP_FDR_CURVES"))) {
  fdr_keys <- ls(fdr_acc)
  if (length(fdr_keys) > 0L) {
    meta <- .unkey(fdr_keys)
    fdr_long <- do.call(rbind, lapply(seq_along(fdr_keys), function(i) {
      m <- fdr_acc[[fdr_keys[i]]]
      data.frame(meta[i, , drop = FALSE], row.names = NULL,
                 threshold = THRESH, tp = m[, "tp"], fp = m[, "fp"], fn = m[, "fn"],
                 stringsAsFactors = FALSE)
    }))
    saveRDS(fdr_long, file.path(OUTPUT_ROOT, "combined_fdr_curves.rds"))
    cat(sprintf("  combined_fdr_curves.rds       (%d rows, pooled counts)\n",
                nrow(fdr_long)))
  }
} else {
  cat("  combined_fdr_curves.rds       (skipped; set FMB_DUMP_FDR_CURVES=1 to write)\n")
}

status_df <- do.call(rbind, status_rows)
write.csv(status_df, file.path(OUTPUT_ROOT, "run_summary.csv"), row.names = FALSE)

if (length(combined) == 0L) {
  cat("No readable evaluation files. Wrote run_summary.csv only.\n")
  quit(save = "no")
}

combined_df <- do.call(rbind, combined)

# Join the params_grid info if available so each row carries its job context.
if (!is.null(grid)) {
  grid$job_dir <- sprintf("job_%03d_%s", grid$job_id, grid$label)
  # NB: "p"/"enrichment"/"n_ref" are from the OLD grid schema and silently
  # vanished via intersect(), taking p_causal + annotation_correlation with
  # them - i.e. two of the plan's headline swept axes (Section 1.3) were
  # missing from the aggregate. Use the current schema.
  keep_cols <- c("job_dir", "model", "p_causal", "annotation_type",
                 "annotation_correlation", "enrichment_fold", "n_ref",
                 "n_annotations", "n_regions", "n", "n_iter")
  combined_df <- merge(combined_df, grid[, intersect(keep_cols, names(grid))],
                       by = "job_dir", all.x = TRUE, sort = FALSE)
}

saveRDS(combined_df, file.path(OUTPUT_ROOT, "combined_evaluation.rds"))
write.csv(combined_df, file.path(OUTPUT_ROOT, "combined_evaluation.csv"),
          row.names = FALSE)

cat(sprintf("\nWrote:\n  %s/combined_evaluation.rds (%d rows)\n",
            OUTPUT_ROOT, nrow(combined_df)))
cat(sprintf("  %s/combined_evaluation.csv\n", OUTPUT_ROOT))
cat(sprintf("  %s/run_summary.csv\n", OUTPUT_ROOT))

cat("\nPer-job status:\n")
print(status_df)
