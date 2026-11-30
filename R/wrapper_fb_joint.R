# =============================================================================
# wrapper_fb_joint.R
#
# CROSS-REGION JOINT (Functional) BEATRICE  -  Iteration 003 model changes.
#
# Two methods that train ONE shared annotation prior head JOINTLY across all
# regions of a scenario (not the sequential warm-start chain, not per-locus):
#
#   fb_pooled   -> prior_head = 'linear'    (user idea #1, flagship):
#                  a shared logistic annotation->prior map, funmap/PolyFun-style.
#   fb_xregion  -> prior_head = 'lassonet'  (user idea #2):
#                  the LassoNet prior, shared and jointly trained across regions.
#
# Objective  L(phi,{psi_r}) = sum_r ELBO_r( psi_r ; p0_r = f_phi(v_r) ), with the
# shared head phi updated ONCE per step from the equal-weighted mean of the
# per-region gradients (EQUAL WEIGHT PER REGION; see docs/autoresearch/iteration-003.md).
#
# Mechanism. run_methods() calls a method's `run_<method>_scenario_setup(genotypes,
# regions, user_args)` ONCE per scenario (all regions visible) and merges the
# returned list into every region's args. We use that hook to run the joint Python
# trainer (BEATRICE_annot_sparse/beatrice_joint.py) over ALL regions in one process,
# parse each region's pip.csv/credible_set.txt, and return a cache keyed by a
# z-fingerprint. The thin per-region function looks up its own region's result.
#
# Falls back to per-region (single-locus) FB when a scenario has no annotations
# (the `none` arm -> plain BEATRICE) or when the joint run fails for a region;
# such results are tagged additional$joint_fallback = TRUE so they are traceable.
# =============================================================================


# --- deterministic per-region key from the z vector (always available) -------
# Computed identically in the scenario hook (regions[[i]]$z) and the per-region
# wrapper (region_pheno$z); those are the same in-memory vector, so the key is
# exact. Does not rely on region_id being set by the simulator.
.fb_fingerprint <- function(z) {
  z <- as.numeric(z)
  paste(length(z),
        format(sum(z),      digits = 15),
        format(sum(z * z),  digits = 15),
        format(z[1],        digits = 15),
        format(z[length(z)], digits = 15),
        sep = "|")
}


# --- write one region's .z/.ld/.annot into work_dir (mirrors FB wrapper I/O) --
.fb_joint_write_region <- function(work_dir, idx, z, LD, annotations, variant_ids) {
  p <- length(z)
  if (is.null(variant_ids)) variant_ids <- paste0("rs", seq(0, p - 1))
  variant_ids <- gsub("\\s+", "_", variant_ids)   # collapse embedded spaces (see FB wrapper)

  z_path     <- file.path(work_dir, sprintf("region%d.z", idx))
  ld_path    <- file.path(work_dir, sprintf("region%d.ld", idx))
  annot_path <- file.path(work_dir, sprintf("region%d.annot", idx))
  target_dir <- file.path(work_dir, sprintf("out%d", idx))
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)

  writeLines(paste(variant_ids, z, sep = " "), z_path)
  utils::write.table(round(LD, 8), ld_path,
                     quote = FALSE, row.names = FALSE, col.names = FALSE, sep = " ")
  annot_df <- cbind(variant_ids, as.data.frame(annotations))
  utils::write.table(annot_df, annot_path,
                     quote = FALSE, row.names = FALSE, col.names = FALSE, sep = " ")

  list(z = z_path, LD = ld_path, annot = annot_path, target = target_dir,
       variant_ids = variant_ids, p = p)
}


# --- precondition for the RSS z rescaling -------------------------------------
# rss_rescale_z (BEATRICE_annot_sparse/scripts/joint_trainer.py) puts z on a
# common residual scale. Its one premise is that z is the MARGINAL z of the
# summary statistics it is handed, i.e. z_j = beta_hat_j / se_j, because the
# marginal residual variance it rescales by is recovered from z itself:
#
#   sigma_hat_j^2 = RSS_j/(n-2) = (y'y_c)/(n - 2 + z_j^2)       EXACTLY
#
# Note what is NOT in that identity: x_j'x_j. It cancels, so the correction is
# free of the genotype coding. Verified to 2.4e-16 on raw 1000G dosages
# (x_j'x_j spread 7.4), on standardised genotypes (3.7e-13) and under random
# per-column rescaling (spread 18.9). Real unstandardised GWAS dosages are
# therefore just as valid an input as the simulator's standardised ones.
#
# What the correction genuinely cannot survive is z that has been ALTERED after
# the summary statistics were computed, because it is not idempotent: applied to
# z already on a common scale it inflates the LD partners a SECOND time. On z
# drawn from N(Rb, R) with scenario 7's signal, mode 'off' gave AP 1.000 / FDR
# 0.000 / sum(PIP) 1.34 while mode 'lead' gave FDR 0.882 / sum(PIP) 14.5.
#
# So the check is the exact, coding-free identity z == beta_hat/se. Measured
# |z - beta_hat/se|/|z|: 0 on every input above, against 0.3-0.6 for
# already-rescaled z. (An earlier version of this check tested whether
# se_j*sqrt(n-2+z_j^2) was constant, which is a test for STANDARDISED
# GENOTYPES, not for this premise -- it reads 2.8 on raw dosages and 61 under
# random rescaling, and it would have failed the cholesterol chr19 region.)
#
# The materiality gate keeps this out of the way of runs the correction cannot
# affect. It is set at 1.02 because the largest factor anywhere in the
# cholesterol application is 1.01004 (ldEUR_19_0031, max|Z| = 82.85 at
# n = 3.4e5): real GWAS v is tiny, and sqrt(1/(1-v)) with it.
.fb_check_z_premise <- function(z, beta_hat, se, n, mode,
                                tol_warn = 1e-6, tol_stop = 1e-3,
                                tol_factor = 1.02) {
  if (is.null(mode) || mode %in% c("off", "none", "")) return(invisible(NULL))
  if (is.null(beta_hat) || is.null(se) ||
      length(beta_hat) != length(z) || length(se) != length(z) ||
      !is.finite(n) || n <= 2) {
    return(invisible(NULL))                      # nothing to check against
  }
  ok <- is.finite(z) & is.finite(beta_hat) & is.finite(se) & se > 0 & abs(z) > 0
  if (sum(ok) < 3L) return(invisible(NULL))
  root <- sqrt(n - 2 + z[ok]^2)
  if (max(root) / min(root) <= tol_factor) return(invisible(NULL))   # inert
  dev <- max(abs(z[ok] - beta_hat[ok] / se[ok]) / abs(z[ok]))
  msg <- sprintf(paste0(
    "fb_xregion: rss_z_rescale = '%s' but z != beta_hat/se (max relative ",
    "deviation %.3g; n = %g, largest correction factor %.4f). The rescaling ",
    "assumes z is the marginal z of these summary statistics; applying it to z ",
    "that is already on a common residual scale inflates LD partners a second ",
    "time and inflates the FDR. Pass rss_z_rescale = 'off' for pre-scaled z."),
    mode, dev, n, max(root) / min(root))
  if (dev > tol_stop) stop(msg, call. = FALSE)
  if (dev > tol_warn) warning(msg, call. = FALSE)
  invisible(NULL)
}

# --- parse one region's joint output (same contract as the FB wrapper) --------
.fb_joint_parse_output <- function(out_dir, variant_ids, p) {
  pip_path  <- file.path(out_dir, "pip.csv")
  cred_path <- file.path(out_dir, "credible_set.txt")
  cond_path <- file.path(out_dir, "conditional_credible_variants_probability.txt")
  if (!file.exists(pip_path)) return(NULL)

  pip_df <- tryCatch(utils::read.csv(pip_path, stringsAsFactors = FALSE),
                     error = function(e) NULL)
  if (is.null(pip_df) || !"pip" %in% names(pip_df)) return(NULL)

  if ("variant_names" %in% names(pip_df)) {
    ord <- match(variant_ids, pip_df$variant_names)
    if (anyNA(ord)) ord <- seq_len(p)
  } else {
    ord <- seq_len(p)
  }
  pip <- pmax(0, pmin(1, as.numeric(pip_df$pip[ord])))

  credible_sets <- list()
  if (file.exists(cred_path)) {
    cred_lines <- readLines(cred_path, warn = FALSE)
    cred_lines <- cred_lines[nchar(trimws(cred_lines)) > 0]
    if (length(cred_lines) > 0) {
      credible_sets <- lapply(cred_lines, function(line) {
        idx <- suppressWarnings(as.integer(strsplit(trimws(line), "\\s+")[[1]]))
        sort(idx[!is.na(idx)] + 1L)                # 0-based -> 1-based
      })
      credible_sets <- credible_sets[lengths(credible_sets) > 0]
    }
  }

  cs_pip <- NULL
  if (file.exists(cond_path)) {
    cond_lines <- readLines(cond_path, warn = FALSE)
    cond_lines <- cond_lines[nchar(trimws(cond_lines)) > 0]
    cs_pip <- lapply(cond_lines, function(line)
      suppressWarnings(as.numeric(strsplit(trimws(line), "\\s+")[[1]])))
  }

  # Annotation importance from the SHARED joint prior head. joint_trainer.py
  # writes the same feature_importance.csv schema into every region's target as
  # the single-locus path does, so this mirrors wrapper_functional_beatrice.R's
  # parser. Before this existed the joint head's importances were computed and
  # then discarded with work_dir, and every fb_xregion importance row in the
  # analysis came from the per-region fallback instead (see
  # scripts/analysis/iter004_annotation_recovery.R).
  feature_importance <- NULL
  fi_path <- file.path(out_dir, "feature_importance.csv")
  if (file.exists(fi_path)) {
    feature_importance <- tryCatch(
      utils::read.csv(fi_path, stringsAsFactors = FALSE),
      error = function(e) NULL)
  }

  list(pip = pip, credible_sets = credible_sets, cs_pip = cs_pip,
       feature_importance = feature_importance)
}


# --- the shared scenario-setup core ------------------------------------------
# Returns list(.fb_joint_cache = <fingerprint -> parsed result>,
#              .fb_joint_annotated = TRUE/FALSE, .fb_joint_head = head).
# Empty annotated-arm cache means the joint run failed -> per-region fallback.
.fb_joint_scenario_setup <- function(genotypes, regions, user_args, prior_head) {
  n_regions <- length(regions)

  # `gv` proper is defined below, after the region loop; the premise check needs
  # rss_z_rescale inside that loop, so read it here with the same default.
  gv0 <- function(k, d) { v <- user_args[[k]]; if (is.null(v)) d else v }

  # collect regions that have an annotation matrix (joint prior needs annotations)
  specs <- vector("list", n_regions)
  keys  <- character(n_regions)
  m_ann <- NULL

  # THE `none` ARM runs here too, on an intercept-only annotation matrix
  # (user's decision, 2026-11-30). It previously returned
  # .fb_joint_annotated = FALSE and every fit took the per-region fallback,
  # which carries NEITHER the RSS z rescaling - that lives only in
  # joint_trainer.py, trainer_annot.py has no occurrence of it - NOR the
  # prior_mass anchor. So the unannotated cell was reported under a different,
  # UNCORRECTED likelihood from every other FB cell; and once prior_mass
  # entered METHOD_ARGS (eec822a, 2026-11-14) it errored outright on the
  # unused argument and returned all-NA pip for every fit. Keeping the whole
  # FB family on one code path fixes both at once.
  #
  # A constant feature is the principled stand-in, not a hack. The head's skip
  # is nn.Linear(m, 1, bias = FALSE) and the hidden path carries a bias
  # (trainer_annot.py:243-248), so a constant input gives EVERY variant the
  # same learnable logit, and the anchored prior is p0_j = M * softmax(0)_j =
  # M/p - published BEATRICE's uniform p0 = 1/m, scaled by the anchor. If the
  # L1 penalty drives theta to zero, the hierarchy constraint zeroes the
  # hidden path too and the logit is identically 0. Uniform either way, so the
  # result does not depend on whether the penalty bites.
  #
  # Only the all-or-nothing case is converted. A grid where SOME regions carry
  # annotations and others do not is not the `none` arm, it is a malformed
  # scenario, and it keeps the old fallback so the anomaly stays visible.
  .has_annot <- function(i) {
    A <- genotypes[[i]]$annotations_matrix
    if (is.null(A)) A <- regions[[i]]$annotations_matrix
    is.matrix(A)
  }
  intercept_only <- n_regions > 0L &&
    !any(vapply(seq_len(n_regions), .has_annot, logical(1)))

  for (i in seq_len(n_regions)) {
    A <- genotypes[[i]]$annotations_matrix
    if (is.null(A)) A <- regions[[i]]$annotations_matrix
    z <- regions[[i]]$z
    if (intercept_only && !is.null(z))
      A <- matrix(1, nrow = length(z), ncol = 1L)
    if (is.null(A) || !is.matrix(A) || is.null(z) || nrow(A) != length(z)) {
      return(list(.fb_joint_annotated = FALSE, .fb_joint_head = prior_head))
    }
    if (is.null(m_ann)) m_ann <- ncol(A) else if (ncol(A) != m_ann) {
      return(list(.fb_joint_annotated = FALSE, .fb_joint_head = prior_head))
    }
    .fb_check_z_premise(z, regions[[i]]$beta_hat, regions[[i]]$se,
                        genotypes[[i]]$n, gv0("rss_z_rescale", "null"))
    specs[[i]] <- list(z = z, LD = genotypes[[i]]$LD, A = A,
                       variant_ids = genotypes[[i]]$variant_ids, n = genotypes[[i]]$n)
    keys[i] <- .fb_fingerprint(z)
  }

  beatrice_dir <- user_args$beatrice_dir
  python       <- user_args$python
  script       <- file.path(beatrice_dir, "beatrice_joint.py")
  if (is.null(beatrice_dir) || is.null(python) || !file.exists(script)) {
    return(list(.fb_joint_annotated = TRUE, .fb_joint_head = prior_head,
                .fb_joint_cache = list()))
  }
  py <- if (file.exists(path.expand(python))) normalizePath(path.expand(python)) else python

  work_dir <- tempfile(pattern = "fbjoint_")
  dir.create(work_dir, recursive = TRUE)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)

  # write regions + manifest
  written <- vector("list", n_regions)
  man <- c("z\tLD\tannot\ttarget\tN")
  for (i in seq_len(n_regions)) {
    w <- .fb_joint_write_region(work_dir, i, specs[[i]]$z, specs[[i]]$LD,
                                specs[[i]]$A, specs[[i]]$variant_ids)
    written[[i]] <- w
    # N is not decoration: rss_rescale_z scales z by sqrt(1/(1-v)) with
    # v = max(z^2)/(n-2+max(z^2)), so a wrong n gives a wrong correction. At the
    # cholesterol chr19 lead (max|Z| = 82.85) the factor is 1.0100 at the true
    # n = 3.4e5 but 1.0740 at beatrice_joint.py's --N default of 50000.
    # And an absent n is WORSE than an error: sprintf() returns character(0) for
    # a zero-length argument, so the region would be silently dropped from the
    # manifest and never fitted at all. Assert it.
    n_i <- specs[[i]]$n
    if (length(n_i) != 1L || !is.finite(n_i) || n_i <= 2) {
      stop(sprintf(paste0("fb_xregion: region %d has no usable sample size ",
                          "(n = %s). It is required: z rescaling and the ABF's ",
                          "kappa = n*sigma_sq both depend on it."),
                   i, paste(format(n_i), collapse = ",")), call. = FALSE)
    }
    man <- c(man, sprintf("%s\t%s\t%s\t%s\t%d",
                          w$z, w$LD, w$annot, w$target, as.integer(n_i)))
  }
  manifest_path <- file.path(work_dir, "manifest.tsv")
  writeLines(man, manifest_path)

  gv <- function(k, d) { v <- user_args[[k]]; if (is.null(v)) d else v }
  args <- c(
    script,
    "--manifest",             manifest_path,
    "--prior_head",           prior_head,
    "--max_iter",             as.character(as.integer(gv("max_iter", 1500))),
    "--n_caus",               as.character(as.integer(gv("n_caus", 5))),
    "--sigma_sq",             as.character(gv("sigma_sq", 0.05)),
    "--gamma_coverage",       as.character(gv("gamma_coverage", 0.95)),
    # gamma builds the reduced space of binary vectors during training, and
    # gamma_key seeds the stepwise search in generate_credible_sets.py. Both
    # act BEFORE pip.csv is written, so both move the PIPs - unlike
    # gamma_coverage/gamma_selection/purity, which are read only afterwards.
    # They were never exposed, so every run so far used the Python defaults.
    "--gamma",                as.character(gv("gamma", 0.1)),
    "--gamma_key",            as.character(gv("gamma_key", 0.2)),
    "--sparse_concrete",      as.character(as.integer(gv("sparse_concrete", 50))),
    "--prior_regularisation", as.character(gv("prior_regularisation", 1.0)),
    "--lambda_l1",            as.character(gv("lambda_l1", 0.01)),
    "--hierarchy_M",          as.character(gv("hierarchy_M", 10.0)),
    # Anchors sum(p_0) per region. Published BEATRICE never learns the
    # prior at all - trainer.py:386 sets p_0 = 1/m, so sum(p_0) = 1 - while
    # the LassoNet head fixes only the prior's SHAPE and leaves its SCALE
    # unidentified. 0 keeps that unanchored behaviour (what every run
    # before this flag used); 1.0 is the published scale.
    "--prior_mass",           as.character(gv("prior_mass", 0)),
    # The RSS model (Zhu & Stephens 2017) treats S = diag(se) as KNOWN, but se
    # is estimated and se_j = 1/sqrt(n - 2 + z_j^2) exactly, so se SHRINKS for
    # variants in LD with a strong causal. S is then signal-dependent, the
    # model's covariance R is wrong, and the standardised conditional residuals
    # are over-dispersed: measured sd 4.61 against the assumed 1.0 on the local
    # sparse grid at S=1, phi=0.6 (pve 0.60, z_causal 85.15). The ABF pays
    # ~0.5 t^2 per added variant against a prior+logdet cost of ~8.3 nats, so
    # it filled configurations to the cap -- 100% of the memo's mass on sizes
    # 8-10, ZERO on size 1, sum(PIP) 9.27, FDR@0.95 0.857 against ONE causal.
    # 'lead' rescales to the full-model residual variance (leaves max|z|
    # unchanged); 'null' is EXACTLY susieR's susie_rss adjustment; 'off' is the
    # pre-fix behaviour. Inert when z^2/n is small, so low-phi is untouched.
    "--rss_z_rescale",        as.character(gv("rss_z_rescale", "null")),
    # calculate_pip normalises over the configurations the Concrete sampler
    # VISITED, not over all of them, so PIPs are inflated by the omitted
    # posterior mass. This completes the sum by add/delete/swap neighbourhood
    # moves until a round finds less than `posterior_completion` of new mass.
    # 0 keeps the partial sum (every run before this flag). It changes no
    # model, prior or likelihood - only how much of the posterior is summed.
    "--posterior_completion", as.character(gv("posterior_completion", 0)),
    "--completion_seeds",     as.character(as.integer(gv("completion_seeds", 8))),
    "--completion_width",     as.character(as.integer(gv("completion_width", 32))),
    "--completion_rounds",    as.character(as.integer(gv("completion_rounds", 4)))
  )

  run_output <- tryCatch(
    system2(py, args = args, stdout = TRUE, stderr = TRUE),
    error = function(e) structure(conditionMessage(e), class = "fb_joint_error"))

  if (inherits(run_output, "fb_joint_error")) {
    message(sprintf("    WARNING: fb_joint (%s) system2 failed: %s",
                    prior_head, as.character(run_output)))
    return(list(.fb_joint_annotated = TRUE, .fb_joint_head = prior_head,
                .fb_joint_cache = list()))
  }

  # Surface the python-side completion trace. system2(stdout = TRUE) CAPTURES
  # stdout into `run_output` rather than streaming it, so without this the
  # `[completion]` line joint_trainer.py prints - the only evidence completion
  # ran at all, and the only place delta_hat (the MEASURED share of posterior
  # mass the sampler alone had missed, which bounds the PIP error) is reported
  # - was silently discarded on every run, HPC included.
  comp_lines <- grep("^\\[completion\\]", run_output, value = TRUE)
  for (ln in comp_lines) message("    ", ln)

  # parse per-region outputs into the fingerprint-keyed cache
  cache <- list()
  for (i in seq_len(n_regions)) {
    parsed <- .fb_joint_parse_output(written[[i]]$target,
                                     written[[i]]$variant_ids, written[[i]]$p)
    if (!is.null(parsed)) cache[[keys[i]]] <- parsed
  }
  if (length(cache) == 0L) {
    message(sprintf("    WARNING: fb_joint (%s) produced no parseable region output.",
                    prior_head))
  }
  list(.fb_joint_cache = cache, .fb_joint_annotated = TRUE, .fb_joint_head = prior_head)
}


# --- public scenario-setup hooks (looked up by name in run_methods) ----------
#' @export
run_fb_pooled_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "linear")
}
#' @export
run_fb_xregion_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "lassonet")
}
# The fb_xregion_id* names come from the lambda_l1 sweep, which compared a
# single-logit LassoNet head with a two-logit one. The two-logit head has since
# been removed and every LassoNet head is single-logit, so fb_xregion_id is now
# identical to fb_xregion and the _lNN arms differ from it only in lambda_l1.
#' @export
run_fb_xregion_id_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "lassonet")
}
#' @export
run_fb_xregion_id_l03_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "lassonet")
}
#' @export
run_fb_xregion_id_l06_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "lassonet")
}
#' @export
run_fb_xregion_id_l25_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "lassonet")
}
#' @export
run_fb_xregion_id_l50_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "lassonet")
}
#' @export
run_fb_xregion_id_l100_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "lassonet")
}
#' @export
run_fb_xregion_id_l200_scenario_setup <- function(genotypes, regions, user_args) {
  .fb_joint_scenario_setup(genotypes, regions, user_args, prior_head = "lassonet")
}


# --- the shared per-region core ----------------------------------------------
.fb_joint_region <- function(region_geno, region_pheno, method_name,
                             .fb_joint_cache = NULL, .fb_joint_annotated = TRUE,
                             .fb_joint_head = NULL, ...) {
  p <- length(region_pheno$z)
  key <- .fb_fingerprint(region_pheno$z)
  entry <- if (!is.null(.fb_joint_cache)) .fb_joint_cache[[key]] else NULL

  if (!is.null(entry)) {
    return(list(
      pip             = entry$pip,
      credible_sets   = entry$credible_sets,
      method          = method_name,
      input_type      = "summary",
      params          = list(prior_head = .fb_joint_head, joint = TRUE),
      runtime_seconds = NA_real_,
      additional      = list(cs_pip = entry$cs_pip, joint_fallback = FALSE,
                             feature_importance = entry$feature_importance)
    ))
  }

  # Cache miss: no annotations (none arm) or joint failed -> per-region FB.
  # On the none arm this is plain BEATRICE; on an annotated arm it is single-locus
  # FB. Tagged joint_fallback = TRUE so it is distinguishable in analysis.
  fb <- tryCatch(
    run_functional_beatrice_region(region_geno = region_geno,
                                   region_pheno = region_pheno, ...),
    error = function(e) list(pip = rep(NA_real_, p), credible_sets = list(),
                             method = method_name, input_type = "summary",
                             params = list(), runtime_seconds = NA_real_,
                             additional = list(), error = conditionMessage(e)))
  fb$method <- method_name
  if (is.null(fb$additional)) fb$additional <- list()
  fb$additional$joint_fallback <- TRUE
  fb
}

#' @export
run_fb_pooled_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_pooled", ...)
}
#' @export
run_fb_xregion_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_xregion", ...)
}
#' @export
run_fb_xregion_id_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_xregion_id", ...)
}
#' @export
run_fb_xregion_id_l03_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_xregion_id_l03", ...)
}
#' @export
run_fb_xregion_id_l06_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_xregion_id_l06", ...)
}
#' @export
run_fb_xregion_id_l25_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_xregion_id_l25", ...)
}
#' @export
run_fb_xregion_id_l50_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_xregion_id_l50", ...)
}
#' @export
run_fb_xregion_id_l100_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_xregion_id_l100", ...)
}
#' @export
run_fb_xregion_id_l200_region <- function(region_geno, region_pheno, ...) {
  .fb_joint_region(region_geno, region_pheno, method_name = "fb_xregion_id_l200", ...)
}
