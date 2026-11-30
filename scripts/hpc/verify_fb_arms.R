#!/usr/bin/env Rscript
# =============================================================================
# scripts/hpc/verify_fb_arms.R
#
# PREFLIGHT for the BEATRICE-family arms: run beatrice, fb_pooled and
# fb_xregion through run_methods() on a tiny synthetic scenario, on BOTH the
# `none` and the annotated arm, with the deployed METHOD_ARGS, and assert that
# every fit returns a finite pip with no error and no joint fallback.
#
# WHY. A 450-task array that is wrong in the arguments it passes fails the same
# way in all 450 tasks, and we only find out hours later. The failure this was
# written for - prior_mass/gamma/gamma_key reaching run_functional_beatrice(),
# whose signature has no `...` - showed up as 500/500 all-NA fits on the `none`
# arm and NOTHING on the annotated arm, because only the `none` arm took the
# per-region fallback. So the check has to cover both arms; one is not a proxy
# for the other.
#
# It takes ~30 s and exits non-zero on failure, so it belongs before every
# array submission, not only after a wrapper change.
#
#   Rscript scripts/hpc/verify_fb_arms.R
#   FMB_VERIFY_PY=/path/to/python Rscript scripts/hpc/verify_fb_arms.R
# =============================================================================
# Defined here rather than relied on from the package: when fmbenchmark is
# INSTALLED (every compute node, and the login node after a reinstall) the
# loader below takes library(), and %||% is internal, not exported - so using
# the package's copy would fail exactly where this script has to work.
`%||%` <- function(a, b) if (is.null(a)) b else a

suppressWarnings(suppressMessages({
  ok <- requireNamespace("fmbenchmark", quietly = TRUE)
  if (ok) library(fmbenchmark) else pkgload::load_all(".", quiet = TRUE)
}))

TOOLS_ROOT <- normalizePath("~/tools", mustWork = FALSE)
PY  <- Sys.getenv("FMB_VERIFY_PY", unset = file.path(TOOLS_ROOT, "py-venv-runner.sh"))
FBD <- normalizePath("BEATRICE_annot_sparse", mustWork = FALSE)
if (!file.exists(file.path(FBD, "beatrice_joint.py")))
  stop("beatrice_joint.py not found under ", FBD, " - run from the project root")
cat(sprintf("python: %s\nFB dir: %s\n", PY, FBD))

# max_iter is the documented floor (500); everything else is the DEPLOYED value
# from run_benchmark_job.R. Keep these in step with it - the point of the check
# is that these exact arguments are accepted by every arm.
.FBv <- list(beatrice_dir = FBD, python = PY, max_iter = 500, n_caus = 9,
             sigma_sq = 0.07612524744363866, gamma_coverage = 0.95,
             sparse_concrete = 20, prior_regularisation = 0.8038180994579655,
             lambda_l1 = 0.28362249427121999, hierarchy_M = 31.754396702014201,
             gamma = 0.062497564365599029, gamma_key = 0.091857139746667316)
.FBj <- utils::modifyList(.FBv, list(prior_mass = 1.9099459067836553))
MA <- list(beatrice = .FBv[setdiff(names(.FBv),
             c("prior_regularisation", "lambda_l1", "hierarchy_M"))],
           fb_pooled = .FBj, fb_xregion = .FBj)

mkregion <- function(p, seed, withA, causal = 5L) {
  set.seed(seed); X <- matrix(rnorm(400 * p), 400, p)
  LD <- cor(X); LD <- (LD + t(LD)) / 2; diag(LD) <- 1
  b <- numeric(p); b[causal] <- 0.35
  y <- as.numeric(scale(X %*% b + rnorm(400))); Xs <- scale(X)
  bh <- as.numeric(crossprod(Xs, y)) / (400 - 1)
  se <- sqrt((1 - bh^2) / (400 - 2))
  g <- list(LD = LD, n = 400L, variant_ids = paste0("rs", seq_len(p)),
            X = Xs, genotypes = Xs)
  if (withA) g$annotations_matrix <- matrix(rnorm(p * 4), p, 4)
  list(g = g, r = list(z = bh / se, beta_hat = bh, se = se,
                       causal_indices = causal, y = y))
}
build <- function(withA) {
  rs <- list(mkregion(60L, 1L, withA), mkregion(60L, 2L, withA))
  list(genotypes = lapply(rs, `[[`, "g"),
       scenarios = list(list(scenario_id = 1L, S = 1L, phi = 0.2, iter = 1L,
                             p_causal = 1, regions = lapply(rs, `[[`, "r"))))
}

bad <- 0L
for (arm in c("none", "annotated")) {
  out <- run_methods(build(arm == "annotated"), methods = names(MA),
                     method_args = MA, save = FALSE, verbose = FALSE)
  cat(sprintf("\n--- arm = %s ---\n", arm))
  for (m in names(MA)) {
    v  <- out[[m]]
    nf <- as.integer(v$n_failed %||% 0L)
    fb <- sum(vapply(v$results, function(f) isTRUE(f$additional$joint_fallback),
                     logical(1)))
    fin <- sum(vapply(v$results, function(f) all(is.finite(f$pip)), logical(1)))
    n   <- length(v$results)
    good <- nf == 0L && fb == 0L && fin == n
    cat(sprintf("  %-11s failed=%d fallback=%d/%d finite=%d/%d  %s\n",
                m, nf, fb, n, fin, n, if (good) "ok" else "FAIL"))
    if (!good) {
      bad <- bad + 1L
      e <- unique(unlist(lapply(v$results, `[[`, "error")))
      if (length(e)) cat("     error: ", substr(e[1], 1, 200), "\n")
      if (fb > 0L) cat("     fell back: the joint fit errored for these regions\n")
    }
  }
}
if (bad) {
  cat(sprintf("\n%d arm/method combination(s) FAILED - do not submit the array.\n", bad))
  quit(status = 1L)
}
cat("\nAll arms accept the deployed arguments and return finite PIPs.\n")
