#!/usr/bin/env Rscript
# =============================================================================
# scripts/hpc/run_benchmark_job.R
#
# Array worker. Run with:
#   Rscript scripts/hpc/run_benchmark_job.R <array_index>
#
# The array is subdivided BY SCENARIO, keeping all regions together in each
# task. A "scenario" is one (S, phi, iter) draw; there are SCENARIOS_PER_ROW
# (= |S| * |phi| * n_iter) of them per grid row, and every scenario contains
# ALL n_regions regions. Splitting by scenario (never by region) is essential:
# methods like SBayesRC, polyfun_ldsc and the cross-fitted-prior candidates
# (plan Idea A / Idea C) POOL annotation + summary-stat information across all
# regions inside run_<method>_scenario_setup(). That pooling only works if a
# task holds the whole region panel. Scenarios, by contrast, are statistically
# independent, so they are the correct unit to parallelise and checkpoint over
# (plan lines: "the shared prior is a single artifact written once per
# scenario"; "you cannot remove specific regions of an iteration").
#
# Each task processes a CONTIGUOUS BLOCK of FMB_SCENARIOS_PER_TASK scenarios
# from ONE row (all from the same sim, so it is simulated/loaded once and
# amortised over the block). With TASKS_PER_ROW = ceil(SCENARIOS_PER_ROW /
# FMB_SCENARIOS_PER_TASK), array_index i (1-based) maps to:
#   row         = ((i - 1) %/% TASKS_PER_ROW) + 1
#   task_in_row = ((i - 1) %%  TASKS_PER_ROW)
#   scenarios   = [task_in_row*chunk + 1 .. min(+chunk, SCENARIOS_PER_ROW)]
# giving nrow(grid) * TASKS_PER_ROW tasks. Iteration 002 (135 rows x 250
# scenarios) at chunk=25 -> 10 tasks/row -> 1350 tasks, each ~10-25 scenarios
# well inside a 72h walltime. chunk=1 recovers one-task-per-scenario (3125 in
# Iteration 001). Every scenario is still checkpointed and skipped on resume, so
# a walltime kill loses only the scenario in flight - which is exactly what
# makes a fat, few-task array safe.
#
# Each invocation:
#   1. Decodes (row, scenario block) from the array index.
#   2. Simulates the row's full region panel once (cached per row in sim.rds).
#   3. For each scenario in the block: runs run_methods on that ONE scenario
#      (all regions -> cross-region pooling intact), evaluates, and saves to
#      <OUTPUT_ROOT>/job_<row>_<label>/scenario_<sc>/ before starting the next.
# =============================================================================

# -----------------------------------------------------------------------------
# Configuration - edit to match your environment
# -----------------------------------------------------------------------------
# THE GRID IS READ ON THE COMPUTE NODE, NOT AT SUBMIT TIME (see line ~411), so
# a hard-coded path makes two concurrent iterations collide: regenerating
# scripts/hpc/params_grid.csv for a second run silently changes the design that
# the FIRST run's still-pending tasks will read, and they simulate the wrong
# rows rather than failing. FMB_PARAMS_CSV lets each submission pin its own
# grid file; submit_benchmark_pbs.sh exports it.
PARAMS_CSV  <- Sys.getenv("FMB_PARAMS_CSV", "scripts/hpc/params_grid.csv")
if (!nzchar(PARAMS_CSV)) PARAMS_CSV <- "scripts/hpc/params_grid.csv"
# OUTPUT_ROOT holds per-task sim/results/evaluation RDS files (~100 MB+
# each). It MUST live on a filesystem with room - on a 1 TB home quota the
# full array overflows and saveRDS() fails with "error writing to
# connection". submit_benchmark_pbs.sh sets FMB_OUTPUT_ROOT to a scratch
# path; the "results/benchmark" fallback is for laptop / small runs only.
OUTPUT_ROOT <- Sys.getenv("FMB_OUTPUT_ROOT", unset = "results/benchmark")
VCF_DIR     <- "data/vcf"          # per-locus benchmark; set to NULL to use
                                    # the bundled chr4 sim1000G example VCF
GENETIC_MAP_DIR <- "data/genetic_maps"

# Methods. Full 15-method benchmark set: 9 Tier-1 (R-only) + 6 Tier-3
# (external binaries via FINEMAP/PAINTOR, and Python via a venv).
# Any missing binary degrades to NA fits without breaking the array.
# All 19 registered methods except caviar, dropped on measured cost
# (enumeration is combinatorial in region size; already too slow at p=150, and
# this grid runs to p=2000).
#
# fb_pooled, fb_xregion, finimom and finemap_inf were ABSENT from this list
# before Iteration 004. fb_pooled and fb_xregion are the cross-region
# joint-prior models - the project's headline contribution - and had to be
# requested through FMB_METHODS to run at all, which is exactly the kind of
# default that silently drops the thing being tested.
# >>> ITERATION 005 ONLY - TEMPORARY (see iteration-005-REVERT.md) <<<
# Iteration 005 fits a reduced set: the annotation-aware methods whose priors
# are linear or log-linear in the annotations, the BEATRICE family whose
# LassoNet is not, and the two annotation-blind controls. Set
# FMB_ITER005_METHODS=1 to select it; unset, the full Iteration 004 set below
# is used unchanged.
ITER005_METHODS <- c(
  "susie", "beatrice",                                    # annotation-blind controls
  "polyfun_oracle", "polyfun_est", "polyfun_ldsc",        # per-SNP prior, linear
  "paintor", "sbayesrc", "funmap",                        # other annotation-aware
  "functional_beatrice", "fb_pooled", "fb_xregion"        # the focus
)
# >>> END ITERATION 005 TEMPORARY BLOCK <<<
# >>> ITERATION 006 ONLY - TEMPORARY (see iteration-006-REVERT.md) <<<
# Iteration 006 fits Iteration 005's set without polyfun_est and fb_pooled - the
# user's decision; both are left out of every LSR figure. Set
# FMB_ITER006_METHODS=1 to select it. It takes precedence over FMB_ITER005_METHODS.
ITER006_METHODS <- setdiff(ITER005_METHODS, c("polyfun_est", "fb_pooled"))
# >>> END ITERATION 006 TEMPORARY BLOCK <<<

METHODS <- c(
  # summary-statistic baselines
  "susie", "susie_inf", "finemap", "finemap_inf", "abf", "marginal_z",
  # sparse / robust.
  # CARMA DROPPED mid-Iteration-004 (2026-08-09) on measured cost: it was 82.2%
  # of total runtime at 26,122 s per scenario against 5,667 s for the other 18
  # methods COMBINED. Its differentiator is LD-discrepancy outlier detection,
  # which an all-in-sample grid cannot exercise at all, so it was paying MCMC at
  # p = 2000 for a capability the design cannot test. Removing it cuts the
  # remaining run from ~3.5 further 72h passes to under one.
  # Scenarios completed before this change DO contain CARMA fits; they are left
  # in place (every other method in them is valid) but CARMA must be EXCLUDED
  # from the analysis - it would otherwise appear in a biased ~28% subset,
  # namely whichever scenarios happened to finish first.
  "finimom", "sparsepro",
  # annotation-informed
  "funmap", "paintor", "polyfun_oracle", "polyfun_est", "polyfun_ldsc",
  "sbayesrc",
  # BEATRICE family: the annotation-blind control, then the two cross-region
  # joint-prior models.
  #
  # `functional_beatrice` - FB fit to one locus at a time - is RETIRED as an arm
  # (2026-11-14, user's decision). Functional BEATRICE IS a cross-region model:
  # the prior head is shared across the loci of a scenario, and that sharing is
  # the method, not an option on top of it. Running the head on a single locus
  # is a degenerate case of the model, not a second method, so reporting it
  # beside fb_xregion presented one model as two.
  #
  # The wrapper and the .FM_REGISTRY entry are KEPT, for three reasons:
  #   1. `run_functional_beatrice_region` is the internal fallback of every
  #      joint arm (R/wrapper_fb_joint.R:304) - on the `none` arm by design,
  #      where it is plain BEATRICE, and on an annotated arm only if the joint
  #      fit errors. Those records are tagged additional$joint_fallback = TRUE
  #      and carried through by scripts/hpc/extract_aux.R:114.
  #   2. METHOD_ARGS$functional_beatrice below still holds the FB base
  #      configuration that every joint arm inherits.
  #   3. The Iteration 002-005 analysis scripts reference the method by name and
  #      must stay runnable against already-collected results.
  # The ITER005/ITER006 sets above are frozen records of what those iterations
  # ran and are deliberately NOT edited.
  "beatrice", "fb_pooled", "fb_xregion"
)

# Supplemental mode: FMB_METHODS="beatrice,sparsepro" re-runs ONLY those
# methods and writes results_supp.rds / evaluation_supp.rds alongside the
# originals, leaving the existing (good) results untouched. Used to re-run
# a method after a wrapper fix without redoing the whole 15-method grid -
# the per-row sim.rds cache means no re-simulation either. collect_results.R
# prefers _supp results for any method present in both.
SUPP_METHODS <- Sys.getenv("FMB_METHODS", unset = "")
IS_SUPP      <- nzchar(SUPP_METHODS)
if (IS_SUPP) {
  METHODS <- trimws(strsplit(SUPP_METHODS, ",")[[1]])
  METHODS <- METHODS[nzchar(METHODS)]
}
OUT_SUFFIX <- if (IS_SUPP) "_supp" else ""

# Tool locations - edit if you move ~/tools to project space.
TOOLS_ROOT <- normalizePath("~/tools", mustWork = FALSE)
PY_VENV    <- file.path(TOOLS_ROOT, "py-venv-runner.sh")

# BEATRICE and Functional BEATRICE both point at the in-repo
# BEATRICE_annot_sparse/ fork. It ships a numpy-2.x-safe calculate_pip and
# accepts --annot None, so it serves as vanilla BEATRICE too. The upstream
# sayangsep/Beatrice-Finemapping repo has a late-training crash under
# numpy>=2 and is intentionally not used.
FB_DIR <- normalizePath("BEATRICE_annot_sparse", mustWork = FALSE)

# ITERATION 005 (TEMPORARY): swap in the reduced set when asked.
if (nzchar(Sys.getenv("FMB_ITER005_METHODS", ""))) {
  METHODS <- ITER005_METHODS
  cat(sprintf("[iter005] reduced method set: %d methods\n", length(METHODS)))
}
# ITERATION 006 (TEMPORARY): Iteration 005's set less polyfun_est and fb_pooled.
if (nzchar(Sys.getenv("FMB_ITER006_METHODS", ""))) {                 # ITER-006 (temp)
  METHODS <- ITER006_METHODS
  cat(sprintf("[iter006] reduced method set: %d methods: %s\n",
              length(METHODS), paste(METHODS, collapse = ", ")))
}                                                                    # ITER-006 (temp)
# >>> ITERATION 007 ONLY - TEMPORARY (see iteration-007-REVERT.md) <<<
# Iteration 007 (LD misspecification) fits the twelve methods the user named. Set
# FMB_ITER007_METHODS=1 to select it. It takes precedence over the 005 and 006 sets.
ITER007_METHODS <- c(
  "susie", "susie_inf", "finemap", "finemap_inf", "finimom", "sparsepro",
  "funmap", "paintor", "polyfun_oracle", "polyfun_ldsc",
  "beatrice", "fb_xregion"
)
if (nzchar(Sys.getenv("FMB_ITER007_METHODS", ""))) {
  METHODS <- ITER007_METHODS
  cat(sprintf("[iter007] reduced method set: %d methods: %s\n",
              length(METHODS), paste(METHODS, collapse = ", ")))
}
# >>> END ITERATION 007 TEMPORARY BLOCK <<<

METHOD_ARGS <- list(
  susie               = list(L = 10, coverage = 0.95),
  susie_inf           = list(L = 10),
  abf                 = list(prior_variance = 0.04),
  # num.causal = 10 matches CARMA's own default AND the grid's maximum S;
  # an earlier value of 5 would have under-modelled every S=10 scenario.
  carma               = list(num.causal = 10),
  marginal_z          = list(coverage = 0.95),
  polyfun_oracle      = list(L = 10),
  polyfun_est         = list(L = 10),
  polyfun_ldsc        = list(L = 10),
  sbayesrc            = list(n_iter = 300L, burn_in = 150L,
                             gamma_update_every = 10L),
  finemap             = list(finemap_path = file.path(TOOLS_ROOT,
                                "finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64"),
                             n_causal = 5, n_iter = 100000,
                             prior_std = 0.05, coverage = 0.95),
  paintor             = list(paintor_path = file.path(TOOLS_ROOT,
                                "PAINTOR_V3.0/PAINTOR"),
                             max_causal = 2, mcmc = FALSE, coverage = 0.95),
  # BEATRICE / FB, Iteration 004.
  #
  # max_iter RAISED 1500 -> 2000. The Optuna study fb_insample_v2 ran every trial
  # at 2000, so the hyperparameters adopted below are optimal FOR 2000; running
  # them at 1500 would judge the configuration under a different model. Both
  # BEATRICE and FB use 2000 so the family comparison is at equal compute.
  #
  # functional_beatrice values are study fb_insample_v2 trial #401, chosen from
  # 962 completed trials as the highest-AP configuration among those reaching a
  # defensible mass ratio. On the tuning simulation it gave:
  #   AP 0.7702 | mass ratio 1.73 | hi-PIP reliability 1.00 | FDR@0.95 0.0000
  #   ece_hi 0.244
  # against the Pareto front's best-AP point (AP 0.8109) which carried mass
  # ratio 8.62 and reliability 0.90. We take the 5% AP loss for a 5x reduction
  # in posterior-mass inflation and zero incorrect high-PIP calls.
  # hierarchy_M and lambda_l1 were HELD FIXED during that search (v1 fANOVA put
  # them at 0.002 and 0.001 of AP variance); their values are carried through.
  #
  # sparse_concrete is a LIKELIHOOD TRUNCATION, not a prior: it is the working
  # set retained per Monte Carlo configuration, so it trades bias for cost. The
  # study's sweep showed AP saturating by ~40 (0.7941 best at [40,60) vs 0.8109
  # at the [240,300) ceiling, and only +0.012 on the median), so 51 is on the
  # flat part of that curve. Both methods use the same value.
  # BEATRICE takes the SAME n_caus, sigma_sq, sparse_concrete, max_iter, gamma
  # and gamma_key as FB.
  # The two share a likelihood, a variational family and the meaning of these
  # parameters, and differ only in the prior: BEATRICE fixes p0 = 1/p uniform,
  # FB learns p0 = G(v; psi) from annotations. Holding everything else equal
  # makes any FB-over-BEATRICE gap attributable to the annotation prior rather
  # than to one arm being tuned and the other not.
  # Caveat to state in the paper: these values were selected against FB's
  # objective, so they may be suboptimal for BEATRICE and could understate it.
  # The alternative - BEATRICE at its published defaults - confounds the prior
  # with the tuning, which is the worse of the two problems for an ablation.
  # Hyperparameters below are candidate s400 of the post-z-fix search, selected
  # 2026-11-29 by scripts/tuning/select_fb_config.py: it maximises the worst
  # SPARSE cell's AP (0.671 against the previous config's 0.628) subject to a
  # feasible sparse mass and no sparse_inf regression. It improves the previous
  # config on sparse AP (0.792 -> 0.795), sparse FDR@.95 (0.023 -> 0.014),
  # sparse_inf AP (0.418 -> 0.439) and sparse_inf worst-cell FDR (0.860 ->
  # 0.822) as well. gamma and gamma_key are TUNED values: before this they were
  # absent here and every run silently used the python defaults 0.1 / 0.2.
  beatrice            = list(beatrice_dir = FB_DIR,
                             python = PY_VENV, max_iter = 2000, n_caus = 9,
                             sigma_sq = 0.07612524744363866,
                             gamma_coverage = 0.95,
                             sparse_concrete = 20,
                             gamma = 0.06249756436559903,
                             gamma_key = 0.09185713974666732),
  functional_beatrice = list(beatrice_dir = FB_DIR,
                             python = PY_VENV, max_iter = 2000, n_caus = 9,
                             sigma_sq = 0.07612524744363866,
                             gamma_coverage = 0.95,
                             sparse_concrete = 20,
                             prior_regularisation = 0.8038180994579655,
                             lambda_l1 = 0.28362249427122,
                             hierarchy_M = 31.7543967020142,
                             gamma = 0.06249756436559903,
                             gamma_key = 0.09185713974666732),
  sparsepro           = list(sparsepro_dir = file.path(TOOLS_ROOT, "SparsePro"),
                             python = PY_VENV, cthres = 0.95),
  funmap              = list(python = PY_VENV, max_iter = 100, tol = 5e-5)
)

# --- Iteration 003: cross-region JOINT prior models --------------------------
# (The manual FB/BEATRICE hyperparameter-variant methods were removed - a
# hand-picked knob grid is the wrong tool for tuning; use a principled search
# such as Optuna in a dedicated study instead. Only the joint-prior models remain.)
# The FB base configuration. It is keyed `functional_beatrice` because that is
# the wrapper the fallback path calls, but it is no longer a deployed arm (see
# the METHODS note above): read it as "the FB hyperparameters", which the joint
# arms inherit below.
.FBv <- METHOD_ARGS$functional_beatrice
# Same FB base args (beatrice_dir, python, max_iter, n_caus, ...). The joint
# training is driven by each method's scenario_setup hook (run_fb_*_scenario_setup
# in R/wrapper_fb_joint.R), which invokes BEATRICE_annot_sparse/beatrice_joint.py
# once per scenario. fb_pooled = shared logistic head (idea #1); fb_xregion =
# shared LassoNet head (idea #2). On the `none` arm they fall back to plain FB.
# prior_mass anchors sum(p_0) per region, i.e. the prior EXPECTED NUMBER OF
# CAUSAL VARIANTS in a locus. It exists because that number was unidentified.
# Under the independent-Bernoulli configuration prior that `abf` implements,
# sum_j PIP_j = E[|gamma| | z], so sum_j p0_j sets the scale of every PIP.
# Published BEATRICE fixes p0_j = 1/m (Beatrice-Finemapping trainer.py:386), so
# its sum is exactly 1. LassoNetPrior instead emits p0_j = sigmoid(theta'a_j +
# h(a_j)), which takes the prior's SHAPE from annotations - the point of the
# method - but leaves its total to whatever training drifts to: measured 498.5
# at initialisation, and the only loss term touching it,
# lambda_reg * sum(p_0**2), pulls toward 0 rather than toward anything
# calibrated. Posterior mass on the v4 tuning grid ran 2.06-35.26.
#
# With the anchor, p0_j = M * softmax(logit)_j, so the head redistributes a
# fixed budget M instead of choosing it - annotations say WHERE, not HOW MANY -
# and a flat logit gives p0_j = M/m, which at M = 1 is published BEATRICE
# exactly. See docs/autoresearch/hyperparameter-tuning.md.
#
# TUNED VALUE, 2026-11-29. The provisional 3 came from a 2-region local sparse
# grid run BEFORE the RSS z-scale fix (joint_trainer.rss_rescale_z); that fix
# changed the likelihood, so its justification no longer holds. 1.90995 is
# candidate s400 of the post-fix search on the full 27-cell grid.
#
# prior_mass turns out to be nearly INERT post-fix, which is worth knowing
# before anyone tunes it again. A line search over four front points (jobs
# 3035907-3035912) moved M by 36-55% and moved posterior mass by at most 7%:
# the elasticity d log(mass) / d log(M) is 0.02-0.16, and worst-cell sparse AP
# moved by at most 0.027 across M in [0.7, 2.7]. Under sparse_inf the mass is
# likelihood-driven - the polygenic background supplies real signal that no
# prior budget argues away - so sum_j PIP_j = E[|gamma| | z] governed by
# sum_j p0_j = M describes the PRIOR only. The anchor still matters because it
# makes the scale identified at all (unanchored, posterior mass ran 2.06-35.26
# on the v4 grid); it is simply not a usable lever on calibration.
.FBj <- modifyList(.FBv, list(prior_mass = 1.9099459067836553))
# Applied to EVERY joint arm, not just fb_xregion. fb_pooled's LinearPrior has
# the same unanchored sigmoid scale, and the lambda_l1 sweep arms are
# fb_xregion variants - anchoring only some of them would confound the
# head comparison and the sweep with the anchor.
METHOD_ARGS$fb_pooled         <- .FBj
METHOD_ARGS$fb_xregion        <- .FBj
# The lambda_l1 sweep's arms. Every LassoNet head is single-logit now (the
# two-logit head was removed), so these differ from fb_xregion only in
# lambda_l1: fb_xregion_id carries the production value from .FBv and is
# identical to fb_xregion; the others bracket it. NB the production value moved
# from 0.1223 to 0.28363 at the 2026-11-29 retune, so the sweep's own earlier
# finding (best AP at 0.12-0.25) was measured around the OLD production point
# and under the pre-z-fix likelihood; re-read it before quoting.
METHOD_ARGS$fb_xregion_id     <- .FBj                                 # 0.28363
METHOD_ARGS$fb_xregion_id_l03 <- modifyList(.FBj, list(lambda_l1 = 0.03))
METHOD_ARGS$fb_xregion_id_l06 <- modifyList(.FBj, list(lambda_l1 = 0.06))
# 0.1223 was the production value the PUBLISHED sweep was centred on. Once
# fb_xregion_id moved to 0.28363 that point stopped being represented at all, so
# a re-run would have silently dropped the arm the supplement's figures are read
# against. Carried as an explicit arm so the post-fix sweep spans the published
# seven values AND the new production point (user's choice, 2026-12-03).
METHOD_ARGS$fb_xregion_id_l1223 <- modifyList(.FBj, list(lambda_l1 = 0.1223))
METHOD_ARGS$fb_xregion_id_l25 <- modifyList(.FBj, list(lambda_l1 = 0.25))
METHOD_ARGS$fb_xregion_id_l50  <- modifyList(.FBj, list(lambda_l1 = 0.5))
METHOD_ARGS$fb_xregion_id_l100 <- modifyList(.FBj, list(lambda_l1 = 1.0))
METHOD_ARGS$fb_xregion_id_l200 <- modifyList(.FBj, list(lambda_l1 = 2.0))
# The anchor lives in joint_trainer.py, so it covers every path that is now
# deployed. The single-region trainer_annot.py has the identical defect and is
# still unanchored - and it also lacks the RSS z rescaling, which exists only
# in joint_trainer.py.
#
# CORRECTION (2026-11-30). This note used to say the per-region fallback was
# "harmless on the `none` arm, where there are no annotations and the prior is
# BEATRICE's uniform p0 = 1/m". That was wrong twice over. It was not harmless:
# the fallback ran a likelihood WITHOUT the z fix, so the unannotated cell was
# reported on different model assumptions from every other FB cell. And from
# eec822a (2026-11-14) it did not run at all - run_functional_beatrice()'s
# signature ends at hierarchy_M with no `...`, so prior_mass reached it as an
# unused argument and every `none`-arm fit returned all-NA pip. A canary caught
# it at 500/500 before any production array; no collected result is affected,
# since iteration 009 predates eec822a.
#
# The `none` arm now runs the JOINT path on an intercept-only annotation matrix
# (R/wrapper_fb_joint.R), so every FB cell shares one code path and one
# likelihood. The fallback is therefore reached only on a joint-fit error. Such records are tagged
# joint_fallback = TRUE, so check that tag is absent before quoting an FB
# number; if the error path ever fires at a non-trivial rate, anchor
# trainer_annot.py rather than treating the fallback as comparable.

# --- Iteration 004: additional summary-statistic methods ---------------------
# CARMA is registered in .FM_REGISTRY already but has never been installed, so
# it produced 100% NA in Iterations 001-003. Install it (see
# docs/autoresearch/adding-methods.md) before including it in FMB_METHODS.
# CAVIAR: enumeration is combinatorial in max_causal, so 2-3 is the practical
# ceiling for p up to 1000.
METHOD_ARGS$caviar      <- list(caviar_path = file.path(TOOLS_ROOT, "caviar/CAVIAR-C++/CAVIAR"),
                                max_causal = 2L, rho = 0.95)
# FiniMOM: insample_ld is auto-detected per region from the presence of X_ref,
# so it is deliberately NOT set here.
METHOD_ARGS$finimom     <- list(maxsize = 10L, niter = 12500L, burnin = 2500L,
                                cs_level = 0.95)
METHOD_ARGS$finemap_inf <- list(finemap_inf_dir = file.path(TOOLS_ROOT, "fine-mapping-inf"),
                                python = PY_VENV, num_sparse_effects = 10L,
                                coverage = 0.95, purity = 0.5)

# -----------------------------------------------------------------------------
# Parse array index
# -----------------------------------------------------------------------------
args      <- commandArgs(trailingOnly = TRUE)
array_idx <- suppressWarnings(as.integer(args[1]))
if (is.na(array_idx) || array_idx < 1L) {
  stop("Usage: Rscript scripts/hpc/run_benchmark_job.R <array_index>")
}

# -----------------------------------------------------------------------------
# Load the package
# -----------------------------------------------------------------------------
ok <- requireNamespace("fmbenchmark", quietly = TRUE)
if (!ok) {
  if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) {
    pkgload::load_all(quiet = TRUE)
  } else {
    stop("fmbenchmark is not installed. Run from the project root after:\n",
         "  R -e 'renv::restore(); install.packages(\".\", repos = NULL, type = \"source\")'")
  }
} else {
  library(fmbenchmark)
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

# -----------------------------------------------------------------------------
# Read grid + decode this task's (row, scenario)
# -----------------------------------------------------------------------------
if (!file.exists(PARAMS_CSV)) {
  stop("params_grid.csv not found at ", PARAMS_CSV,
       ". Run: Rscript scripts/hpc/generate_params_grid.R")
}
grid <- read.csv(PARAMS_CSV, stringsAsFactors = FALSE)

# Scenarios per row = |S| * |phi| * n_iter, identical for every row. Derive it
# from the grid so the decode and the submit-side array size always agree.
scenarios_for_row <- function(r) {
  length(strsplit(r$S_values,   "\\|")[[1]]) *
  length(strsplit(r$phi_values, "\\|")[[1]]) *
  as.integer(r$n_iter)
}
per_row <- vapply(seq_len(nrow(grid)),
                  function(i) scenarios_for_row(grid[i, ]), integer(1))
if (length(unique(per_row)) != 1L) {
  stop("All grid rows must yield the same scenario count for the scenario-split array.")
}
SCENARIOS_PER_ROW <- per_row[1]

# Scenario chunking. Each array task processes a CONTIGUOUS BLOCK of
# SCENARIOS_PER_TASK scenarios from ONE row, so it simulates/loads that row's
# sim.rds just once and amortises it over the whole block. Every scenario is
# still checkpointed individually (its own scenario_<sc>/evaluation.rds) and
# skipped on resume, so a walltime kill costs at most the single scenario in
# flight - the guarantee that lets us pack many scenarios per task and raise
# walltime rather than run 33,750 one-scenario tasks past the array cap. The
# worker and submit script MUST agree on this value: the submit script exports
# FMB_SCENARIOS_PER_TASK into the job. Set to 1 to recover one-task-per-scenario.
SCENARIOS_PER_TASK <- suppressWarnings(as.integer(
  Sys.getenv("FMB_SCENARIOS_PER_TASK", unset = "25")))
if (is.na(SCENARIOS_PER_TASK) || SCENARIOS_PER_TASK < 1L) SCENARIOS_PER_TASK <- 1L
SCENARIOS_PER_TASK <- min(SCENARIOS_PER_TASK, SCENARIOS_PER_ROW)
TASKS_PER_ROW <- as.integer(ceiling(SCENARIOS_PER_ROW / SCENARIOS_PER_TASK))
n_tasks <- nrow(grid) * TASKS_PER_ROW
if (array_idx > n_tasks) {
  stop(sprintf("array_index %d past end (%d rows x %d tasks/row = %d tasks)",
               array_idx, nrow(grid), TASKS_PER_ROW, n_tasks))
}
row_idx        <- ((array_idx - 1L) %/% TASKS_PER_ROW) + 1L
task_in_row    <-  (array_idx - 1L) %%  TASKS_PER_ROW           # 0-based
scenario_start <- task_in_row * SCENARIOS_PER_TASK + 1L
scenario_end   <- min(scenario_start + SCENARIOS_PER_TASK - 1L, SCENARIOS_PER_ROW)
scenario_ids   <- scenario_start:scenario_end

job <- as.list(grid[row_idx, ])

S_vec          <- as.integer(strsplit(job$S_values,          "\\|")[[1]])
phi_vec        <- as.numeric(strsplit(job$phi_values,        "\\|")[[1]])
p_vec          <- as.integer(strsplit(job$p_values,          "\\|")[[1]])
enrichment_vec <- as.numeric(strsplit(job$enrichment_values, "\\|")[[1]])

# job_<row>/ holds the shared per-row sim.rds; each scenario_<sc>/ holds one
# scenario's results. This task owns scenarios scenario_start..scenario_end.
job_dir <- file.path(OUTPUT_ROOT, sprintf("job_%03d_%s", job$job_id, job$label))
dir.create(job_dir, recursive = TRUE, showWarnings = FALSE)

cat("=====================================================================\n")
cat(sprintf("Task %d  ->  row %d (%s), scenarios %d-%d of %d  (chunk=%d)\n",
            array_idx, row_idx, job$label, scenario_start, scenario_end,
            SCENARIOS_PER_ROW, SCENARIOS_PER_TASK))
cat("=====================================================================\n")
cat(sprintf("Started:  %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(sprintf("Out dir:  %s\n", job_dir))
cat(sprintf("Model:    %s%s\n", job$model,
            if (identical(job$model, "sparse_inf") &&
                !is.na(job$p_causal)) sprintf("  p_causal=%g", job$p_causal) else ""))
cat(sprintf("Regions:  %d  (p = %s)\n", job$n_regions, paste(p_vec, collapse = ",")))
cat(sprintf("Annot:    %s%s\n", job$annotation_type,
            if (job$annotation_type != "none")
              sprintf("  (%s tracks, corr=%s, enrich_fold=%s)", job$n_annotations,
                      if (is.na(job$annotation_correlation)) "NA"
                      else format(job$annotation_correlation, nsmall = 2),
                      if (is.null(job$enrichment_fold) || is.na(job$enrichment_fold)) "NA"
                      else format(job$enrichment_fold)) else ""))
cat(sprintf("LD:       %s\n",
            if (is.null(job$n_ref) || is.na(job$n_ref)) "in-sample (perfect)"
            else sprintf("reference panel n_ref=%d", as.integer(job$n_ref))))
cat(sprintf("Methods:  %s\n", paste(METHODS, collapse = ", ")))
if (IS_SUPP) cat(sprintf("SUPPLEMENTAL run: methods = %s -> evaluation%s.rds\n",
                         paste(METHODS, collapse = ", "), OUT_SUFFIX))
cat("\n")

# Scenario-level resume. Determine which of this task's scenarios still need
# doing BEFORE touching the sim: if the whole block is already checkpointed we
# can exit without paying the (1-3h) simulation/load cost.
scenario_eval_file <- function(sc)
  file.path(job_dir, sprintf("scenario_%03d", sc),
            paste0("evaluation", OUT_SUFFIX, ".rds"))
todo <- scenario_ids[!vapply(scenario_ids,
                             function(sc) file.exists(scenario_eval_file(sc)),
                             logical(1))]
if (length(todo) == 0L) {
  cat(sprintf("All %d scenarios (%d-%d) already complete. Nothing to do.\n",
              length(scenario_ids), scenario_start, scenario_end))
  quit(save = "no", status = 0)
}
cat(sprintf("Scenarios to run this task: %d of %d (rest already checkpointed)\n\n",
            length(todo), length(scenario_ids)))

# -----------------------------------------------------------------------------
# Pipeline
# -----------------------------------------------------------------------------
t0 <- Sys.time()

# --- [1/3] Simulate the row's FULL region panel (cached per row) ------------
# All scenarios of a row share the same genotypes + the same deterministic
# per-scenario phenotypes (seed = 1000 + row). Simulating the whole row and
# then subsetting to one scenario keeps the region panel intact for pooling.
# The sim.rds is shared across all of the row's tasks; the atomic write
# (tmp + rename) makes concurrent first-run writers safe, and resubmits skip
# re-simulation entirely.
sim_file <- file.path(job_dir, "sim.rds")
if (file.exists(sim_file)) {
  cat("[1/3] loading cached row sim.rds\n")
  sim <- readRDS(sim_file)
} else {
  cat("[1/3] simulating row region panel ... ")

  p_causal_arg <- if (identical(job$model, "sparse_inf") &&
                      !is.null(job$p_causal) && !is.na(job$p_causal))
    as.numeric(job$p_causal) else NULL
  annotation_corr_arg <- if (!is.null(job$annotation_correlation) &&
                             !is.na(job$annotation_correlation))
    as.numeric(job$annotation_correlation) else 0
  # n_ref: LD reference-panel size. Absent column or NA -> NULL (in-sample LD),
  # preserving Iteration 001 behaviour. Integer -> methods receive cor(X_ref).
  n_ref_arg <- if (!is.null(job$n_ref) && !is.na(job$n_ref))
    as.integer(job$n_ref) else NULL

  sim_args <- list(
    n_regions              = as.integer(job$n_regions),
    n                      = as.integer(job$n),
    p                      = p_vec,
    n_iter                 = as.integer(job$n_iter),
    S                      = S_vec,
    phi                    = phi_vec,
    model                  = job$model,
    annotations            = job$annotation_type,
    n_annotations          = if (is.null(job$n_annotations) ||
                                 is.na(job$n_annotations)) 0L
                             else as.integer(job$n_annotations),
    enrichment             = if (identical(job$annotation_type, "none")) NULL
                             else enrichment_vec,
    annotation_correlation = annotation_corr_arg,
    vcf_dir                = if (is.null(VCF_DIR) || !nzchar(VCF_DIR)) NULL else VCF_DIR,
    genetic_map_dir        = GENETIC_MAP_DIR,
    seed                   = 1000L + row_idx,
    save                   = FALSE,
    verbose                = FALSE
  )
  if (!is.null(p_causal_arg)) sim_args$p_causal <- p_causal_arg
  if (!is.null(n_ref_arg))    sim_args$n_ref    <- n_ref_arg

  # >>> ITERATION 005 ONLY - TEMPORARY (see iteration-005-REVERT.md) <<<
  # Grids that carry a `relationship` column route causal selection through the
  # alternative annotation->causality forms. Iteration 004's grid has no such
  # column, so this block is inert there and that iteration is unaffected.
  if (!is.null(job$relationship) && !is.na(job$relationship) &&
      nzchar(as.character(job$relationship))) {
    sim_args$relationship <- as.character(job$relationship)
    if (!is.null(job$n_informative) && !is.na(job$n_informative))
      sim_args$n_informative <- as.integer(job$n_informative)
    # The null arm still simulates annotations and hands them to every method;
    # they simply never enter selection. Pass a neutral enrichment vector rather
    # than NA so nothing downstream has to special-case a missing value.
    if (identical(sim_args$relationship, "null"))
      sim_args$enrichment <- rep(1, max(1L, as.integer(job$n_annotations)))
    cat(sprintf("[iter005] relationship=%s  informative=%s\n",
                sim_args$relationship,
                sim_args$n_informative %||% "default"))
  }
  # >>> END ITERATION 005 TEMPORARY BLOCK <<<

  # The loaded fmbenchmark may be an INSTALLED build older than the source tree:
  # the loader above prefers library(fmbenchmark) whenever the package is
  # installed, so a `git pull` touching R/ does not reach the node until it is
  # reinstalled. Array 3895282 lost all 240 tasks here - the source had gained
  # `relationship` and `n_informative`, the installed build had not, and every
  # task ran to this line before dying on "unused argument". Name the mismatch
  # instead of letting do.call report it as an anonymous-closure error.
  unknown_args <- setdiff(names(sim_args), names(formals(run_simulation)))
  if (length(unknown_args)) {
    stop("the loaded fmbenchmark does not accept: ",
         paste(unknown_args, collapse = ", "),
         "\n  loaded from: ", dirname(getNamespaceInfo("fmbenchmark", "path")),
         "\n  This is a STALE INSTALL - the source tree has these arguments but",
         "\n  the installed build does not. Reinstall from the project root:",
         "\n    R -e 'install.packages(\".\", repos = NULL, type = \"source\")'",
         call. = FALSE)
  }
  sim <- do.call(run_simulation, sim_args)

  tmp <- paste0(sim_file, ".tmp.", Sys.getpid())
  saveRDS(sim, tmp)
  file.rename(tmp, sim_file)   # atomic on the same filesystem
  cat(sprintf("done (%.1f min)\n", as.numeric(Sys.time() - t0, units = "mins")))
}

n_sc_total <- length(sim$scenarios)
if (scenario_end > n_sc_total) {
  stop(sprintf("scenario_end %d exceeds simulated scenarios %d",
               scenario_end, n_sc_total))
}

# --- [2/3 + 3/3] Loop over this task's scenarios, checkpointing each ---------
# For each scenario: keep every region (sim$genotypes) and just that one
# scenario, so scenario_setup pools across the full region panel as designed.
# evaluate_methods() maps fits back via scenario_id used as a LIST INDEX
# (simulation$scenarios[[f$scenario_id]]); after subsetting the single scenario
# sits at position 1, so its scenario_id must be reset to 1. The true scenario
# index is preserved in the scenario_<sc> dir name and params.json. Each
# scenario is saved before the next begins, so a walltime kill only loses the
# scenario in flight and a resubmit resumes at `todo`.
n_done <- 0L
for (scenario_idx in todo) {
  scenario_dir <- file.path(job_dir, sprintf("scenario_%03d", scenario_idx))
  dir.create(scenario_dir, recursive = TRUE, showWarnings = FALSE)
  evaluation_file <- file.path(scenario_dir, paste0("evaluation", OUT_SUFFIX, ".rds"))
  results_file    <- file.path(scenario_dir, paste0("results",    OUT_SUFFIX, ".rds"))
  # Re-check just before the work: a resubmit that overlaps could have filled it.
  if (file.exists(evaluation_file)) {
    cat(sprintf("  scenario %d already complete; skip\n", scenario_idx)); next
  }

  ts   <- Sys.time()
  mini <- sim
  mini$scenarios <- sim$scenarios[scenario_idx]   # length-1 list
  mini$scenarios[[1]]$scenario_id <- 1L
  sc_meta <- sim$scenarios[[scenario_idx]]
  cat(sprintf("[scenario %d/%d] S=%s phi=%s iter=%s  x %d regions x %d methods\n",
              scenario_idx, SCENARIOS_PER_ROW, sc_meta$S %||% "?", sc_meta$phi %||% "?",
              sc_meta$iter %||% "?", job$n_regions, length(METHODS)))

  results <- run_methods(mini, methods = METHODS,
                         method_args = METHOD_ARGS[intersect(names(METHOD_ARGS), METHODS)],
                         save = FALSE, verbose = FALSE)
  saveRDS(results, results_file)
  for (m in METHODS) {
    cat(sprintf("       %-20s n_fits=%d  failed=%d\n",
                m, results[[m]]$n_total %||% 0L, results[[m]]$n_failed %||% 0L))
  }

  # Wrapped so a structural hiccup can't discard the expensive method compute -
  # results.rds is already on disk and collect_results.R can re-evaluate.
  evaluation <- tryCatch(
    evaluate_methods(mini, results, save = FALSE, verbose = FALSE),
    error = function(e) {
      cat(sprintf("  evaluate_methods failed: %s\n", conditionMessage(e)))
      cat("  results.rds is saved; collect_results.R can evaluate later.\n")
      NULL
    }
  )
  if (!is.null(evaluation)) {
    saveRDS(evaluation, evaluation_file)
    meta <- list(
      array_index = array_idx,
      job_id      = job$job_id,
      label       = job$label,
      scenario    = scenario_idx,
      methods     = METHODS,
      seed        = 1000L + row_idx,
      vcf_dir     = VCF_DIR,
      runtime_sec = as.numeric(Sys.time() - ts, units = "secs"),
      R_version   = R.version.string,
      finished_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    )
    jsonlite::write_json(meta, file.path(scenario_dir, "params.json"),
                         auto_unbox = TRUE, pretty = TRUE, null = "null")
    n_done <- n_done + 1L
    cat(sprintf("  [done] scenario %d in %.1f min  (%d/%d this task)\n",
                scenario_idx, as.numeric(Sys.time() - ts, units = "mins"),
                n_done, length(todo)))
  }
}
cat(sprintf("\n[task complete] %d scenario(s) evaluated in %.1f min total. Output: %s\n",
            n_done, as.numeric(Sys.time() - t0, units = "mins"), job_dir))
