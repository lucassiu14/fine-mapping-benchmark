#!/bin/bash
# =============================================================================
# scripts/analysis/rebuild_iter010_paper_figures.sh
#
# Rebuild the six paper figures that depend on the PIP tails, credible sets or
# a region's z-scores, each method taken from the vintage that is current FOR
# THAT METHOD. Run after submit_iter010_reductions.sh and
# submit_example_region.sh have completed and their outputs are copied down.
#
# THE VINTAGE RULE, which is the whole point of this script:
#   susie, finemap_inf, beatrice   Iteration 004  (unchanged since)
#   polyfun_ldsc, polyfun_oracle,
#   sbayesrc                       Iteration 008  (rewritten to the papers)
#   fb_xregion                     Iteration 010  (post RSS z-scale fix)
#
# results/iter004/{piptail,credsets} were extracted before the supplemental
# -source argument existed, so they hold the SUPERSEDED comparators and the
# pre-fix fb_xregion. They are correct ONLY for the first three methods.
#
# BEATRICE IS DELIBERATELY NOT TAKEN FROM ITERATION 010. That run refitted it
# under hyperparameters selected for Functional BEATRICE, which damaged it
# (sparse-annotated FDR@0.95 0.0066 -> 0.254) and is not a baseline. The
# reported baseline is Iteration 004's own-config BEATRICE. Every overlay below
# is therefore restricted with "#<methods>", and fig_cal_fdr.R independently
# takes only fb_xregion from its P9 argument.
#
#   bash scripts/analysis/rebuild_iter010_paper_figures.sh
#   OUT=/some/dir bash scripts/analysis/rebuild_iter010_paper_figures.sh
# =============================================================================
set -euo pipefail

REPO="${REPO:-$HOME/Documents/StatML/fine-mapping-benchmark}"
DRAFTS="${DRAFTS:-$HOME/Downloads/FB_xregion_Bioinformatics/drafts}"
MERGED="${MERGED:-$REPO/results/iter010_merged}"
I08="${I08:-$REPO/results/iter008_fidelity}"
I10="${I10:-$REPO/results/iter010_fb_zfix}"
OUT="${OUT:-$MERGED/figures}"

export LSR_PALETTE="${LSR_PALETTE:-$REPO/scripts/analysis/lsr_palette.R}"

L3="$MERGED/combined_scenario_metrics_with_power.rds"
P4="$REPO/results/iter004/calib_fdr_periter.rds"
P8="$DRAFTS/periter_iter008.rds"
P9="$I10/calib_fdr_periter.rds"
M4="$DRAFTS/mass_iter004.rds"
M8="$DRAFTS/mass_iter008.rds"
M10="$I10/mass_iter010.rds"
N4="$REPO/results/iter004/native_credible_sets.rds"
N8="$I08/native_credible_sets.rds"
N10="$I10/native_credible_sets.rds"
EX="$I10/example_region.rds"

JOB="${JOB:-job_004_sparse_anBinary_e8.1_refInsample}"
SC="${SC:-118}"; RG="${RG:-6}"
export TAIL_004="${TAIL_004:-$REPO/results/iter004/piptail}"
export TAIL_008="${TAIL_008:-$I08/piptail}"
export TAIL_010="${TAIL_010:-$I10/piptail}"

# --- preflight ---------------------------------------------------------------
fail=0
for f in "$LSR_PALETTE" "$L3" "$P4" "$P8" "$P9" "$M4" "$M8" "$M10" \
         "$N4" "$N8" "$N10" "$EX"; do
  if [[ -f "$f" ]]; then printf "  ok   %s\n" "${f#$HOME/}"
  else printf "  MISS %s\n" "${f#$HOME/}"; fail=1; fi
done
for d in "$TAIL_004" "$TAIL_008" "$TAIL_010"; do
  t="$d/piptail_${JOB}.rds"
  if [[ -f "$t" ]]; then printf "  ok   %s\n" "${t#$HOME/}"
  else printf "  MISS %s\n" "${t#$HOME/}"; fail=1; fi
done
[[ "$fail" -eq 0 ]] || { echo; echo "Inputs missing; nothing rebuilt." >&2; exit 1; }

mkdir -p "$OUT"
# Run from the REPO root, not from $DRAFTS. The repo is an renv project, and
# only its library holds a working ggplot2 (4.0.2); the user library's copy
# segfaults in dyn.load while loading a compiled dependency, which kills the
# Rscript outright rather than erroring. Every path passed below is absolute,
# so the working directory only decides which R library is used.
cd "$REPO"
echo
echo "=== fig_calibration, fig_fdr (P9 = Iteration 010) ==="
Rscript "$DRAFTS/fig_cal_fdr.R" "$OUT" "$P4" "$P8" "$P9"

echo
echo "=== fig_mass_pair ==="
Rscript "$DRAFTS/fig_mass_pair.R" "$OUT/fig_mass_pair.pdf" "$M4" \
    "$M8#polyfun_ldsc,polyfun_oracle,sbayesrc" "$M10#fb_xregion"

echo
echo "=== fig_coverage, fig_power, fig_cs_native_coverage, fig_cs_native_power ==="
Rscript "$DRAFTS/fig_cs_sets.R" "$OUT" "$L3" "$N4" \
    "$N8#polyfun_ldsc,polyfun_oracle,sbayesrc" "$N10#fb_xregion"

echo
echo "=== fig_example_region ($JOB sc $SC rg $RG) ==="
Rscript "$DRAFTS/fig_example_region.R" "$OUT/fig_example_region.pdf" "$EX" "$JOB" "$SC" "$RG"

echo
echo "Wrote to $OUT:"
ls -la "$OUT"/*.pdf
