#!/bin/bash
# =============================================================================
# scripts/analysis/submit_example_region.sh
#
# Extract the published example region's z-scores and truth for
# fig_example_region.R. One short PBS job - sim.rds holds a whole grid row's
# genotypes, so it is not a login-node read.
#
# WHICH REGION, AND HOW IT WAS IDENTIFIED. The figure in the paper is
# job_004_sparse_anBinary_e8.1_refInsample, scenario 118, region 6: 999
# variants, causal at indices 301, 793 and 794. It was recovered on 2026-12-04
# by scanning results/iter004/piptail for the unique fb_xregion fit whose three
# causal variants carry PIPs rounding to 0.53, 0.90 and 0.95 - the values
# quoted in the results section - and confirmed independently against the
# marginal_z tail, whose PIPs are |z_j| / sum_k |z_k|: the three causal ratios
# come to 0.364, 0.653, 1.000 against the paper's 14.4, 25.8, 39.5 (0.365,
# 0.653, 1.000), with the two strongest adjacent in index as the text says.
#
# WHY THE TRUTH CHECK. $EPHEMERAL now holds only the Iteration 010 tree, which
# is a SUPPLEMENTAL re-run: it regenerated its simulations from
# seed = 1000 + row_idx, so its truth equals Iteration 004's only while the
# grid and the simulation path are unchanged. EXPECT_CAUSAL passes the indices
# read off Iteration 004's own tail, and the extractor hard-fails on any
# mismatch rather than writing a figure input from a different region.
#
#   bash scripts/analysis/submit_example_region.sh
#   DRY=1 bash scripts/analysis/submit_example_region.sh
# =============================================================================
set -euo pipefail

PROJECT_ROOT="$(pwd)"
[[ -f scripts/analysis/extract_example_region.R ]] || {
  echo "ERROR: run from the project root" >&2; exit 1; }

BENCH_ROOT="${BENCH_ROOT:-${EPHEMERAL}/fmbench/results/benchmark}"
JOB="${JOB:-job_004_sparse_anBinary_e8.1_refInsample}"
SC="${SC:-118}"
RG="${RG:-6}"
EXPECT_CAUSAL="${EXPECT_CAUSAL:-301,793,794}"
OUT="${OUT:-${PROJECT_ROOT}/results/iter010_fb_zfix/example_region.rds}"
LOG_DIR="${LOG_DIR:-${PROJECT_ROOT}/results/iter010_fb_zfix/logs}"
R_MODULE="${R_MODULE:-R/4.5.2-gfbf-2025b}"
SELECT="${SELECT:-1:ncpus=1:mem=48gb}"
WALL="${WALL:-01:00:00}"

SIM="${BENCH_ROOT}/${JOB}/sim.rds"
if [[ ! -f "$SIM" ]]; then
  echo "ERROR: no sim.rds at $SIM" >&2
  echo "       Trees present under \$EPHEMERAL:" >&2
  ls -d "${EPHEMERAL}"/fmbench*/results/benchmark 2>/dev/null | sed 's/^/         /' >&2
  exit 1
fi
echo "sim.rds   : $SIM ($(du -h "$SIM" | cut -f1))"
echo "region    : ${JOB} scenario ${SC} region ${RG}"
echo "expect    : causal ${EXPECT_CAUSAL}"
echo "output    : $OUT"

mkdir -p "$LOG_DIR" "$(dirname "$OUT")"
JOBF="$(mktemp -t fmbexreg_XXXXXX.sh)"
cat > "$JOBF" <<EOF
#!/bin/bash
#PBS -N fmbexreg
#PBS -l select=${SELECT}
#PBS -l walltime=${WALL}
#PBS -o ${LOG_DIR}/
#PBS -e ${LOG_DIR}/
set -euo pipefail
cd "${PROJECT_ROOT}"
module load ${R_MODULE}
Rscript scripts/analysis/extract_example_region.R \\
    "${BENCH_ROOT}" "${JOB}" "${SC}" "${RG}" "${OUT}" "${EXPECT_CAUSAL}"
ls -la "${OUT}"
EOF

if [[ -n "${DRY:-}" ]]; then echo; cat "$JOBF"; exit 0; fi
ID="$(qsub "$JOBF")"
echo
echo "Example-region job: ${ID}"
