#!/bin/bash
# =============================================================================
# scripts/analysis/submit_iter010_reductions.sh
#
# Reduce the surviving PIP tails and credible sets into the small derived
# tables the paper figures read, so only those tables need copying off the
# cluster. One PBS job, six steps, in order.
#
# WHY ON THE CLUSTER. The tails are large (Iteration 004's are 2.2 GB for 45
# files) and the credible sets another 430 MB per vintage. Every figure input
# derived from them is a few MB. Reducing here and copying the reductions turns
# a multi-gigabyte transfer into a handful of small files. It is also real
# compute, so it goes through PBS rather than a login node.
#
# WHAT IT PRODUCES
#   results/iter010_fb_zfix/calibration_bands9.rds   reference, Iteration 010
#   results/iter010_fb_zfix/fdr_thresholds.rds       reference, Iteration 010
#   results/iter010_fb_zfix/calib_fdr_periter.rds    -> fig_calibration, fig_fdr
#   results/iter010_fb_zfix/mass_iter010.rds         -> fig_mass_pair
#   results/iter008_fidelity/native_credible_sets.rds -> fig_cs_native_*
#   results/iter010_fb_zfix/native_credible_sets.rds  -> fig_cs_native_*
#
# WHY THE TWO REFERENCE TABLES COME FIRST. iter004_calib_fdr_periter.R
# validates its rebuilt cell-level estimator against frozen reference tables
# and hard-stops if they do not reproduce exactly. The defaults point at
# Iteration 004's, which hold seven methods and the pre-fix fb_xregion, so
# validating Iteration 010 against them fails by construction. Steps 1 and 2
# build Iteration 010's OWN references from the same tails and L1 table that
# step 3 reads, which is the pairing the check is for. Do not point REF_CAL or
# REF_FDR at another iteration's tables to get past a failure here: a mismatch
# then means the estimator disagrees with the run it is summarising.
#
# Iteration 008's and 009's tails and credible sets under results/ are now the
# ONLY surviving copies - $EPHEMERAL holds just the Iteration 010 tree - so
# this script never writes into those directories except for the one
# native_credible_sets.rds that step 5 adds.
#
#   bash scripts/analysis/submit_iter010_reductions.sh
#   DRY=1 bash scripts/analysis/submit_iter010_reductions.sh   # print, submit nothing
# =============================================================================
set -euo pipefail

PROJECT_ROOT="$(pwd)"
[[ -f scripts/analysis/iter004_calib_fdr_periter.R ]] || {
  echo "ERROR: run from the project root" >&2; exit 1; }

I10="${I10:-results/iter010_fb_zfix}"
I08="${I08:-results/iter008_fidelity}"
LOG_DIR="${LOG_DIR:-${PROJECT_ROOT}/${I10}/logs}"
R_MODULE="${R_MODULE:-R/4.5.2-gfbf-2025b}"
SELECT="${SELECT:-1:ncpus=1:mem=64gb}"
WALL="${WALL:-08:00:00}"

# --- preflight: every input must exist before anything is queued -------------
fail=0
for d in "${I10}/piptail" "${I10}/credsets" "${I08}/piptail" "${I08}/credsets"; do
  if [[ ! -d "$d" ]]; then echo "MISSING dir : $d" >&2; fail=1; continue; fi
  # `|| true` matters: under `set -e` with pipefail a failing find would abort
  # the script before the diagnostic below could be printed.
  n=$( { find "$d" -maxdepth 1 -name '*.rds' 2>/dev/null || true; } | wc -l | tr -d ' ')
  if [[ "$n" -eq 0 ]]; then echo "EMPTY dir   : $d" >&2; fail=1
  else printf "%-34s %s files\n" "$d" "$n"; fi
done
for f in "${I10}/combined_fit_metrics.rds" "${I10}/combined_scenario_metrics.rds" \
         "${I08}/combined_scenario_metrics.rds"; do
  if [[ ! -f "$f" ]]; then echo "MISSING file: $f" >&2; fail=1
  else printf "%-34s %s\n" "$f" "$(du -h "$f" | cut -f1)"; fi
done
[[ "$fail" -eq 0 ]] || { echo >&2; echo "Preflight failed; nothing submitted." >&2; exit 1; }

# --- refuse to overwrite Iteration 004's frozen references ------------------
for f in "${I10}/calibration_bands9.rds" "${I10}/fdr_thresholds.rds"; do
  case "$f" in
    results/iter004/*) echo "ERROR: would overwrite Iteration 004's frozen reference $f" >&2; exit 1;;
  esac
done

mkdir -p "$LOG_DIR"
echo
echo "Iteration 010 tree : ${I10}"
echo "Iteration 008 tree : ${I08}"
echo "Logs               : ${LOG_DIR}"
echo "Resources          : ${SELECT}, ${WALL}"

JOB="$(mktemp -t fmb10red_XXXXXX.sh)"
cat > "$JOB" <<EOF
#!/bin/bash
#PBS -N fmb10reduce
#PBS -l select=${SELECT}
#PBS -l walltime=${WALL}
#PBS -o ${LOG_DIR}/
#PBS -e ${LOG_DIR}/
set -euo pipefail
cd "${PROJECT_ROOT}"
module load ${R_MODULE}
echo "[reduce on \$(hostname)] start \$(date)"

echo "--- 1/6 Iteration 010 calibration bands (reference) ---"
Rscript scripts/analysis/iter004_calibration_bands.R \\
    "${I10}/piptail" "${I10}/combined_fit_metrics.rds" \\
    "${I10}/calibration_bands9.rds"

echo "--- 2/6 Iteration 010 FDR thresholds (reference) ---"
Rscript scripts/analysis/iter004_fdr_thresholds.R \\
    "${I10}/piptail" "${I10}/combined_fit_metrics.rds" \\
    "${I10}/fdr_thresholds.rds"

echo "--- 3/6 Iteration 010 per-iteration calibration and FDR ---"
REF_CAL="${I10}/calibration_bands9.rds" \\
REF_FDR="${I10}/fdr_thresholds.rds" \\
Rscript scripts/analysis/iter004_calib_fdr_periter.R \\
    "${I10}/piptail" "${I10}/combined_fit_metrics.rds" \\
    "${I10}/calib_fdr_periter.rds"

echo "--- 4/6 Iteration 010 posterior mass (fb_xregion) ---"
Rscript scripts/analysis/iter004_mass_extract.R \\
    "${I10}/piptail" "${I10}/combined_fit_metrics.rds" \\
    "${I10}/mass_iter010.rds" fb_xregion

echo "--- 5/6 Iteration 008 native credible sets ---"
Rscript scripts/analysis/iter004_native_credible_sets.R \\
    "${I08}/combined_scenario_metrics.rds" "${I08}/credsets" "${I08}/piptail" \\
    "${I08}/native_credible_sets.rds"

echo "--- 6/6 Iteration 010 native credible sets ---"
Rscript scripts/analysis/iter004_native_credible_sets.R \\
    "${I10}/combined_scenario_metrics.rds" "${I10}/credsets" "${I10}/piptail" \\
    "${I10}/native_credible_sets.rds"

echo "[reduce] done \$(date)"
ls -la ${I10}/calib_fdr_periter.rds ${I10}/mass_iter010.rds \\
       ${I08}/native_credible_sets.rds ${I10}/native_credible_sets.rds
EOF

if [[ -n "${DRY:-}" ]]; then echo; echo "--- DRY: job script ---"; cat "$JOB"; exit 0; fi
ID="$(qsub "$JOB")"
echo
echo "Reduction job: ${ID}"
echo "Watch: qstat -x ${ID}; tail -f ${LOG_DIR}/fmb10reduce.o*"
