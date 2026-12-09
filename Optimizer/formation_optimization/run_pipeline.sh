#!/usr/bin/env bash
# The inputs for a run live in Optimizer/run_pipeline.py. Use that file.
# This shell script is the same three stages, driven by environment variables.
#
# Full formation-design pipeline for one chief:
#   1. multi-start BO screen (analytic J2 ROE model)      -> bayes_opt_roe.py
#   2. Orekit local refine of the best screen design        -> refine_roe_local.py
#   3. multi-day Orekit relative RTN of the refined design  -> plot_refine_diagnostics.py
# Outputs go to figures/, logs to logs/, wall times to figures/<run>_timing.json.
#
# Usage: run_pipeline.sh [CONSTELLATION ...]          (default: MUOS Galileo)
# Env (all optional):
#   CHIEF_SAT=2            CYGNSS chief satellite number
#   CYGNSS_EPOCH_DATE=YYYYMMDD   chief epoch (L1 file date; default 20260110)
#   N_ORBITS=              scoring window in chief orbits (unset = repeating space track)
#   R_CUT=0.873            resolved-pair fraction; a specular point counts at R(σ) ≥ this
#   MAX_INCIDENCE_DEG=60   drop catalog speculars with Tx/Rx incidence above this
#   OVERLAP_ALPHA=         optional: SP sep ≤ α × GPS 3-chip glistening zone ("" = off; try 1 or 2)
#   SEEDS="7 11 19 23 31 37 41 43"   BO multi-start seeds
#   N_INIT=20 N_ITER=12    BO budget per start
#   XI=0                   EI margin (larger values favor uncertain regions)
#   EXPLORE_FRAC=0         fraction of improvement steps drawn uniformly in F
#   R_MAX_KM=50            maximum |Δr| over one relative cycle [km]
#   R_MIN_KM=              optional minimum |Δr| [km] (empty = unset)
#   SKIP_REFINE=0          1 = stop after the screen (steps 2-3 skipped).
#   BASELINE_DLAMBDA_KM=-100   also score this sparse-array baseline during refine ("" = skip)
#   REL_DAYS=14            duration of the step-3 relative-dynamics plot ("" or 0 = skip)
#   TAG=<auto>             run label; default nc${N_ORBITS}_cygXX
set -euo pipefail
cd "$(dirname "$0")"
PY="${PY:-$(cd .. && pwd)/propagator_orekit/.venv/bin/python}"
export PYTHONUNBUFFERED=1
export CYGNSS_EPOCH_DATE="${CYGNSS_EPOCH_DATE:-20260110}"

CONS=("$@")
if [[ ${#CONS[@]} -eq 0 ]]; then
  CONS=(MUOS Galileo)
fi
CHIEF_SAT="${CHIEF_SAT:-2}"
R_CUT="${R_CUT:-0.873}"
MAX_INCIDENCE_DEG="${MAX_INCIDENCE_DEG:-60}"
OVERLAP_ALPHA="${OVERLAP_ALPHA:-}"
SEEDS="${SEEDS:-7 11 19 23 31 37 41 43}"
N_INIT="${N_INIT:-20}"
N_ITER="${N_ITER:-12}"
XI="${XI:-0}"
EXPLORE_FRAC="${EXPLORE_FRAC:-0}"
R_MAX_KM="${R_MAX_KM:-50}"
R_MIN_KM="${R_MIN_KM:-}"
SKIP_REFINE="${SKIP_REFINE:-0}"
BASELINE_DLAMBDA_KM="${BASELINE_DLAMBDA_KM--100}"
REL_DAYS="${REL_DAYS:-14}"
CYG=$(printf "cyg%02d" "$CHIEF_SAT")
if [[ -z "${N_ORBITS:-}" ]]; then
  N_ORBITS=$("$PY" -u repeating_track.py --chief-sat "$CHIEF_SAT" --constellations "${CONS[@]}" --quiet)
fi
TAG="${TAG:-nc${N_ORBITS}_${CYG}}"

BAND="r${R_CUT}"
if [[ -n "$OVERLAP_ALPHA" ]]; then
  BAND="${BAND}_o${OVERLAP_ALPHA}"
fi
OV_ARGS=()
if [[ -n "$OVERLAP_ALPHA" ]]; then
  OV_ARGS=(--overlap-alpha "$OVERLAP_ALPHA")
fi
DIST_ARGS=(--r-max-km "$R_MAX_KM")
if [[ -n "$R_MIN_KM" ]]; then
  DIST_ARGS+=(--r-min-km "$R_MIN_KM")
fi
SLUG=$(printf '%s\n' "${CONS[@]}" | tr '[:upper:]' '[:lower:]' | paste -sd_)
FIG="figures"
mkdir -p "$FIG" logs
LOG="logs/pipeline_C${BAND}_${SLUG}_${TAG}.log"
SCREEN_BEST="${FIG}/bayes_opt_roe_C${BAND}_${SLUG}_screen_${TAG}_best.json"
REFINE_BEST="${FIG}/refine_orekit_C${BAND}_${SLUG}_refine_${TAG}_best.json"
TIMING="${FIG}/pipeline_C${BAND}_${SLUG}_${TAG}_timing.json"

BASE_ARGS=()
if [[ -n "$BASELINE_DLAMBDA_KM" ]]; then
  BASE_ARGS=(--baseline-dlambda-km "$BASELINE_DLAMBDA_KM")
fi

echo "[$(date -Is)] pipeline ${SLUG} chief=CYG$(printf %02d "$CHIEF_SAT") epoch=${CYGNSS_EPOCH_DATE} Nc=${N_ORBITS} R=${R_CUT} band=${BAND} tag=${TAG}" | tee "$LOG"

T0=$(date +%s)
echo "[$(date -Is)] STEP 1: BO screen (seeds: ${SEEDS})" | tee -a "$LOG"
# shellcheck disable=SC2086
"$PY" bayes_opt_roe.py \
  --chief-sat "$CHIEF_SAT" \
  --constellations "${CONS[@]}" \
  --n-orbits "$N_ORBITS" \
  --r-cut "$R_CUT" \
  --max-incidence-deg "$MAX_INCIDENCE_DEG" \
  "${OV_ARGS[@]}" \
  --n-init "$N_INIT" --n-iter "$N_ITER" --explore-frac "$EXPLORE_FRAC" --xi "$XI" \
  "${DIST_ARGS[@]}" \
  --multi-start-seeds $SEEDS \
  --tag "screen_${TAG}" 2>&1 | tee -a "$LOG"
T1=$(date +%s)
[[ -f "$SCREEN_BEST" ]] || { echo "ERROR: missing $SCREEN_BEST" | tee -a "$LOG" >&2; exit 1; }

T2=$T1
REL_S=0
if [[ "$SKIP_REFINE" != "1" ]]; then
  echo "[$(date -Is)] STEP 2: Orekit refine (screen took $((T1 - T0))s)" | tee -a "$LOG"
  "$PY" refine_roe_local.py \
    --chief-sat "$CHIEF_SAT" \
    --solutions "$SCREEN_BEST" \
    --constellations "${CONS[@]}" \
    --n-orbits "$N_ORBITS" \
    --r-cut "$R_CUT" \
    --max-incidence-deg "$MAX_INCIDENCE_DEG" \
    "${OV_ARGS[@]}" \
    --n-init 8 --n-iter 24 --explore-frac 0 --xi 0 --local-frac 0.1 \
    "${DIST_ARGS[@]}" \
    "${BASE_ARGS[@]}" \
    --tag "refine_${TAG}" 2>&1 | tee -a "$LOG"
  T2=$(date +%s)

  if [[ -n "$REL_DAYS" && "$REL_DAYS" != "0" ]]; then
    echo "[$(date -Is)] STEP 3: ${REL_DAYS}-day Orekit relative RTN (refine took $((T2 - T1))s)" | tee -a "$LOG"
    "$PY" plot_refine_diagnostics.py \
      --chief-sat "$CHIEF_SAT" \
      --best "$REFINE_BEST" \
      --constellations "${CONS[@]}" \
      --duration-days "$REL_DAYS" --plot-dt-s 60 \
      --tag "refine_${TAG}" --relative-only 2>&1 | tee -a "$LOG"
    REL_S=$(( $(date +%s) - T2 ))
  fi
else
  echo "[$(date -Is)] steps 2-3 skipped; best design: $SCREEN_BEST" | tee -a "$LOG"
fi
T3=$(date +%s)

printf '{"constellations": "%s", "chief_sat": %d, "epoch_date": "%s", "n_orbits": %s, "r_cut": %s, "band": "%s", "screen_s": %d, "refine_s": %d, "relative_s": %d, "total_s": %d}\n' \
  "${CONS[*]}" "$CHIEF_SAT" "$CYGNSS_EPOCH_DATE" "$N_ORBITS" "$R_CUT" "$BAND" \
  $((T1 - T0)) $((T2 - T1)) "$REL_S" $((T3 - T0)) > "$TIMING"
echo "[$(date -Is)] done in $((T3 - T0))s; timing -> $TIMING" | tee -a "$LOG"
