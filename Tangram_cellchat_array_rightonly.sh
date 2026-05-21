#!/bin/bash
#SBATCH -J cellchat_arr_rightonly
#SBATCH -p intel-fat
#SBATCH -q hmem
#SBATCH -c 4
#SBATCH --mem=800G
#SBATCH --array=0-1%2
#SBATCH --time=3-00:00:00
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com
#SBATCH -o slurm_%x_%A_%a.out
#SBATCH -e slurm_%x_%A_%a.err

set -euo pipefail
umask 002

SCRIPT_DIR="${SCRIPT_DIR:-$(pwd)}"
BASE_OUTDIR="${BASE_OUTDIR:-./output/tangram_ips_cellchat}"

WORKERS=8
STAGES=("3M")
MAX_ATTEMPTS=2

LOGROOT="${BASE_OUTDIR}/logs_cellchat_array_rightonly"
mkdir -p "$LOGROOT"

TASK_ID="${SLURM_ARRAY_TASK_ID:-0}"
st="${STAGES[$TASK_ID]}"
INDIR="${BASE_OUTDIR}/ips-${st}"

PY_STEP1="${SCRIPT_DIR}/export_mtx_from_rightonly_h5ad_batch.py"
R_STEP2="${SCRIPT_DIR}/run_cellchat_joint_spatial_rightonly_commongenes.R"

SPATIAL_RIGHT="${INDIR}/ips-${st}_with_tangram_pred_HR_RIGHTONLY_for_cellchat.h5ad"
ADGE_HUM_RIGHT="${INDIR}/ad_ge_human_${st}_clusters_RIGHTONLY.h5ad"
ADGE_RAT_RIGHT="${INDIR}/ad_ge_rat_${st}_clusters_RIGHTONLY.h5ad"

CKPT_STEP1="${INDIR}/.done_step1_export_mtx_RIGHTONLY"
CKPT_STEP2="${INDIR}/.done_step2_cellchat_RIGHTONLY"

setup_env() {
  cd "$SCRIPT_DIR" || exit 1
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate Jupyter
  source /etc/profile.d/modules.sh 2>/dev/null || true
  module load R/4.3.1
  echo "[ENV] python=$(which python)"; python -V
  echo "[ENV] R=$(which R)"; R --version | head -n 1
}

check_inputs() {
  [ -d "$INDIR" ] || { echo "[ERROR] INDIR not found: $INDIR" >&2; exit 1; }
  [ -f "$PY_STEP1" ] || { echo "[ERROR] Missing: $PY_STEP1" >&2; exit 1; }
  [ -f "$R_STEP2" ] || { echo "[ERROR] Missing: $R_STEP2" >&2; exit 1; }

  for f in "$SPATIAL_RIGHT" "$ADGE_HUM_RIGHT" "$ADGE_RAT_RIGHT"; do
    [ -f "$f" ] || { echo "[ERROR] Missing input: $f" >&2; exit 1; }
  done
}

run_step1() {
  echo "[STEP1] export RIGHTONLY mtx/coords/meta for stage=$st"
  python "$PY_STEP1" "$INDIR" "$st"
  touch "$CKPT_STEP1"
  echo "[STEP1] done -> $CKPT_STEP1"
}

run_step2() {
  echo "[STEP2] CellChat RIGHTONLY for stage=$st workers=$WORKERS"
  if ! Rscript "$R_STEP2" "$INDIR" "$WORKERS"; then
    rc=$?
    echo "[STEP2] failed rc=$rc" >&2
    return "$rc"
  fi
  touch "$CKPT_STEP2"
  echo "[STEP2] done -> $CKPT_STEP2"
}

step1_done() { [ -f "$CKPT_STEP1" ]; }
step2_done() { [ -f "$CKPT_STEP2" ]; }

main() {
  echo "===================================================="
  echo "[INFO] JobID=${SLURM_JOB_ID:-NA} ArrayTask=${TASK_ID} stage=$st"
  echo "[INFO] INDIR=$INDIR"
  echo "===================================================="

  setup_env
  check_inputs

  for attempt in $(seq 1 "$MAX_ATTEMPTS"); do
    ts="$(date +%Y%m%d_%H%M%S)"
    RUNLOG="${LOGROOT}/stage_${st}_job${SLURM_JOB_ID:-NA}_task${TASK_ID}_attempt${attempt}_${ts}.log"
    echo "[INFO] attempt $attempt/$MAX_ATTEMPTS -> $RUNLOG"
    echo "[INFO] start attempt $attempt at $(date)" | tee -a "$RUNLOG"

    (
      set -euo pipefail

      if step1_done; then
        echo "[SKIP] step1 already done ($CKPT_STEP1)" | tee -a "$RUNLOG"
      else
        run_step1 2>&1 | tee -a "$RUNLOG"
      fi

      if step2_done; then
        echo "[SKIP] step2 already done ($CKPT_STEP2)" | tee -a "$RUNLOG"
      else
        run_step2 2>&1 | tee -a "$RUNLOG"
      fi

      echo "[OK] stage=$st RIGHTONLY finished successfully." | tee -a "$RUNLOG"
    ) && exit 0

    rc=$?
    echo "[WARN] attempt $attempt failed for stage=$st rc=$rc at $(date)" | tee -a "$RUNLOG"

    if [ "$attempt" -lt "$MAX_ATTEMPTS" ]; then
      echo "[INFO] cleanup before retry..." | tee -a "$RUNLOG"
      rm -f "${INDIR}/cellchat_joint_humanDB_spatial_RIGHTONLY.rds" \
            "${INDIR}/cellchat_joint_communications_RIGHTONLY.csv" \
            "${INDIR}/cellchat_comm_graft_graft_RIGHTONLY.csv" \
            "${INDIR}/cellchat_comm_host_host_RIGHTONLY.csv" \
            "${INDIR}/cellchat_comm_graft_host_RIGHTONLY.csv" || true
      rm -f "$CKPT_STEP2" || true
      echo "[INFO] retrying..." | tee -a "$RUNLOG"
      sleep 10
    fi
  done

  echo "[ERROR] stage=$st RIGHTONLY failed after $MAX_ATTEMPTS attempts." >&2
  exit 1
}

main
