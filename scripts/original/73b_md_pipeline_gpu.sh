#!/usr/bin/env bash
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Fig7 MD — GPU only (do not run formal 100 ns on CPU).
# Usage on a CUDA node:
#   export CUDA_VISIBLE_DEVICES=0
#   bash scripts/73b_md_pipeline_gpu.sh
set -uo pipefail

ROOT=${MIGRAINE_PROJECT_ROOT}
ENV=${MIGRAINE_USER_ROOT}/miniforge3/envs/gaipu_pipeline
# Prefer a CUDA-enabled env if present
if [[ -x ${MIGRAINE_USER_ROOT}/miniforge3/envs/fig7md_cuda/bin/python ]]; then
  ENV=${MIGRAINE_USER_ROOT}/miniforge3/envs/fig7md_cuda
fi

export PATH="$ENV/bin:$PATH"
export AMBERHOME="$ENV"
export TMPDIR=${MIGRAINE_USER_ROOT}/.cache/fig7_tmp
export FIG7_MD_SCRATCH="${FIG7_MD_SCRATCH:-/dev/shm}"
export FIG7_REQUIRE_GPU=1
export OPENMM_CUDA_PRECISION="${OPENMM_CUDA_PRECISION:-mixed}"
# 4 fs HMR on GPU (override with FIG7_DT_PS=0.002 if unstable)
export FIG7_DT_PS="${FIG7_DT_PS:-0.004}"
mkdir -p "$TMPDIR"
PY="$ENV/bin/python"
cd "$ROOT"
LOGDIR="$ROOT/data/08_results/27_fig7_sc_drug/logs"
mkdir -p "$LOGDIR"

echo "== $(date -Is) GPU MD preflight =="
nvidia-smi || { echo "ERROR: nvidia-smi failed — need a GPU node"; exit 1; }
$PY - <<'PY'
from openmm import Platform
names=[Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())]
print("OpenMM platforms:", names)
assert "CUDA" in names or "OpenCL" in names, "Install OpenMM CUDA build (e.g. mamba install -c conda-forge openmm cudatoolkit=11.8)"
print("GPU platform OK")
PY

# Formal τ reverse docking (not legacy 03_docking / tofacitinib·metoprolol)
DOCK_DIR="${FIG7_DOCK_DIR:-03_docking_tau_reverse}"

run_one () {
  local mode="$1" tag="$2"
  echo "== $(date -Is) $mode $tag dock=$DOCK_DIR =="
  if [[ "$mode" == smoke ]]; then
    $PY -u scripts/73b_fig7_prepare_and_run_md.py --smoke --reuse --require-gpu \
      --dock-dir "$DOCK_DIR" --tag "$tag"
  else
    $PY -u scripts/73b_fig7_prepare_and_run_md.py --full100ns --reuse --require-gpu \
      --dock-dir "$DOCK_DIR" --tag "$tag"
  fi
}

run_with_retry () {
  local mode="$1" tag="$2" max=5
  local i=1 rc=0
  while (( i <= max )); do
    echo "== try $i/$max $mode $tag =="
    set +e
    run_one "$mode" "$tag"
    rc=$?
    set -e
    if (( rc == 0 )); then return 0; fi
    echo "!! failed exit=$rc ; sleep 30 then resume from checkpoint"
    sleep 30
    i=$((i+1))
  done
  return 1
}

# Formal τ reverse top docks (see 04_md/GPU_RUN.md). Do NOT use discarded interim drugs.
# Resume-friendly: smoke then 100 ns for both complexes
run_with_retry smoke STAT6_SH2__LY-83583
run_with_retry full100 STAT6_SH2__LY-83583
run_with_retry smoke SLC25A38__LDN-193189
run_with_retry full100 SLC25A38__LDN-193189
echo ALL_MD_PIPELINE_GPU_DONE
date -Is
