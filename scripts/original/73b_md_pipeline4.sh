#!/usr/bin/env bash
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# DEPRECATED for formal MD — use 73b_md_pipeline_gpu.sh (FIG7_REQUIRE_GPU). This CPU launcher should not be used for 100 ns.
echo "Refusing CPU formal MD. Use: bash scripts/73b_md_pipeline_gpu.sh on a CUDA node" >&2
exit 1
set -uo pipefail
export PATH=${MIGRAINE_USER_ROOT}/miniforge3/envs/gaipu_pipeline/bin:$PATH
export AMBERHOME=${MIGRAINE_USER_ROOT}/miniforge3/envs/gaipu_pipeline
export TMPDIR=${MIGRAINE_USER_ROOT}/.cache/fig7_tmp
export OPENMM_CPU_THREADS=4
export FIG7_MD_SCRATCH=/dev/shm
mkdir -p "$TMPDIR"
PY=${MIGRAINE_USER_ROOT}/miniforge3/envs/gaipu_pipeline/bin/python
cd ${MIGRAINE_PROJECT_ROOT}

run_one () {
  local mode="$1" tag="$2"
  echo "== $(date -Is) $mode $tag =="
  if [[ "$mode" == smoke ]]; then
    $PY -u scripts/73b_fig7_prepare_and_run_md.py --smoke --reuse --tag "$tag"
  else
    $PY -u scripts/73b_fig7_prepare_and_run_md.py --full100ns --reuse --tag "$tag"
  fi
}

run_with_retry () {
  local mode="$1" tag="$2" max=8
  local i=1 rc=0
  while (( i <= max )); do
    echo "== try $i/$max $mode $tag =="
    set +e
    run_one "$mode" "$tag"
    rc=$?
    set -e
    if (( rc == 0 )); then
      return 0
    fi
    echo "!! failed exit=$rc ; sleep 20 then resume"
    sleep 20
    i=$((i+1))
  done
  return 1
}

run_with_retry smoke STAT6_SH2__tofacitinib
run_with_retry full100 STAT6_SH2__tofacitinib
run_with_retry smoke SLC25A38__metoprolol
run_with_retry full100 SLC25A38__metoprolol
echo ALL_MD_PIPELINE4_DONE
date -Is
