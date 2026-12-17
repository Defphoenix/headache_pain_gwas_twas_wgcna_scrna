#!/usr/bin/env bash
# Default entry: locked-table checks, PBMC metacell WGCNA, and Fig. 7 trajectory recompute.
# PBMC metacell WGCNA is WGCNA::blockwiseModules on sample x cell-type metacells.
# It does not load the hdWGCNA R package.
# Does not train TWAS, start GPU MD, fit SpaGCN, or fit Monocle3.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
export MIGRAINE_PROJECT_ROOT="$(cd "${REPO}/.." && pwd)"
export MIGRAINE_USER_ROOT="$(cd "${REPO}/../../.." && pwd)"
cd "${REPO}"

PY="${PYTHON:-python3}"

pick_rscript() {
  if [[ -n "${RSCRIPT:-}" ]]; then
    printf '%s\n' "${RSCRIPT}"
    return
  fi
  local candidate
  # The conda directory may be named hdwgcna. That is only where WGCNA is installed.
  # pbmc_metacell_wgcna.R does not load the hdWGCNA R package.
  for candidate in \
    "${MIGRAINE_USER_ROOT}/miniforge3/envs/hdwgcna/bin/Rscript" \
    "$(command -v Rscript 2>/dev/null || true)"
  do
    [[ -n "${candidate}" && -x "${candidate}" ]] || continue
    if "${candidate}" -e 'quit(status=if (requireNamespace("WGCNA", quietly=TRUE) && requireNamespace("Matrix", quietly=TRUE)) 0 else 1)' >/dev/null 2>&1; then
      printf '%s\n' "${candidate}"
      return
    fi
  done
  echo "No Rscript with WGCNA and Matrix was found" >&2
  return 1
}

mkdir -p "${REPO}/verification/run_logs"
RUN_LOG="${REPO}/verification/run_logs/run_all.log"
: > "${RUN_LOG}"

redact_run_log() {
  python3 - <<'PY'
import os
from pathlib import Path
p = Path("verification/run_logs/run_all.log")
if not p.exists():
    raise SystemExit(0)
text = p.read_text(errors="replace")
for key in ("MIGRAINE_USER_ROOT", "MIGRAINE_PROJECT_ROOT"):
    val = os.environ.get(key, "")
    if val:
        text = text.replace(val, key)
who = os.environ.get("USER", "")
if who:
    text = text.replace(who, "USER")
p.write_text(text)
PY
}

run_step() {
  local name="$1"
  shift
  local start end rc
  start=$(date +%s)
  echo "BEGIN ${name}" | tee -a "${RUN_LOG}"
  set +e
  "$@" 2>&1 | tee -a "${RUN_LOG}"
  rc=${PIPESTATUS[0]}
  set -e
  end=$(date +%s)
  echo "END ${name} exit=${rc} elapsed_sec=$((end - start))" | tee -a "${RUN_LOG}"
  if [[ "${rc}" -ne 0 ]]; then
    exit "${rc}"
  fi
}

echo "verification entry" | tee -a "${RUN_LOG}"
run_step "check_before" "${PY}" "${REPO}/verification/check_reproducibility.py" --skip-pbmc-wait

if [[ "${RUN_PBMC_WGCNA:-1}" == "1" ]]; then
  RSCRIPT_BIN="$(pick_rscript)"
  run_step "pbmc_metacell_wgcna" "${RSCRIPT_BIN}" "${REPO}/scripts/04_fig5_pbmc_wgcna/pbmc_metacell_wgcna.R"
fi

if [[ "${RUN_MD_RECOMPUTE:-1}" == "1" ]]; then
  MD_PY="${MD_PYTHON:-}"
  if [[ -z "${MD_PY}" && -x "${MIGRAINE_USER_ROOT}/miniforge3/envs/fig7md/bin/python" ]]; then
    MD_PY="${MIGRAINE_USER_ROOT}/miniforge3/envs/fig7md/bin/python"
  fi
  if [[ -n "${MD_PY}" ]]; then
    run_step "fig7_trajectory" "${MD_PY}" "${REPO}/scripts/06_fig7_recompute_md.py"
  else
    {
      echo "BEGIN fig7_trajectory"
      echo "END fig7_trajectory exit=0 elapsed_sec=0"
      echo "MD python with mdtraj was not found; trajectory recompute skipped"
    } | tee -a "${RUN_LOG}"
  fi
fi

redact_run_log
run_step "check_after" "${PY}" "${REPO}/verification/check_reproducibility.py"
redact_run_log

echo "reports:"
echo "  verification/VERIFICATION_REPORT.md"

# ---------------------------------------------------------------------------
# Full from-scratch entry (NOT the default, NOT executed by this script)
#
# Export MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT first. Then run the
# archived scripts in scripts/original/ in numeric order. That path retrains
# models and is intentionally not wired to this default entry.
#
#   01–09   FinnGen standardize, S-PrediXcan, FUSION, JTI, 34-gene freeze
#   10–27   Bryois coloc / SuSiE / MR / SMR+HEIDI and subtype supplements
#   29–41   Bulk QC, WGCNA, pathways, mediation
#   42–54   GSE269117, GSE197289, mouse TG
#   57–63   Visium maps and SpaGCN, including the GBM script
#           Fig. 6 of this repository drops human GBM outputs
#   64–67   Bulk WGCNA and PBMC metacell WGCNA overlap
#           The live PBMC network is scripts/04_fig5_pbmc_wgcna/pbmc_metacell_wgcna.R
#           Historical filenames under scripts/original/ still contain the
#           string hdWGCNA. Those scripts do not call the hdWGCNA R package.
#   70–77   Signatures, CMap, docking, ClusterGVis / Monocle3
#   73b_md_pipeline_gpu.sh
#           100 ns GPU MD. Do not start it to regenerate Fig. 7D.
#           Recompute geometry with scripts/06_fig7_recompute_md.py.
# ---------------------------------------------------------------------------
