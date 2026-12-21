#!/usr/bin/env bash
# Default entry: locked-table checks and PBMC metacell WGCNA.
# PBMC metacell WGCNA is WGCNA::blockwiseModules on sample x cell-type metacells.
# Does not train TWAS, fit SpaGCN, or fit Monocle3.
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
#           34_mediation_metabolite.py needs a personal OpenGWAS JWT
#   42–54   GSE269117, GSE197289, mouse TG
#   fig6_*  Author Fig. 6 panel/table writers (archived notebooks)
#   57–63   Visium maps and SpaGCN, including the GBM script
#           Fig. 6 of this repository drops human GBM outputs
#   64–67   Bulk WGCNA and PBMC metacell WGCNA overlap
#           The live PBMC network is scripts/04_fig5_pbmc_wgcna/pbmc_metacell_wgcna.R
#   70b/70c/74  Dual-core orthologs and ClusterGVis co-trend (Fig. 7)
# ---------------------------------------------------------------------------
