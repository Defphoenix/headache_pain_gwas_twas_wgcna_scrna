#!/usr/bin/env bash
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Run S-PrediXcan for selected phenotypes × tissues.
# Usage:
#   bash 02_run_spredixcan.sh [--force] [PHENOTYPE ...]
# Env:
#   TISSUES="Brain_Cortex,Nerve_Tibial"  (optional override)
set -euo pipefail

ROOT="${MIGRAINE_PROJECT_ROOT}"
DATA="${ROOT}/data"
LOGDIR="${ROOT}/log"
SPREDIXCAN="${DATA}/03_SPrediXcan/software/MetaXcan/software/SPrediXcan.py"
MODEL_DIR="${DATA}/03_SPrediXcan/models/eqtl/mashr"
GWAS_DIR="${DATA}/08_results/00_GWAS_QC"
OUT_ROOT="${DATA}/08_results/01_SPrediXcan"
METAXCAN_PY="${MIGRAINE_USER_ROOT}/miniconda3/envs/metaxcan/bin/python"
MANIFEST="${DATA}/01_finngen_R13/manifest/finngen_R13_manifest.tsv"

mkdir -p "${LOGDIR}" "${OUT_ROOT}"

FORCE=0
ARGS=()
for a in "$@"; do
  if [[ "$a" == "--force" ]]; then
    FORCE=1
  else
    ARGS+=("$a")
  fi
done

if [[ ${#ARGS[@]} -eq 0 ]]; then
  PHENOS=(MIGRAINE MA MO)
else
  PHENOS=("${ARGS[@]}")
fi

# Default migraine-relevant tissues
if [[ -n "${TISSUES:-}" ]]; then
  IFS=',' read -r -a TISSUE_ARR <<< "${TISSUES}"
else
  TISSUE_ARR=(
    Brain_Cortex
    Brain_Frontal_Cortex_BA9
    Brain_Anterior_cingulate_cortex_BA24
    Brain_Hippocampus
    Brain_Hypothalamus
    Brain_Amygdala
    Brain_Cerebellum
    Brain_Cerebellar_Hemisphere
    Artery_Aorta
    Artery_Coronary
    Artery_Tibial
    Nerve_Tibial
    Whole_Blood
  )
fi

declare -A PHENOCODE=(
  [MIGRAINE]=G6_MIGRAINE
  [MA]=G6_MIGRAINE_WITH_AURA
  [MO]=G6_MIGRAINE_NO_AURA
)

get_gwas_N() {
  local phenocode="$1"
  awk -F'\t' -v p="$phenocode" 'NR>1 && $1==p {print $4+$5; exit}' "${MANIFEST}"
}

if [[ ! -x "${METAXCAN_PY}" ]]; then
  echo "ERROR: metaxcan python not found: ${METAXCAN_PY}" >&2
  exit 1
fi

SUMMARY_LOG="${LOGDIR}/02_run_spredixcan.log"
{
  echo "==== $(date -Is) S-PrediXcan batch start ===="
  echo "phenotypes: ${PHENOS[*]}"
  echo "tissues: ${TISSUE_ARR[*]}"
  echo "force=${FORCE}"
} | tee -a "${SUMMARY_LOG}"

fail=0
for pheno in "${PHENOS[@]}"; do
  gwas="${GWAS_DIR}/${pheno}.standard.tsv.gz"
  if [[ ! -f "${gwas}" ]]; then
    echo "ERROR: missing GWAS: ${gwas}" | tee -a "${SUMMARY_LOG}" >&2
    fail=1
    continue
  fi
  code="${PHENOCODE[$pheno]:-}"
  if [[ -z "${code}" ]]; then
    echo "ERROR: unknown phenotype ${pheno}" | tee -a "${SUMMARY_LOG}" >&2
    fail=1
    continue
  fi
  N="$(get_gwas_N "${code}")"
  if [[ -z "${N}" ]]; then
    echo "ERROR: cannot read N for ${code} from manifest" | tee -a "${SUMMARY_LOG}" >&2
    fail=1
    continue
  fi

  outdir="${OUT_ROOT}/${pheno}"
  mkdir -p "${outdir}"

  for tissue in "${TISSUE_ARR[@]}"; do
    db="${MODEL_DIR}/mashr_${tissue}.db"
    cov="${MODEL_DIR}/mashr_${tissue}.txt.gz"
    out="${outdir}/${tissue}.csv"
    step_log="${LOGDIR}/01_spredixcan_${pheno}_${tissue}.log"

    if [[ ! -f "${db}" || ! -f "${cov}" ]]; then
      echo "SKIP missing model: ${tissue}" | tee -a "${SUMMARY_LOG}"
      continue
    fi
    if [[ -f "${out}" && "${FORCE}" -eq 0 ]]; then
      echo "SKIP exists: ${out}" | tee -a "${SUMMARY_LOG}"
      continue
    fi

    echo "RUN ${pheno} × ${tissue} (N=${N})" | tee -a "${SUMMARY_LOG}"
    # Subshell so `exit` only ends this tissue step, not the whole batch
    (
      echo "==== $(date -Is) START ${pheno} ${tissue} ===="
      echo "gwas=${gwas}"
      echo "db=${db}"
      echo "cov=${cov}"
      echo "out=${out}"
      echo "gwas_N=${N}"
      set +e
      "${METAXCAN_PY}" "${SPREDIXCAN}" \
        --model_db_path "${db}" \
        --covariance "${cov}" \
        --gwas_file "${gwas}" \
        --snp_column VARIANT_B38 \
        --effect_allele_column EA \
        --non_effect_allele_column NEA \
        --beta_column BETA \
        --pvalue_column P \
        --model_db_snp_key varID \
        --keep_non_rsid \
        --additional_output \
        --throw \
        --gwas_N "${N}" \
        --output_file "${out}"
      rc=$?
      set -e
      echo "==== $(date -Is) END rc=${rc} ===="
      exit "${rc}"
    ) >"${step_log}" 2>&1 || {
      echo "FAIL ${pheno} × ${tissue} (see ${step_log})" | tee -a "${SUMMARY_LOG}" >&2
      fail=1
      continue
    }
    echo "OK ${out}" | tee -a "${SUMMARY_LOG}"
  done
done

echo "==== $(date -Is) S-PrediXcan batch done fail=${fail} ====" | tee -a "${SUMMARY_LOG}"
exit "${fail}"
