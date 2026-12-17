#!/usr/bin/env bash
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Run JTI TWAS via MetaXcan SPrediXcan.py (JTI *.db + covariance).
# Models use rsID (not varID) → match FinnGen SNP column.
# Usage:
#   bash 07_run_jti.sh [--force] [--smoke] [PHENOTYPE ...]
# Env:
#   TISSUES="Brain_Cortex,Artery_Aorta"
set -euo pipefail

ROOT="${MIGRAINE_PROJECT_ROOT}"
DATA="${ROOT}/data"
LOGDIR="${ROOT}/log"
SPREDIXCAN="${DATA}/03_SPrediXcan/software/MetaXcan/software/SPrediXcan.py"
MODEL_DIR="${DATA}/05_JTI/models"
GWAS_DIR="${DATA}/08_results/00_GWAS_QC"
OUT_ROOT="${DATA}/08_results/05_JTI"
METAXCAN_PY="${MIGRAINE_USER_ROOT}/miniconda3/envs/metaxcan/bin/python"
MANIFEST="${DATA}/01_finngen_R13/manifest/finngen_R13_manifest.tsv"

mkdir -p "${LOGDIR}" "${OUT_ROOT}"

FORCE=0
SMOKE=0
ARGS=()
for a in "$@"; do
  case "$a" in
    --force) FORCE=1 ;;
    --smoke) SMOKE=1 ;;
    *) ARGS+=("$a") ;;
  esac
done

if [[ ${#ARGS[@]} -eq 0 ]]; then
  PHENOS=(MIGRAINE MA MO)
else
  PHENOS=("${ARGS[@]}")
fi

if [[ -n "${TISSUES:-}" ]]; then
  IFS=',' read -r -a TISSUE_ARR <<< "${TISSUES}"
elif [[ "${SMOKE}" -eq 1 ]]; then
  PHENOS=(MIGRAINE)
  TISSUE_ARR=(Brain_Cortex Artery_Aorta)
else
  # Align with S-PrediXcan / FUSION priority set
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

SUMMARY_LOG="${LOGDIR}/07_run_jti.log"
{
  echo "==== $(date -Is) JTI batch start ===="
  echo "phenotypes: ${PHENOS[*]}"
  echo "tissues: ${TISSUE_ARR[*]}"
  echo "force=${FORCE} smoke=${SMOKE}"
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
  N="$(get_gwas_N "${code}")"
  if [[ -z "${N}" ]]; then
    echo "ERROR: cannot read N for ${code}" | tee -a "${SUMMARY_LOG}" >&2
    fail=1
    continue
  fi

  outdir="${OUT_ROOT}/${pheno}"
  mkdir -p "${outdir}"

  for tissue in "${TISSUE_ARR[@]}"; do
    db="${MODEL_DIR}/JTI_${tissue}.db"
    cov="${MODEL_DIR}/JTI_${tissue}.txt.gz"
    out="${outdir}/${tissue}.csv"
    step_log="${LOGDIR}/07_jti_${pheno}_${tissue}.log"

    if [[ ! -f "${db}" || ! -f "${cov}" ]]; then
      echo "SKIP missing model: ${tissue}" | tee -a "${SUMMARY_LOG}"
      continue
    fi
    if [[ -f "${out}" && "${FORCE}" -eq 0 ]]; then
      echo "SKIP exists: ${out}" | tee -a "${SUMMARY_LOG}"
      continue
    fi

    echo "RUN JTI ${pheno} × ${tissue} (N=${N})" | tee -a "${SUMMARY_LOG}"
    (
      echo "==== $(date -Is) START ${pheno} ${tissue} ===="
      echo "gwas=${gwas}"
      echo "db=${db}"
      echo "cov=${cov}"
      echo "out=${out}"
      set +e
      # JTI weights keyed by rsid → use FinnGen SNP column (no varID)
      "${METAXCAN_PY}" "${SPREDIXCAN}" \
        --model_db_path "${db}" \
        --covariance "${cov}" \
        --gwas_file "${gwas}" \
        --snp_column SNP \
        --effect_allele_column EA \
        --non_effect_allele_column NEA \
        --beta_column BETA \
        --pvalue_column P \
        --additional_output \
        --throw \
        --gwas_N "${N}" \
        --output_file "${out}"
      rc=$?
      set -e
      echo "==== $(date -Is) END rc=${rc} ===="
      exit "${rc}"
    ) >"${step_log}" 2>&1 || {
      echo "FAIL JTI ${pheno} × ${tissue} (see ${step_log})" | tee -a "${SUMMARY_LOG}" >&2
      fail=1
      continue
    }
    echo "OK ${out}" | tee -a "${SUMMARY_LOG}"
  done
done

echo "==== $(date -Is) JTI batch done fail=${fail} ====" | tee -a "${SUMMARY_LOG}"
exit "${fail}"
