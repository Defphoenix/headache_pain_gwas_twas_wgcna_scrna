#!/usr/bin/env bash
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Run FUSION TWAS (GTEx v8 weights × FinnGen sumstats).
# Usage:
#   bash 06_run_fusion.sh [--force] [--smoke] [PHENOTYPE ...]
# Env:
#   TISSUES="Brain_Cortex,Artery_Aorta"   optional override
#   CHRS="6"                             optional (default 1-22)
set -euo pipefail

ROOT="${MIGRAINE_PROJECT_ROOT}"
DATA="${ROOT}/data"
LOGDIR="${ROOT}/log"
FUSION_ROOT="${DATA}/04_FUSION"
FUSION_SW="${FUSION_ROOT}/software/fusion_twas"
WEIGHT_TGZ_DIR="${FUSION_ROOT}/weights"
WEIGHT_DIR="${FUSION_ROOT}/weights_unpacked"
LDREF_PREFIX="${FUSION_ROOT}/LDREF/LDREF/1000G.EUR."
SUM_DIR="${DATA}/08_results/04_FUSION/sumstats"
OUT_ROOT="${DATA}/08_results/04_FUSION"
GFH01_PY="${MIGRAINE_USER_ROOT}/miniconda3/envs/gfh01/bin/python"
RSCRIPT="$(command -v Rscript)"

mkdir -p "${LOGDIR}" "${WEIGHT_DIR}" "${OUT_ROOT}"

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

if [[ -n "${CHRS:-}" ]]; then
  IFS=',' read -r -a CHR_ARR <<< "${CHRS}"
elif [[ "${SMOKE}" -eq 1 ]]; then
  CHR_ARR=(6)
  TISSUE_ARR=(Artery_Aorta)
  PHENOS=(MIGRAINE)
else
  CHR_ARR=($(seq 1 22))
fi

SUMMARY_LOG="${LOGDIR}/06_run_fusion.log"
{
  echo "==== $(date -Is) FUSION batch start ===="
  echo "phenotypes: ${PHENOS[*]}"
  echo "tissues: ${TISSUE_ARR[*]}"
  echo "chrs: ${CHR_ARR[*]}"
  echo "force=${FORCE} smoke=${SMOKE}"
} | tee -a "${SUMMARY_LOG}"

# Ensure sumstats
echo "Preparing FUSION sumstats..." | tee -a "${SUMMARY_LOG}"
PREP_ARGS=()
[[ "${FORCE}" -eq 1 ]] && PREP_ARGS+=(--force)
"${GFH01_PY}" "${ROOT}/scripts/05_prep_fusion_sumstats.py" "${PHENOS[@]}" "${PREP_ARGS[@]}" \
  2>&1 | tee -a "${SUMMARY_LOG}"

unpack_tissue() {
  local tissue="$1"
  local tgz="${WEIGHT_TGZ_DIR}/GTExv8.ALL.${tissue}.tar.gz"
  local pos="${WEIGHT_DIR}/GTExv8.ALL.${tissue}.pos"
  if [[ -f "${pos}" && -d "${WEIGHT_DIR}/GTExv8.ALL.${tissue}" ]]; then
    return 0
  fi
  if [[ ! -f "${tgz}" ]]; then
    echo "ERROR: missing weight archive: ${tgz}" >&2
    return 1
  fi
  echo "Unpack ${tissue}..." | tee -a "${SUMMARY_LOG}"
  tar -xzf "${tgz}" -C "${WEIGHT_DIR}"
}

fail=0
for pheno in "${PHENOS[@]}"; do
  sumstats="${SUM_DIR}/${pheno}.fusion.sumstats.txt"
  if [[ ! -f "${sumstats}" ]]; then
    echo "ERROR: missing sumstats ${sumstats}" | tee -a "${SUMMARY_LOG}" >&2
    fail=1
    continue
  fi

  for tissue in "${TISSUE_ARR[@]}"; do
    unpack_tissue "${tissue}" || { fail=1; continue; }
    pos="${WEIGHT_DIR}/GTExv8.ALL.${tissue}.pos"
    outdir="${OUT_ROOT}/${pheno}/${tissue}"
    mkdir -p "${outdir}"
    final="${outdir}/${pheno}.${tissue}.fusion.tsv"
    if [[ -f "${final}" && "${FORCE}" -eq 0 ]]; then
      echo "SKIP exists: ${final}" | tee -a "${SUMMARY_LOG}"
      continue
    fi

    echo "RUN ${pheno} × ${tissue} chrs=${CHR_ARR[*]}" | tee -a "${SUMMARY_LOG}"
    chr_fail=0
    for chr in "${CHR_ARR[@]}"; do
      chr_out="${outdir}/chr${chr}.dat"
      step_log="${LOGDIR}/06_fusion_${pheno}_${tissue}_chr${chr}.log"
      if [[ -s "${chr_out}" && "${FORCE}" -eq 0 ]]; then
        echo "  SKIP chr${chr} exists" | tee -a "${SUMMARY_LOG}"
        continue
      fi
      (
        cd "${FUSION_SW}"
        "${RSCRIPT}" FUSION.assoc_test.R \
          --sumstats "${sumstats}" \
          --weights "${pos}" \
          --weights_dir "${WEIGHT_DIR}" \
          --ref_ld_chr "${LDREF_PREFIX}" \
          --chr "${chr}" \
          --out "${chr_out}"
      ) >"${step_log}" 2>&1 || {
        echo "FAIL ${pheno}×${tissue} chr${chr} (see ${step_log})" | tee -a "${SUMMARY_LOG}" >&2
        chr_fail=1
        fail=1
        continue
      }
      echo "  OK chr${chr}" | tee -a "${SUMMARY_LOG}"
    done

    # Merge chromosomes (keep header once)
    {
      first=1
      for chr in "${CHR_ARR[@]}"; do
        f="${outdir}/chr${chr}.dat"
        [[ -s "${f}" ]] || continue
        if [[ "${first}" -eq 1 ]]; then
          cat "${f}"
          first=0
        else
          tail -n +2 "${f}"
        fi
      done
    } >"${final}"
    if [[ ! -s "${final}" ]]; then
      echo "FAIL empty merge ${final}" | tee -a "${SUMMARY_LOG}" >&2
      fail=1
    elif [[ "${chr_fail}" -eq 0 ]]; then
      echo "OK ${final}" | tee -a "${SUMMARY_LOG}"
    else
      echo "WARN partial ${final}" | tee -a "${SUMMARY_LOG}"
    fi
  done
done

echo "==== $(date -Is) FUSION batch done fail=${fail} ====" | tee -a "${SUMMARY_LOG}"
exit "${fail}"
