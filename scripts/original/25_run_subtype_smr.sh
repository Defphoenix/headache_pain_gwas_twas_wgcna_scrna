#!/usr/bin/env bash
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Supplement C: SMR+HEIDI for MO and MA vs Bryois.
set -euo pipefail

ROOT="${MIGRAINE_PROJECT_ROOT}"
SMR="${ROOT}/software/SMR/smr"
LDREF="${ROOT}/data/04_FUSION/LDREF/LDREF"
BASE="${ROOT}/data/08_results/16_subtype_MO_MA"
LOG="${ROOT}/log/25_subtype_smr.log"
PEQTL_SMR="${PEQTL_SMR:-1e-4}"
PEQTL_HEIDI="${PEQTL_HEIDI:-1e-3}"
CIS_WIND_KB="${CIS_WIND_KB:-1000}"
THREADS="${THREADS:-4}"
N_EQTL="${N_EQTL:-192}"

mkdir -p "${ROOT}/log"
: >"${LOG}"

run_pheno() {
  local pheno="$1"
  local OUT="${BASE}/${pheno}/smr"
  local INP="${OUT}/inputs"
  local GWAS_MA="${INP}/${pheno}.gwas.ma"
  local PAIRS="${INP}/pairs.tsv"
  local BY_PAIR="${OUT}/by_pair"
  mkdir -p "${BY_PAIR}" "${OUT}/logs_make_besd" "${OUT}/logs_smr"

  if [[ ! -f "${GWAS_MA}" ]]; then
    # fallback if prep left MIGRAINE name
    if [[ -f "${INP}/MIGRAINE.gwas.ma" ]]; then
      GWAS_MA="${INP}/MIGRAINE.gwas.ma"
    else
      echo "[ERROR] no GWAS ma for ${pheno}" | tee -a "${LOG}"
      return 1
    fi
  fi

  mapfile -t READY < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $h["status"]=="ready"{print $h["gene_symbol"]"\t"$h["cell_type"]"\t"$h["chr"]}' "${PAIRS}")
  echo "[$(date)] ${pheno} ready=${#READY[@]}" | tee -a "${LOG}"
  local n_ok=0 n_fail=0

  for line in "${READY[@]}"; do
    local sym cell chrom tag eqtl_txt qfile besd_pref bfile out_pref
    sym=$(printf '%s' "$line" | cut -f1)
    cell=$(printf '%s' "$line" | cut -f2)
    chrom=$(printf '%s' "$line" | cut -f3)
    tag="${sym}__${cell}"
    eqtl_txt="${INP}/${tag}/eqtl.smr.txt"
    qfile="${INP}/${tag}/eqtl.qfile"
    besd_pref="${INP}/${tag}/besd"
    bfile="${LDREF}/1000G.EUR.${chrom}"
    out_pref="${BY_PAIR}/${tag}"

    if [[ ! -f "${eqtl_txt}" || ! -f "${bfile}.bed" ]]; then
      echo "[SKIP] ${pheno} ${tag}" | tee -a "${LOG}"
      n_fail=$((n_fail + 1))
      continue
    fi

    {
      echo 'SNP Chr BP A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation b se p'
      awk -F'\t' '{print $6,$7,$8,$9,$10,$11,$1,$2,$3,$4,$5,$12,$13,$14}' "${eqtl_txt}"
    } >"${qfile}"

    if [[ ! -f "${besd_pref}.besd" ]]; then
      if ! "${SMR}" --qfile "${qfile}" --add-n "${N_EQTL}" --make-besd --out "${besd_pref}" \
        >"${OUT}/logs_make_besd/${tag}.log" 2>&1; then
        echo "[FAIL] make-besd ${pheno} ${tag}" | tee -a "${LOG}"
        n_fail=$((n_fail + 1))
        continue
      fi
    fi

    if "${SMR}" \
      --bfile "${bfile}" \
      --gwas-summary "${GWAS_MA}" \
      --beqtl-summary "${besd_pref}" \
      --out "${out_pref}" \
      --thread-num "${THREADS}" \
      --cis-wind "${CIS_WIND_KB}" \
      --peqtl-smr "${PEQTL_SMR}" \
      --peqtl-heidi "${PEQTL_HEIDI}" \
      --heidi-min-m 3 \
      --diff-freq-prop 0.2 \
      >"${OUT}/logs_smr/${tag}.log" 2>&1; then
      if [[ -f "${out_pref}.smr" ]] && [[ "$(wc -l < "${out_pref}.smr")" -gt 1 ]]; then
        echo "[OK] ${pheno} ${tag}" | tee -a "${LOG}"
        n_ok=$((n_ok + 1))
      else
        echo "[WARN] empty .smr ${pheno} ${tag}" | tee -a "${LOG}"
        n_fail=$((n_fail + 1))
      fi
    else
      echo "[FAIL] smr ${pheno} ${tag}" | tee -a "${LOG}"
      n_fail=$((n_fail + 1))
    fi
  done
  echo "[$(date)] ${pheno} done ok=${n_ok} fail_or_empty=${n_fail}" | tee -a "${LOG}"
}

for ph in MO MA; do
  run_pheno "${ph}"
done
