#!/usr/bin/env bash
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
# Supplement A (fast path): SMR+HEIDI using yanglab GTEx v8 BESD lite × 34 genes.
set -euo pipefail

ROOT="${MIGRAINE_PROJECT_ROOT}"
SMR="${ROOT}/software/SMR/smr"
OUT="${ROOT}/data/08_results/14_GTEx_vascular_blood/smr_besd"
BESD_DIR="${ROOT}/data/05_GTEx_eQTL/besd_lite"
LDREF="${ROOT}/data/04_FUSION/LDREF/LDREF"
CAND="${ROOT}/data/08_results/07_candidates/MIGRAINE.candidates.tsv"
GWAS_MA="${ROOT}/data/08_results/14_GTEx_vascular_blood/smr_besd/inputs/MIGRAINE.gwas.ma"
LOG="${ROOT}/log/21b_gtex_smr_besd.log"
BY_PAIR="${OUT}/by_pair"

PEQTL_SMR="${PEQTL_SMR:-1e-4}"
PEQTL_HEIDI="${PEQTL_HEIDI:-1e-3}"
CIS_WIND_KB="${CIS_WIND_KB:-1000}"
THREADS="${THREADS:-4}"

TISSUES=(Artery_Aorta Artery_Coronary Artery_Tibial Whole_Blood)

mkdir -p "${BY_PAIR}" "${OUT}/logs_smr" "${ROOT}/log"
: >"${LOG}"

if [[ ! -f "${GWAS_MA}" ]]; then
  echo "ERROR: missing ${GWAS_MA}" | tee -a "${LOG}"
  exit 1
fi

mapfile -t GENES < <(awk -F'\t' 'NR>1{print $2"\t"$3"\t"$4}' "${CAND}")
echo "[$(date)] GTEx BESD-lite SMR  genes=${#GENES[@]} tissues=${#TISSUES[@]}" | tee -a "${LOG}"

n_ok=0
n_fail=0
: >"${OUT}/pairs.tsv"
echo -e "gene_symbol\tgene_id\ttissue\tchr\tstatus\tsmr_path" >>"${OUT}/pairs.tsv"

for line in "${GENES[@]}"; do
  sym=$(printf '%s' "$line" | cut -f1)
  gid=$(printf '%s' "$line" | cut -f2 | cut -d. -f1)
  chrom=$(printf '%s' "$line" | cut -f3 | sed 's/chr//')
  bfile="${LDREF}/1000G.EUR.${chrom}"
  if [[ ! -f "${bfile}.bed" ]]; then
    echo "[SKIP] no bfile chr${chrom} ${sym}" | tee -a "${LOG}"
    continue
  fi
  for tissue in "${TISSUES[@]}"; do
    besd="${BESD_DIR}/${tissue}.lite"
    tag="${sym}__${tissue}"
    out_pref="${BY_PAIR}/${tag}"
    if [[ ! -f "${besd}.besd" ]]; then
      echo -e "${sym}\t${gid}\t${tissue}\t${chrom}\tmissing_besd\t" >>"${OUT}/pairs.tsv"
      n_fail=$((n_fail + 1))
      continue
    fi
    # prefer gene symbol; fallback ENSG
    if "${SMR}" \
      --bfile "${bfile}" \
      --gwas-summary "${GWAS_MA}" \
      --beqtl-summary "${besd}" \
      --out "${out_pref}" \
      --thread-num "${THREADS}" \
      --cis-wind "${CIS_WIND_KB}" \
      --peqtl-smr "${PEQTL_SMR}" \
      --peqtl-heidi "${PEQTL_HEIDI}" \
      --heidi-min-m 3 \
      --diff-freq-prop 0.2 \
      --gene "${sym}" \
      >"${OUT}/logs_smr/${tag}.log" 2>&1; then
      if [[ -f "${out_pref}.smr" ]] && [[ "$(wc -l < "${out_pref}.smr")" -gt 1 ]]; then
        echo "[OK] ${tag}" | tee -a "${LOG}"
        echo -e "${sym}\t${gid}\t${tissue}\t${chrom}\tok\t${out_pref}.smr" >>"${OUT}/pairs.tsv"
        n_ok=$((n_ok + 1))
      else
        # retry with ENSG probe id
        if "${SMR}" \
          --bfile "${bfile}" \
          --gwas-summary "${GWAS_MA}" \
          --beqtl-summary "${besd}" \
          --out "${out_pref}" \
          --thread-num "${THREADS}" \
          --cis-wind "${CIS_WIND_KB}" \
          --peqtl-smr "${PEQTL_SMR}" \
          --peqtl-heidi "${PEQTL_HEIDI}" \
          --heidi-min-m 3 \
          --diff-freq-prop 0.2 \
          --gene "${gid}" \
          >"${OUT}/logs_smr/${tag}.ensg.log" 2>&1 \
          && [[ -f "${out_pref}.smr" ]] && [[ "$(wc -l < "${out_pref}.smr")" -gt 1 ]]; then
          echo "[OK-ENSG] ${tag}" | tee -a "${LOG}"
          echo -e "${sym}\t${gid}\t${tissue}\t${chrom}\tok\t${out_pref}.smr" >>"${OUT}/pairs.tsv"
          n_ok=$((n_ok + 1))
        else
          echo "[WARN] empty ${tag}" | tee -a "${LOG}"
          echo -e "${sym}\t${gid}\t${tissue}\t${chrom}\tempty_smr\t" >>"${OUT}/pairs.tsv"
          n_fail=$((n_fail + 1))
        fi
      fi
    else
      echo "[FAIL] ${tag}" | tee -a "${LOG}"
      echo -e "${sym}\t${gid}\t${tissue}\t${chrom}\tfail\t" >>"${OUT}/pairs.tsv"
      n_fail=$((n_fail + 1))
    fi
  done
done

echo "[$(date)] done ok=${n_ok} fail_or_empty=${n_fail}" | tee -a "${LOG}"
