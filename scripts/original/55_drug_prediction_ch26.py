#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Chapter 26 — drug prediction (STAT6 target track + SLC/OXPHOS signature reverse).

Tracks
  A) Target druggability: STAT6 pathway nodes (STAT6, JAKs, IL4R…) via Open Targets
  B) Signature reverse: NP disease-down / OXPHOS / heme signatures via Enrichr LINCS/Drug libs
  C) Migraine reference drug overlap + ranked candidate table + figures

vKO is frozen; this chapter does not claim wet-lab KO causality.
"""
from __future__ import annotations
import os

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
RES25 = ROOT / "data/08_results/25_keygene_mechanism"
OUT = ROOT / "data/08_results/26_drug_prediction"
for sub in [
    "00_signatures",
    "01_target_db",
    "02_connectivity",
    "03_migraine_drug_ref",
    "figures",
]:
    (OUT / sub).mkdir(parents=True, exist_ok=True)

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
ENRICHR_ADD = "https://maayanlab.cloud/Enrichr/addList"
ENRICHR_ENR = "https://maayanlab.cloud/Enrichr/enrich"

# Curated modules (human symbols) — align with ch25
OXPHOS = [
    "NDUFA1", "NDUFA4", "NDUFB3", "NDUFS2", "SDHA", "SDHB", "UQCRB", "UQCRC1",
    "COX4I1", "COX5A", "COX6A1", "COX7A2", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PF",
]
HEME = [
    "ALAS1", "ALAS2", "HMBS", "UROD", "CPOX", "PPOX", "FECH", "HMOX1", "HMOX2",
    "FTH1", "FTL", "TFRC", "SLC25A37", "SLC25A38",
]
STAT6_PATHWAY_TARGETS = [
    "STAT6", "JAK1", "JAK2", "JAK3", "TYK2", "IL4R", "IL13RA1", "IL4", "IL13",
]
SLC_DIRECT = ["SLC25A38"]

# Known migraine / headache drugs (reference set for overlap)
MIGRAINE_REF = {
    "sumatriptan": "triptan_5HT1B/1D",
    "rizatriptan": "triptan_5HT1B/1D",
    "zolmitriptan": "triptan_5HT1B/1D",
    "eletriptan": "triptan_5HT1B/1D",
    "naratriptan": "triptan_5HT1B/1D",
    "frovatriptan": "triptan_5HT1B/1D",
    "almotriptan": "triptan_5HT1B/1D",
    "erenumab": "CGRP_mAb",
    "fremanezumab": "CGRP_mAb",
    "galcanezumab": "CGRP_mAb",
    "eptinezumab": "CGRP_mAb",
    "ubrogepant": "gepant_CGRP_antagonist",
    "rimegepant": "gepant_CGRP_antagonist",
    "atogepant": "gepant_CGRP_antagonist",
    "zavegepant": "gepant_CGRP_antagonist",
    "topiramate": "preventive_AED",
    "valproate": "preventive_AED",
    "valproic acid": "preventive_AED",
    "propranolol": "preventive_beta_blocker",
    "metoprolol": "preventive_beta_blocker",
    "amitriptyline": "preventive_TCA",
    "venlafaxine": "preventive_SNRI",
    "onabotulinumtoxina": "preventive_BoNT",
    "botulinum toxin a": "preventive_BoNT",
    "dihydroergotamine": "ergot",
    "ergotamine": "ergot",
    "lasmiditan": "ditan_5HT1F",
    "aspirin": "analgesic_NSAID",
    "ibuprofen": "analgesic_NSAID",
    "naproxen": "analgesic_NSAID",
    "acetaminophen": "analgesic",
    "paracetamol": "analgesic",
}

ENRICHR_LIBS = [
    "LINCS_L1000_Chem_Pert_up",
    "LINCS_L1000_Chem_Pert_down",
    "Drug_Perturbations_from_GEO_2014",
    "Drug_Perturbations_from_GEO_up",
    "Drug_Perturbations_from_GEO_down",
    "DrugMatrix",
    "GDSC_Drug_toxicity_up",
]


def http_json(url: str, data: bytes | None = None, headers: dict | None = None, timeout: int = 90):
    req = urllib.request.Request(url, data=data, headers=headers or {})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode())


def ot_graphql(query: str, variables: dict | None = None):
    payload = json.dumps({"query": query, "variables": variables or {}}).encode()
    return http_json(
        OT_URL,
        data=payload,
        headers={"Content-Type": "application/json"},
        timeout=120,
    )


def mouse_to_human(g: str) -> str:
    """Simple Title-case mouse → HUMAN for curated panels."""
    if not g:
        return g
    if g.isupper():
        return g
    return g[0].upper() + g[1:] if len(g) > 1 else g.upper()


def build_signatures():
    rows = []

    # A: STAT6 pathway + top protein-coding-ish neighbors (filter weird names)
    neigh_s = pd.read_csv(
        RES25 / "01_seed_coexp/tg_GSE197289_pseudobulk/STAT6_top150_neighbors_pseudobulk.tsv",
        sep="\t",
    )
    stat6_genes = set(STAT6_PATHWAY_TARGETS)
    for g in neigh_s.gene.head(40):
        if isinstance(g, str) and g.replace("-", "").replace(".", "").isalnum() and not g.startswith("AP00"):
            if "." not in g and len(g) <= 15:
                stat6_genes.add(g)
    for g in sorted(stat6_genes):
        rows.append({"signature": "STAT6_immune_axis", "gene": g, "direction": "query_targets", "source": "pathway+neighbors"})

    # B: OXPHOS module (disease co-down support)
    for g in OXPHOS:
        rows.append({"signature": "Disease_NP_OXPHOS_module", "gene": g, "direction": "down_in_disease_model", "source": "ch25_curated"})

    # C: Heme + SLC axis
    for g in HEME:
        rows.append({"signature": "Disease_NP_heme_SLC_axis", "gene": g, "direction": "down_in_disease_model", "source": "ch25_curated"})

    # D: NP pseudobulk genes down in both IS and CSD (from contrasts)
    pb = pd.read_csv(
        RES25 / "03_independent/mouse_TG_NP_SLC_boost/np_pseudobulk/NP_pseudobulk_contrasts.tsv",
        sep="\t",
    )
    both_down = pb[
        (pb.dir_IS == "down")
        & (pb.dir_CSD == "down")
        & (pb.padj_NvIS < 0.1)
        & (pb.padj_NvCSD < 0.1)
    ]
    for _, r in both_down.iterrows():
        rows.append({
            "signature": "Disease_NP_pb_both_down",
            "gene": r.gene_human,
            "direction": "down_in_IS_and_CSD",
            "source": f"NP_pb padj_IS={r.padj_NvIS:.3g};padj_CSD={r.padj_NvCSD:.3g}",
        })

    # E: SLC neighbors intersect mito-ish (top 30 clean symbols)
    neigh_l = pd.read_csv(
        RES25 / "01_seed_coexp/tg_GSE197289_pseudobulk/SLC25A38_top150_neighbors_pseudobulk.tsv",
        sep="\t",
    )
    n_add = 0
    for g in neigh_l.gene:
        if n_add >= 30:
            break
        if isinstance(g, str) and g.replace("-", "").isalnum() and "." not in g and len(g) <= 12:
            rows.append({
                "signature": "SLC25A38_neighbor_top30",
                "gene": g,
                "direction": "coexpression",
                "source": "tg_pseudobulk_neighbors",
            })
            n_add += 1

    sig = pd.DataFrame(rows).drop_duplicates(subset=["signature", "gene"])
    sig.to_csv(OUT / "00_signatures/all_signatures_long.tsv", sep="\t", index=False)
    summary = sig.groupby("signature").size().reset_index(name="n_genes")
    summary.to_csv(OUT / "00_signatures/signature_sizes.tsv", sep="\t", index=False)

    # write gene lists for Enrichr
    for name, sub in sig.groupby("signature"):
        genes = sorted(sub.gene.unique())
        (OUT / "00_signatures" / f"{name}.genes.txt").write_text("\n".join(genes) + "\n")

    return sig


STAGE_TO_PHASE = {
    "APPROVAL": 4,
    "PHASE_IV": 4,
    "PHASE_III": 3,
    "PHASE_II": 2,
    "PHASE_I": 1,
    "PHASE_0": 0,
    "EARLY": 0,
    "UNKNOWN": 0,
}


def fetch_ot_drugs_for_symbol(symbol: str) -> list[dict]:
    """Open Targets: map symbol → drugs via drugAndClinicalCandidates (API v4)."""
    q_id = """
    query ($q: String!) {
      search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 1}) {
        hits { id name entity }
      }
    }
    """
    try:
        d = ot_graphql(q_id, {"q": symbol})
    except Exception as e:
        return [{"query_symbol": symbol, "error": f"search_failed:{e}"}]
    hits = (((d or {}).get("data") or {}).get("search") or {}).get("hits") or []
    if not hits:
        return [{"query_symbol": symbol, "ensembl_id": "", "drug_name": "", "status": "no_target_hit"}]
    ens = hits[0]["id"]
    q_drugs = """
    query ($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        drugAndClinicalCandidates {
          count
          rows {
            id
            maxClinicalStage
            drug { id name drugType maximumClinicalStage }
            diseases { disease { id name } }
          }
        }
      }
    }
    """
    try:
        d2 = ot_graphql(q_drugs, {"ensemblId": ens})
    except Exception as e:
        return [{"query_symbol": symbol, "ensembl_id": ens, "error": f"drugs_failed:{e}"}]
    tgt = (((d2 or {}).get("data") or {}).get("target")) or {}
    kd = tgt.get("drugAndClinicalCandidates") or {}
    rows = kd.get("rows") or []
    if not rows:
        return [{
            "query_symbol": symbol,
            "ensembl_id": ens,
            "approved_symbol": tgt.get("approvedSymbol", symbol),
            "drug_name": "",
            "phase": "",
            "phase_num": 0,
            "drug_type": "",
            "moa": "",
            "disease": "",
            "is_approved": False,
            "status": "no_known_drugs",
        }]
    out = []
    seen = set()
    for r in rows:
        drug = (r.get("drug") or {})
        name = (drug.get("name") or "").strip()
        stage = r.get("maxClinicalStage") or drug.get("maximumClinicalStage") or ""
        diseases = []
        for di in (r.get("diseases") or []):
            dd = (di or {}).get("disease") or {}
            if dd.get("name"):
                diseases.append(dd["name"])
        disease = "; ".join(diseases[:5])
        key = (name.lower(), stage, disease[:40])
        if not name or key in seen:
            continue
        seen.add(key)
        phase_num = STAGE_TO_PHASE.get(str(stage).upper(), 0)
        out.append({
            "query_symbol": symbol,
            "ensembl_id": ens,
            "approved_symbol": tgt.get("approvedSymbol", symbol),
            "drug_name": name,
            "phase": stage,
            "phase_num": phase_num,
            "drug_type": drug.get("drugType"),
            "moa": "",
            "disease": disease,
            "is_approved": str(stage).upper() == "APPROVAL",
            "status": "hit",
        })
    return out


def run_target_track():
    targets = STAT6_PATHWAY_TARGETS + SLC_DIRECT + ["CALCA", "CALCB", "CALCRL", "RAMP1", "HTR1B", "HTR1D"]
    all_rows = []
    for sym in targets:
        print(f"  Open Targets: {sym}")
        rows = fetch_ot_drugs_for_symbol(sym)
        all_rows.extend(rows)
        time.sleep(0.35)
    df = pd.DataFrame(all_rows)
    df.to_csv(OUT / "01_target_db/opentargets_known_drugs_raw.tsv", sep="\t", index=False)

    hits = df[df.get("status", pd.Series(dtype=str)) == "hit"].copy() if "status" in df.columns else df.copy()
    if len(hits) and "drug_name" in hits.columns:
        hits = hits[hits.drug_name.fillna("").str.len() > 0]
        if "phase_num" not in hits.columns:
            hits["phase_num"] = pd.to_numeric(hits.get("phase"), errors="coerce").fillna(0)
        hits = hits.sort_values(["query_symbol", "phase_num", "is_approved"], ascending=[True, False, False])
        hits.to_csv(OUT / "01_target_db/opentargets_known_drugs_hits.tsv", sep="\t", index=False)
        summ = (
            hits.groupby("query_symbol")
            .agg(
                n_drug_rows=("drug_name", "size"),
                n_unique_drugs=("drug_name", lambda s: s.str.lower().nunique()),
                max_phase=("phase_num", "max"),
                example_drugs=("drug_name", lambda s: "; ".join(list(dict.fromkeys(s.astype(str)))[:5])),
            )
            .reset_index()
        )
    else:
        summ = pd.DataFrame({"query_symbol": targets, "n_unique_drugs": 0, "note": "no hits or API empty"})
    # ensure SLC appears in summary even if empty
    for sym in targets:
        if "query_symbol" in summ.columns and sym not in set(summ.query_symbol):
            summ = pd.concat([summ, pd.DataFrame([{
                "query_symbol": sym, "n_drug_rows": 0, "n_unique_drugs": 0,
                "max_phase": 0, "example_drugs": "",
            }])], ignore_index=True)
    summ.to_csv(OUT / "01_target_db/target_druggability_summary.tsv", sep="\t", index=False)

    # literature / class notes
    notes = pd.DataFrame([
        {
            "track": "STAT6_immune",
            "note": "STAT6 rarely directly drugged; JAK1/2/3 inhibitors are the practical on-pathway pharmacology.",
        },
        {
            "track": "SLC25A38_mito",
            "note": "SLC25A38 has essentially no direct clinical pharmacology; use OXPHOS/heme signature reverse (track B), not target chase.",
        },
        {
            "track": "migraine_ref_targets",
            "note": "CALCA/CALCRL/RAMP1/HTR1B/D included as positive-control target classes (CGRP / triptan axis).",
        },
    ])
    notes.to_csv(OUT / "01_target_db/track_interpretation_notes.tsv", sep="\t", index=False)
    return df, summ


def enrichr_add_list(genes: list[str], description: str) -> str:
    """Enrichr requires multipart/form-data (urlencoded returns HTTP 400)."""
    boundary = "----CursorEnrichrBoundary7MA4YWxk"
    parts = [
        f"--{boundary}",
        'Content-Disposition: form-data; name="list"',
        "",
        "\n".join(genes),
        f"--{boundary}",
        'Content-Disposition: form-data; name="description"',
        "",
        description,
        f"--{boundary}--",
        "",
    ]
    data = "\r\n".join(parts).encode()
    res = http_json(
        ENRICHR_ADD,
        data=data,
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    return res["userListId"]


def enrichr_enrich(user_list_id: str, library: str) -> list:
    url = f"{ENRICHR_ENR}?userListId={user_list_id}&backgroundType={urllib.parse.quote(library)}"
    try:
        return http_json(url)
    except urllib.error.HTTPError:
        return {}


def parse_enrichr_term(term: str) -> dict:
    """LINCS terms often look like 'DrugName-dose-cell-time' or similar."""
    drug = term.split("-")[0].strip() if term else ""
    # GEO drug libs: 'DrugName_GEO...' or 'drug name up'
    if "_" in term and drug.lower() in {"up", "down"}:
        drug = term.split("_")[0]
    low = term.lower()
    mig = ""
    for m, klass in MIGRAINE_REF.items():
        if m in low or m.replace(" ", "") in low.replace(" ", ""):
            mig = klass
            break
    return {"term": term, "drug_guess": drug, "migraine_class": mig}


def run_connectivity(sig: pd.DataFrame):
    # signatures to reverse: disease-down style
    use_names = [
        "Disease_NP_OXPHOS_module",
        "Disease_NP_heme_SLC_axis",
        "Disease_NP_pb_both_down",
        "STAT6_immune_axis",
    ]
    all_hits = []
    for sname in use_names:
        genes = sig.loc[sig.signature == sname, "gene"].astype(str).unique().tolist()
        genes = [g for g in genes if g and g.lower() != "nan"]
        if len(genes) < 3:
            print(f"  skip {sname}: n={len(genes)}")
            continue
        print(f"  Enrichr addList: {sname} n={len(genes)}")
        try:
            uid = enrichr_add_list(genes, sname)
        except Exception as e:
            print(f"    addList failed: {e}")
            continue
        time.sleep(0.4)
        for lib in ENRICHR_LIBS:
            try:
                raw = enrichr_enrich(uid, lib)
            except Exception as e:
                print(f"    enrich fail {lib}: {e}")
                continue
            # response: {library: [[term, pval, zscore, combined, overlapping, adjusted, ...], ...]}
            rows = raw.get(lib) if isinstance(raw, dict) else None
            if not rows:
                # sometimes returns list wrapper
                if isinstance(raw, list) and raw:
                    rows = raw
                else:
                    continue
            for i, rec in enumerate(rows[:50]):
                # Enrichr format: [rank?, term, pval, odds, combined, genes, adj_p, ...] varies
                # Standard: Term, P-value, Odds Ratio, Combined Score, Overlapping Genes, Adjusted P-value
                try:
                    term = rec[1] if not isinstance(rec[0], str) else rec[0]
                    # detect layout
                    if isinstance(rec[0], str):
                        term, pval, odds, combined, genes_ov, adj = rec[0], rec[1], rec[2], rec[3], rec[5], rec[6]
                    else:
                        # [idx, term, p, z/odds, combined, genes, adj, ...]
                        term = rec[1]
                        pval = rec[2]
                        odds = rec[3]
                        combined = rec[4]
                        genes_ov = rec[5]
                        adj = rec[6] if len(rec) > 6 else np.nan
                except Exception:
                    continue
                meta = parse_enrichr_term(str(term))
                # For disease-DOWN signatures, Chem_Pert_up / GEO_up = candidate reverse
                reverse_lib = ("_up" in lib.lower()) or (lib == "LINCS_L1000_Chem_Pert_up") or (
                    lib == "Drug_Perturbations_from_GEO_2014"
                )
                all_hits.append({
                    "signature": sname,
                    "library": lib,
                    "term": term,
                    "drug_guess": meta["drug_guess"],
                    "migraine_class_if_known": meta["migraine_class"],
                    "pval": pval,
                    "odds_or_z": odds,
                    "combined_score": combined,
                    "adjusted_pval": adj,
                    "overlap_genes": genes_ov if isinstance(genes_ov, str) else ";".join(genes_ov) if isinstance(genes_ov, list) else str(genes_ov),
                    "intended_as_reverse": reverse_lib,
                    "rank_in_lib": i + 1,
                })
            time.sleep(0.25)

    hit_df = pd.DataFrame(all_hits)
    hit_df.to_csv(OUT / "02_connectivity/enrichr_drug_connectivity_raw.tsv", sep="\t", index=False)

    if len(hit_df) == 0:
        return hit_df, pd.DataFrame()

    # Prefer reverse libraries for mito/OXPHOS/disease-down signatures
    rev = hit_df[hit_df.intended_as_reverse].copy()
    if len(rev) == 0:
        rev = hit_df.copy()
    rev["combined_score"] = pd.to_numeric(rev.combined_score, errors="coerce")
    rev["adjusted_pval"] = pd.to_numeric(rev.adjusted_pval, errors="coerce")
    rev = rev.sort_values(["signature", "combined_score"], ascending=[True, False])

    # collapse by drug_guess within signature
    rev["drug_key"] = rev.drug_guess.fillna("").str.lower().str.strip()
    top = (
        rev[rev.drug_key.str.len() > 1]
        .groupby(["signature", "drug_key"], as_index=False)
        .agg(
            best_combined=("combined_score", "max"),
            best_adj_p=("adjusted_pval", "min"),
            n_lib_hits=("library", "nunique"),
            example_term=("term", "first"),
            migraine_class=("migraine_class_if_known", lambda s: next((x for x in s if x), "")),
            libraries=("library", lambda s: ";".join(sorted(set(s))[:4])),
        )
        .sort_values(["signature", "best_combined"], ascending=[True, False])
    )
    top.to_csv(OUT / "02_connectivity/connectivity_by_drug_collapsed.tsv", sep="\t", index=False)

    # top reverse hits overall for mito signatures
    mito_sig = top[top.signature.isin([
        "Disease_NP_OXPHOS_module",
        "Disease_NP_heme_SLC_axis",
        "Disease_NP_pb_both_down",
    ])].copy()
    mito_sig.head(40).to_csv(OUT / "02_connectivity/top_reverse_hits_mito_signatures.tsv", sep="\t", index=False)

    stat_sig = top[top.signature == "STAT6_immune_axis"].copy()
    stat_sig.head(40).to_csv(OUT / "02_connectivity/top_hits_STAT6_signature.tsv", sep="\t", index=False)

    return hit_df, top


def write_migraine_ref():
    ref = pd.DataFrame([
        {"drug": k, "class": v, "role": "reference_known_migraine_or_analgesic"}
        for k, v in MIGRAINE_REF.items()
    ])
    ref.to_csv(OUT / "03_migraine_drug_ref/migraine_reference_drugs.tsv", sep="\t", index=False)
    return ref


def rank_candidates(ot_hits: pd.DataFrame, conn_top: pd.DataFrame):
    rows = []

    # Track A from Open Targets
    if len(ot_hits) and "status" in ot_hits.columns:
        A = ot_hits[ot_hits.status == "hit"].copy()
        A = A[A.drug_name.fillna("").astype(str).str.len() > 0]
        A["phase_num"] = pd.to_numeric(A.phase, errors="coerce").fillna(0)
        for drug, sub in A.groupby(A.drug_name.str.lower()):
            max_phase = float(pd.to_numeric(sub.phase_num, errors="coerce").fillna(0).max())
            symbols = ";".join(sorted(sub.query_symbol.unique()))
            approved = bool(sub.is_approved.fillna(False).astype(bool).any()) if "is_approved" in sub.columns else max_phase >= 4
            mig_t = any(s in {"CALCA", "CALCB", "CALCRL", "RAMP1", "HTR1B", "HTR1D"} for s in sub.query_symbol)
            stat_t = any(s in STAT6_PATHWAY_TARGETS for s in sub.query_symbol)
            slc_t = any(s == "SLC25A38" for s in sub.query_symbol)
            track = "migraine_ref_target" if mig_t else ("STAT6_pathway_target" if stat_t else ("SLC_direct_target" if slc_t else "other_target"))
            score = 0.35 * (max_phase / 4.0) + 0.25 * (1.0 if approved else 0.0) + 0.25 * (1.0 if mig_t else 0.0) + 0.15 * (1.0 if stat_t else 0.0)
            if slc_t:
                score += 0.05
            disease_note = ""
            if "disease" in sub.columns and sub.disease.notna().any():
                disease_note = str(sub.disease.dropna().iloc[0])[:120]
            rows.append({
                "drug": sub.drug_name.iloc[0],
                "track": track,
                "evidence": "OpenTargets_drugAndClinicalCandidates",
                "targets": symbols,
                "max_phase": max_phase,
                "is_approved": approved,
                "connectivity_score": np.nan,
                "migraine_class": MIGRAINE_REF.get(drug, ""),
                "score": score,
                "note": disease_note,
            })

    # Track B from connectivity
    if len(conn_top):
        for _, r in conn_top.iterrows():
            drug = str(r.drug_key)
            if len(drug) < 3:
                continue
            cs = float(r.best_combined) if pd.notna(r.best_combined) else 0.0
            # normalize combined score roughly
            conn_s = min(cs / 200.0, 1.0) if cs > 0 else 0.0
            mig = r.migraine_class if isinstance(r.migraine_class, str) else ""
            if r.signature.startswith("Disease_NP") or "heme" in r.signature or "OXPHOS" in r.signature:
                track = "SLC_mito_signature_reverse"
            elif "STAT6" in r.signature:
                track = "STAT6_signature_connectivity"
            else:
                track = "other_signature"
            score = 0.45 * conn_s + 0.25 * (1.0 if mig else 0.0) + 0.15 * min(r.n_lib_hits / 3.0, 1.0)
            rows.append({
                "drug": drug,
                "track": track,
                "evidence": f"Enrichr:{r.signature}",
                "targets": "",
                "max_phase": np.nan,
                "is_approved": "",
                "connectivity_score": cs,
                "migraine_class": mig,
                "score": score,
                "note": str(r.example_term)[:120],
            })

    cand = pd.DataFrame(rows)
    if len(cand) == 0:
        cand.to_csv(OUT / "04_ranked_candidates.tsv", sep="\t", index=False)
        return cand

    # collapse duplicate drug+track keeping max score
    cand["drug_key"] = cand.drug.str.lower()
    cand = (
        cand.sort_values("score", ascending=False)
        .groupby(["drug_key", "track"], as_index=False)
        .first()
    )
    cand = cand.sort_values("score", ascending=False)
    cand.to_csv(OUT / "04_ranked_candidates.tsv", sep="\t", index=False)

    # top tables by track
    for tr, name in [
        ("STAT6_pathway_target", "top_STAT6_pathway_target_drugs.tsv"),
        ("SLC_mito_signature_reverse", "top_SLC_mito_signature_reverse.tsv"),
        ("migraine_ref_target", "top_migraine_ref_target_drugs.tsv"),
        ("STAT6_signature_connectivity", "top_STAT6_signature_connectivity.tsv"),
    ]:
        sub = cand[cand.track == tr].head(25)
        sub.to_csv(OUT / "02_connectivity" / name if "signature" in tr or "reverse" in tr else OUT / "01_target_db" / name, sep="\t", index=False)
        # also always under OUT root copies for reverse
        sub.to_csv(OUT / name, sep="\t", index=False)

    return cand


def make_figures(cand: pd.DataFrame, ot_summ: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.2))

    # Left: target druggability n unique drugs
    ax = axes[0]
    if len(ot_summ) and "n_unique_drugs" in ot_summ.columns:
        s = ot_summ.sort_values("n_unique_drugs", ascending=True).tail(12)
        ax.barh(s.query_symbol, s.n_unique_drugs, color="#4C72B0")
        ax.set_xlabel("# unique drugs (Open Targets)")
        ax.set_title("A  Target track (STAT6 pathway vs SLC)", loc="left", fontweight="bold")
    else:
        ax.text(0.5, 0.5, "No OT summary", ha="center")
        ax.set_axis_off()

    # Right: top connectivity / ranked by track
    ax = axes[1]
    if len(cand):
        show = cand[cand.track.isin([
            "SLC_mito_signature_reverse",
            "STAT6_pathway_target",
            "STAT6_signature_connectivity",
            "migraine_ref_target",
        ])].head(15)
        colors = {
            "SLC_mito_signature_reverse": "#D73027",
            "STAT6_pathway_target": "#4575B4",
            "STAT6_signature_connectivity": "#74ADD1",
            "migraine_ref_target": "#1A9850",
        }
        y = np.arange(len(show))[::-1]
        ax.barh(y, show.score.values, color=[colors.get(t, "gray") for t in show.track])
        ax.set_yticks(y)
        labels = [f"{d[:22]}" for d in show.drug.astype(str)]
        ax.set_yticklabels(labels, fontsize=8)
        ax.set_xlabel("composite score")
        ax.set_title("B  Ranked candidates (multi-track)", loc="left", fontweight="bold")
        handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in colors.values()]
        ax.legend(handles, list(colors.keys()), fontsize=6, loc="lower right")
    else:
        ax.text(0.5, 0.5, "No candidates", ha="center")
        ax.set_axis_off()

    fig.suptitle("Chapter 26 drug prediction — STAT6 targets + SLC/OXPHOS signature reverse", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / "figures/Fig_ch26_drug_prediction_overview.png", dpi=180)
    fig.savefig(OUT / "figures/Fig_ch26_drug_prediction_overview.pdf")
    plt.close()


def write_readme(sig: pd.DataFrame, cand: pd.DataFrame):
    n_sig = sig.groupby("signature").size().to_dict()
    top_lines = []
    if len(cand):
        for tr in ["STAT6_pathway_target", "SLC_mito_signature_reverse", "migraine_ref_target"]:
            sub = cand[cand.track == tr].head(5)
            if len(sub):
                top_lines.append(f"### {tr}")
                for _, r in sub.iterrows():
                    top_lines.append(f"- {r.drug} (score={r.score:.3f}; {r.evidence})")
    text = f"""# 26_drug_prediction

Dual-track drug chapter (vKO frozen in ch25).

## Tracks
- **A STAT6 pathway targets**: Open Targets known drugs for STAT6 / JAKs / IL4R (JAK = on-pathway pharmacology, not a new core gene).
- **B SLC/mito signature reverse**: Enrichr LINCS/Drug libraries queried with OXPHOS + heme/SLC + NP both-down signatures. Finds compounds associated with reversing disease-down programs — **not** direct SLC25A38 binders.
- **C Migraine reference**: CGRP / triptan / preventive list for overlap sanity check.

## Signature sizes
{chr(10).join(f'- `{k}`: {v} genes' for k, v in n_sig.items())}

## Key outputs
- `00_signatures/` — gene lists
- `01_target_db/opentargets_known_drugs_hits.tsv` — target track
- `02_connectivity/connectivity_by_drug_collapsed.tsv` — signature connectivity
- `04_ranked_candidates.tsv` — master ranking
- `figures/Fig_ch26_drug_prediction_overview.png`

## Top glimpses
{chr(10).join(top_lines) if top_lines else '_run incomplete or empty_'}

## Caveats
- Connectivity is associative (L1000/GEO drug signatures), not clinical proof.
- SLC25A38 direct druggability expected near-zero; interpret track B as pathway-level hypothesis.
- STAT6 often lacks direct binders; prioritize JAK inhibitors as pathway pharmacology.

Generated by `scripts/55_drug_prediction_ch26.py`.
"""
    (OUT / "README.md").write_text(text)


def main():
    print("=== 26 drug prediction ===")
    print("[1] signatures")
    sig = build_signatures()
    print(sig.groupby("signature").size())

    print("[2] migraine ref")
    write_migraine_ref()

    print("[3] Open Targets")
    ot_raw, ot_summ = run_target_track()

    print("[4] Enrichr connectivity")
    raw_conn, conn_top = run_connectivity(sig)

    print("[5] rank + figures")
    ot_hits = ot_raw if isinstance(ot_raw, pd.DataFrame) else pd.DataFrame()
    cand = rank_candidates(ot_hits, conn_top if isinstance(conn_top, pd.DataFrame) else pd.DataFrame())
    make_figures(cand, ot_summ if isinstance(ot_summ, pd.DataFrame) else pd.DataFrame())
    write_readme(sig, cand)

    # update ch25 pointer
    readme25 = RES25 / "README.md"
    if readme25.exists():
        t = readme25.read_text()
        t2 = t.replace("Drug chapter 26: not in this run", "Drug chapter 26: see `../26_drug_prediction/`")
        if t2 != t:
            readme25.write_text(t2)

    print("DONE →", OUT)
    print("candidates:", len(cand))


if __name__ == "__main__":
    main()
