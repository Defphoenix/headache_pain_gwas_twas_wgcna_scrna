#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Fig7 S1b/c — formal CMap connectivity τ (not Enrichr).

Priority:
  1) CLUE Query API (sig_gutc_tool / Touchstone) → ps_pert_summary τ ∈ [-100, 100]
     Requires env CLUE_USER_KEY or file meta/clue_user_key.txt
  2) Local Level5 gctx (cmapPy) → WTCS + empirical τ vs Touchstone null
     Requires meta/lincs/level5*.gctx (+ gene_info)

Outputs under 01_cmap_tau/ for Panel A (cell×drug τ heatmap) and Panel B (ranked reverse).
"""
from __future__ import annotations

import json
import os
import subprocess
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ["MIGRAINE_PROJECT_ROOT"])
SIG = ROOT / "data/08_results/27_fig7_sc_drug/00_signatures"
OUT = ROOT / "data/08_results/27_fig7_sc_drug/01_cmap_tau"
META = ROOT / "data/08_results/27_fig7_sc_drug/meta"
LINCS = META / "lincs"
FIG = ROOT / "figures/fig7_candidates"
for p in (OUT, LINCS, FIG):
    p.mkdir(parents=True, exist_ok=True)

CLUE_JOBS = "https://api.clue.io/api/jobs"
LEVEL5_URL = (
    "https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/"
    "level5_beta_trt_cp_n720216x12328.gctx"
)
GENE_INFO_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/"
    "GSE92742_Broad_LINCS_gene_info.txt.gz"
)


def clue_key() -> str | None:
    k = os.environ.get("CLUE_USER_KEY") or os.environ.get("user_key")
    if k:
        return k.strip()
    f = META / "clue_user_key.txt"
    if f.exists():
        return f.read_text().strip() or None
    return None


def read_gmt(path: Path) -> dict[str, list[str]]:
    out = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        out[parts[0]] = [g for g in parts[2:] if g]
    return out


def submit_clue(key: str, name: str, up: list[str], dn: list[str]) -> str:
    """Submit L1000 Touchstone query (JSON body; Entrez IDs); return job_id."""
    # serialized GMT: name \t \t gene1 \t gene2 ...  (Entrez IDs required)
    up_s = name + "\t\t" + "\t".join(str(x) for x in up)
    dn_s = name + "\t\t" + "\t".join(str(x) for x in dn)
    payload = {
        "tool_id": "sig_gutc_tool",
        "name": name,
        "data_type": "L1000",
        "dataset": "Touchstone",
        "ignoreWarnings": True,
        "uptag-cmapfile": up_s,
        "dntag-cmapfile": dn_s,
    }
    req = urllib.request.Request(
        CLUE_JOBS,
        data=json.dumps(payload).encode(),
        headers={
            "user_key": key,
            "Content-Type": "application/json",
            "Accept": "application/json",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=120) as resp:
            body = json.loads(resp.read().decode())
    except urllib.error.HTTPError as e:
        err = e.read().decode() if hasattr(e, "read") else str(e)
        raise RuntimeError(f"CLUE submit HTTP {e.code}: {err[:800]}") from e
    job_id = body.get("job_id") or body.get("id") or (body.get("result") or {}).get("job_id")
    if not job_id:
        raise RuntimeError(f"CLUE submit failed: {body}")
    return str(job_id)


def _clue_get_json(key: str, url: str) -> dict | list:
    req = urllib.request.Request(url, headers={"user_key": key, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode())


def poll_clue(key: str, job_id: str, timeout_s: int = 7200) -> dict:
    """Poll until completed. Prefer /jobs list (has download_url) over findByJobId."""
    t0 = time.time()
    list_url = (
        "https://api.clue.io/api/jobs?filter="
        + urllib.parse.quote(json.dumps({"where": {"job_id": job_id}, "limit": 1}))
    )
    find_url = f"https://api.clue.io/api/jobs/findByJobId/{job_id}"
    while time.time() - t0 < timeout_s:
        payload: dict = {}
        try:
            listed = _clue_get_json(key, list_url)
            if isinstance(listed, list) and listed:
                payload = listed[0]
            elif isinstance(listed, dict):
                payload = listed
        except Exception:
            payload = {}
        if not payload.get("download_url"):
            try:
                payload = _clue_get_json(key, find_url)  # type: ignore[assignment]
            except Exception as e:
                print(f"  poll error: {e}", flush=True)
                time.sleep(30)
                continue
        st = payload.get("download_status") or payload.get("status")
        dl = payload.get("download_url") or (payload.get("result") or {}).get("download_url")
        if isinstance(dl, str) and dl.startswith("//"):
            dl = "https:" + dl
            payload["download_url"] = dl
        if st == "completed" and dl:
            payload["download_url"] = dl
            return payload
        if st in {"failed", "error"}:
            err = payload.get("errorMessage") or payload.get("error") or payload
            raise RuntimeError(f"CLUE job failed: {err}")
        print(f"  poll {job_id} status={st}", flush=True)
        time.sleep(30)
    raise TimeoutError(f"CLUE job {job_id} not done in {timeout_s}s")


def download(url: str, dest: Path) -> None:
    """Robust download via curl (urlretrieve stalled mid-file on large CLUE tarballs)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if url.startswith("//"):
        url = "https:" + url
    # verify existing
    if dest.exists() and dest.stat().st_size > 1_000_000:
        try:
            mode = "r:gz" if dest.name.endswith(".gz") else "r:"
            with tarfile.open(dest, mode) as tar:
                _ = tar.getmembers()[:1]
            print(f"reuse {dest} ({dest.stat().st_size} bytes)", flush=True)
            return
        except Exception:
            print(f"corrupt reuse removed: {dest}", flush=True)
            dest.unlink()

    tmp = dest.with_suffix(dest.suffix + ".partial")
    if tmp.exists():
        tmp.unlink()
    print(f"download {url} -> {dest}", flush=True)
    # Prefer curl: resume + retries; fall back to urllib chunked
    curl = Path("/usr/bin/curl")
    if curl.exists():
        cmd = [
            str(curl), "-L", "--fail", "--retry", "5", "--retry-delay", "5",
            "--connect-timeout", "30",
            "-o", str(tmp), url,
        ]
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"curl download failed: {p.stderr[-500:]}")
    else:
        with urllib.request.urlopen(url, timeout=600) as resp, open(tmp, "wb") as out:
            while True:
                chunk = resp.read(1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
    # validate tar
    mode = "r:gz"
    try:
        with tarfile.open(tmp, "r:gz") as tar:
            n = len(tar.getmembers())
    except Exception:
        with tarfile.open(tmp, "r:") as tar:
            n = len(tar.getmembers())
        mode = "r:"
        # rewrite dest without .gz if needed
    tmp.replace(dest)
    print(f"  downloaded OK ({dest.stat().st_size} bytes, {n} members, mode={mode})", flush=True)


def parse_clue_tau_tarball(tar_path: Path, query_name: str) -> pd.DataFrame:
    """Extract ps_pert_summary τ from CLUE result tarball."""
    rows = []
    # detect gzip vs plain tar
    mode = "r:gz"
    try:
        with tarfile.open(tar_path, "r:gz") as _:
            pass
    except Exception:
        mode = "r:"
    with tarfile.open(tar_path, mode) as tar:
        members = [m for m in tar.getmembers() if "ps_pert_summary" in m.name]
        if not members:
            members = [m for m in tar.getmembers() if "ps_pert" in m.name and m.name.endswith((".gctx", ".txt", ".tsv", ".gct"))]
        if not members:
            names = [m.name for m in tar.getmembers()][:40]
            raise FileNotFoundError(f"no ps_pert* in tarball; sample={names}")
        # prefer gctx then txt
        members = sorted(members, key=lambda m: (0 if m.name.endswith(".gctx") else 1, m.name))
        m = members[0]
        extracted = OUT / "clue_raw" / f"{query_name.replace('/', '_')}__{Path(m.name).name}"
        extracted.parent.mkdir(parents=True, exist_ok=True)
        with tar.extractfile(m) as src, open(extracted, "wb") as dst:
            dst.write(src.read())
        print(f"  extracted {m.name} -> {extracted.name}", flush=True)

        if extracted.suffix == ".gctx" or extracted.name.endswith(".gctx"):
            from cmapPy.pandasGEXpress.parse import parse as gctx_parse

            g = gctx_parse(str(extracted))
            mat = g.data_df
            if query_name in mat.index:
                ser = mat.loc[query_name]
            elif query_name in mat.columns:
                ser = mat[query_name]
            else:
                ser = mat.iloc[0] if mat.shape[0] == 1 else mat.iloc[:, 0]
            for pert, tau in ser.items():
                rows.append({"query": query_name, "pert": pert, "tau": float(tau)})
        else:
            # text table
            df = pd.read_csv(extracted, sep="\t")
            # common CLUE columns
            tau_col = next((c for c in df.columns if c.lower() in ("tau", "score", "raw_cs", "cs")), None)
            pert_col = next((c for c in df.columns if c.lower() in ("pert_iname", "pert", "name", "id")), None)
            if tau_col is None or pert_col is None:
                raise RuntimeError(f"cannot parse tau table cols={list(df.columns)[:20]}")
            for _, r in df.iterrows():
                rows.append({"query": query_name, "pert": r[pert_col], "tau": float(r[tau_col])})
    return pd.DataFrame(rows)


def local_wtcs_tau() -> None:
    """Compute WTCS + empirical τ if Level5 gctx is present."""
    gctx_cands = list(LINCS.glob("level5*.gctx")) + list(LINCS.glob("*.gctx"))
    if not gctx_cands:
        (OUT / "LOCAL_LEVEL5_MISSING.txt").write_text(
            "Place LINCS Level5 compound gctx under meta/lincs/ "
            f"(e.g. download {LEVEL5_URL}) then re-run.\n"
            "Formal τ also available via CLUE_USER_KEY → API path.\n"
        )
        print("No local Level5 gctx — wrote LOCAL_LEVEL5_MISSING.txt")
        return

    from cmapPy.pandasGEXpress.parse import parse as gctx_parse

    gctx_path = gctx_cands[0]
    print(f"local Level5: {gctx_path}")
    # Load metadata only first — full matrix may be huge; use exemplar filter if siginfo present
    siginfo = META / "siginfo_beta.txt"
    exemplar_ids = None
    if siginfo.exists() and siginfo.stat().st_size > 1_000_000:
        si = pd.read_csv(siginfo, sep="\t", low_memory=False)
        ex = si[(si.get("pert_type") == "trt_cp") & (si.get("is_exemplar_sig") == 1)]
        exemplar_ids = ex["sig_id"].astype(str).tolist()
        print(f"exemplar signatures: {len(exemplar_ids)}")

    # Parse a column subset if possible
    if exemplar_ids and len(exemplar_ids) > 5000:
        exemplar_ids = exemplar_ids[:5000]
    g = gctx_parse(str(gctx_path), cid=exemplar_ids) if exemplar_ids else gctx_parse(str(gctx_path))
    mat = g.data_df  # genes × signatures
    # map gene ids to symbols if needed
    gene_info = META / "gene_info.txt.gz"
    if gene_info.exists():
        gi = pd.read_csv(gene_info, sep="\t", compression="gzip")
        id2sym = dict(zip(gi["pr_gene_id"].astype(str), gi["pr_gene_symbol"].astype(str)))
        mat = mat.rename(index=lambda i: id2sym.get(str(i), str(i)))

    up = read_gmt(SIG / "uptag.gmt")
    dn = read_gmt(SIG / "dntag.gmt")
    # pair UP/DN by prefix
    queries = []
    for uk in up:
        base = uk.replace("__UP", "")
        dk = base + "__DN"
        if dk in dn:
            queries.append((base, up[uk], dn[dk]))

    def enrich(score: np.ndarray, genes: list[str], universe: list[str]) -> float:
        """Weighted KS enrichment (CMap WTCS component)."""
        idx = {g: i for i, g in enumerate(universe)}
        hits = sorted([idx[g] for g in genes if g in idx])
        if len(hits) < 2:
            return 0.0
        n = len(universe)
        nh = len(hits)
        # rank by descending score
        order = np.argsort(-score)
        ranks = np.empty(n, dtype=int)
        ranks[order] = np.arange(n)
        hit_ranks = np.sort(ranks[hits])
        # tag weights = |score|
        abs_s = np.abs(score)
        total = abs_s[hits].sum()
        if total <= 0:
            return 0.0
        # running enrichment
        phit = np.zeros(n)
        for i, gix in enumerate(hits):
            phit[ranks[gix]] = abs_s[gix] / total
        phit = np.cumsum(phit)
        pmiss = np.cumsum(~np.isin(np.arange(n), hit_ranks)) / (n - nh)
        # map miss onto rank order positions
        # simpler classic: walk in score order
        is_hit = np.zeros(n, dtype=bool)
        is_hit[hit_ranks] = True
        walk_hit = np.zeros(n)
        walk_miss = np.zeros(n)
        wh = wm = 0.0
        for r in range(n):
            gi = order[r]
            if gi in set(hits):  # slow — fix below
                wh += abs_s[gi] / total
            else:
                wm += 1.0 / (n - nh)
            walk_hit[r] = wh
            walk_miss[r] = wm
        # fix is_hit in order space
        hitset = set(hits)
        wh = wm = 0.0
        for r in range(n):
            gi = order[r]
            if gi in hitset:
                wh += abs_s[gi] / total
            else:
                wm += 1.0 / (n - nh)
            walk_hit[r] = wh
            walk_miss[r] = wm
        es = walk_hit - walk_miss
        return float(es[np.argmax(np.abs(es))])

    universe = list(mat.index.astype(str))
    records = []
    for qname, up_genes, dn_genes in queries:
        up_g = [g for g in up_genes if g in mat.index]
        dn_g = [g for g in dn_genes if g in mat.index]
        for sid in mat.columns:
            sc = mat[sid].values.astype(float)
            es_up = enrich(sc, up_g, universe)
            es_dn = enrich(sc, dn_g, universe)
            # WTCS combine (Subramanian): if same sign → 0 else mean of abs with signs
            if np.sign(es_up) == np.sign(es_dn):
                wtcs = 0.0
            else:
                wtcs = (es_up - es_dn) / 2.0
            records.append({"query": qname, "sig_id": sid, "wtcs": wtcs, "es_up": es_up, "es_dn": es_dn})
        print(f"WTCS done: {qname}")

    wt = pd.DataFrame(records)
    wt.to_csv(OUT / "local_wtcs_by_sig.tsv", sep="\t", index=False)

    # empirical τ: percentile of |WTCS| among all sigs, signed
    def tau_of(series: pd.Series) -> pd.Series:
        # compare each value to all others' abs distribution (Touchstone-style approx)
        abs_all = series.abs().values
        out = []
        for v in series.values:
            pct = 100.0 * (np.mean(abs_all < abs(v)))
            out.append(np.sign(v) * pct if v != 0 else 0.0)
        return pd.Series(out, index=series.index)

    # collapse to pert name if col meta available — else use sig_id
    tau_rows = []
    for q, sub in wt.groupby("query"):
        t = tau_of(sub.set_index("sig_id")["wtcs"])
        for sid, tau in t.items():
            tau_rows.append({"query": q, "pert": sid, "tau": float(tau), "wtcs": float(sub.set_index("sig_id").loc[sid, "wtcs"])})
    tau_df = pd.DataFrame(tau_rows)
    tau_df.to_csv(OUT / "local_tau_by_sig.tsv", sep="\t", index=False)
    print(f"wrote local tau ({len(tau_df)} rows) — note: full Touchstone τ prefers CLUE API")


def load_clue_query_jobs() -> list[tuple[str, list[str], list[str]]]:
    """Prefer co-trend Entrez GMTs (Panel B); fallback to DEG uptag/dntag."""
    up_path = SIG / "uptag_cotrend_entrez.gmt"
    dn_path = SIG / "dntag_cotrend_entrez.gmt"
    if up_path.exists() and dn_path.exists():
        up = read_gmt(up_path)
        dn = read_gmt(dn_path)
        jobs = []
        for uk, ug in up.items():
            # NP__Stat6__cotrend_UP → DN = NP__opposite_DN
            scope = "NP" if uk.startswith("NP__") else "sensory"
            dk = f"{scope}__opposite_DN"
            if dk not in dn:
                print(f"skip unpaired UP {uk}")
                continue
            base = uk.replace("__cotrend_UP", "").replace("__UP", "")
            if len(ug) < 10 or len(dn[dk]) < 10:
                print(f"skip small {base} up={len(ug)} dn={len(dn[dk])}")
                continue
            jobs.append((base, ug, dn[dk]))
        if jobs:
            print(f"using cotrend Entrez GMT: {len(jobs)} queries")
            return jobs

    up = read_gmt(SIG / "uptag.gmt")
    dn = read_gmt(SIG / "dntag.gmt")
    jobs = []
    for uk, up_genes in up.items():
        base = uk.replace("__UP", "")
        dk = base + "__DN"
        if dk not in dn:
            continue
        if len(up_genes) < 10 or len(dn[dk]) < 10:
            print(f"skip small {base}")
            continue
        jobs.append((base, up_genes, dn[dk]))
    print(f"using DEG GMT: {len(jobs)} queries")
    return jobs


def run_clue_batch(key: str) -> pd.DataFrame:
    jobs = load_clue_query_jobs()
    all_tau = []
    job_log = []
    prev = {}
    if (OUT / "clue_jobs.tsv").exists():
        try:
            prev = pd.read_csv(OUT / "clue_jobs.tsv", sep="\t").set_index("query").to_dict("index")
        except Exception:
            prev = {}

    for base, ug, dg in jobs:
        safe = base.replace("/", "_")
        tau_path = OUT / f"tau_{safe}.tsv"
        if tau_path.exists() and tau_path.stat().st_size > 100:
            tau = pd.read_csv(tau_path, sep="\t")
            all_tau.append(tau)
            job_log.append({"query": base, "status": "reused", "n_tau": len(tau),
                            "job_id": (prev.get(base) or {}).get("job_id", "")})
            print(f"reuse tau {base}: {len(tau)} rows", flush=True)
            pd.DataFrame(job_log).to_csv(OUT / "clue_jobs.tsv", sep="\t", index=False)
            continue

        ug = [str(x) for x in ug[:150]]
        dg = [str(x) for x in dg[:150]]
        jid = (prev.get(base) or {}).get("job_id")
        # reuse completed CLUE job_id if present
        if jid and str((prev.get(base) or {}).get("status", "")).startswith("failed") is False:
            print(f"CLUE resume {base} job_id={jid}", flush=True)
        else:
            print(f"CLUE submit {base} up={len(ug)} dn={len(dg)}", flush=True)
            try:
                jid = submit_clue(key, base, ug, dg)
            except Exception as e:
                print(f"  submit failed: {e}", flush=True)
                job_log.append({"query": base, "status": "submit_failed", "error": str(e)})
                pd.DataFrame(job_log).to_csv(OUT / "clue_jobs.tsv", sep="\t", index=False)
                continue
        job_log.append({"query": base, "job_id": jid, "status": "submitted"})
        pd.DataFrame(job_log).to_csv(OUT / "clue_jobs.tsv", sep="\t", index=False)
        try:
            payload = poll_clue(key, jid)
            url = payload["download_url"]
            tar_path = OUT / "clue_raw" / f"{safe}.tar.gz"
            # force re-download if previous partial
            if tar_path.exists():
                try:
                    with tarfile.open(tar_path, "r:gz") as _:
                        pass
                except Exception:
                    tar_path.unlink()
            download(url, tar_path)
            tau = parse_clue_tau_tarball(tar_path, base)
            tau.to_csv(tau_path, sep="\t", index=False)
            all_tau.append(tau)
            job_log[-1]["status"] = "completed"
            job_log[-1]["n_tau"] = len(tau)
            print(f"  done {base}: {len(tau)} τ rows", flush=True)
        except Exception as e:
            print(f"  poll/parse failed: {e}", flush=True)
            job_log[-1]["status"] = f"failed:{e}"
        pd.DataFrame(job_log).to_csv(OUT / "clue_jobs.tsv", sep="\t", index=False)

    if not all_tau:
        return pd.DataFrame()
    return pd.concat(all_tau, ignore_index=True)


def panel_exports(tau_df: pd.DataFrame) -> None:
    if tau_df.empty:
        return
    # reverse hits: tau <= -80 (strong opposing)
    tau_df = tau_df.copy()
    tau_df["reverse"] = tau_df["tau"] <= -80
    # Panel B ranking per query
    ranked = (
        tau_df.sort_values(["query", "tau"])
        .groupby("query", group_keys=False)
        .head(50)
    )
    ranked.to_csv(OUT / "Fig7B_top_reverse_by_query.tsv", sep="\t", index=False)
    ranked.to_csv(FIG / "Fig7B_top_reverse_by_query.tsv", sep="\t", index=False)
    # Panel B matrix: queries × top reverse drugs (most negative mean tau)
    top_drugs = (
        tau_df.groupby("pert")["tau"].mean().sort_values().head(40).index.tolist()
    )
    mat = tau_df[tau_df["pert"].isin(top_drugs)].pivot_table(
        index="query", columns="pert", values="tau", aggfunc="mean"
    )
    mat.to_csv(OUT / "Fig7B_tau_heatmap_matrix.tsv", sep="\t")
    tau_df.to_csv(OUT / "tau_all_queries.tsv", sep="\t", index=False)
    tau_df.to_csv(FIG / "Fig7B_tau_all_queries.tsv", sep="\t", index=False)

    # quick matplotlib drafts (Panel B = formal τ)
    try:
        import matplotlib.pyplot as plt

        if mat.size:
            fig, ax = plt.subplots(figsize=(12, 5))
            im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r", vmin=-100, vmax=100)
            ax.set_yticks(range(len(mat.index)))
            ax.set_yticklabels(mat.index, fontsize=7)
            ax.set_xticks(range(len(mat.columns)))
            ax.set_xticklabels(mat.columns, rotation=90, fontsize=6)
            ax.set_title("Fig7B — CMap Touchstone τ (co-trend queries)")
            fig.colorbar(im, ax=ax, label="τ")
            fig.tight_layout()
            fig.savefig(FIG / "Fig7B_tau_heatmap.png", dpi=200)
            fig.savefig(FIG / "Fig7B_tau_heatmap.pdf")
            plt.close(fig)

        q0 = ranked["query"].iloc[0]
        sub = ranked[ranked["query"] == q0].head(20)
        fig, ax = plt.subplots(figsize=(7, 5))
        ax.barh(sub["pert"][::-1].astype(str), sub["tau"][::-1], color="#4393C3")
        ax.set_xlabel("τ")
        ax.set_title(f"Fig7B — top reverse ({q0})")
        fig.tight_layout()
        fig.savefig(FIG / "Fig7B_top_reverse.png", dpi=200)
        fig.savefig(FIG / "Fig7B_top_reverse.pdf")
        plt.close(fig)
    except Exception as e:
        print(f"plot skip: {e}")


def main() -> None:
    has_cotrend = (SIG / "uptag_cotrend_entrez.gmt").exists()
    has_deg = (SIG / "uptag.gmt").exists()
    if not has_cotrend and not has_deg:
        raise SystemExit("Need uptag_cotrend_entrez.gmt or uptag.gmt — build signatures first")

    status = {"clue": None, "local": None}
    key = clue_key()
    tau_df = pd.DataFrame()
    if key:
        print("CLUE key found — submitting formal Touchstone τ queries", flush=True)
        try:
            tau_df = run_clue_batch(key)
            status["clue"] = "ok" if not tau_df.empty else "empty"
        except Exception as e:
            status["clue"] = f"error:{e}"
            print(status["clue"], flush=True)
    else:
        status["clue"] = "no_key"
        (OUT / "CLUE_KEY_REQUIRED.txt").write_text(
            "Formal Touchstone τ via CLUE API needs a key.\n"
            "1) Register at https://clue.io → API key\n"
            "2) export CLUE_USER_KEY=...  OR write meta/clue_user_key.txt\n"
            "3) re-run: python scripts/71_fig7_cmap_tau.py\n"
            "Fallback: place Level5 gctx under meta/lincs/ for local WTCS+τ.\n"
        )
        print("No CLUE_USER_KEY — wrote CLUE_KEY_REQUIRED.txt")

    # local Level5 only if present (skip slow missing-path noise when CLUE ok)
    if list(LINCS.glob("*.gctx")):
        try:
            local_wtcs_tau()
            status["local"] = "attempted"
        except Exception as e:
            status["local"] = f"error:{e}"
            print(status["local"])
    else:
        status["local"] = "skipped_no_gctx"

    if tau_df.empty and (OUT / "local_tau_by_sig.tsv").exists():
        tau_df = pd.read_csv(OUT / "local_tau_by_sig.tsv", sep="\t")

    panel_exports(tau_df)
    (OUT / "run_status.json").write_text(json.dumps(status, indent=2) + "\n")
    print(json.dumps(status, indent=2), flush=True)


if __name__ == "__main__":
    main()
