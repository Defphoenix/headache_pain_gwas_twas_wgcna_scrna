#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
import os

from pathlib import Path
import pandas as pd


ROOT = Path(
    os.path.join(os.environ["MIGRAINE_PROJECT_ROOT"], "data")
)

MANIFEST = (
    ROOT
    / "01_finngen_R13/manifest/finngen_R13_manifest.tsv"
)

OUTDIR = ROOT / "08_results/00_GWAS_QC"
OUTDIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 数据集
# ============================================================

datasets = {

    "MIGRAINE": {
        "phenocode": "G6_MIGRAINE",
        "file": (
            ROOT
            / "01_finngen_R13/GWAS/MIGRAINE/"
              "finngen_R13_G6_MIGRAINE.gz"
        ),
    },

    "MA": {
        "phenocode": "G6_MIGRAINE_WITH_AURA",
        "file": (
            ROOT
            / "01_finngen_R13/GWAS/MA/"
              "finngen_R13_G6_MIGRAINE_WITH_AURA.gz"
        ),
    },

    "MO": {
        "phenocode": "G6_MIGRAINE_NO_AURA",
        "file": (
            ROOT
            / "01_finngen_R13/GWAS/MO/"
              "finngen_R13_G6_MIGRAINE_NO_AURA.gz"
        ),
    },
}


# ============================================================
# 读取 manifest
# ============================================================

manifest = pd.read_csv(
    MANIFEST,
    sep="\t"
)

manifest = manifest.set_index("phenocode")


# ============================================================
# 逐个 phenotype 处理
# ============================================================

for phenotype, info in datasets.items():

    phenocode = info["phenocode"]
    infile = info["file"]

    print("=" * 70)
    print(f"Processing: {phenotype}")
    print(f"Phenocode : {phenocode}")
    print(f"Input     : {infile}")

    if not infile.exists():
        raise FileNotFoundError(infile)

    if phenocode not in manifest.index:
        raise ValueError(
            f"{phenocode} not found in manifest"
        )

    n_case = int(
        manifest.loc[phenocode, "num_cases"]
    )

    n_control = int(
        manifest.loc[phenocode, "num_controls"]
    )

    n_total = n_case + n_control

    print(f"Cases     : {n_case}")
    print(f"Controls  : {n_control}")
    print(f"Total N   : {n_total}")

    outfile = (
        OUTDIR
        / f"{phenotype}.standard.tsv.gz"
    )

    first_chunk = True

    total_rows = 0
    kept_rows = 0


    # ========================================================
    # 分块读取，避免占用大量内存
    # ========================================================

    reader = pd.read_csv(
        infile,
        sep="\t",
        compression="gzip",
        chunksize=1_000_000,
        low_memory=False,
    )

    for df in reader:

        total_rows += len(df)


        # ====================================================
        # 检查必须字段
        # ====================================================

        required = [
            "#chrom",
            "pos",
            "ref",
            "alt",
            "rsids",
            "nearest_genes",
            "pval",
            "beta",
            "sebeta",
            "af_alt",
        ]

        missing = [
            x for x in required
            if x not in df.columns
        ]

        if missing:
            raise ValueError(
                f"Missing columns: {missing}\n"
                f"Available columns: {list(df.columns)}"
            )


        # ====================================================
        # 重命名
        # ====================================================

        df = df.rename(
            columns={
                "#chrom": "CHR",
                "pos": "BP",
                "rsids": "SNP",
                "ref": "REF",
                "alt": "ALT",
                "nearest_genes": "NEAREST_GENE",
                "pval": "P",
                "beta": "BETA",
                "sebeta": "SE",
                "af_alt": "EAF",
            }
        )


        # ====================================================
        # 转换数值
        # ====================================================

        numeric_columns = [
            "BP",
            "P",
            "BETA",
            "SE",
            "EAF",
        ]

        for col in numeric_columns:
            df[col] = pd.to_numeric(
                df[col],
                errors="coerce"
            )


        # ====================================================
        # 基础 QC
        # 这里只去掉明显坏记录
        # 不做 P / MAF 强过滤
        # ====================================================

        df = df[
            df["CHR"].notna()
            & df["BP"].notna()
            & df["REF"].notna()
            & df["ALT"].notna()
            & df["BETA"].notna()
            & df["SE"].notna()
            & df["P"].notna()
            & (df["SE"] > 0)
            & (df["P"] > 0)
            & (df["P"] <= 1)
        ].copy()


        # ====================================================
        # 等位基因定义
        #
        # FinnGen:
        # ALT = effect allele
        # beta = ALT effect
        # af_alt = ALT frequency
        # ====================================================

        df["EA"] = df["ALT"]
        df["NEA"] = df["REF"]


        # ====================================================
        # 标准化 chromosome
        # ====================================================

        df["CHR"] = (
            df["CHR"]
            .astype(str)
            .str.replace("^chr", "", regex=True)
        )


        # ====================================================
        # 建立统一 variant ID
        # ====================================================

        df["VARIANT"] = (
            df["CHR"]
            + ":"
            + df["BP"].astype("Int64").astype(str)
            + ":"
            + df["REF"]
            + ":"
            + df["ALT"]
        )

        # GTEx v8 / PredictDB 常用格式
        df["VARIANT_B38"] = (
            "chr"
            + df["CHR"]
            + "_"
            + df["BP"].astype("Int64").astype(str)
            + "_"
            + df["REF"]
            + "_"
            + df["ALT"]
            + "_b38"
        )


        # ====================================================
        # 样本量
        # ====================================================

        df["N_CASE"] = n_case
        df["N_CONTROL"] = n_control
        df["N"] = n_total


        # ====================================================
        # phenotype 标签
        # ====================================================

        df["PHENOTYPE"] = phenotype


        # ====================================================
        # 输出字段
        # ====================================================

        columns = [
            "CHR",
            "BP",
            "SNP",

            "REF",
            "ALT",

            "EA",
            "NEA",

            "BETA",
            "SE",
            "P",
            "EAF",

            "N_CASE",
            "N_CONTROL",
            "N",

            "NEAREST_GENE",

            "VARIANT",
            "VARIANT_B38",

            "PHENOTYPE",
        ]

        df = df[columns]

        kept_rows += len(df)


        # ====================================================
        # 写文件
        # ====================================================

        df.to_csv(
            outfile,
            sep="\t",
            index=False,
            compression="gzip",
            mode="wt" if first_chunk else "at",
            header=first_chunk,
        )

        first_chunk = False


    print(
        f"Original variants : {total_rows:,}"
    )

    print(
        f"Variants retained : {kept_rows:,}"
    )

    print(
        f"Output            : {outfile}"
    )


print("=" * 70)
print("FinnGen standardization finished.")
