#!/usr/bin/env python3
# Archived original script. Machine paths were rewritten to MIGRAINE_PROJECT_ROOT and MIGRAINE_USER_ROOT.
# The default verification entry does not execute this file.
"""Stream-filter GWAS to SNPs listed in a text file (one rsID per line)."""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gwas", type=Path, required=True)
    ap.add_argument("--snps", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    snps = set(args.snps.read_text().split())
    n = 0
    with gzip.open(args.gwas, "rt") as f, args.out.open("w") as out:
        hdr = f.readline()
        out.write(hdr)
        cols = hdr.rstrip("\n").split("\t")
        i = cols.index("SNP")
        for line in f:
            if line.split("\t", i + 1)[i] in snps:
                out.write(line)
                n += 1
    print(n)


if __name__ == "__main__":
    main()
