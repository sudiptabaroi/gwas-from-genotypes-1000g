#!/usr/bin/env python3
"""For each simulated GWAS: which true variants were found, and were there false loci?"""
import argparse, pandas as pd
ap = argparse.ArgumentParser()
ap.add_argument("--prefix"); ap.add_argument("--seeds", type=int, nargs=2); ap.add_argument("--out")
a = ap.parse_args()
WIN = 1_000_000
truth = pd.read_csv(f"{a.prefix}.truth.tsv", sep="\t")

def hits(name):
    d = pd.read_csv(f"{a.prefix}.{name}.glm.linear", sep="\t")
    return d[["#CHROM", "POS", "ID"]].rename(columns={"#CHROM": "CHR"})

rows = []
for s in range(a.seeds[0], a.seeds[1] + 1):
    h, t = hits(f"trait{s}"), truth[truth.seed == s]
    near = pd.Series(False, index=h.index)
    for r in t.itertuples():
        m = (h.CHR == r.CHR) & ((h.POS - r.POS).abs() <= WIN)
        near |= m
        rows.append((s, "causal", r.ID, r.var_explained, int(m.any())))
    # hits with no true variant within 1 Mb, counted as separate loci
    f = h[~near].sort_values(["CHR", "POS"])
    n_false = int(((f.CHR != f.CHR.shift()) | (f.POS - f.POS.shift() > WIN)).sum())
    rows.append((s, "false_loci_trait", "", None, n_false))
    n0 = hits(f"null{s}").sort_values(["CHR", "POS"])
    rows.append((s, "false_loci_null", "", None, int(((n0.CHR != n0.CHR.shift()) | (n0.POS - n0.POS.shift() > WIN)).sum())))
pd.DataFrame(rows, columns=["seed", "measure", "ID", "var_explained", "value"]).to_csv(a.out, sep="\t", index=False)
