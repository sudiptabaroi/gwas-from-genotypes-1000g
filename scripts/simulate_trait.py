#!/usr/bin/env python3
"""Simulate traits whose true causal variants are known.

trait = genetics (20 SNPs) + an ancestry-linked NON-genetic shift + random noise
null  = the same ancestry shift + noise, but no genetics at all

Any 'hit' for the null trait is a false positive, so it tests the analysis itself.
"""
import argparse, subprocess
import numpy as np, pandas as pd

N_CAUSAL = 20
VAR_EXPLAINED = np.linspace(0.005, 0.03, N_CAUSAL)  # share of within-group trait variance, per SNP
POP_SHIFT_SD = 0.5
POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]

ap = argparse.ArgumentParser()
ap.add_argument("--work", default="work")
ap.add_argument("--seeds", type=int, nargs=2, metavar=("FIRST", "LAST"), required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()

# Candidate causal SNPs: independent, and common (MAF >= 5%) in every group
cand = pd.read_csv(f"{a.work}/prune.prune.in", header=None, names=["ID"])["ID"]
keep = set(cand)
for p in POPS:
    f = pd.read_csv(f"{a.work}/hwe_{p}.afreq", sep="\t", usecols=["ID", "ALT_FREQS"])
    keep &= set(f.loc[f.ALT_FREQS.between(0.05, 0.95), "ID"])
pvar = pd.read_csv(f"{a.work}/qc.pvar", sep="\t", comment=None, usecols=["#CHROM", "POS", "ID"])
pvar = pvar[pvar.ID.isin(keep)].reset_index(drop=True)

def pick(rng):
    """20 SNPs, at least 5 Mb apart, so each true signal is a separate locus."""
    out = []
    for i in rng.permutation(len(pvar)):
        r = pvar.iloc[i]
        if all(r["#CHROM"] != q["#CHROM"] or abs(r.POS - q.POS) > 5e6 for q in out):
            out.append(r)
        if len(out) == N_CAUSAL:
            return pd.DataFrame(out).reset_index(drop=True)

seeds = range(a.seeds[0], a.seeds[1] + 1)
rngs = {s: np.random.default_rng(s) for s in seeds}
causal = {s: pick(rngs[s]) for s in seeds}

ids = sorted({i for c in causal.values() for i in c.ID})
open(f"{a.out}.ids", "w").write("\n".join(ids) + "\n")
subprocess.run(["plink2", "--pfile", f"{a.work}/qc", "--extract", f"{a.out}.ids", "--export", "A",
                "--out", a.out], check=True, stdout=subprocess.DEVNULL)
raw = pd.read_csv(f"{a.out}.raw", sep="\t", low_memory=False)
G = raw.iloc[:, 6:]
# PLINK names each column SNP_ALLELE: the allele being counted. Keep it, because an effect
# has no meaning (and may look reversed) unless we know which allele it refers to.
allele = dict(c.rsplit("_", 1) for c in G.columns)
G.columns = [c.rsplit("_", 1)[0] for c in G.columns]
pop = raw[["IID"]].merge(pd.read_csv(f"{a.work}/pop.tsv", sep="\t").rename(columns={"#IID": "IID"}),
                         on="IID", how="left", validate="1:1").SUPERPOP.to_numpy()

ph = {"#FID": raw.FID, "IID": raw.IID}
truth = []
for s in seeds:
    rng, c = rngs[s], causal[s]
    X = G[c.ID].to_numpy(float)
    within = X.copy()
    for p in POPS:
        within[pop == p] -= within[pop == p].mean(0)
    beta = rng.choice([-1, 1], N_CAUSAL) * np.sqrt(VAR_EXPLAINED) / within.std(0)
    shift = rng.normal(size=5); shift = (shift - shift.mean()) / shift.std() * POP_SHIFT_SD
    env = shift[[POPS.index(p) for p in pop]]
    n = len(pop)
    ph[f"trait{s}"] = X @ beta + env + rng.normal(0, np.sqrt(1 - VAR_EXPLAINED.sum()), n)
    ph[f"null{s}"] = env + rng.normal(0, 1, n)
    truth.append(c.assign(seed=s, effect_allele=c.ID.map(allele), beta=beta, var_explained=VAR_EXPLAINED))
pd.DataFrame(ph).to_csv(f"{a.out}.pheno", sep="\t", index=False)
pd.concat(truth).rename(columns={"#CHROM": "CHR"}).to_csv(f"{a.out}.truth.tsv", sep="\t", index=False)
