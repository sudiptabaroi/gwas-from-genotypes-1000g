#!/usr/bin/env python3
"""Step 5. Score the GWAS against the known truth, and draw the figures."""
import glob
import os

os.environ["MPLBACKEND"] = "Agg"  # draw to files; also needed on Google Colab
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

W, S = os.environ.get("WORK", "work"), int(os.environ.get("SEED", 2026))
GW, WIN = 5e-8, 1_000_000
os.makedirs("figures", exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11, "xtick.labelsize": 9,
                     "ytick.labelsize": 9, "legend.fontsize": 10, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
POP = {"AFR": ("African", "#D55E00", "o"), "AMR": ("Admixed American", "#CC79A7", "s"),
       "EAS": ("East Asian", "#009E73", "^"), "EUR": ("European", "#0072B2", "D"),
       "SAS": ("South Asian", "#8C6D00", "v")}


def load(run, trait):
    d = pd.read_csv(f"{W}/gwas_{run}.{trait}{S}.glm.linear", sep="\t",
                    usecols=["#CHROM", "POS", "ID", "A1", "TEST", "BETA", "SE", "P"])
    d = d[(d.TEST == "ADD") & d.P.notna()].rename(columns={"#CHROM": "CHR"})
    d["CHR"] = d.CHR.astype(int)
    d["P"] = d.P.clip(lower=1e-300)
    return d.reset_index(drop=True)


def lam(p):
    """Genomic inflation: 1.0 means the typical variant behaves as chance predicts."""
    return np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1)


runs = {(r, t): load(r, t) for r in ("raw", "pc") for t in ("trait", "null")}
truth = pd.read_csv(f"{W}/sim.truth.tsv", sep="\t")

# ---- 1. Score against the truth ------------------------------------------------
g = runs["pc", "trait"]
clumps = pd.read_csv(f"{W}/clump.clumps", sep="\t").rename(columns={"#CHROM": "CHR"})
rows = []
for r in truth.itertuples():
    near = g[(g.CHR == r.CHR) & ((g.POS - r.POS).abs() <= WIN)]
    top = near.loc[near.P.idxmin()]
    own = near[near.ID == r.ID].iloc[0]
    # Put the estimate on the same allele as the truth before comparing them
    sign = 1 if own.A1 == r.effect_allele else -1
    rows.append(dict(CHR=r.CHR, POS=r.POS, causal_SNP=r.ID, effect_allele=r.effect_allele, variance_explained=round(r.var_explained, 4),
                     true_beta=round(r.beta, 3), estimated_beta=round(sign * own.BETA, 3), causal_SNP_P=own.P,
                     lead_SNP=top.ID, lead_P=top.P, lead_distance_kb=round(abs(top.POS - r.POS) / 1e3, 1),
                     found=bool(top.P < GW), lead_is_causal=bool(top.ID == r.ID)))
score = pd.DataFrame(rows).sort_values("variance_explained", ascending=False)
score.to_csv("results/causal_variant_recovery.tsv", sep="\t", index=False)
is_true = [bool(((truth.CHR == c.CHR) & ((truth.POS - c.POS).abs() <= WIN)).any()) for c in clumps.itertuples()]
summ = pd.DataFrame([dict(analysis={"raw": "no ancestry correction", "pc": "with ancestry PCs"}[r],
                          trait={"trait": "simulated trait", "null": "null trait (no genetics)"}[t],
                          lambda_gc=round(lam(d.P), 3), variants_below_5e8=int((d.P < GW).sum()))
                     for (r, t), d in runs.items()])
summ.to_csv("results/gwas_summary.tsv", sep="\t", index=False)
print(summ.to_string(index=False))
print(f"variants tested {len(g)}; causal found {score.found.sum()}/{len(score)}; "
      f"lead SNP is the causal SNP in {score.lead_is_causal[score.found].sum()}; "
      f"clumps {len(clumps)}, of which near a causal SNP {sum(is_true)}")

# ---- 2. PCA ---------------------------------------------------------------------
pc = pd.read_csv(f"{W}/pca.eigenvec", sep="\t").rename(columns=lambda c: c.lstrip("#"))
pc = pc.merge(pd.read_csv(f"{W}/pop.tsv", sep="\t").rename(columns={"#IID": "IID"}), on="IID")
fig, axs = plt.subplots(1, 2, figsize=(8, 3.7), layout="constrained")
for ax, (x, y) in zip(axs, [("PC1", "PC2"), ("PC3", "PC4")]):
    for k, (name, c, m) in POP.items():
        d = pc[pc.SUPERPOP == k]
        ax.scatter(d[x], d[y], s=11, c=c, marker=m, alpha=0.6, lw=0, label=f"{name} ({len(d)})")
    ax.set(xlabel=x, ylabel=y); ax.margins(0.05); ax.locator_params(nbins=5)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncols=3, markerscale=2)
axs[0].set_title("PCs 1 and 2 separate continental ancestry")
axs[1].set_title("PCs 3 and 4 show finer structure")
fig.savefig("figures/1_ancestry_pca.png"); plt.close(fig)

# ---- 3. QQ ----------------------------------------------------------------------
fig, axs = plt.subplots(1, 2, figsize=(8, 4.1), layout="constrained", sharey=False)
for ax, t, title in zip(axs, ("null", "trait"), ("Null trait: every hit is false", "Trait with 20 causal SNPs")):
    for r, c, ls, name in (("raw", "#D55E00", "--", "No correction"), ("pc", "#0072B2", "-", "With ancestry PCs")):
        p = np.sort(runs[r, t].P.to_numpy()); n = len(p)
        i = np.unique(np.concatenate([np.arange(min(2000, n)), np.geomspace(1, n, 4000).astype(int) - 1]))
        ax.plot(-np.log10((i + 0.5) / n), -np.log10(p[i]), ls, c=c, lw=2, label=f"{name}: λ = {lam(p):.2f}")
    k = np.unique(np.geomspace(1, n, 300).astype(int))
    ax.fill_between(-np.log10((k - 0.5) / n), -np.log10(stats.beta.ppf(0.025, k, n - k + 1)),
                    -np.log10(stats.beta.ppf(0.975, k, n - k + 1)), color="0.85", lw=0, label="Expected by chance (95%)")
    ax.set_yscale("symlog", linthresh=10, linscale=2)
    ax.set_yticks([0, 2, 4, 6, 8, 10, 30, 100, 300], ["0", "2", "4", "6", "8", "10", "30", "100", "300"]); ax.minorticks_off()
    ax.set_ylim(0, max(12, ax.get_ylim()[1])); ax.set_xlim(0, 6.6)
    ax.set(xlabel="Expected −log10(P)", ylabel="Observed −log10(P), log scale above 10", title=title); ax.legend(loc="upper left", fontsize=9)
fig.savefig("figures/2_qq_ancestry_correction.png"); plt.close(fig)

# ---- 4. Manhattan ---------------------------------------------------------------
size = g.groupby("CHR").POS.max(); off = size.cumsum().shift(fill_value=0)
d = g[(g.P < 0.01)]
fig, ax = plt.subplots(figsize=(9, 3.9), layout="constrained")
ax.scatter(d.POS + d.CHR.map(off), -np.log10(d.P), s=3, lw=0, rasterized=True,
           c=np.where(d.CHR % 2, "#5B6B7B", "#A9B4BF"))
ax.axhline(-np.log10(GW), color="black", lw=0.9, ls="--")
for ok, m, fc, lab in ((True, "o", "#D55E00", "Causal region, found"), (False, "o", "white", "Causal region, missed")):
    q = score[score.found == ok]
    ax.scatter(q.POS + q.CHR.map(off), -np.log10(q.lead_P), marker=m, s=30, fc=fc, ec="#D55E00", lw=1.2, label=f"{lab} ({len(q)})", zorder=3)
ax.set_xticks([off[c] + size[c] / 2 for c in size.index], [str(c) if c < 13 or c % 2 == 0 else "" for c in size.index])
ax.set_xlim(-2e7, off.iloc[-1] + size.iloc[-1] + 2e7); ax.set_ylim(2, None)
ax.set_yticks(range(5, 26, 5))
ax.set(xlabel="Chromosome", ylabel="−log10(P)")
fig.legend(loc="outside upper right", ncols=2)
ax.set_title("GWAS with ancestry PCs (dashed: P = 5×10⁻⁸)", pad=6)
fig.savefig("figures/3_manhattan.png"); plt.close(fig)

# ---- 5. Power, from the replicates (step 6), when there are any ------------------
files = sorted(glob.glob("results/replicates/seeds_*.tsv"))
if files:
    r = pd.concat(pd.read_csv(f, sep="\t") for f in files)
    r = r.drop_duplicates(["seed", "measure", "ID"])
    n_rep = r.seed.nunique(); n_people = len(pc)
    c = r[r.measure == "causal"].groupby("var_explained").value.agg(["sum", "count"]).reset_index()
    c["power"] = c["sum"] / c["count"]
    ci = [stats.binomtest(int(a), int(b)).proportion_ci(method="wilson") for a, b in zip(c["sum"], c["count"])]
    c["lo"], c["hi"] = [x.low for x in ci], [x.high for x in ci]
    c.to_csv("results/power_by_effect.tsv", sep="\t", index=False)
    null = r[r.measure == "false_loci_null"].value; fl = r[r.measure == "false_loci_trait"].value
    print(f"replicates {n_rep}; null GWAS with >=1 false locus {(null > 0).sum()}/{n_rep}; "
          f"false loci per trait GWAS mean {fl.mean():.2f}")
    v = np.linspace(0.004, 0.031, 200)
    theory = stats.ncx2.sf(stats.chi2.isf(GW, 1), 1, n_people * v / (1 - v))
    fig, ax = plt.subplots(figsize=(6, 4), layout="constrained")
    ax.plot(100 * v, 100 * theory, color="0.45", lw=1.6, ls="--", label="Theory, one test per SNP")
    ax.errorbar(100 * c.var_explained, 100 * c.power, yerr=[100 * (c.power - c.lo), 100 * (c.hi - c.power)], fmt="o", ms=5,
                color="#0072B2", capsize=2, lw=1.2, label=f"{n_rep} simulated GWAS (95% CI)")
    ax.set(xlabel="Trait variance explained by the SNP (%)", ylabel="Causal regions found (%)", ylim=(-3, 104),
           title=f"Power with {n_people:,} people")
    ax.legend(loc="lower right"); fig.savefig("figures/4_power.png"); plt.close(fig)
