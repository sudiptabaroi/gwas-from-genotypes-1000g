# A GWAS from genotypes, tested against a known answer

A complete genome-wide association study on real 1000 Genomes genotypes, with a **simulated trait** whose 20 causal SNPs are known. Knowing the truth lets the pipeline be scored: what it finds, what it misses, and when it is wrong.

> The trait is simulated. Nothing here is a discovery about human disease.

## How it works

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 420}}}%%
flowchart TD
    G["<b>Real genotypes</b><br/>1000 Genomes<br/>2,490 people<br/>1,836,406 SNPs"]
    Q["<b>Quality control</b><br/>Keep common SNPs<br/>1,357,705 left"]
    P["<b>Ancestry PCA</b><br/>10 numbers per person,<br/>used for correction"]
    T["<b>Simulated trait</b><br/>20 causal SNPs<br/>+ ancestry shift + noise"]
    N["<b>Null trait</b><br/>No causal SNPs<br/>ancestry shift + noise only"]
    W["<b>GWAS</b><br/>Test one SNP at a time,<br/>with and without<br/>ancestry correction"]
    C["<b>Compare with<br/>the known answer</b>"]
    R1["<b>Simulated trait</b><br/>13 of 20 regions found<br/>0 false regions<br/>(with correction)"]
    R2["<b>Null trait</b><br/>205,488 false hits<br/>without correction<br/>0 with correction"]
    S["<b>Repeat 150 times</b><br/>New causal SNPs each time<br/>to measure power and<br/>false positives"]

    G --> Q
    Q --> P
    Q --> T
    Q --> N
    P --> W
    T --> W
    N --> W
    W --> C
    C --> R1
    C --> R2
    C --> S

    classDef real fill:#DCEBF7,stroke:#0072B2,color:#111
    classDef sim fill:#FCE5D4,stroke:#D55E00,color:#111
    classDef step fill:#F2F2F2,stroke:#666,color:#111
    classDef result fill:#DDF1E8,stroke:#009E73,color:#111
    class G real
    class T,N sim
    class Q,P,W,C step
    class R1,R2,S result
```

Blue: real data. Orange: simulated. Grey: analysis steps. Green: results.

## Main results

| Question | Result |
|---|---|
| Data after QC | 2,490 people, 1,357,705 SNPs |
| Causal regions found | 13 of 20 |
| Significant loci with no causal SNP nearby | 0 of 13 |
| λ without / with ancestry correction | 21.65 / 1.03 |
| False hits for a trait with **no** genetics, without / with correction | 205,488 / 0 SNPs |
| Null GWAS with any false locus, over 150 repeats | 12 of 150 (8%, 95% CI 4.6-13.5%) |

### Ancestry correction is what makes the result trustworthy

The null trait has no genetic cause, only a non-genetic difference between ancestry groups. Without ancestry PCs it still gives over 200,000 "significant" SNPs.

![QQ plots](figures/2_qq_ancestry_correction.png)

### The missed SNPs are explained by power

![Manhattan plot](figures/3_manhattan.png)

Across 150 repeats with new causal SNPs each time, the detection rate follows statistical theory. With 2,490 people, a SNP must explain about 2% of the trait to be found reliably.

![Power](figures/4_power.png)

### Ancestry structure

![PCA](figures/1_ancestry_pca.png)

## Run it

Needs Linux, conda (or mamba), about 8 GB of RAM and 6 GB of disk. No GPU.

```bash
conda env create -f environment.yml && conda activate gwas
bash run_all.sh                          # download, QC, PCA, GWAS, figures
bash scripts/06_replicates.sh 151 200    # optional: more repeats
```

To check it on a clean machine, use [`colab_reproduce.ipynb`](colab_reproduce.ipynb).

## Method

1. **Download** genotypes and verify checksums.
2. **QC:** autosomal SNPs, call rate ≥ 98%, MAF ≥ 5%, Hardy-Weinberg P ≥ 1e-6 within each ancestry group, no close relatives.
3. **PCA** on 83,123 LD-pruned SNPs, leaving out four long-range LD regions.
4. **Simulate:** 20 causal SNPs, each explaining 0.5-3% of within-group variance, plus an ancestry-linked non-genetic shift and noise.
5. **GWAS:** linear regression in PLINK 2, with and without 10 PCs, then clumping (r² < 0.1, 1 Mb).
6. **Score** against the truth. A region counts as found if any SNP within 1 Mb has P < 5e-8.

[`docs/LEARN.md`](docs/LEARN.md) explains each step in plain language.

## Limitations

- The simulated SNPs have far larger effects than most real ones.
- The trait is simple: additive effects, normal noise, 20 loci. Real traits can have thousands.
- Causal SNPs were chosen from LD-pruned SNPs present in the data, which makes the exact SNP easier to pinpoint than in real studies.
- The genotypes were already cleaned by their providers, so QC removes little.
- PCs work well here because the ancestry shift was simulated at the continental level. Finer or local confounding is harder to correct.

## Data and tools

- Genotypes: 1000 Genomes phase 3 (GRCh37), [Zenodo 6614170](https://doi.org/10.5281/zenodo.6614170), CC BY 4.0. Source: 1000 Genomes Project Consortium, *Nature* 2015.
- [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) and [PLINK 2](https://www.cog-genomics.org/plink/2.0/): Chang et al., *GigaScience* 2015.
- Code written with assistance from Claude (Anthropic).
