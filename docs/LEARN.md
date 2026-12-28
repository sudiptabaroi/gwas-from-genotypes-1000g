# What each step does, and why

Read one section before you run that step. Each has the same four parts: the idea, the goal, how we do it, and why this way.

## The big picture

**The idea.** People differ at millions of single DNA letters (SNPs). A GWAS asks one simple question at each SNP: *do people with more copies of this letter have a higher or lower trait value?* It is one regression, repeated over a million times.

**The hard part is not the regression.** It is avoiding false answers. Most of the pipeline exists for that.

**Why simulate the trait?** Public genotypes come without health data. By creating the trait ourselves we know the 20 true SNPs, so we can mark our own exam. With a real trait you never know the full answer.

---

## Step 1. Download

- **Idea:** 1000 Genomes is a public set of genotypes from people around the world.
- **Goal:** get about 1.2 GB of data and prove it arrived intact.
- **How:** `curl` downloads the files, then an MD5 checksum (a file fingerprint) is compared with the published one.
- **Why this way:** a half-finished download can still open and give wrong results. The Zenodo copy has a DOI, so others can get exactly the same files.

**PLINK files:** `.bed` holds genotypes, `.bim` lists the SNPs, `.fam` lists the people.

## Step 2. Quality control

- **Idea:** remove unreliable SNPs and people before testing anything.
- **Goal:** keep data where a difference reflects biology, not a lab error.

| Filter | What it removes | Why |
|---|---|---|
| Missing calls (2%) | SNPs or people with many blanks | Blanks often signal poor quality |
| Minor allele frequency (5%) | Rare SNPs | Too few carriers for a stable estimate with 2,490 people |
| Hardy-Weinberg (P < 1e-6) | SNPs with odd genotype proportions | Often a genotyping error |
| Relatedness (KING) | One of each close pair | Regression assumes people are independent |

- **Why Hardy-Weinberg within each ancestry group:** frequencies differ between groups. Test everyone together and good SNPs fail for that reason alone.
- **What to expect:** this release is already clean, so few SNPs fail and nobody is removed. On raw data these filters matter far more.

## Step 3. Ancestry PCA

- **Idea:** PCA finds the main directions in which people differ genetically. The first few follow ancestry. It is the same maths as PCA in scRNA-seq, with people instead of cells and SNPs instead of genes.
- **Goal:** give each person 10 numbers that describe their ancestry.
- **How:** first keep only roughly independent SNPs (LD pruning), then run PCA.
- **Why prune:** nearby SNPs are inherited together (linkage disequilibrium, LD). Without pruning, one large block could dominate a PC.

## Step 4. The GWAS

- **Idea:** `trait = SNP + PC1 + ... + PC10`, once per SNP. We read off the SNP's effect and P value.
- **Goal:** find SNPs linked to the trait beyond ancestry.
- **How:** we run it twice, without and with the PCs, on two traits. One has 20 causal SNPs. The other (the *null*) has none.
- **Why correct for ancestry:** suppose one group has higher values because of diet. Every SNP more common in that group will look associated. This is *population stratification*.
- **Why linear regression, not a mixed model:** our people are unrelated and few, so PCs are enough. Large biobanks use mixed models such as REGENIE or SAIGE, which also handle relatives.

**The threshold 5 × 10⁻⁸** is 0.05 divided by about one million independent tests.

**Clumping** groups neighbouring hits that reflect one signal, so we count loci, not SNPs.

## Step 5. Reading the figures

- **QQ plot:** observed against expected P values. A good GWAS follows the diagonal, then lifts at the right end. Lifting from the start means a systematic problem.
- **Lambda (λ):** the same check in one number. Near 1.0 is good. With real, highly polygenic traits and big samples, λ can exceed 1 for honest reasons, and LD score regression is used to tell the two apart.
- **Manhattan plot:** each dot is a SNP, by position and −log10(P). Towers are loci.

## Step 6. Replicates and power

- **Idea:** one GWAS could be lucky, so repeat it with new causal SNPs each time.
- **Goal:** measure **power** (how often a true SNP is found) and the **false-positive rate**.
- **Why it matters:** it explains why real GWAS need hundreds of thousands of people. Most real SNPs explain far less than 0.5% of a trait, the smallest effect simulated here.

---

## The trap this project hit: effect alleles

The first version of the scoring script reported every effect with the wrong sign. The simulator counted one allele and PLINK reported the other. Nothing crashed, and the P values were correct.

**The lesson:** an effect size means nothing without its *effect allele*. Always check it before you combine two GWAS files.

## Questions to answer without notes

1. Why is 5 × 10⁻⁸ the usual threshold?
2. Without PCs, why did a trait with *no genetics* give over 200,000 hits?
3. What would λ = 1.4 make you check?
4. Why did we miss 7 of 20 true SNPs, and what would fix that?
5. Is the top SNP at a locus always the causal one? (Look at `rs2518583` in the results.)
6. Why test Hardy-Weinberg within groups?
7. Why does the nearest gene often turn out not to be the causal gene?

<details><summary>Short answers</summary>

1. It keeps the chance of any false hit near 5% across about one million independent tests.
2. The trait differed between ancestry groups, and so do allele frequencies. The hits reflect ancestry, not biology.
3. Ancestry, relatedness and batch effects first. Then ask whether the trait is just very polygenic, using LD score regression.
4. Too little power for small effects. More people is the main fix.
5. No. There, a neighbour 0.7 kb away had a slightly smaller P value. LD makes neighbours look alike, and fine-mapping deals with this.
6. Pooling groups with different frequencies produces too few heterozygotes even at good SNPs.
7. Many hits lie in enhancers that can act on genes far away.

</details>
