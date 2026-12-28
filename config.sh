# Settings shared by every step. Change values here, not inside the scripts.
export DATA=${DATA:-data}            # raw downloads (not committed to git)
export WORK=${WORK:-work}            # large intermediate files (not committed)
export THREADS=${THREADS:-$(nproc)}
export MEM_MB=${MEM_MB:-8000}        # memory PLINK may use
export SEED=${SEED:-2026}            # makes the simulated trait reproducible
export MAF=0.05                      # keep variants with minor allele frequency >= 5%
export HWE=1e-6                      # Hardy-Weinberg cutoff, applied WITHIN each ancestry group
export KING=0.0884                   # drop one of each pair related at 2nd degree or closer
export N_PCS=10                      # ancestry PCs used as covariates
export POPS="AFR AMR EAS EUR SAS"
