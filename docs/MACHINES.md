# Which computer does what

The main analysis took under 3 minutes on a 2-core test machine, so it does not need splitting. Running small steps on several computers would only add copying. The useful split is by *type* of job.

| Computer | Job | Why it fits |
|---|---|---|
| **OptiPlex** (40 GB RAM) | Steps 1-5, writing, git | Most memory, and you are sitting at it |
| **starserver** (12 GB RAM) | Day 2 downloads, then extra replicates | Always on; slow downloads need time, not power |
| **Google Colab** (about 12 GB RAM, CPU) | Fresh-machine check | Proves the repo works for a stranger |

**No GPU is used.** PLINK runs on the CPU, so choosing a GPU runtime in Colab would waste your quota.

## Running replicates in parallel

Give each computer its own seed range. Seeds 1-150 are already in the repo.

```bash
# on starserver, after cloning the repo and running run_all.sh once there
MEM_MB=6000 bash scripts/06_replicates.sh 251 300
MEM_MB=6000 bash scripts/06_replicates.sh 151 200

# on the OptiPlex: collect the small result files, then redraw the power figure
scp star@starserver:gwas-from-genotypes-1000g/results/replicates/seeds_*.tsv results/replicates/
WORK=work python scripts/05_figures.py
```

Pause Ollama on starserver first if a 7B model is loaded, because it holds several GB of memory.
