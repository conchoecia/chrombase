# Bringing Chrombase up on a new cluster

Chrombase runs on any SLURM cluster through `scripts/run_build_slurm.sh` and Snakemake's SLURM executor. Settings a particular cluster needs go on the command line, so the workflows stay generic.

Check these first:

- the longest wall time a job may request, compared with the controller's `--time`; a longer request can wait in the queue forever instead of being rejected
- how much space the home directory, project space and compute-node `/tmp` really allow, by writing a test file and not trusting `df`
- which partitions have idle nodes, and the memory per CPU of each; the SLURM plugin always passes a partition, so list the ones you want in `--default-resources slurm_partition=...`
- whether compute nodes can reach `ftp.ncbi.nlm.nih.gov` and `api.ncbi.nlm.nih.gov`
- whether the system Python runs on every node type; run workflow Python from a conda environment
- that a second `--default-resources` replaces the controller's set, so repeat `mem_mb` and `runtime` with it
- what happens when one node is broken: a node that fails every job within seconds uses up the retries of each job sent to it. Look for failures that all name one node, then cancel the controller, run `snakemake --unlock`, and resubmit with `--exclude=<node>` on `sbatch` and `slurm_extra="--exclude=<node>"` in `--default-resources`
