#!/bin/bash
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --mem-per-cpu 8G
#SBATCH --time 48:00:00



module purge
module load snakemake/9.23.1
source myconda
module load apptainer

# Force execution from real path of current directory
# which allows apptainer to correctly look up symlinked directories
cd $(realpath .)

snakemake ${@} \
    --verbose \
    --nolock \
    -p \
    --profile slurm_profile \
    --configfile config.yaml \
    --use-apptainer
