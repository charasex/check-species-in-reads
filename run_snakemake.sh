#!/bin/bash
#
# SLURM launcher. For PBS Pro or SGE, submit an equivalent wrapper with the
# scheduler's own directives and swap --profile for ./profiles/pbs or ./profiles/sge;
# see the "Running on another job scheduler" section of the README.
#
# Note the absence of --cores: it is set by the profile (cores: 64). Passing --cores N
# on the command line clamps EVERY rule's threads to N, even in cluster mode, so a
# --cores 1 here would silently undo the whole of set-threads.
#SBATCH --mail-user=ishaac.chninak@inrae.fr
#SBATCH --mail-type=all
#SBATCH --cpus-per-task=1
#SBATCH --mem=10GB
#SBATCH --account=ichninak
#SBATCH --partition=workq
#SBATCH --time=72:00:00
#SBATCH --job-name=Check_species_in_reads
#SBATCH --output=log/slurm-%A.out

# Activate here the environment that contains snakemake + snakemake-executor-plugin-slurm, e.g.:
# module load conda
# source activate snakemake


# module load snakemake/8.9.0
# module load snakemake/8.27.1
# module load snakemake/9.4.0
# . /local/env/envconda.sh
# source activate snakemake
# module load conda
# source activate snakemake

echo "Running mamba"
mamba activate snakemake
echo "Snakemake version"
snakemake --version
echo "SLURM version"
srun --version
echo "mamba version"
mamba --version

mkdir -p log

snakemake -s workflow/snakefile --configfile config/config.yaml \
--use-conda --conda-frontend mamba --profile profiles/slurm \
--rerun-incomplete --printshellcmds --unlock 

snakemake -s workflow/snakefile --configfile config/config.yaml \
--use-conda --conda-frontend mamba --profile profiles/slurm \
--rerun-incomplete --printshellcmds 