#!/bin/bash
#SBATCH --job-name=esmfold_60
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=72:00:00
#SBATCH --output=/data4/wheeler_erc/protein_folding/results/esmfold_60_%j.log

module load Anaconda3/2024.02-1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate esmfold

cd /data4/wheeler_erc/protein_folding

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

python run_esmfold_60.py
