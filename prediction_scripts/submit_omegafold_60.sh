#!/bin/bash
#SBATCH --job-name=omegafold_60
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=72:00:00
# Change this log path if you are not running on Lugh (SLURM does not expand variables here)
#SBATCH --output=/data4/wheeler_erc/protein_folding/results/omegafold_60_%j.log

module load Anaconda3/2024.02-1
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate omegafold

BASE="${PROTEIN_FOLDING_BASE:-/data4/wheeler_erc/protein_folding}"
cd "$BASE"

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK

python run_omegafold_60.py
