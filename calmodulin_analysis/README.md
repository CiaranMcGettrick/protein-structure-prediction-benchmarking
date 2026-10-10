# Calmodulin: two-conformation structural accuracy analysis

This directory preserves the calmodulin-1 (`NP_008819.1`, 149 residues) comparisons
against two experimentally determined conformations, as generated on the Lugh HPC system.

## Experimental references

- **1CFD, chain A**: calcium-free (apo) calmodulin; 148 aligned residues,
  100% sequence identity in aligned region, 99.33% target coverage.
- **1CLL, chain A**: calcium-bound calmodulin; 144 aligned residues,
  100% sequence identity in aligned region, 96.64% target coverage.

Both were marked `VALID_NEAR_FULL_LENGTH` and `SEQUENCE_VALIDATED` in the
source manifests. The structures and manifests are preserved unchanged.

## Contents

- `references/`: original experimental PDB structures
- `manifests/`: original per-reference sequence-validation manifests
- `scripts/`: original Lugh US-align comparison scripts, by reference conformation
- `results/`: original per-tool CSV results, US-align raw output, and extracted
  predicted/experimental regions
- `calmodulin_accuracy_summary.csv`: six comparisons (3 prediction tools × 2 references)

This package covers ESMFold, OmegaFold, and Boltz-2 only. AlphaFold3
comparisons are not included in this repository subset.

## Important reproducibility notes

The scripts and source CSVs intentionally retain the absolute Lugh filesystem
paths used during the original analyses, including the US-align executable,
prediction output locations, and runtime library paths. These paths are not
portable. To rerun elsewhere, update the paths and provide the original model
predictions and a compatible US-align installation.

The main 40-protein manifest currently references a different calmodulin
structure (9MXD). Incorporating both 1CFD and 1CLL into the final aggregate
40-protein statistics is a separate analysis decision and is NOT automatically
performed by adding this directory.

Calmodulin is **one target protein** with **two reference-conformation
comparisons**. Do not treat these as two independent proteins in protein-level
aggregate statistics. Decide and document a consistent aggregation or paired
analysis rule before publishing final benchmark summaries.

The original results, scripts, and experimental PDB files are preserved as
generated; the summary CSV and this README are added for navigation.
