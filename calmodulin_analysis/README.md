# Calmodulin structural accuracy analysis

I carried out an additional analysis of calmodulin-1 (`NP_008819.1`) using two experimental reference structures, as calmodulin can adopt different conformations depending on whether calcium is bound.

The two structures used were:

- **1CFD, chain A:** Calcium-free (apo) calmodulin
- **1CLL, chain A:** Calcium-bound calmodulin

Both structures were checked against the target sequence before carrying out the structural comparisons.

| Reference | Aligned residues | Sequence identity | Target coverage |
| --- | --- | --- | --- |
| 1CFD | 148 | 100% | 99.33% |
| 1CLL | 144 | 100% | 96.64% |

Both references were classified as valid near-full-length structures.

## Analysis

I used US-align to compare the structures predicted by ESMFold, OmegaFold and Boltz-2 against each of the two experimental references.

This gave six comparisons in total: three prediction tools against two reference structures.

The results include TM-score, RMSD and aligned length. The individual outputs are kept in `results/`, while `calmodulin_accuracy_summary.csv` contains the six comparisons together.

## Files

- `references/` contains the experimental PDB files for 1CFD and 1CLL.
- `manifests/` contains the sequence-validation information for each reference.
- `scripts/` contains the US-align scripts used for both conformations.
- `results/` contains the individual CSVs, raw US-align outputs and extracted structural regions.
- `calmodulin_accuracy_summary.csv` contains the results from all six comparisons.

## How this fits into the main analysis

The comparisons using 1CFD and 1CLL are included in `../results/benchmark40_accuracy_two_calmodulin_references.csv`, alongside the structural accuracy results for the other proteins.

Calmodulin has two structural comparisons per prediction tool but remains one of the 40 proteins in the dataset.

The scripts and original output files still contain paths from the Lugh HPC system. These would need to be updated before rerunning the analysis on another system.
