# Protein Structure Prediction Benchmarking

This repository contains the scripts and data I used for a protein structure prediction benchmarking project at the University of Galway. The project compares different AI-based structure prediction tools, looking at both how accurate their predictions are and the computational resources they need.

The full study includes **ESMFold, OmegaFold, Boltz-2 and AlphaFold3**, but this repository mainly covers my work with the first three tools. The AlphaFold3 and fusion protein analyses are being handled separately as part of the wider project.

## Proteins used

The original dataset contained **60 proteins**, split into three groups:

- 20 well-characterised proteins used as structural benchmarks
- 20 cancer-associated proteins
- 20 cancer-derived fusion proteins

The structural accuracy work in this repository focuses on the **40 non-fusion proteins**.

The `reference_data` folder contains the FASTA file for these 40 proteins, the experimental reference structures, and CSV files showing how the references were selected and validated.

The original prediction scripts were run using a 60-protein FASTA file called `benchmark_all_60.faa`. That file hasn't been added to the repository yet, so the prediction scripts can't currently be rerun on the full original dataset using only the files here.

## What's in each folder?

| Folder | What it's for |
| --- | --- |
| `input_preparation` | Creates the YAML input files needed for Boltz-2 |
| `prediction_scripts` | Runs ESMFold, OmegaFold and Boltz-2 and records resource usage |
| `reference_data` | Protein sequences, experimental structures and reference validation data |
| `reference_validation` | Scripts used to check the experimental reference structures and chains |
| `structural_accuracy` | Compares predicted structures with experimental structures using US-align |
| `results_analysis` | Combines results into CSV files and an Excel workbook |
| `calmodulin_analysis` | Extra accuracy comparisons for calcium-free and calcium-bound calmodulin |

## How the analysis was carried out

### 1. Predicting the structures

ESMFold, OmegaFold and Boltz-2 were used to predict structures from the protein sequences. The Python scripts are in `prediction_scripts`, along with the SLURM submission scripts used on Lugh.

For each prediction, I collected confidence scores where available, along with measurements such as runtime, CPU time and memory usage.

### 2. Checking the experimental references

To assess accuracy, the predicted structures needed to be compared against experimentally determined structures.

I used reference retrieval and sequence-validation scripts to check that the experimental structures matched the intended proteins and chains. Some references covered nearly the full protein, while others only covered a particular domain or region.

The `frozen_experimental_reference_manifest_40.csv` file records the reference used for each protein, its chain, the residue ranges, sequence coverage and whether it was suitable for global or regional accuracy analysis. Some entries still have metadata marked for further review.

### 3. Measuring structural accuracy

The scripts in `structural_accuracy` use **US-align** to compare predicted and experimental structures.

The main measurements are:

- **TM-score**, including scores normalised by the predicted and reference structures
- **RMSD**
- **Aligned length**
- **Sequence identity** across the aligned region

The scripts use the reference manifest to select the appropriate residues. For overall whole-protein accuracy, it's important to distinguish near-full-length references from partial or domain-only references.

### 4. Looking at computational resources

The three prediction tools were not measured in exactly the same way:

- **ESMFold:** Python's `time` and `psutil` were used to record inference time, CPU time and memory. The RAM measurement is taken after prediction rather than being a peak RAM measurement.
- **OmegaFold:** GNU `time -v` was used to collect CPU time and peak resident memory during the command.
- **Boltz-2:** GNU `time -v` was also used. The original runs used the MSA server, 16 preprocessing threads and a random seed of 42.

CPU time was calculated from user and system CPU time. Since the tools have slightly different timing and memory measurements, this needs to be considered when comparing their performance.

## Calmodulin: two reference structures

Calmodulin was looked at separately because it can adopt different conformations depending on whether calcium is bound.

I compared the predicted calmodulin structures against two experimental references:

- **1CFD:** calcium-free (apo) calmodulin, chain A
- **1CLL:** calcium-bound calmodulin, chain A

Both references had 100% sequence identity across the aligned regions, with target coverage of about 99.3% and 96.6%, respectively.

The `calmodulin_analysis` folder contains both structures, their validation files, the US-align scripts and the results for ESMFold, OmegaFold and Boltz-2.

The main 40-protein reference manifest still contains the earlier **9MXD** calmodulin reference. The two updated comparisons haven't yet been incorporated into the main summary tables. When that is done, calmodulin should still count as **one protein**, even though it has two reference comparisons.

## Software and running the scripts

Most of the work was carried out on the **Lugh HPC system** at the University of Galway, using Python 3.11.7 through the `Anaconda3/2024.02-1` module.

Software used across the project includes Python packages such as Biopython, NumPy, psutil, PyTorch, ESMFold and XlsxWriter, as well as OmegaFold, Boltz-2, US-align, GNU `time` and SLURM.

The scripts are currently kept close to the versions used during the project. This means several paths still point to my original Lugh working directory:

```text
/data4/wheeler_erc/protein_folding/
```

The reference manifest also contains paths to the original `pdb_structures` folders, whereas the experimental PDB and CIF files are stored directly in `reference_data` on GitHub. These paths will need to be adjusted before running the analysis from a fresh checkout.

## What still needs to be finished?

The main scripts and experimental reference files are here, but there are a few things left to do before the repository can be considered fully reproducible:

- Add the original 60-protein FASTA and the relevant final result tables.
- Update the hard-coded file paths and record the exact software versions.
- Incorporate both updated calmodulin references into the final accuracy analysis.
- Test the scripts again using the repository files.

The full predicted structure outputs and most of the original results CSVs aren't currently included, although the separate calmodulin results are available.

For now, the repository documents the methods and preserves the scripts and reference data used in the project. I'll update it as the remaining analysis and reproducibility checks are completed.
