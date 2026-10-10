# Protein Structure Prediction Benchmarking

This repository contains the scripts and results from my protein structure prediction benchmarking project at the University of Galway.

The project compares ESMFold, OmegaFold, Boltz-2 and AlphaFold3, with a focus on structural accuracy, prediction confidence and computational resource usage. My work has mainly involved running ESMFold, OmegaFold and Boltz-2, collecting their results and comparing the predicted structures against experimental references.

## Dataset

The full project uses 60 human protein sequences, divided into three groups:

- 20 well-characterised proteins used as structural benchmarks
- 20 cancer-associated proteins
- 20 cancer-derived fusion proteins

The work included in this repository focuses on the **40 non-fusion proteins**. The fusion proteins and AlphaFold3 analyses are being handled separately.

The FASTA file for these 40 proteins is in `reference_data/benchmark_nonfusion_40.faa`.

The original prediction scripts were run using a 60-protein FASTA file (`benchmark_all_60.faa`), which is not currently included here. This is why some of the original script and output filenames still refer to 60 proteins.

## Repository contents

| Folder | Contents |
| --- | --- |
| `input_preparation` | Script for generating Boltz-2 YAML inputs |
| `prediction_scripts` | Python prediction scripts and SLURM submission scripts |
| `reference_data` | Protein FASTA file, experimental structures and reference-validation CSVs |
| `reference_validation` | Scripts used to retrieve and validate experimental references |
| `structural_accuracy` | US-align scripts for comparing predicted and experimental structures |
| `results_analysis` | Scripts used to combine and organise results |
| `results` | Resource measurements and structural accuracy results for the 40 proteins |
| `calmodulin_analysis` | Additional comparisons using two experimental calmodulin conformations |

## Structure prediction and resource measurements

I ran ESMFold, OmegaFold and Boltz-2 on the Lugh HPC system. The prediction scripts save the predicted structures and record confidence scores and resource measurements where available.

The resource measurements include runtime, CPU time and memory usage. There are some differences in how these were collected:

- **ESMFold:** Inference time and CPU time were recorded in Python using `time` and `psutil`. The RAM value is a measurement taken after prediction, rather than peak memory usage.
- **OmegaFold:** GNU `time -v` was used to record CPU time and maximum resident memory.
- **Boltz-2:** GNU `time -v` was also used. The original CPU runs used the MSA server, 16 preprocessing threads and a random seed of 42.

These differences need to be taken into account when comparing resource usage between tools.

The resource CSVs in `results/original_results/` contain the measurements for my 40 proteins.

## Experimental reference structures

To measure structural accuracy, I needed experimental structures corresponding to the protein sequences.

I initially retrieved candidate structures and then checked their sequences against the intended proteins. This was important because some structures contained different protein chains, while others represented only part of the full-length protein.

The reference-validation scripts and CSVs are in `reference_validation` and `reference_data`.

The file `frozen_experimental_reference_manifest_40.csv` records the selected structures, chains, residue ranges, sequence coverage and reference classifications.

References were divided into near-full-length structures and partial or domain structures. Insulin and polyubiquitin-C were excluded from the reference-based accuracy comparisons because the available experimental structures did not adequately represent the full target sequences. Both proteins were retained in the resource measurements.

## Structural accuracy

I used US-align to compare the predicted structures against their experimental references.

The main measurements were:

- TM-score, normalised by both the predicted and reference structures
- RMSD
- Aligned length
- Sequence identity across the aligned region

The comparison scripts are in `structural_accuracy`, with their original outputs in `results/original_results/`.

The original accuracy files contain 38 successful comparisons per tool.

### Calmodulin

I also compared the predicted calmodulin structures against two different experimental conformations:

- **1CFD:** Calcium-free calmodulin
- **1CLL:** Calcium-bound calmodulin

The `calmodulin_analysis` folder contains the experimental structures, validation files, scripts and individual results for both conformations. The combined results are available in `results/benchmark40_accuracy_two_calmodulin_references.csv`.

This gives 39 structural comparisons per tool across 38 proteins with suitable experimental references. Calmodulin contributes two comparisons but remains one protein when calculating protein-level statistics.

## Running the scripts

Most of the scripts were developed and run on Lugh using Python 3.11.7 and the `Anaconda3/2024.02-1` module.

The project uses software including Biopython, NumPy, PyTorch, psutil, ESMFold, OmegaFold, Boltz-2, US-align, SLURM and GNU `time`.

The scripts have been kept close to the versions used for the original analyses, so several contain paths specific to my Lugh working directory:

`/data4/wheeler_erc/protein_folding/`

The experimental structures have also been reorganised for this repository, so their GitHub locations differ from some of the paths stored in the original reference manifest.

The scripts have not yet been tested from a fresh clone of this repository. Their paths, software environments and input locations would need to be checked before rerunning them elsewhere.
