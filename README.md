# Protein Structure Prediction Benchmarking

This repository contains the scripts and results from my protein structure prediction benchmarking project at the University of Galway, for the paper Benchmarking of protein-folding models on known vs. chimeric proteins (Mc Gettrick and Wheeler, in preparation).

The project compares ESMFold, OmegaFold, Boltz-2 and AlphaFold3, with a focus on structural accuracy, prediction confidence and computational resource usage. I ran ESMFold, OmegaFold and Boltz-2, collected their results and compared the predicted structures against experimental references. AlphaFold3 was run by Gregory Wheeler.

## Dataset

The full project uses 60 human protein sequences, divided into three groups:

- 20 well-characterised proteins used as structural benchmarks
- 20 cancer-associated proteins
- 20 cancer-derived fusion proteins

The accuracy and confidence analyses cover 38 of the 40 non-fusion proteins. Insulin and polyubiquitin-C were left out because their available experimental structures cover less than 20% of the sequence, but they are included in the resource and inter-tool comparisons.  The fusion-protein analysis was carried out with Gregory Wheeler and is in 'fusion_analysis'

All 60 sequences are in `reference_data/benchmark_all_60.faa`, which is the file the prediction scripts read. The 40 non-fusion proteins are also in `reference_data/benchmark_nonfusion_40.faa`. The predicted structures from all four tools for all 60 proteins are in `predicted_structures`.

## Repository contents

| Folder | Contents |
| --- | --- |
| `input_preparation` | Script for generating Boltz-2 YAML inputs |
| `prediction_scripts` | Python prediction scripts and SLURM submission scripts |
| `predicted_structures` | ESMFold, OmegaFold, Boltz-2 and AlphaFold3 models for all 60 proteins |
| `reference_data` | Protein FASTA file, experimental structures, reference manifests and Supplementary Table S1 |
| `reference_validation` | Scripts used to retrieve, validate and replace experimental references |
| `structural_accuracy` | US-align scripts for comparing predicted and experimental structures |
| `results_analysis` | Scripts used to combine and organise results |
| `results` | Accuracy, confidence and resource results, and the table used for the statistics |
| `calmodulin_analysis` | Comparisons against calcium-free and calcium-bound calmodulin |
| `supplementary` | Supplementary Tables S1–S4 (`Supplementary_Tables.xlsx`) |

## Structure prediction and resource measurements

I ran ESMFold, OmegaFold and Boltz-2 on CPU on the Lugh HPC system, using the SLURM scripts in `prediction_scripts`. Each protein was predicted on its own as a single chain.

- ESMFold: fair-esm 2.0.0, model `esmfold_v1`, chunk size 64. 32 CPU cores and 160 GB RAM.
- OmegaFold: installed from the GitHub repository (commit 313c873, December 2022), default settings. 16 CPU cores and 128 GB RAM.
- Boltz-2: version 2.2.1, using the ColabFold MSA server, 16 preprocessing threads and a random seed of 42. 16 CPU cores and 96 GB RAM.
- AlphaFold3: run by Gregory Wheeler on a GPU (NVIDIA A100), random seed 42. Version and template settings: to be added.

The resource measurements include runtime, CPU time and memory usage. There are some differences in how these were collected:

- ESMFold: Inference time and CPU time were recorded in Python using `time` and `psutil`. The RAM value is a measurement taken after prediction, rather than peak memory usage.
- OmegaFold and Boltz-2: GNU `time -v` was used to record CPU time and maximum resident memory.

ESMFold also had 32 cores while the other two had 16, so CPU time is a fairer comparison than wall-clock time. AlphaFold3 ran on different hardware and isn't included in the resource comparison.

The resource CSVs are in `results/original_results/`.

## Experimental reference structures

To measure structural accuracy, I needed experimental structures corresponding to the protein sequences.

I retrieved the top-ranked structure for each protein from the PDBe Best Structures service and then checked its sequence against the intended protein. A chain was accepted if it had at least 95% sequence identity to the target and at least 95% of the chain aligned to it. This was important because some structures contained the wrong protein chain (haemoglobin beta, p53, KRAS and BCL-xL had to be corrected), while others represented only part of the full-length protein.

References covering at least 90% of the target sequence were classed as near-full-length, and those covering 20–89% as partial or domain references. Insulin and polyubiquitin-C were excluded from the accuracy comparisons because their only structures covered less than 20% of the sequence. Both were kept in the resource measurements.

### Reference criteria

Reference structures also had to be X-ray or cryo-EM at 4 Å or better, and not a complex where a partner holds the protein in a non-native shape. Point mutations were allowed. Five structures from the initial search didn't meet these criteria and were replaced with the next structure in the PDBe ranking that did, using `reference_validation/replace_references.py`. The replacement was based only on the method, resolution and binding state of each structure, not on how well the tools predicted it.

| Protein | Initial structure | Reason | Replacement |
| --- | --- | --- | --- |
| β2-microglobulin | 2XKS | NMR | 1K5N |
| MCL1 | 2KBW | NMR | 5JSB |
| BAX | 1F16 | NMR | 5W60 |
| CDK4 | 5FWM | Cryo-EM at 8 Å, bound to the HSP90–CDC37 chaperone | 3G33 |
| MET | 7MO7 | Cryo-EM at 4.8 Å | 7MO9 |

Every structure the script looked at, and why it was accepted or rejected, is in `results/reference_update_2026_10/candidate_review.csv`. The initial structures are in `reference_data/superseded_references/` and the results against them are in `results/original_results/`.

### Calmodulin

Calmodulin's top-ranked structure, 9MXD, is calmodulin bound to a myosin light-chain kinase peptide. Calmodulin changes shape a lot depending on whether it is calcium-free, calcium-bound or bound to a peptide, so I compared the predictions against calcium-bound (1CLL) and calcium-free (1CFD) structures instead. 1CLL is used in the main analysis, and the comparison between the two is in `calmodulin_analysis`.

The final references are listed in `reference_data/final_reference_manifest_40.csv`. `reference_data/supplementary_table_S1_references.csv` gives the method, resolution, engineered mutations and bound partners for each one.

## Structural accuracy

I used US-align (version 20260527) with default settings to compare the predicted structures against their experimental references. Before each comparison, the predicted model and the reference chain were both trimmed to the same residue range, so for partial references only the experimentally resolved region is scored.

The main measurements were:

- TM-score, normalised by the reference structure
- RMSD
- Aligned length
- Sequence identity across the aligned region

The comparison scripts are in `structural_accuracy`. The final TM-scores for all 38 proteins and four tools are in `results/final_accuracy_38.csv`.

## Statistics

The statistics and figures were done in GraphPad Prism 11.1.0, using the table in `results/statistics/frozen40_stats_final.xlsx`. TM-scores were compared between tools with Friedman tests and Dunn's multiple comparisons. The difference between TM-score and pTM was compared with a two-way repeated-measures ANOVA, followed by Tukey's and Šídák's multiple comparisons.

## How to reproduce the analysis

These are the steps in the order I ran them. Folders with their own README.md have more detail on each script.

1. Make the Boltz-2 inputs. `input_preparation/create_boltz_inputs.py` reads `reference_data/benchmark_all_60.faa` and writes one YAML input file per protein.

2. Run the predictions. Submit the three SLURM scripts in `prediction_scripts`:
   - `sbatch submit_esmfold_60.sh` (runs `run_esmfold_60.py`)
   - `sbatch submit_omegafold_60.sh` (runs `run_omegafold_60.py`)
   - `sbatch submit_boltz2_cpu_60.sh` (runs `run_boltz2_cpu_60.py`)

   Each one predicts all 60 proteins and records runtime, CPU time and memory. AlphaFold3 was run by Gregory Wheeler in two stages (`slurm_AF3_stage1.sh` for the MSA search on CPU, `slurm_AF3_stage2.sh` for inference on GPU), using JSON inputs made with `input_preparation/faa2afj.py`.

3. Get and check the reference structures (`reference_validation`):
   1. `fetch_true_structures.py` downloads the top-ranked PDBe structure for each protein
   2. `validate_reference_sequences_40.py` checks each chain against the target sequence (95% identity and coverage)
   3. `scan_problem_reference_chains.py` finds the right chain in multi-chain entries where the first choice was wrong
   4. `replace_references.py` swaps out references that fail the method, resolution or binding-state criteria
   5. `annotate_reference_metadata.py` adds the method, resolution, mutations and bound partners (Supplementary Table S1)
   6. `build_frozen_manifest_40.py` writes the final list of references, `reference_data/final_reference_manifest_40.csv`

4. Score the predictions against the references with the scripts in `structural_accuracy`: `run_esmfold_frozen40_usalign.py`, `run_omegafold_frozen40_usalign.py`, `run_boltz2_frozen40_usalign.py` and `run_alphafold3_frozen40_usalign.py` . These trim each model and reference to the same residues and run US-align.

5. Combine the results (`results_analysis`):
   1. `build_esmfold_boltz2_master60.py` builds the main results table
   2. `add_boltz2_accuracy_to_master60.py` adds the Boltz-2 TM-scores
   3. `create_esmfold_boltz2_workbook.py` writes the workbook used for the statistics
   4. The final tables with all four tools are `results/final_accuracy_38.csv` and `results/statistics/frozen40_stats_final.xlsx`.

6. Calmodulin (optional): the comparison against calcium-bound and calcium-free calmodulin is in `calmodulin_analysis`.

7. Fusion proteins: the pairwise comparisons and the scores used in the paper are in `fusion_analysis` (see the Fusion proteins section above).

8. Statistics and figures were made in GraphPad Prism from `results/statistics/frozen40_stats_final.xlsx`.

## Running the scripts

Most of the scripts were run on Lugh using Python 3.11.7 and the `Anaconda3/2024.02-1` module, with Biopython 1.84. ESMFold needed a modified OpenFold install (C++17 flag in `setup.py`), and DeepSpeed was removed from its environment because it caused Triton errors on the cluster.

The scripts use the Lugh working directory (`/data4/wheeler_erc/protein_folding/`) by default. To run them somewhere else, set the `PROTEIN_FOLDING_BASE` environment variable to your own folder with the same layout. The `#SBATCH --output` lines in the SLURM scripts still point to Lugh and would need changing.

The scripts have only been run on Lugh, not from a fresh copy of this repository.

## Licence

The code is released under the MIT licence. Experimental structures come from the Protein Data Bank.
