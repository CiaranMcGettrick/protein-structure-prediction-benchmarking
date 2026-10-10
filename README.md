# Protein structure prediction benchmarking

Research code and reference data for a comparative evaluation of AI-based protein structure prediction, focusing here on **ESMFold, OmegaFold and Boltz-2**. The wider study also involves AlphaFold3 and cancer-derived fusion proteins; those collaborators' analyses are **not reproduced in this repository**.

## Study scope and dataset

The original prediction/resource-measurement runs processed **60 protein sequences**: 20 well-characterised benchmark proteins, 20 cancer-associated proteins and 20 cancer-derived fusion proteins. The structural-accuracy workflow represented here focuses on the **40 non-fusion proteins** (the first two categories).

- `reference_data/benchmark_nonfusion_40.faa`: the 40 non-fusion target sequences.
- `reference_data/frozen_experimental_reference_manifest_40.csv`: experimental reference assignments, chain identifiers, validated residue ranges, coverage, inclusion flags and review status.
- `reference_data/reference_sequence_validation_40.csv`: reference-sequence validation output.
- `reference_data/*.pdb` and `reference_data/*.cif`: 40 experimental reference structure files.

**Important input limitation:** The archived prediction and master-table scripts still refer to `reference_data/benchmark_all_60.faa`, the original 60-sequence input. That file is **not currently supplied here**. The included 40-sequence FASTA is not a drop-in substitute for scripts that expect 60 records. Thus the original complete 60-sequence runs cannot be reproduced solely from the checked-in inputs.

## Repository layout

| Directory | Contents |
| --- | --- |
| `input_preparation/` | Generates per-protein Boltz-2 YAML inputs |
| `prediction_scripts/` | Original ESMFold, OmegaFold and Boltz-2 prediction/resource scripts and SLURM submission files |
| `reference_data/` | Non-fusion FASTA, frozen reference manifest, sequence-validation table and experimental structures |
| `reference_validation/` | Scripts used to retrieve, inspect, validate and curate experimental references |
| `structural_accuracy/` | Original US-align accuracy scripts for each of the three prediction tools |
| `results_analysis/` | Scripts to merge prediction/resource and accuracy outputs and generate a workbook |
| `calmodulin_analysis/` | Separate apo and calcium-bound calmodulin reference comparisons, source scripts and results |

The `README.md` in each analysis directory describes its role.

## Original workflow

1. **Prepare sequences and inputs.** Target sequences were provided in FASTA format. `input_preparation/create_boltz_inputs.py` generates the YAML inputs used by Boltz-2.
2. **Predict structures and measure resources.** Run the ESMFold, OmegaFold and Boltz-2 scripts in `prediction_scripts/` using their corresponding software environments and, where applicable, SLURM submission scripts. Predictions, confidence information and per-tool resource tables are written to the Lugh `results/` tree.
3. **Curate experimental references.** Reference retrieval and sequence/chain validation scripts are in `reference_validation/`. The frozen 40-protein manifest specifies which reference regions were included in accuracy calculations.
4. **Measure structural similarity.** `structural_accuracy/run_*_frozen40_usalign.py` extracts specified target and experimental residue ranges, invokes US-align and records aligned length, RMSD, sequence identity and TM-scores normalised by prediction and reference lengths. Only rows marked `include_domain_accuracy=YES` enter these scripts.
5. **Assemble tables.** `results_analysis/` contains scripts to join the ESMFold and Boltz-2 resource/accuracy results and create an Excel workbook. These scripts reflect the original work and are **not** a complete unified four-tool analysis pipeline.

### Structural reference coverage

The frozen manifest distinguishes near-full-length references from partial/domain references and short or unsuitable fragments. The flags `include_global_accuracy` and `include_domain_accuracy` must be respected when aggregating results; a domain-only comparison should not automatically be treated as a whole-protein comparison. See the manifest for each protein's classification, coverage, residue bounds and validation status. Some rows retain pending-review metadata and should not be described as uniformly finalised.

### Calmodulin: two conformations

Calmodulin-1 (`NP_008819.1`) has a separate two-reference analysis in `calmodulin_analysis/`:

- **1CFD**, chain A: calcium-free/apo reference; 148 aligned residues, 99.33% target coverage, 100% identity across the aligned region.
- **1CLL**, chain A: calcium-bound reference; 144 aligned residues, 96.64% target coverage, 100% identity across the aligned region.

The directory includes the two structures, manifests, original scripts and the six ESMFold/OmegaFold/Boltz-2 comparisons. The main frozen 40-protein manifest still names **9MXD** for calmodulin. **Adding the two-reference directory does not change the existing aggregate tables or scripts.** Before reporting a final protein-level accuracy summary, define and document how the two conformation-specific comparisons enter the analysis. Calmodulin remains **one target protein**, not two independent proteins.

## Resource measurements and comparability

- **ESMFold:** inference elapsed time and process CPU time measured within Python (`time`/`psutil`); process resident memory measured after prediction, **not peak RAM**; optional CUDA peak allocation when running on GPU. Initial model loading is outside the inference timer.
- **OmegaFold:** external CPU command measured with GNU `time -v` for user/system CPU time and maximum resident set size; Python also records elapsed command runtime.
- **Boltz-2:** external CPU command measured with GNU `time -v`; original command uses `--model boltz2`, `--seed 42`, `--use_msa_server` and `--preprocessing-threads 16`.

CPU time is the sum of user and system CPU time; the scripts also report CPU time divided by elapsed runtime as effective core use. **Measurement boundaries and RAM definitions are not identical across tools**, so cross-tool resource comparisons require care. Boltz-2's MSA-server mode also depends on an external service.

## Software and computing environment

These scripts were developed on the **Lugh HPC** system at the University of Galway, with **Python 3.11.7** available through `Anaconda3/2024.02-1`. Depending on the stage, software includes:

- Python packages: `biopython`, `numpy`, `psutil`, `torch`, `esm`/ESMFold and `xlsxwriter`;
- command-line tools: OmegaFold, Boltz-2, US-align and GNU `time -v`;
- SLURM for original batch submission.

**Package versions and environment lockfiles are not currently provided.** The original code includes absolute `/data4/wheeler_erc/protein_folding/` paths and, in the US-align scripts, cluster-specific shared-library paths. Before running elsewhere, adapt those paths, install compatible tool versions and provide the expected prediction outputs.

## Reproduction status and outstanding items

**This is an archive of the original research scripts and selected supporting data, not yet a clean-environment-tested reproduction package.** In particular:

1. The original `benchmark_all_60.faa` input is absent; the repository includes only the 40 non-fusion sequences.
2. The 40 experimental structures are checked in directly under `reference_data/`, whereas the frozen manifest contains original absolute paths under Lugh's `reference_data/pdb_structures/` hierarchy (including `batch_13_candidates/`). The current scripts will **not** resolve these repository files without path adaptation or reconstruction of that directory layout.
3. The full prediction output directories, resource-summary CSVs and final aggregate workbooks referenced by the scripts are **not currently included**; the calmodulin two-conformation outputs are included separately.
4. The main 40-protein accuracy workflow still uses the 9MXD calmodulin entry, and the two updated references have not yet been incorporated into the main summary statistics.
5. A fresh-environment end-to-end run and version-pinned dependency validation remain outstanding.

These limitations are documented to distinguish the preserved methods from functionality that has not yet been independently verified.

## Research context

This repository covers the author's ESMFold, OmegaFold and Boltz-2 benchmarking, reference validation and non-fusion structural accuracy analyses. AlphaFold3 and the fusion-specific comparison work are part of the wider collaborative study and are outside this repository's current scope.
