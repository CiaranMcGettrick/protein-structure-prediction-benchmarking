# Computational Resource Benchmarking of Protein Structure Prediction Tools

This repository contains the Python scripts used to measure computational resource usage during protein structure prediction with three tools: ESMFold, OmegaFold and Boltz-2.

The scripts were developed as part of a comparative study evaluating AI-based protein structure prediction methods on a dataset of 60 protein sequences, including well-characterised proteins, cancer-associated proteins and cancer-derived fusion proteins.

## Scripts

### 1. `run_esmfold_60.py`

Runs ESMFold predictions and records computational resource usage for each protein.

The script uses `psutil` to measure CPU time and RAM usage, alongside Python's `time` module to measure wall-clock runtime.

CPU time is calculated as the difference in user and system CPU time before and after each prediction. The script also calculates effective CPU core usage by dividing CPU time by wall-clock runtime.

RAM usage is recorded using the process's resident set size (RSS) after prediction. This represents memory usage at the time of measurement rather than peak RAM consumption.

The script supports CPU or GPU execution depending on CUDA availability.

### 2. `run_omegafold_60.py`

Runs OmegaFold predictions on the CPU and records computational resource usage using GNU `time -v`.

For each protein, the script records wall-clock runtime, total CPU time (user time + system time) and maximum resident set size.

Unlike the ESMFold script, the recorded wall-clock runtime includes the execution of the complete OmegaFold command.

### 3. `run_boltz2_cpu_60.py`

Runs Boltz-2 predictions on the CPU and measures computational resource usage using GNU `time -v`.

The script records wall-clock runtime, total CPU time and maximum resident set size for each prediction.

Boltz-2 was run using its MSA server option, with 16 preprocessing threads and a random seed of 42.

## Resource Measurements

The following computational measurements were recorded:

- **Wall-clock runtime:** Total elapsed time during the measured prediction process.
- **CPU time:** Sum of user and system CPU time consumed during execution.
- **Effective CPU cores:** CPU time divided by wall-clock runtime.
- **RAM usage:** Resident memory usage, recorded either as an instantaneous measurement (ESMFold) or maximum resident set size (OmegaFold and Boltz-2).

CPU time was used to assess computational resource consumption, while wall-clock runtime provided an indication of elapsed prediction time.

## Methodological Considerations

The resource measurements were collected using different approaches because ESMFold was executed directly within Python, whereas OmegaFold and Boltz-2 were executed as external command-line processes.

Consequently, the timing boundaries and memory measurements are not identical across all three scripts. In particular, ESMFold timing excludes initial model loading, while the OmegaFold and Boltz-2 measurements include their command-line execution overhead.

These differences should be considered when interpreting comparisons of computational resource usage.

## Research Context

These scripts form part of a wider protein structure prediction benchmarking study comparing ESMFold, OmegaFold, Boltz-2 and AlphaFold3.

The repository focuses specifically on the computational resource benchmarking procedures used for ESMFold, OmegaFold and Boltz-2.
