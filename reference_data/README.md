# Reference data

`benchmark_all_60.faa` has the sequences for all 60 proteins, and `benchmark_nonfusion_40.faa` has the 40 non-fusion proteins.

`final_reference_manifest_40.csv` lists the experimental reference used for each protein in the paper, with the chain, residue range and coverage. `supplementary_table_S1_references.csv` is Supplementary Table S1, which adds the method, resolution, engineered mutations and bound partners for each reference.

`frozen_experimental_reference_manifest_40.csv` is the original manifest, before calmodulin and the five failing references were replaced. `reference_sequence_validation_40.csv` is the sequence-validation output for those original references.

The structures used are in this folder, plus `replacement_references/` for the five that were swapped in. The original structures that were replaced are in `superseded_references/`. The calmodulin structures 1CLL and 1CFD are in `../calmodulin_analysis/references/`.

The "TRUE" and "CANDIDATE" parts of the file names just come from the stage when each structure was downloaded. The `reference_file` column in the manifests holds the path on Lugh.
