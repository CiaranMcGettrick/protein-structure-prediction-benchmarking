# Predicted structures

These are the predicted structures for all 60 proteins from ESMFold, OmegaFold and Boltz-2, one PDB file per protein, named by the protein ID in `../reference_data/benchmark_all_60.faa`. Each protein was predicted on its own as a single chain.

- `esmfold/`: ESMFold models
- `omegafold/`: OmegaFold models (pLDDT values are in the B-factor column)
- `boltz2/`: the top-ranked Boltz-2 model for each protein (`model_0`)

The AlphaFold3 models were run separately by Gregory Wheeler and will be added to this repository.

On Lugh these files were in `results/all60_esmfold/`, `results/all60_omegafold/<protein>/` and `results/all60_boltz2_cpu/<protein>/boltz_results_<protein>/predictions/<protein>/`, which is where the scoring scripts look for them. To rerun the scoring from this repository, copy them back into that layout under your `PROTEIN_FOLDING_BASE` folder.
