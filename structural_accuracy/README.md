# Structural accuracy

`run_esmfold_frozen40_usalign.py`, `run_omegafold_frozen40_usalign.py` and `run_boltz2_frozen40_usalign.py` compare each tool's predictions with the experimental references in the reference manifest.

For each protein, the script trims the predicted model to the residues covered by the reference, trims the reference chain to its resolved residues, and runs US-align on the two with default settings. It records the TM-score, RMSD, aligned length and sequence identity. Because both structures cover the same residues, the two TM-score normalisations come out almost the same. The paper uses the one normalised by the reference.

The outputs are in `../results/original_results/`. The proteins whose references were replaced were rescored the same way by `../reference_validation/replace_references.py`.
