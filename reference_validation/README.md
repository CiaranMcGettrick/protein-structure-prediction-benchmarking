# Reference validation

These are the scripts I used to find and check the experimental reference structures, in the order they were run:

1. `fetch_true_structures.py` gets the top-ranked structure for each protein from the PDBe Best Structures service.
2. `validate_reference_sequences_40.py` extracts the sequence of each chain, aligns it to the target sequence and classifies it.
3. `scan_problem_reference_chains.py` checks the other chains in entries where the first chain was wrong.
4. `build_frozen_manifest_40.py` puts the results together into the reference manifest.
5. `replace_references.py` replaces references that don't meet the reference criteria (X-ray or cryo-EM at 4 Å or better, not held in a non-native shape by a partner) and rescores all four tools against the new ones.
6. `annotate_reference_metadata.py` reads each final reference's PDB header and writes Supplementary Table S1. This one runs straight from a copy of the repository.

`validate_reference_sequences.py` is an earlier version of step 2.

A chain was accepted if it had at least 95% sequence identity to the target and at least 95% of the chain aligned. References covering at least 90% of the target were classed as near-full-length, 20–90% as partial or domain, and under 20% as short fragments, which were excluded. The alignment is a local alignment in Biopython (match 2, mismatch −1, gap open −10, gap extend −0.5).
