# Results analysis

These scripts combine the separate ESMFold and Boltz-2 result files into single tables:

- `build_esmfold_boltz2_master60.py` joins the confidence and resource results for all 60 proteins.
- `add_boltz2_accuracy_to_master60.py` adds the Boltz-2 US-align results.
- `create_esmfold_boltz2_workbook.py` writes everything to an Excel workbook, one sheet per file.

The statistics were done in GraphPad Prism.
