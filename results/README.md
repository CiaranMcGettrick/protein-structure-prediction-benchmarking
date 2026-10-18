# Results

`final_accuracy_38.csv` has the TM-scores used in the paper for the 38 scored proteins and all four tools.

`statistics/frozen40_stats_final.xlsx` is the table used for all the GraphPad Prism analyses. It has the TM-score, RMSD, coverage and confidence scores (pLDDT, pTM, PAE/pDE) for every protein and tool.

`original_results/` has the US-align results against the original references (`*_accuracy_40.csv`) and the runtime, memory and confidence results (`*_resources_40.csv`) for ESMFold, OmegaFold and Boltz-2.

`benchmark40_accuracy_two_calmodulin_references.csv` has the accuracy results with calmodulin scored against both 1CFD and 1CLL.

`reference_update_2026_10/` has the output from replacing the five failing references: the review of every candidate structure, the new manifest rows, the new TM-scores and the raw US-align output.
