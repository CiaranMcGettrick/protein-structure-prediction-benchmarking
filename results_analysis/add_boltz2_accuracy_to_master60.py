#!/usr/bin/env python3
import os

import csv
from pathlib import Path


BASE = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))

MASTER = BASE / "results/master_esmfold_boltz2_60.csv"

BOLTZ_ACCURACY = (
    BASE
    / "results/boltz2_cpu_frozen40_usalign/"
      "boltz2_cpu_frozen40_usalign_results.csv"
)

OUTPUT = (
    BASE
    / "results/master_esmfold_boltz2_60_with_accuracy.csv"
)


def main():
    with open(MASTER, newline="") as handle:
        master_rows = list(csv.DictReader(handle))

    with open(BOLTZ_ACCURACY, newline="") as handle:
        boltz_rows = list(csv.DictReader(handle))

    boltz_by_id = {
        row["protein_id"]: row
        for row in boltz_rows
    }

    merged_rows = []

    excluded = {
        "protein_id",
        "reference_class",
        "validation_class",
        "target_length",
        "target_start",
        "target_end",
        "reference_file",
        "reference_chain",
        "reference_start",
        "reference_end",
        "target_coverage_manifest",
        "reference_coverage_manifest",
    }

    for row in master_rows:
        protein_id = row["protein_id"]
        merged = dict(row)

        accuracy = boltz_by_id.get(protein_id, {})

        for key, value in accuracy.items():
            if key not in excluded:
                merged["boltz2_accuracy_" + key] = value

        merged_rows.append(merged)

    fieldnames = []

    for row in merged_rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)

    with open(OUTPUT, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
        )
        writer.writeheader()
        writer.writerows(merged_rows)

    print("Wrote:", OUTPUT)
    print("Rows:", len(merged_rows))
    print(
        "Boltz-2 accuracy rows matched:",
        sum(
            row["protein_id"] in boltz_by_id
            for row in master_rows
        ),
    )


if __name__ == "__main__":
    main()
