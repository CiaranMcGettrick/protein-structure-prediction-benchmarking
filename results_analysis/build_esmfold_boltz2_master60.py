#!/usr/bin/env python3
import os

import csv
from pathlib import Path


BASE = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))

FASTA = BASE / "reference_data/benchmark_all_60.faa"

ESMFOLD_STATS = (
    BASE
    / "results/all60_esmfold/all60_esmfold_stats.csv"
)

BOLTZ_STATS = (
    BASE
    / "results/all60_boltz2_cpu/all60_boltz2_cpu_stats.csv"
)

REFERENCE_MANIFEST = (
    BASE
    / "reference_data/frozen_experimental_reference_manifest_40.csv"
)

ESMFOLD_ACCURACY = (
    BASE
    / "results/esmfold_frozen40_usalign/esmfold_frozen40_usalign_results.csv"
)

OUTPUT = (
    BASE
    / "results/master_esmfold_boltz2_60.csv"
)


def read_csv_by_id(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))

    return {
        row["protein_id"]: row
        for row in rows
    }


def read_fasta_order(path):
    records = []
    current_id = None
    sequence = []

    with open(path) as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None:
                    records.append(
                        {
                            "protein_id": current_id,
                            "sequence": "".join(sequence),
                        }
                    )

                current_id = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line)

    if current_id is not None:
        records.append(
            {
                "protein_id": current_id,
                "sequence": "".join(sequence),
            }
        )

    return records


def prefixed_values(row, prefix, excluded=None):
    excluded = excluded or set()

    if not row:
        return {}

    return {
        prefix + key: value
        for key, value in row.items()
        if key not in excluded
    }


def main():
    fasta_records = read_fasta_order(FASTA)

    if len(fasta_records) != 60:
        raise RuntimeError(
            "Expected 60 FASTA records, found {}".format(
                len(fasta_records)
            )
        )

    esmfold = read_csv_by_id(ESMFOLD_STATS)
    boltz = read_csv_by_id(BOLTZ_STATS)
    references = read_csv_by_id(REFERENCE_MANIFEST)
    esm_accuracy = read_csv_by_id(ESMFOLD_ACCURACY)

    rows = []

    for index, record in enumerate(
        fasta_records,
        start=1,
    ):
        protein_id = record["protein_id"]
        sequence = record["sequence"]

        if index <= 20:
            analysis_group = "BENCHMARK"
            group_order = index
        elif index <= 40:
            analysis_group = "CANCER"
            group_order = index - 20
        else:
            analysis_group = "FUSION"
            group_order = index - 40

        esm_row = esmfold.get(protein_id, {})
        boltz_row = boltz.get(protein_id, {})
        ref_row = references.get(protein_id, {})
        accuracy_row = esm_accuracy.get(protein_id, {})

        output_row = {
            "dataset_order": index,
            "analysis_group": analysis_group,
            "group_order": group_order,
            "protein_id": protein_id,
            "sequence_length_fasta": len(sequence),
            "terminal_stop_present": (
                "YES" if sequence.endswith("_") else "NO"
            ),
            "internal_stop_count": (
                sequence[:-1].count("_")
                if sequence.endswith("_")
                else sequence.count("_")
            ),
        }

        output_row.update(
            prefixed_values(
                ref_row,
                "reference_",
                excluded={"protein_id"},
            )
        )

        output_row.update(
            prefixed_values(
                esm_row,
                "esmfold_",
                excluded={"protein_id"},
            )
        )

        output_row.update(
            prefixed_values(
                boltz_row,
                "boltz2_cpu_",
                excluded={"protein_id"},
            )
        )

        output_row.update(
            prefixed_values(
                accuracy_row,
                "esmfold_accuracy_",
                excluded={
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
                },
            )
        )

        complex_plddt = boltz_row.get(
            "complex_plddt",
            "",
        )

        try:
            output_row[
                "boltz2_cpu_complex_plddt_percent"
            ] = float(complex_plddt) * 100
        except (TypeError, ValueError):
            output_row[
                "boltz2_cpu_complex_plddt_percent"
            ] = ""

        if analysis_group == "FUSION":
            output_row[
                "reference_availability"
            ] = "FUSION_REFERENCE_PENDING_DOMAIN_CURATION"

        elif ref_row:
            reference_class = ref_row.get(
                "reference_class",
                "",
            )

            if reference_class.startswith("A_"):
                output_row[
                    "reference_availability"
                ] = "NEAR_FULL_LENGTH_EXPERIMENTAL"

            elif reference_class.startswith("B_"):
                output_row[
                    "reference_availability"
                ] = "PARTIAL_OR_DOMAIN_EXPERIMENTAL"

            elif reference_class.startswith("C_"):
                output_row[
                    "reference_availability"
                ] = "SHORT_FRAGMENT_SECONDARY_ONLY"

            else:
                output_row[
                    "reference_availability"
                ] = reference_class
        else:
            output_row[
                "reference_availability"
            ] = "NO_REFERENCE_METADATA"

        rows.append(output_row)

    fieldnames = []

    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)

    OUTPUT.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with open(
        OUTPUT,
        "w",
        newline="",
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            extrasaction="ignore",
        )

        writer.writeheader()
        writer.writerows(rows)

    print("Wrote:", OUTPUT)
    print("Rows:", len(rows))

    for group in [
        "BENCHMARK",
        "CANCER",
        "FUSION",
    ]:
        count = sum(
            row["analysis_group"] == group
            for row in rows
        )
        print(group + ":", count)

    print(
        "ESMFold stats matched:",
        sum(
            bool(esmfold.get(row["protein_id"]))
            for row in rows
        ),
    )

    print(
        "Boltz-2 CPU stats matched:",
        sum(
            bool(boltz.get(row["protein_id"]))
            for row in rows
        ),
    )

    print(
        "Experimental references matched:",
        sum(
            bool(references.get(row["protein_id"]))
            for row in rows
        ),
    )

    print(
        "ESMFold accuracy rows matched:",
        sum(
            bool(esm_accuracy.get(row["protein_id"]))
            for row in rows
        ),
    )


if __name__ == "__main__":
    main()
