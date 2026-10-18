#!/usr/bin/env python3
import os

import csv
from pathlib import Path


BASE = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))
REFERENCE_DIR = BASE / "reference_data"

VALIDATION_FILE = (
    REFERENCE_DIR / "reference_sequence_validation_40.csv"
)

SELECTED_13_FILE = (
    REFERENCE_DIR / "selected_13_provisional_references.csv"
)

OUTPUT_FILE = (
    REFERENCE_DIR / "frozen_experimental_reference_manifest_40.csv"
)


MANUAL_DECISIONS = {
    "NP_000198.1_insulin": {
        "reference_class": "C_SHORT_PROCESSED_FRAGMENT",
        "include_global_accuracy": "NO",
        "include_domain_accuracy": "NO",
        "construct_notes": (
            "Experimental chain represents mature insulin only and does "
            "not represent the complete 110-residue preproinsulin target."
        ),
        "exclusion_reason": (
            "Reference is too short and represents only a processed "
            "mature-product chain."
        ),
        "manual_validation_status": "MANUALLY_REVIEWED_EXCLUDED",
    },

    "NP_000506.2_growth_hormone": {
        "reference_class": "B_VALID_PARTIAL_OR_DOMAIN",
        "include_global_accuracy": "NO",
        "include_domain_accuracy": "YES",
        "construct_notes": (
            "1HWG chain A exactly matches the experimentally resolved "
            "mature growth-hormone region. The precursor signal peptide "
            "and unresolved residues are absent."
        ),
        "exclusion_reason": "",
        "manual_validation_status": "MANUALLY_ACCEPTED",
    },

    "NP_000509.1_hemoglobin_beta": {
        "reference_class": "A_VALID_NEAR_FULL_LENGTH",
        "include_global_accuracy": "YES",
        "include_domain_accuracy": "YES",
        "construct_notes": (
            "Reference chain corrected from A to B after direct sequence "
            "validation. Chain A was haemoglobin alpha."
        ),
        "exclusion_reason": "",
        "manual_validation_status": (
            "MANUALLY_ACCEPTED_CHAIN_CORRECTION"
        ),
    },

    "NP_000537.3_p53": {
        "reference_class": "B_VALID_PARTIAL_OR_DOMAIN",
        "include_global_accuracy": "NO",
        "include_domain_accuracy": "YES",
        "construct_notes": (
            "Reference chain corrected from A to K. The structure is an "
            "exact partial p53 construct, not full-length p53."
        ),
        "exclusion_reason": "",
        "manual_validation_status": (
            "MANUALLY_ACCEPTED_CHAIN_CORRECTION"
        ),
    },

    "NP_004976.2_KRAS": {
        "reference_class": "B_VALID_PARTIAL_OR_DOMAIN",
        "include_global_accuracy": "NO",
        "include_domain_accuracy": "YES",
        "construct_notes": (
            "Reference chain corrected from B to A after direct sequence "
            "validation. The originally selected chain was unrelated."
        ),
        "exclusion_reason": "",
        "manual_validation_status": (
            "MANUALLY_ACCEPTED_CHAIN_CORRECTION"
        ),
    },

    "NP_066289.3_polyubiquitin_C": {
        "reference_class": "C_SHORT_REPEAT_FRAGMENT",
        "include_global_accuracy": "NO",
        "include_domain_accuracy": "NO",
        "construct_notes": (
            "Chain U exactly matches one ubiquitin repeat but does not "
            "represent the complete 685-residue polyubiquitin precursor."
        ),
        "exclusion_reason": (
            "Only one short ubiquitin repeat is experimentally represented."
        ),
        "manual_validation_status": "MANUALLY_REVIEWED_EXCLUDED",
    },

    "NP_612815.1_BCL2L1_BclXL": {
        "reference_class": "B_VALID_PARTIAL_OR_DOMAIN",
        "include_global_accuracy": "NO",
        "include_domain_accuracy": "YES",
        "construct_notes": (
            "Reference chain corrected from A to D after direct sequence "
            "validation. The accepted chain is a partial Bcl-xL construct."
        ),
        "exclusion_reason": "",
        "manual_validation_status": (
            "MANUALLY_ACCEPTED_CHAIN_CORRECTION"
        ),
    },
}


def read_csv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def automatic_decision(validation_class):
    if validation_class == "VALID_NEAR_FULL_LENGTH":
        return {
            "reference_class": "A_VALID_NEAR_FULL_LENGTH",
            "include_global_accuracy": "YES",
            "include_domain_accuracy": "YES",
            "construct_notes": (
                "Sequence-validated near-full-length experimental reference."
            ),
            "exclusion_reason": "",
            "manual_validation_status": (
                "SEQUENCE_VALIDATED_PENDING_FINAL_METADATA_REVIEW"
            ),
        }

    if validation_class == "VALID_PARTIAL_OR_DOMAIN":
        return {
            "reference_class": "B_VALID_PARTIAL_OR_DOMAIN",
            "include_global_accuracy": "NO",
            "include_domain_accuracy": "YES",
            "construct_notes": (
                "Sequence-validated partial or domain experimental reference."
            ),
            "exclusion_reason": "",
            "manual_validation_status": (
                "SEQUENCE_VALIDATED_PENDING_FINAL_METADATA_REVIEW"
            ),
        }

    if validation_class == "REVIEW_VERY_SHORT_FRAGMENT":
        return {
            "reference_class": "C_SHORT_FRAGMENT",
            "include_global_accuracy": "NO",
            "include_domain_accuracy": "NO",
            "construct_notes": "Very short experimental fragment.",
            "exclusion_reason": (
                "Experimental reference is too short for the primary "
                "reference-based accuracy analysis."
            ),
            "manual_validation_status": "REQUIRES_MANUAL_REVIEW",
        }

    return {
        "reference_class": "C_NO_VALID_REFERENCE",
        "include_global_accuracy": "NO",
        "include_domain_accuracy": "NO",
        "construct_notes": "",
        "exclusion_reason": (
            "Reference failed sequence or alignment validation."
        ),
        "manual_validation_status": "REJECTED",
    }


def new_13_decision(row, validation_class):
    status = row["manual_validation_status"]
    notes = []

    if "EXPRESSION_TAG" in status:
        notes.append(
            "Expression-tag residues lie outside the validated canonical "
            "target region."
        )

    if "C_TERMINAL_LINKER" in status:
        notes.append(
            "An artificial C-terminal linker lies outside the validated "
            "canonical target region."
        )

    if not notes:
        notes.append(
            "Sequence-exact experimental construct manually reviewed."
        )

    if validation_class == "VALID_NEAR_FULL_LENGTH":
        reference_class = "A_VALID_NEAR_FULL_LENGTH"
        include_global = "YES"
    else:
        reference_class = "B_VALID_PARTIAL_OR_DOMAIN"
        include_global = "NO"

    return {
        "reference_class": reference_class,
        "include_global_accuracy": include_global,
        "include_domain_accuracy": "YES",
        "construct_notes": " ".join(notes),
        "exclusion_reason": "",
        "manual_validation_status": status,
    }


def main():
    validation_rows = read_csv(VALIDATION_FILE)

    selected_13 = {
        row["protein_id"]: row
        for row in read_csv(SELECTED_13_FILE)
    }

    output_fields = [
        "protein_id",
        "target_length",
        "reference_file",
        "reference_chain",
        "reference_length",
        "target_start",
        "target_end",
        "reference_start",
        "reference_end",
        "aligned_residues",
        "matching_residues",
        "sequence_identity",
        "target_coverage",
        "reference_coverage",
        "exact_subsequence",
        "first_pdb_residue",
        "last_pdb_residue",
        "validation_class",
        "reference_class",
        "include_global_accuracy",
        "include_domain_accuracy",
        "construct_notes",
        "exclusion_reason",
        "manual_validation_status",
    ]

    final_rows = []

    for row in validation_rows:
        protein_id = row["protein_id"]
        validation_class = row["validation_class"]

        if protein_id in MANUAL_DECISIONS:
            decision = MANUAL_DECISIONS[protein_id]

        elif protein_id in selected_13:
            decision = new_13_decision(
                selected_13[protein_id],
                validation_class,
            )

        else:
            decision = automatic_decision(validation_class)

        final_row = {
            "protein_id": protein_id,
            "target_length": row["target_length"],
            "reference_file": row["reference_file"],
            "reference_chain": row["reference_chain"],
            "reference_length": row["coordinate_reference_length"],
            "target_start": row["target_start"],
            "target_end": row["target_end"],
            "reference_start": row["reference_start"],
            "reference_end": row["reference_end"],
            "aligned_residues": row["aligned_residues"],
            "matching_residues": row["matching_residues"],
            "sequence_identity": row["sequence_identity"],
            "target_coverage": row["target_coverage"],
            "reference_coverage": row["reference_coverage"],
            "exact_subsequence": row["exact_subsequence"],
            "first_pdb_residue": row["first_pdb_residue"],
            "last_pdb_residue": row["last_pdb_residue"],
            "validation_class": validation_class,
        }

        final_row.update(decision)
        final_rows.append(final_row)

    final_rows.sort(key=lambda item: item["protein_id"])

    with open(OUTPUT_FILE, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=output_fields,
        )
        writer.writeheader()
        writer.writerows(final_rows)

    class_counts = {}

    for row in final_rows:
        reference_class = row["reference_class"]
        class_counts[reference_class] = (
            class_counts.get(reference_class, 0) + 1
        )

    global_count = sum(
        row["include_global_accuracy"] == "YES"
        for row in final_rows
    )

    domain_count = sum(
        row["include_domain_accuracy"] == "YES"
        for row in final_rows
    )

    print("Wrote:", OUTPUT_FILE)
    print("Total references:", len(final_rows))

    print("\nReference classes:")
    for reference_class in sorted(class_counts):
        print(
            "{:>4}  {}".format(
                class_counts[reference_class],
                reference_class,
            )
        )

    print("\nAccuracy inclusion:")
    print("Global accuracy:", global_count)
    print("Domain/partial accuracy:", domain_count)
    print(
        "Excluded from reference-based accuracy:",
        len(final_rows) - domain_count,
    )


if __name__ == "__main__":
    main()
