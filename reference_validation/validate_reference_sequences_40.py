#!/usr/bin/env python3

import csv
import os
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1


BASE = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))

FASTA_FILE = BASE / "reference_data/benchmark_all_60.faa"
MANIFEST_FILE = BASE / "reference_data/provisional_usalign_reference_manifest_40.csv"
OUTPUT_FILE = BASE / "reference_data/reference_sequence_validation_40.csv"


def load_targets(path):
    targets = {}

    for record in SeqIO.parse(str(path), "fasta"):
        protein_id = record.id
        sequence = str(record.seq).replace("*", "").upper()
        targets[protein_id] = sequence

    return targets


def load_manifest(path):
    rows = []

    with open(path, newline="") as handle:
        for raw_row in csv.reader(handle):
            if not raw_row:
                continue

            if raw_row[0] == "protein_id":
                continue

            if len(raw_row) < 4:
                print("Skipping malformed row:", raw_row)
                continue

            rows.append(
                {
                    "protein_id": raw_row[0],
                    "reference_file": raw_row[1],
                    "reference_chain": raw_row[2],
                    "previous_reference_length": raw_row[3],
                }
            )

    return rows


def extract_chain_sequence(structure_file, chain_id):
    suffix = Path(structure_file).suffix.lower()

    if suffix in {".cif", ".mmcif"}:
        parser = MMCIFParser(QUIET=True, auth_chains=True)
    else:
        parser = PDBParser(QUIET=True)

    structure = parser.get_structure("reference", structure_file)
    model = next(structure.get_models())

    available_chains = [chain.id for chain in model]

    if chain_id not in available_chains:
        raise ValueError(
            "Chain {} not found; available chains: {}".format(
                chain_id,
                ",".join(available_chains),
            )
        )

    residues = []
    residue_ids = []

    for residue in model[chain_id]:
        if not is_aa(residue, standard=False):
            continue

        if "CA" not in residue:
            continue

        amino_acid = seq1(residue.get_resname(), undef_code="X")
        residues.append(amino_acid)

        residue_number = residue.id[1]
        insertion_code = residue.id[2].strip()
        residue_ids.append("{}{}".format(residue_number, insertion_code))

    return "".join(residues), residue_ids, available_chains


def align_reference_to_target(target_sequence, reference_sequence):
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    alignments = aligner.align(target_sequence, reference_sequence)

    if len(alignments) == 0:
        return None

    alignment = alignments[0]
    target_blocks, reference_blocks = alignment.aligned

    aligned_residues = 0
    matches = 0

    target_starts = []
    target_ends = []
    reference_starts = []
    reference_ends = []

    for target_block, reference_block in zip(target_blocks, reference_blocks):
        target_start, target_end = map(int, target_block)
        reference_start, reference_end = map(int, reference_block)

        target_piece = target_sequence[target_start:target_end]
        reference_piece = reference_sequence[reference_start:reference_end]

        block_length = min(len(target_piece), len(reference_piece))

        aligned_residues += block_length
        matches += sum(
            target_piece[index] == reference_piece[index]
            for index in range(block_length)
        )

        target_starts.append(target_start)
        target_ends.append(target_end)
        reference_starts.append(reference_start)
        reference_ends.append(reference_end)

    if aligned_residues == 0:
        return None

    return {
        "alignment_score": float(alignment.score),
        "aligned_residues": aligned_residues,
        "matching_residues": matches,
        "sequence_identity": matches / aligned_residues,
        "target_coverage": aligned_residues / len(target_sequence),
        "reference_coverage": aligned_residues / len(reference_sequence),
        "target_start": min(target_starts) + 1,
        "target_end": max(target_ends),
        "reference_start": min(reference_starts) + 1,
        "reference_end": max(reference_ends),
        "exact_subsequence": reference_sequence in target_sequence,
    }


def classify_reference(result):
    identity = result["sequence_identity"]
    target_coverage = result["target_coverage"]
    reference_coverage = result["reference_coverage"]

    if identity < 0.95:
        return "REJECT_SEQUENCE_MISMATCH"

    if reference_coverage < 0.95:
        return "REVIEW_REFERENCE_ALIGNMENT"

    if target_coverage >= 0.90:
        return "VALID_NEAR_FULL_LENGTH"

    if target_coverage >= 0.20:
        return "VALID_PARTIAL_OR_DOMAIN"

    return "REVIEW_VERY_SHORT_FRAGMENT"


def main():
    targets = load_targets(FASTA_FILE)
    manifest = load_manifest(MANIFEST_FILE)

    output_fields = [
        "protein_id",
        "target_length",
        "reference_file",
        "reference_chain",
        "available_chains",
        "previous_reference_length",
        "coordinate_reference_length",
        "first_pdb_residue",
        "last_pdb_residue",
        "target_start",
        "target_end",
        "reference_start",
        "reference_end",
        "aligned_residues",
        "matching_residues",
        "sequence_identity",
        "target_coverage",
        "reference_coverage",
        "alignment_score",
        "exact_subsequence",
        "validation_class",
        "status",
        "error",
    ]

    results = []

    for row in manifest:
        protein_id = row["protein_id"]

        result_row = {
            field: ""
            for field in output_fields
        }

        result_row.update(row)

        try:
            if protein_id not in targets:
                raise KeyError("Protein ID not found in benchmark FASTA")

            if not os.path.exists(row["reference_file"]):
                raise FileNotFoundError(row["reference_file"])

            target_sequence = targets[protein_id]

            reference_sequence, residue_ids, available_chains = (
                extract_chain_sequence(
                    row["reference_file"],
                    row["reference_chain"],
                )
            )

            if not reference_sequence:
                raise ValueError("No amino-acid residues extracted")

            alignment_result = align_reference_to_target(
                target_sequence,
                reference_sequence,
            )

            if alignment_result is None:
                raise ValueError("No sequence alignment produced")

            result_row.update(
                {
                    "target_length": len(target_sequence),
                    "available_chains": ";".join(available_chains),
                    "coordinate_reference_length": len(reference_sequence),
                    "first_pdb_residue": residue_ids[0],
                    "last_pdb_residue": residue_ids[-1],
                    **alignment_result,
                    "validation_class": classify_reference(alignment_result),
                    "status": "SUCCESS",
                }
            )

        except Exception as error:
            result_row["status"] = "FAILED"
            result_row["error"] = str(error)

        results.append(result_row)

    with open(OUTPUT_FILE, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=output_fields)
        writer.writeheader()
        writer.writerows(results)

    print("Wrote:", OUTPUT_FILE)
    print("References checked:", len(results))

    counts = {}
    for row in results:
        label = row["validation_class"] or row["status"]
        counts[label] = counts.get(label, 0) + 1

    print("\nValidation classes:")
    for label in sorted(counts):
        print("{:>4}  {}".format(counts[label], label))


if __name__ == "__main__":
    main()
