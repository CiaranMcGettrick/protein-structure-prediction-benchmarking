#!/usr/bin/env python3
import os

from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1


BASE = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))
FASTA = BASE / "reference_data/benchmark_all_60.faa"
VALIDATION = BASE / "reference_data/reference_sequence_validation.csv"

PROBLEM_IDS = {
    "NP_000198.1_insulin",
    "NP_000506.2_growth_hormone",
    "NP_000509.1_hemoglobin_beta",
    "NP_000537.3_p53",
    "NP_004976.2_KRAS",
    "NP_066289.3_polyubiquitin_C",
    "NP_612815.1_BCL2L1_BclXL",
}


def load_targets():
    return {
        record.id: str(record.seq).replace("*", "").upper()
        for record in SeqIO.parse(str(FASTA), "fasta")
    }


def load_reference_paths():
    import csv

    result = {}

    with open(VALIDATION, newline="") as handle:
        for row in csv.DictReader(handle):
            if row["protein_id"] in PROBLEM_IDS:
                result[row["protein_id"]] = row["reference_file"]

    return result


def chain_sequences(path):
    suffix = Path(path).suffix.lower()

    if suffix in {".cif", ".mmcif"}:
        parser = MMCIFParser(QUIET=True, auth_chains=True)
    else:
        parser = PDBParser(QUIET=True)

    structure = parser.get_structure("reference", path)
    model = next(structure.get_models())

    sequences = {}

    for chain in model:
        residues = []

        for residue in chain:
            if not is_aa(residue, standard=False):
                continue

            if "CA" not in residue:
                continue

            residues.append(seq1(residue.get_resname(), undef_code="X"))

        if residues:
            sequences[chain.id] = "".join(residues)

    return sequences


def score_alignment(target, reference):
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    alignment = aligner.align(target, reference)[0]

    target_blocks, reference_blocks = alignment.aligned

    aligned = 0
    matches = 0

    for target_block, reference_block in zip(target_blocks, reference_blocks):
        ts, te = map(int, target_block)
        rs, re = map(int, reference_block)

        target_piece = target[ts:te]
        reference_piece = reference[rs:re]

        block_length = min(len(target_piece), len(reference_piece))

        aligned += block_length
        matches += sum(
            target_piece[i] == reference_piece[i]
            for i in range(block_length)
        )

    identity = matches / aligned if aligned else 0
    target_coverage = aligned / len(target) if target else 0
    reference_coverage = aligned / len(reference) if reference else 0

    return {
        "score": float(alignment.score),
        "aligned": aligned,
        "identity": identity,
        "target_coverage": target_coverage,
        "reference_coverage": reference_coverage,
    }


targets = load_targets()
references = load_reference_paths()

for protein_id in sorted(PROBLEM_IDS):
    print("\n" + "=" * 80)
    print(protein_id)
    print("Target length:", len(targets[protein_id]))
    print("Reference:", references[protein_id])

    chains = chain_sequences(references[protein_id])

    ranked = []

    for chain_id, sequence in chains.items():
        result = score_alignment(targets[protein_id], sequence)
        ranked.append((chain_id, len(sequence), result))

    ranked.sort(
        key=lambda item: (
            item[2]["target_coverage"],
            item[2]["identity"],
            item[2]["score"],
        ),
        reverse=True,
    )

    for chain_id, length, result in ranked:
        print(
            "chain={:<5} length={:<5} aligned={:<5} "
            "identity={:.3f} target_cov={:.3f} ref_cov={:.3f} score={:.1f}".format(
                chain_id,
                length,
                result["aligned"],
                result["identity"],
                result["target_coverage"],
                result["reference_coverage"],
                result["score"],
            )
        )
