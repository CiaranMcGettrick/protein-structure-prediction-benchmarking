#!/usr/bin/env python3

import csv
import os
import re
import subprocess
import time
from pathlib import Path

import requests
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1


BASE = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))

FASTA_FILE = BASE / "reference_data/benchmark_all_60.faa"
MANIFEST = BASE / "reference_data/frozen_experimental_reference_manifest_40.csv"
USALIGN = BASE / "tools/USalign/USalign"
LIBSTDCXX = os.environ.get("USALIGN_LD_PRELOAD", "/opt/ohpc/pub/apps/gcc/10.3.1/lib64/libstdc++.so.6")

AF3_DIR = BASE / "alphafold3/alphafold3_outputs/stage2"
BOLTZ_DIR = BASE / "results/all60_boltz2_cpu"
ESMFOLD_DIR = BASE / "results/all60_esmfold"
OMEGAFOLD_DIR = BASE / "results/all60_omegafold"

WORK_DIR = BASE / "reference_data/reference_update_2026_10"
STRUCTURE_DIR = WORK_DIR / "pdb_structures"
EXTRACTED_DIR = WORK_DIR / "extracted_regions"
RAW_DIR = WORK_DIR / "raw_usalign"

CANDIDATES_CSV = WORK_DIR / "candidate_review.csv"
REPLACEMENT_MANIFEST_CSV = WORK_DIR / "replacement_manifest.csv"
SCORES_CSV = WORK_DIR / "rescored_tm_scores.csv"

MAX_RESOLUTION = 4.0
ALLOWED_METHODS = ["x-ray diffraction", "electron microscopy"]
CANDIDATES_TO_CHECK = 15

# Proteins whose initial reference did not meet the criteria, with their UniProt accessions
PROTEINS = {
    "NP_004039.1_beta_2_microglobulin": "P61769",
    "NP_068779.1": "Q07820",
    "NP_620116.1": "Q07812",
    "NP_000066.1": "P11802",
    "NP_000236.2": "P08581",
}

INITIAL_REFERENCE_PROBLEM = {
    "NP_004039.1_beta_2_microglobulin": "NMR structure",
    "NP_068779.1": "NMR structure",
    "NP_620116.1": "NMR structure",
    "NP_000066.1": "cryo-EM at 8 A, bound to the HSP90-CDC37 chaperone",
    "NP_000236.2": "cryo-EM at 4.8 A",
}

# HSP90-CDC37 complexes hold CDK4 partly unfolded, so they are not used as references
CHAPERONE_NAMES = re.compile(r"heat shock|hsp ?90|cdc ?37", re.IGNORECASE)


class ResidueRangeSelect(Select):
    def __init__(self, chain_id, start_residue, end_residue):
        self.chain_id = chain_id
        self.start_residue = start_residue
        self.end_residue = end_residue

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        if residue.id[0] != " ":
            return 0

        return int(self.start_residue <= residue.id[1] <= self.end_residue)


def load_targets(path):
    targets = {}

    for record in SeqIO.parse(str(path), "fasta"):
        targets[record.id] = str(record.seq).replace("*", "").upper()

    return targets


def parse_structure(path):
    if Path(path).suffix.lower() in {".cif", ".mmcif"}:
        parser = MMCIFParser(QUIET=True, auth_chains=True)
    else:
        parser = PDBParser(QUIET=True)

    return parser.get_structure(Path(path).stem, str(path))


def find_models(protein_id):
    af3_model = AF3_DIR / protein_id / "{}_model.cif".format(protein_id)

    if not af3_model.exists():
        accession = "_".join(protein_id.split("_")[:2]).lower()

        for path in sorted(AF3_DIR.glob("*/*_model.cif")):
            if path.parent.name.lower().startswith(accession):
                af3_model = path
                break

    boltz_model = (
        BOLTZ_DIR
        / protein_id
        / "boltz_results_{}".format(protein_id)
        / "predictions"
        / protein_id
        / "{}_model_0.pdb".format(protein_id)
    )

    return {
        "alphafold3": af3_model,
        "boltz2": boltz_model,
        "esmfold": ESMFOLD_DIR / "{}.pdb".format(protein_id),
        "omegafold": OMEGAFOLD_DIR / protein_id / "{}.pdb".format(protein_id),
    }


def get_pdbe_ranking(uniprot_id):
    url = "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{}".format(uniprot_id)

    response = requests.get(url, timeout=60)
    response.raise_for_status()

    return response.json()[uniprot_id]


def download_structure(pdb_id):
    path = STRUCTURE_DIR / "{}.cif".format(pdb_id)

    if not path.exists():
        url = "https://files.rcsb.org/download/{}.cif".format(pdb_id)

        response = requests.get(url, timeout=120)
        response.raise_for_status()

        path.write_text(response.text)
        time.sleep(0.3)

    return path


def as_list(value):
    if value is None:
        return []

    if isinstance(value, list):
        return value

    return [value]


def read_entry_details(path):
    data = MMCIF2Dict(str(path))

    chains = []

    for entity_type, description in zip(
        as_list(data.get("_entity.type")),
        as_list(data.get("_entity.pdbx_description")),
    ):
        if entity_type == "polymer":
            chains.append(description.strip("'\""))

    mutations = set()

    for details in as_list(data.get("_struct_ref_seq_dif.details")):
        if "mutation" in details.lower():
            mutations.add(details)

    return chains, sorted(mutations)


def extract_chain_sequence(structure_file, chain_id):
    structure = parse_structure(structure_file)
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

        residues.append(seq1(residue.get_resname(), undef_code="X"))
        residue_ids.append("{}{}".format(residue.id[1], residue.id[2].strip()))

    return "".join(residues), residue_ids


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
    if result["sequence_identity"] < 0.95:
        return "REJECT_SEQUENCE_MISMATCH"

    if result["reference_coverage"] < 0.95:
        return "REVIEW_REFERENCE_ALIGNMENT"

    if result["target_coverage"] >= 0.90:
        return "VALID_NEAR_FULL_LENGTH"

    if result["target_coverage"] >= 0.20:
        return "VALID_PARTIAL_OR_DOMAIN"

    return "REVIEW_VERY_SHORT_FRAGMENT"


def extract_region(source_file, output_file, chain_id, start_residue, end_residue):
    structure = parse_structure(source_file)

    io = PDBIO()
    io.set_structure(structure)
    io.save(
        str(output_file),
        ResidueRangeSelect(chain_id, start_residue, end_residue),
    )

    atom_count = 0

    with open(output_file) as handle:
        for line in handle:
            if line.startswith(("ATOM  ", "HETATM")):
                atom_count += 1

    if atom_count == 0:
        raise RuntimeError(
            "No atoms extracted from {} chain {} residues {}-{}".format(
                source_file,
                chain_id,
                start_residue,
                end_residue,
            )
        )


def run_usalign(model_region, reference_region):
    completed = subprocess.run(
        [str(USALIGN), str(model_region), str(reference_region)],
        capture_output=True,
        text=True,
        check=False,
        env=dict(os.environ, LD_PRELOAD=LIBSTDCXX),
    )

    return completed.stdout + completed.stderr


def parse_usalign_output(text):
    result = {
        "aligned_length": "",
        "rmsd": "",
        "sequence_identity_usalign": "",
        "tm_score_prediction_normalized": "",
        "tm_score_reference_normalized": "",
    }

    summary_match = re.search(
        r"Aligned length=\s*(\d+),\s*"
        r"RMSD=\s*([0-9.]+),\s*"
        r"Seq_ID=n_identical/n_aligned=\s*([0-9.]+)",
        text,
    )

    if summary_match:
        result["aligned_length"] = summary_match.group(1)
        result["rmsd"] = summary_match.group(2)
        result["sequence_identity_usalign"] = summary_match.group(3)

    tm_scores = re.findall(r"TM-score=\s*([0-9.]+)", text)

    if len(tm_scores) >= 1:
        result["tm_score_prediction_normalized"] = tm_scores[0]

    if len(tm_scores) >= 2:
        result["tm_score_reference_normalized"] = tm_scores[1]

    return result


def check_candidate(entry, target_sequence):
    pdb_id = entry["pdb_id"].upper()
    chain_id = entry["chain_id"]
    method = str(entry.get("experimental_method", "")).strip()
    resolution = entry.get("resolution")

    row = {
        "pdb_id": pdb_id,
        "chain": chain_id,
        "method": method,
        "resolution": resolution,
        "pdbe_coverage": entry.get("coverage"),
        "partners": "",
        "mutations": "",
        "validation_class": "",
        "target_coverage": "",
        "sequence_identity": "",
        "decision": "",
    }

    if method.lower() not in ALLOWED_METHODS:
        row["decision"] = "REJECT_METHOD"
        return row, None

    if resolution is None or float(resolution) > MAX_RESOLUTION:
        row["decision"] = "REJECT_RESOLUTION"
        return row, None

    structure_file = download_structure(pdb_id)

    chains, mutations = read_entry_details(structure_file)
    row["partners"] = "; ".join(chains)
    row["mutations"] = "; ".join(mutations)

    reference_sequence, residue_ids = extract_chain_sequence(structure_file, chain_id)
    alignment = align_reference_to_target(target_sequence, reference_sequence)

    if alignment is None:
        row["decision"] = "REJECT_NO_ALIGNMENT"
        return row, None

    validation_class = classify_reference(alignment)

    row["validation_class"] = validation_class
    row["target_coverage"] = round(alignment["target_coverage"], 4)
    row["sequence_identity"] = round(alignment["sequence_identity"], 4)

    if CHAPERONE_NAMES.search(row["partners"]):
        row["decision"] = "REJECT_CHAPERONE_COMPLEX"
        return row, None

    if not validation_class.startswith("VALID"):
        row["decision"] = "REJECT_" + validation_class
        return row, None

    row["decision"] = "SELECTED"

    selected = {
        "pdb_id": pdb_id,
        "chain_id": chain_id,
        "structure_file": structure_file,
        "reference_sequence": reference_sequence,
        "residue_ids": residue_ids,
        "alignment": alignment,
        "validation_class": validation_class,
    }

    return row, selected


def make_manifest_row(protein_id, target_sequence, initial_reference, selected, fields):
    alignment = selected["alignment"]
    near_full_length = selected["validation_class"] == "VALID_NEAR_FULL_LENGTH"

    row = {field: "" for field in fields}

    row.update(
        {
            "protein_id": protein_id,
            "target_length": len(target_sequence),
            "reference_file": str(selected["structure_file"]),
            "reference_chain": selected["chain_id"],
            "reference_length": len(selected["reference_sequence"]),
            "target_start": alignment["target_start"],
            "target_end": alignment["target_end"],
            "reference_start": alignment["reference_start"],
            "reference_end": alignment["reference_end"],
            "aligned_residues": alignment["aligned_residues"],
            "matching_residues": alignment["matching_residues"],
            "sequence_identity": alignment["sequence_identity"],
            "target_coverage": alignment["target_coverage"],
            "reference_coverage": alignment["reference_coverage"],
            "exact_subsequence": alignment["exact_subsequence"],
            "first_pdb_residue": selected["residue_ids"][0],
            "last_pdb_residue": selected["residue_ids"][-1],
            "validation_class": selected["validation_class"],
            "reference_class": (
                "A_VALID_NEAR_FULL_LENGTH"
                if near_full_length
                else "B_VALID_PARTIAL_OR_DOMAIN"
            ),
            "include_global_accuracy": "YES" if near_full_length else "NO",
            "include_domain_accuracy": "YES",
            "construct_notes": "Initial structure {} did not meet the reference criteria ({}).".format(
                initial_reference,
                INITIAL_REFERENCE_PROBLEM[protein_id],
            ),
            "manual_validation_status": "REPLACED_REFERENCE_CRITERIA",
        }
    )

    return row


def score_models(protein_id, initial_reference, selected, reference_class):
    alignment = selected["alignment"]

    reference_region = EXTRACTED_DIR / "{}_{}_experimental_region.pdb".format(
        protein_id,
        selected["pdb_id"],
    )

    extract_region(
        source_file=selected["structure_file"],
        output_file=reference_region,
        chain_id=selected["chain_id"],
        start_residue=int(selected["residue_ids"][0].rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ")),
        end_residue=int(selected["residue_ids"][-1].rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ")),
    )

    rows = []

    for tool, model in find_models(protein_id).items():
        row = {
            "protein_id": protein_id,
            "prediction_tool": tool,
            "old_reference": initial_reference,
            "new_reference": selected["pdb_id"],
            "new_chain": selected["chain_id"],
            "reference_class": reference_class,
            "target_start": alignment["target_start"],
            "target_end": alignment["target_end"],
            "status": "",
            "aligned_length": "",
            "rmsd": "",
            "sequence_identity_usalign": "",
            "tm_score_prediction_normalized": "",
            "tm_score_reference_normalized": "",
        }

        try:
            if not model.exists():
                raise FileNotFoundError(model)

            model_region = EXTRACTED_DIR / "{}_{}_target_region.pdb".format(protein_id, tool)

            extract_region(
                source_file=model,
                output_file=model_region,
                chain_id="A",
                start_residue=alignment["target_start"],
                end_residue=alignment["target_end"],
            )

            output = run_usalign(model_region, reference_region)

            raw_file = RAW_DIR / "{}_{}_{}_usalign_raw.txt".format(
                protein_id,
                tool,
                selected["pdb_id"],
            )
            raw_file.write_text(output)

            row.update(parse_usalign_output(output))

            if row["tm_score_reference_normalized"]:
                row["status"] = "SUCCESS"
            else:
                row["status"] = "PARSE_FAILED"

        except Exception as error:
            row["status"] = "FAILED: {}".format(error)

        print(
            "  {:<10} TM-score = {}  {}".format(
                tool,
                row["tm_score_reference_normalized"],
                row["status"],
            )
        )

        rows.append(row)

    return rows


def write_csv(path, rows):
    if not rows:
        return

    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print("Wrote:", path)


def main():
    for directory in [WORK_DIR, STRUCTURE_DIR, EXTRACTED_DIR, RAW_DIR]:
        directory.mkdir(parents=True, exist_ok=True)

    targets = load_targets(FASTA_FILE)

    with open(MANIFEST, newline="") as handle:
        manifest = {row["protein_id"]: row for row in csv.DictReader(handle)}

    manifest_fields = list(next(iter(manifest.values())).keys())

    candidate_rows = []
    replacement_rows = []
    score_rows = []

    for protein_id, uniprot_id in PROTEINS.items():
        print("\n=== {} ({})".format(protein_id, uniprot_id))

        target_sequence = targets[protein_id]
        initial_reference = Path(manifest[protein_id]["reference_file"]).stem.split("_")[-1]

        ranking = get_pdbe_ranking(uniprot_id)[:CANDIDATES_TO_CHECK]
        selected = None

        for rank, entry in enumerate(ranking, start=1):
            if selected is not None:
                row = {
                    "pdb_id": entry["pdb_id"].upper(),
                    "chain": entry["chain_id"],
                    "method": entry.get("experimental_method", ""),
                    "resolution": entry.get("resolution"),
                    "decision": "NOT_NEEDED",
                }
            else:
                try:
                    row, selected = check_candidate(entry, target_sequence)
                except Exception as error:
                    row = {
                        "pdb_id": entry["pdb_id"].upper(),
                        "chain": entry["chain_id"],
                        "decision": "ERROR: {}".format(error),
                    }

            print(
                "  {:>2} {} {:<3} {:<22} {:<6} {}".format(
                    rank,
                    row["pdb_id"],
                    row["chain"],
                    str(row.get("method", "")),
                    str(row.get("resolution", "")),
                    row["decision"],
                )
            )

            candidate_row = {
                "protein_id": protein_id,
                "uniprot_id": uniprot_id,
                "old_reference": initial_reference,
                "pdbe_rank": rank,
                "pdb_id": "",
                "chain": "",
                "method": "",
                "resolution": "",
                "pdbe_coverage": "",
                "partners": "",
                "mutations": "",
                "validation_class": "",
                "target_coverage": "",
                "sequence_identity": "",
                "decision": "",
            }
            candidate_row.update(row)
            candidate_rows.append(candidate_row)

        if selected is None:
            print("  No structure in the ranking met the criteria")
            continue

        manifest_row = make_manifest_row(
            protein_id,
            target_sequence,
            initial_reference,
            selected,
            manifest_fields,
        )
        replacement_rows.append(manifest_row)

        score_rows.extend(
            score_models(
                protein_id,
                initial_reference,
                selected,
                manifest_row["reference_class"],
            )
        )

    print()
    write_csv(CANDIDATES_CSV, candidate_rows)
    write_csv(REPLACEMENT_MANIFEST_CSV, replacement_rows)
    write_csv(SCORES_CSV, score_rows)


if __name__ == "__main__":
    main()
