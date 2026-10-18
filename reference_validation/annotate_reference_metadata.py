#!/usr/bin/env python3

import csv
import re
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1


REPO = Path(__file__).resolve().parents[1]

MANIFEST_FILE = REPO / "reference_data/final_reference_manifest_40.csv"
OUTPUT_FILE = REPO / "reference_data/supplementary_table_S1_references.csv"

STRUCTURE_DIRS = [
    REPO / "reference_data",
    REPO / "reference_data/replacement_references",
    REPO / "reference_data/superseded_references",
    REPO / "calmodulin_analysis/references",
]

PROTEIN_NAMES = {
    "NP_000066.1": "CDK4",
    "NP_000236.2": "MET",
    "NP_000305.3": "PTEN",
    "NP_000542.1": "VHL",
    "NP_001138778.1": "CDK6",
    "NP_001369359.1": "AKT1",
    "NP_002515.1": "NRAS",
    "NP_004439.2": "ERBB2 (HER2)",
    "NP_005334.1": "HRAS",
    "NP_005887.2": "IDH1",
    "NP_006209.2": "PIK3CA",
    "NP_068779.1": "MCL1",
    "NP_620116.1": "BAX",
}

CANCER_PROTEINS = set(PROTEIN_NAMES) | {
    "NP_000116.2_ESR1",
    "NP_000312.2_RB1",
    "NP_000624.2_BCL2",
    "NP_004324.2_BRAF",
    "NP_004976.2_KRAS",
    "NP_005219.2_EGFR",
    "NP_612815.1_BCL2L1_BclXL",
}


def find_structure(file_name):
    for directory in STRUCTURE_DIRS:
        path = directory / Path(file_name).name

        if path.exists():
            return path

    raise FileNotFoundError(file_name)


def as_list(value):
    if value is None:
        return []

    if isinstance(value, list):
        return value

    return [value]


def read_cif_header(path, chain_id):
    data = MMCIF2Dict(str(path))

    method = as_list(data.get("_exptl.method"))[0].strip("'")

    resolution = ""

    for key in [
        "_refine.ls_d_res_high",
        "_em_3d_reconstruction.resolution",
        "_reflns.d_resolution_high",
    ]:
        values = [
            value
            for value in as_list(data.get(key))
            if value not in {"?", "."}
        ]

        if values:
            resolution = values[0]
            break

    chain_entity = {}

    for entity_id, chains in zip(
        as_list(data.get("_entity_poly.entity_id")),
        as_list(data.get("_entity_poly.pdbx_strand_id")),
    ):
        for chain in chains.split(","):
            chain_entity[chain.strip()] = entity_id

    target_entity = chain_entity.get(chain_id)

    other_chains = []

    for entity_id, entity_type, description in zip(
        as_list(data.get("_entity.id")),
        as_list(data.get("_entity.type")),
        as_list(data.get("_entity.pdbx_description")),
    ):
        if entity_type == "polymer" and entity_id != target_entity:
            other_chains.append(description.strip("'\""))

    mutations = []

    for chain, original, number, new, details in zip(
        as_list(data.get("_struct_ref_seq_dif.pdbx_pdb_strand_id")),
        as_list(data.get("_struct_ref_seq_dif.db_mon_id")),
        as_list(data.get("_struct_ref_seq_dif.pdbx_seq_db_seq_num")),
        as_list(data.get("_struct_ref_seq_dif.mon_id")),
        as_list(data.get("_struct_ref_seq_dif.details")),
    ):
        if chain == chain_id and "mutation" in details.lower():
            mutations.append(
                "{}{}{}".format(seq1(original), number, seq1(new))
            )

    return method, resolution, other_chains, mutations


def read_pdb_header(path, chain_id):
    method = ""
    resolution = ""
    molecules = []
    mutations = []

    with open(path) as handle:
        for line in handle:
            if line.startswith("EXPDTA"):
                method = line[10:].strip()

            elif line.startswith("REMARK   2 RESOLUTION."):
                match = re.search(r"([0-9.]+)\s+ANGSTROM", line)

                if match:
                    resolution = match.group(1)

            elif line.startswith("COMPND"):
                text = line[10:].strip()

                if text.startswith("MOLECULE:"):
                    molecules.append(
                        {
                            "name": text[9:].strip().rstrip(";"),
                            "chains": [],
                        }
                    )

                elif text.startswith("CHAIN:") and molecules:
                    molecules[-1]["chains"] = [
                        chain.strip()
                        for chain in text[6:].strip().rstrip(";").split(",")
                    ]

            elif (
                line.startswith("SEQADV")
                and line[16] == chain_id
                and "ENGINEERED MUTATION" in line
            ):
                mutations.append(
                    "{}{}{}".format(
                        seq1(line[39:42].strip()),
                        line[43:48].strip(),
                        seq1(line[12:15].strip()),
                    )
                )

    other_chains = [
        molecule["name"]
        for molecule in molecules
        if chain_id not in molecule["chains"]
    ]

    return method, resolution, other_chains, mutations


def protein_name(protein_id):
    if protein_id in PROTEIN_NAMES:
        return PROTEIN_NAMES[protein_id]

    name = protein_id.split("_", 2)[-1].replace("_", " ")

    return name[0].upper() + name[1:]


def main():
    with open(MANIFEST_FILE, newline="") as handle:
        manifest = list(csv.DictReader(handle))

    rows = []

    for entry in manifest:
        protein_id = entry["protein_id"]
        chain_id = entry["reference_chain"]
        structure = find_structure(entry["reference_file"])

        if structure.suffix.lower() == ".cif":
            header = read_cif_header(structure, chain_id)
        else:
            header = read_pdb_header(structure, chain_id)

        method, resolution, other_chains, mutations = header

        if resolution:
            resolution = "{:.2f}".format(float(resolution))

        notes = entry["exclusion_reason"]

        if entry["construct_notes"].startswith("Initial structure"):
            notes = entry["construct_notes"]

        rows.append(
            {
                "protein": protein_name(protein_id),
                "refseq_id": "_".join(protein_id.split("_")[:2]),
                "category": (
                    "Cancer-associated"
                    if protein_id in CANCER_PROTEINS
                    else "Characterised benchmark"
                ),
                "target_length": entry["target_length"],
                "pdb_id": structure.stem.split("_")[-1].upper(),
                "chain": chain_id,
                "method": method.title(),
                "resolution_angstrom": resolution,
                "target_residues": "{}-{}".format(
                    entry["target_start"],
                    entry["target_end"],
                ),
                "target_coverage_pct": round(
                    float(entry["target_coverage"]) * 100,
                    1,
                ),
                "reference_class": entry["reference_class"]
                .split("_", 1)[-1]
                .replace("_", " ")
                .capitalize(),
                "included_in_accuracy": entry["include_domain_accuracy"],
                "engineered_mutations": "; ".join(mutations),
                "other_chains_in_entry": "; ".join(other_chains),
                "notes": notes,
            }
        )

    with open(OUTPUT_FILE, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print("Wrote:", OUTPUT_FILE)
    print("References described:", len(rows))


if __name__ == "__main__":
    main()
