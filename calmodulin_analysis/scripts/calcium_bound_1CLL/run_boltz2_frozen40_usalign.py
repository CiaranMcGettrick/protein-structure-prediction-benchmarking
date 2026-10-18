#!/usr/bin/env python3

import csv
import os
import re
import subprocess
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select


BASE = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))

MANIFEST = BASE / "reference_data/calmodulin_recheck/calmodulin_1cll_manifest.csv"
BOLTZ_STATS = BASE / "results/all60_boltz2_cpu/all60_boltz2_cpu_stats.csv"
USALIGN = BASE / "tools/USalign/USalign"

WORK_DIR = BASE / "reference_data/calmodulin_recheck/1cll/boltz2_usalign"
EXTRACTED_DIR = WORK_DIR / "extracted_regions"
RAW_DIR = WORK_DIR / "raw_output"
OUTPUT_CSV = WORK_DIR / "boltz2_cpu_frozen40_usalign_results.csv"

LIBSTDCXX = os.environ.get("USALIGN_LD_PRELOAD", "/opt/ohpc/pub/apps/gcc/10.3.1/lib64/libstdc++.so.6")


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

        residue_number = residue.id[1]

        return int(
            self.start_residue
            <= residue_number
            <= self.end_residue
        )


def parse_structure(path):
    if path.suffix.lower() in {".cif", ".mmcif"}:
        parser = MMCIFParser(
            QUIET=True,
            auth_chains=True,
        )
    else:
        parser = PDBParser(QUIET=True)

    return parser.get_structure(
        path.stem,
        str(path),
    )


def extract_region(
    source_file,
    output_file,
    chain_id,
    start_residue,
    end_residue,
):
    structure = parse_structure(source_file)

    io = PDBIO()
    io.set_structure(structure)

    io.save(
        str(output_file),
        ResidueRangeSelect(
            chain_id,
            start_residue,
            end_residue,
        ),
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


def load_boltz_structures():
    with open(BOLTZ_STATS, newline="") as handle:
        rows = list(csv.DictReader(handle))

    structures = {}

    for row in rows:
        if row.get("status") != "SUCCESS":
            continue

        structure_file = row.get("structure_file", "")

        if structure_file and structure_file != "NA":
            structures[row["protein_id"]] = Path(structure_file)

    return structures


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

    tm_scores = re.findall(
        r"TM-score=\s*([0-9.]+)",
        text,
    )

    if len(tm_scores) >= 1:
        result["tm_score_prediction_normalized"] = tm_scores[0]

    if len(tm_scores) >= 2:
        result["tm_score_reference_normalized"] = tm_scores[1]

    return result


def main():
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    EXTRACTED_DIR.mkdir(parents=True, exist_ok=True)
    RAW_DIR.mkdir(parents=True, exist_ok=True)

    boltz_structures = load_boltz_structures()

    with open(MANIFEST, newline="") as handle:
        manifest_rows = list(csv.DictReader(handle))

    included = [
        row
        for row in manifest_rows
        if row["include_domain_accuracy"] == "YES"
    ]

    output_fields = [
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
        "boltz2_pdb",
        "boltz2_extracted_region",
        "reference_extracted_region",
        "aligned_length",
        "rmsd",
        "sequence_identity_usalign",
        "tm_score_prediction_normalized",
        "tm_score_reference_normalized",
        "target_coverage_manifest",
        "reference_coverage_manifest",
        "status",
        "error",
    ]

    results = []

    for index, row in enumerate(included, start=1):
        protein_id = row["protein_id"]

        print(
            "[{}/{}] {}".format(
                index,
                len(included),
                protein_id,
            )
        )

        result = {
            field: ""
            for field in output_fields
        }

        result.update(
            {
                "protein_id": protein_id,
                "reference_class": row["reference_class"],
                "validation_class": row["validation_class"],
                "target_length": row["target_length"],
                "target_start": row["target_start"],
                "target_end": row["target_end"],
                "reference_file": row["reference_file"],
                "reference_chain": row["reference_chain"],
                "reference_start": row["reference_start"],
                "reference_end": row["reference_end"],
                "target_coverage_manifest": row["target_coverage"],
                "reference_coverage_manifest": row["reference_coverage"],
            }
        )

        try:
            if protein_id not in boltz_structures:
                raise FileNotFoundError(
                    "No successful Boltz-2 structure recorded for {}".format(
                        protein_id
                    )
                )

            boltz_pdb = boltz_structures[protein_id]

            if not boltz_pdb.exists():
                raise FileNotFoundError(
                    "Boltz-2 structure file does not exist: {}".format(
                        boltz_pdb
                    )
                )

            reference_file = Path(row["reference_file"])

            boltz_region = (
                EXTRACTED_DIR
                / "{}_boltz2_target_region.pdb".format(protein_id)
            )

            reference_region = (
                EXTRACTED_DIR
                / "{}_experimental_region.pdb".format(protein_id)
            )

            extract_region(
                source_file=boltz_pdb,
                output_file=boltz_region,
                chain_id="A",
                start_residue=int(row["target_start"]),
                end_residue=int(row["target_end"]),
            )

            extract_region(
                source_file=reference_file,
                output_file=reference_region,
                chain_id=row["reference_chain"],
                start_residue=int(
                    row["first_pdb_residue"].rstrip(
                        "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                    )
                ),
                end_residue=int(
                    row["last_pdb_residue"].rstrip(
                        "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                    )
                ),
            )

            command = [
                str(USALIGN),
                str(boltz_region),
                str(reference_region),
            ]

            environment = os.environ.copy()
            environment["LD_PRELOAD"] = LIBSTDCXX

            completed = subprocess.run(
                command,
                capture_output=True,
                text=True,
                check=False,
                env=environment,
            )

            raw_output = (
                completed.stdout
                + "\n"
                + completed.stderr
            )

            raw_file = (
                RAW_DIR
                / "{}_usalign_raw.txt".format(protein_id)
            )

            raw_file.write_text(raw_output)

            if completed.returncode != 0:
                raise RuntimeError(
                    "US-align returned exit code {}".format(
                        completed.returncode
                    )
                )

            metrics = parse_usalign_output(raw_output)

            if not metrics["aligned_length"]:
                raise RuntimeError(
                    "Could not parse US-align output"
                )

            result.update(
                {
                    "boltz2_pdb": str(boltz_pdb),
                    "boltz2_extracted_region": str(boltz_region),
                    "reference_extracted_region": str(reference_region),
                    **metrics,
                    "status": "SUCCESS",
                    "error": "",
                }
            )

        except Exception as error:
            result["status"] = "FAILED"
            result["error"] = str(error)

        results.append(result)

    with open(
        OUTPUT_CSV,
        "w",
        newline="",
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=output_fields,
        )

        writer.writeheader()
        writer.writerows(results)

    success_count = sum(
        row["status"] == "SUCCESS"
        for row in results
    )

    print("\nWrote:", OUTPUT_CSV)
    print("Successful:", success_count)
    print("Failed:", len(results) - success_count)


if __name__ == "__main__":
    main()

