import csv
import json
import os
import subprocess
import time
from pathlib import Path
from Bio import SeqIO

base = Path(os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding"))
fasta_file = base / "reference_data/benchmark_all_60.faa"
input_dir = base / "boltz_inputs"
out_dir = base / "results/all60_boltz2_cpu"
csv_file = out_dir / "all60_boltz2_cpu_stats.csv"
time_exe = base / "conda_envs/boltz/bin/time"

out_dir.mkdir(parents=True, exist_ok=True)

fields = [
    "protein_id",
    "length",
    "device",
    "runtime_sec",
    "confidence_score",
    "ptm",
    "complex_plddt",
    "complex_pde",
    "ram_mb",
    "cpu_time_sec",
    "cpu_cores_used",
    "structure_file",
    "status",
]

done = set()

if csv_file.exists():
    with csv_file.open() as handle:
        for row in csv.DictReader(handle):
            if row.get("status") == "SUCCESS":
                done.add(row["protein_id"])
else:
    with csv_file.open("w", newline="") as handle:
        csv.DictWriter(handle, fieldnames=fields).writeheader()


def read_resources(filename):
    user_time = 0.0
    system_time = 0.0
    ram_mb = "NA"

    with open(filename) as handle:
        for line in handle:
            if "User time (seconds):" in line:
                user_time = float(line.split(":")[-1].strip())
            elif "System time (seconds):" in line:
                system_time = float(line.split(":")[-1].strip())
            elif "Maximum resident set size" in line:
                ram_mb = round(float(line.split(":")[-1].strip()) / 1024, 1)

    return ram_mb, round(user_time + system_time, 2)


for record in SeqIO.parse(fasta_file, "fasta"):
    pid = record.id

    if pid in done:
        print("skipping completed", pid)
        continue

    print("running", pid, len(record.seq), flush=True)

    yaml_file = input_dir / f"{pid}.yaml"
    protein_out_dir = out_dir / pid
    resource_file = protein_out_dir / "resource_usage.txt"

    protein_out_dir.mkdir(parents=True, exist_ok=True)

    row = {
        "protein_id": pid,
        "length": len(record.seq),
        "device": "cpu",
    }

    try:
        command = [
            str(time_exe),
            "-v",
            "-o",
            str(resource_file),
            "boltz",
            "predict",
            str(yaml_file),
            "--out_dir",
            str(protein_out_dir),
            "--accelerator",
            "cpu",
            "--devices",
            "1",
            "--model",
            "boltz2",
            "--output_format",
            "pdb",
            "--write_full_pae",
            "--seed",
            "42",
            "--use_msa_server",
            "--preprocessing-threads",
            "16",
        ]

        start = time.time()
        subprocess.run(command, check=True)
        runtime = time.time() - start

        confidence_file = None
        structure_file = None

        for root, _, files in os.walk(protein_out_dir):
            for filename in files:
                path = os.path.join(root, filename)

                if filename.startswith("confidence") and filename.endswith(".json"):
                    confidence_file = path

                if filename.endswith(".pdb"):
                    structure_file = path

        if structure_file is None:
            raise RuntimeError("No PDB file produced")

        confidence = {}

        if confidence_file:
            with open(confidence_file) as handle:
                confidence = json.load(handle)

        ram_mb, cpu_time = read_resources(resource_file)
        cpu_cores = round(cpu_time / runtime, 2) if runtime > 0 else "NA"

        row.update({
            "runtime_sec": round(runtime, 2),
            "confidence_score": confidence.get("confidence_score", "NA"),
            "ptm": confidence.get("ptm", "NA"),
            "complex_plddt": confidence.get("complex_plddt", "NA"),
            "complex_pde": confidence.get("complex_pde", "NA"),
            "ram_mb": ram_mb,
            "cpu_time_sec": cpu_time,
            "cpu_cores_used": cpu_cores,
            "structure_file": structure_file,
            "status": "SUCCESS",
        })

        print("  ok", round(runtime, 2), flush=True)

    except Exception as error:
        row.update({
            "runtime_sec": "NA",
            "confidence_score": "NA",
            "ptm": "NA",
            "complex_plddt": "NA",
            "complex_pde": "NA",
            "ram_mb": "NA",
            "cpu_time_sec": "NA",
            "cpu_cores_used": "NA",
            "structure_file": "NA",
            "status": "FAILED " + str(error),
        })

        print("  failed", error, flush=True)

    with csv_file.open("a", newline="") as handle:
        csv.DictWriter(handle, fieldnames=fields).writerow(row)

print("all done")
