import time
import csv
import os
import re
import subprocess
from Bio import SeqIO

BASE_DIR = os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding")

fasta_file = BASE_DIR + "/reference_data/benchmark_all_60.faa"
out_dir = BASE_DIR + "/results/all60_omegafold"
csv_file = out_dir + "/all60_omegafold_stats.csv"

os.makedirs(out_dir, exist_ok=True)

fields = [
    "protein_id",
    "length",
    "device",
    "runtime_sec",
    "mean_confidence",
    "ram_mb",
    "cpu_time_sec",
    "cpu_cores_used",
    "pdb_file",
    "status"
]

done = set()

if os.path.exists(csv_file):
    with open(csv_file) as f:
        for row in csv.DictReader(f):
            if row["status"] == "SUCCESS":
                done.add(row["protein_id"])
    print(len(done), "already done, skipping those")
else:
    with open(csv_file, "w", newline="") as f:
        csv.DictWriter(f, fieldnames=fields).writeheader()


def read_time_file(filename):
    ram_mb = "NA"
    cpu_time = "NA"

    user_time = 0.0
    system_time = 0.0

    with open(filename) as f:
        for line in f:
            if "User time (seconds):" in line:
                user_time = float(line.split(":")[-1].strip())

            elif "System time (seconds):" in line:
                system_time = float(line.split(":")[-1].strip())

            elif "Maximum resident set size" in line:
                ram_kb = float(line.split(":")[-1].strip())
                ram_mb = round(ram_kb / 1024, 1)

    cpu_time = round(user_time + system_time, 2)

    return ram_mb, cpu_time


def mean_pdb_confidence(pdb_file):
    values = []

    with open(pdb_file) as f:
        for line in f:
            if line.startswith("ATOM"):
                try:
                    confidence = float(line[60:66].strip())
                    values.append(confidence)
                except ValueError:
                    pass

    if len(values) == 0:
        return "NA"

    return round(sum(values) / len(values), 3)


for record in SeqIO.parse(fasta_file, "fasta"):
    pid = record.id
    sequence = str(record.seq)

    if pid in done:
        continue

    original_sequence = sequence

    if sequence.endswith("_"):
        sequence = sequence[:-1]

    internal_stop_replaced = False

    if "_" in sequence:
        sequence = sequence.replace("_", "X")
        internal_stop_replaced = True
        print("warning", pid, "- internal stop symbols replaced with X")

    print("running", pid, len(sequence))

    input_file = out_dir + "/" + pid + ".faa"
    protein_out_dir = out_dir + "/" + pid
    time_file = protein_out_dir + "/resource_usage.txt"

    os.makedirs(protein_out_dir, exist_ok=True)

    with open(input_file, "w") as f:
        f.write(">" + pid + "\n")
        f.write(sequence + "\n")

    row = {
        "protein_id": pid,
        "length": len(sequence),
        "device": "cpu"
    }

    try:
        command = [
            BASE_DIR + "/conda_envs/omegafold/bin/time",
            "-v",
            "-o",
            time_file,
            "omegafold",
            input_file,
            protein_out_dir,
            "--device",
            "cpu"
        ]

        t0 = time.time()

        subprocess.run(
            command,
            check=True
        )

        runtime = time.time() - t0

        pdb_file = protein_out_dir + "/" + pid + ".pdb"

        if not os.path.exists(pdb_file):
            pdb_files = [
                os.path.join(protein_out_dir, name)
                for name in os.listdir(protein_out_dir)
                if name.endswith(".pdb")
            ]

            if len(pdb_files) == 0:
                raise Exception("No PDB file was produced")

            pdb_file = pdb_files[0]

        ram_mb, cpu_time = read_time_file(time_file)

        if cpu_time == "NA" or runtime == 0:
            cpu_cores = "NA"
        else:
            cpu_cores = round(cpu_time / runtime, 2)

        mean_confidence = mean_pdb_confidence(pdb_file)

        row.update({
            "runtime_sec": round(runtime, 2),
            "mean_confidence": mean_confidence,
            "ram_mb": ram_mb,
            "cpu_time_sec": cpu_time,
            "cpu_cores_used": cpu_cores,
            "pdb_file": pdb_file,
            "status": (
                "SUCCESS_INTERNAL_STOPS_REPLACED_WITH_X"
                if internal_stop_replaced
                else "SUCCESS"
            )
        })

        print("  ok", round(runtime, 2), mean_confidence)

    except Exception as e:
        row.update({
            "runtime_sec": "NA",
            "mean_confidence": "NA",
            "ram_mb": "NA",
            "cpu_time_sec": "NA",
            "cpu_cores_used": "NA",
            "pdb_file": "NA",
            "status": "FAILED " + str(e)
        })

        print("  failed", e)

    with open(csv_file, "a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writerow(row)

print("all done")
