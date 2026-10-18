import torch
import esm
import time
import csv
import os
import psutil
import numpy as np
from Bio import SeqIO

BASE_DIR = os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding")

fasta_file = BASE_DIR + "/reference_data/benchmark_all_60.faa"
out_dir = BASE_DIR + "/results/all60_esmfold"
csv_file = out_dir + "/all60_esmfold_stats.csv"
os.makedirs(out_dir, exist_ok=True)

device = "cuda" if torch.cuda.is_available() else "cpu"
print("device:", device)

model = esm.pretrained.esmfold_v1().eval()
model.set_chunk_size(64)
if device == "cuda":
    model = model.cuda()

proc = psutil.Process(os.getpid())
fields = ["protein_id", "length", "device", "runtime_sec", "mean_plddt", "ptm",
          "mean_pae", "ram_mb", "cpu_time_sec", "cpu_cores_used", "gpu_mem_peak_mb", "status"]

done = set()
if os.path.exists(csv_file):
    for row in csv.DictReader(open(csv_file)):
        if row["status"] == "SUCCESS":
            done.add(row["protein_id"])
    print(len(done), "already done, skipping those")
else:
    csv.DictWriter(open(csv_file, "w", newline=""), fieldnames=fields).writeheader()

for record in SeqIO.parse(fasta_file, "fasta"):
    pid = record.id
    seq = str(record.seq)
    if pid in done:
        continue
    print("running", pid, len(seq))

    row = {"protein_id": pid, "length": len(seq), "device": device}
    try:
        if device == "cuda":
            torch.cuda.reset_peak_memory_stats()
        t0 = time.time()
        cpu0 = proc.cpu_times()
        with torch.no_grad():
            out = model.infer([seq])
        runtime = time.time() - t0
        cpu1 = proc.cpu_times()
        cpu_used = (cpu1.user - cpu0.user) + (cpu1.system - cpu0.system)

        pdb_str = model.output_to_pdb(out)[0]
        open(out_dir + "/" + pid + ".pdb", "w").write(pdb_str)

        plddt = out["plddt"][0].cpu().numpy()
        if plddt.ndim > 1:
            plddt = plddt.mean(axis=-1)
        np.savetxt(out_dir + "/" + pid + "_plddt.csv", plddt, delimiter=",")

        ptm = float(out["ptm"][0].cpu().numpy()) if "ptm" in out else "NA"

        if "predicted_aligned_error" in out:
            pae = out["predicted_aligned_error"][0].cpu().numpy()
            np.savetxt(out_dir + "/" + pid + "_pae.csv", pae, delimiter=",")
            mean_pae = float(np.mean(pae))
        else:
            mean_pae = "NA"

        gpu_mem = round(torch.cuda.max_memory_allocated()/1024**2, 1) if device == "cuda" else "NA"

        row.update({"runtime_sec": round(runtime, 2), "mean_plddt": round(float(np.mean(plddt)), 3),
                     "ptm": ptm, "mean_pae": mean_pae,
                     "ram_mb": round(proc.memory_info().rss/1024**2, 1),
                     "cpu_time_sec": round(cpu_used, 2),
                     "cpu_cores_used": round(cpu_used/runtime, 2) if runtime > 0 else 0,
                     "gpu_mem_peak_mb": gpu_mem, "status": "SUCCESS"})
        print("  ok", runtime, row["mean_plddt"])
    except Exception as e:
        row.update({"runtime_sec": "NA", "mean_plddt": "NA", "ptm": "NA", "mean_pae": "NA",
                     "ram_mb": "NA", "cpu_time_sec": "NA", "cpu_cores_used": "NA",
                     "gpu_mem_peak_mb": "NA", "status": "FAILED " + str(e)})
        print("  failed", e)

    w = csv.DictWriter(open(csv_file, "a", newline=""), fieldnames=fields)
    w.writerow(row)

print("all done")
