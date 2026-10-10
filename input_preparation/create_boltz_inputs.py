from Bio import SeqIO
from pathlib import Path

fasta_file = Path(
    "/data4/wheeler_erc/protein_folding/reference_data/benchmark_all_60.faa"
)
output_dir = Path(
    "/data4/wheeler_erc/protein_folding/boltz_inputs"
)

output_dir.mkdir(parents=True, exist_ok=True)

count = 0

for record in SeqIO.parse(fasta_file, "fasta"):
    yaml_file = output_dir / f"{record.id}.yaml"

    with yaml_file.open("w") as out:
        out.write("version: 1\n")
        out.write("sequences:\n")
        out.write("  - protein:\n")
        out.write("      id: A\n")
        out.write(f"      sequence: {record.seq}\n")

    count += 1

print(f"Created {count} Boltz input files")
