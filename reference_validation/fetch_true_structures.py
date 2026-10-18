import requests
import time
import os
import csv

BASE_DIR = os.environ.get("PROTEIN_FOLDING_BASE", "/data4/wheeler_erc/protein_folding")

uniprot_map = {
    "NP_005359.1_myoglobin": "P02144",
    "NP_000230.1_lysozyme_C": "P61626",
    "NP_000549.1_hemoglobin_alpha": "P69905",
    "NP_000509.1_hemoglobin_beta": "P68871",
    "NP_000198.1_insulin": "P01308",
    "NP_066289.3_polyubiquitin_C": "P0CG48",
    "NP_005557.1_lactate_dehydrogenase_A": "P00338",
    "NP_000058.1_carbonic_anhydrase_2": "P00918",
    "NP_061820.1_cytochrome_c": "P99999",
    "NP_000356.1_triosephosphate_isomerase": "P60174",
    "NP_002924.1_ribonuclease_pancreatic": "P07998",
    "NP_004039.1_beta_2_microglobulin": "P61769",
    "NP_000445.1_superoxide_dismutase_1": "P00441",
    "NP_008819.1_calmodulin_1": "P0DP23",
    "NP_000537.3_p53": "P04637",
    "NP_003320.2_thioredoxin": "P10599",
    "NP_000468.1_albumin": "P02768",
    "NP_000506.2_growth_hormone": "P01241",
    "NP_000575.1_interleukin_8": "P10145",
    "NP_000362.1_transthyretin": "P02766",
}

OUTPUT_DIR = BASE_DIR + "/reference_data/pdb_structures"
LOG_CSV = BASE_DIR + "/reference_data/pdb_mapping_log.csv"

os.makedirs(OUTPUT_DIR, exist_ok=True)
results = []

for protein_label, uniprot_id in uniprot_map.items():
    print(f"Looking up {protein_label} (UniProt {uniprot_id})...")
    try:
        api_url = f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{uniprot_id}"
        response = requests.get(api_url, timeout=30)
        if response.status_code != 200:
            print(f"  FAILED: status {response.status_code}")
            results.append({"protein_label": protein_label, "uniprot_id": uniprot_id, "pdb_id": "NA", "status": f"API_ERROR_{response.status_code}"})
            continue

        data = response.json()
        best_entry = data[uniprot_id][0]
        pdb_id = best_entry["pdb_id"]
        chain_id = best_entry["chain_id"]
        coverage = best_entry.get("coverage", "NA")
        resolution = best_entry.get("resolution", "NA")
        print(f"  Best match: {pdb_id} (chain {chain_id}), coverage={coverage}, resolution={resolution}")

        pdb_download_url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
        pdb_response = requests.get(pdb_download_url, timeout=30)
        if pdb_response.status_code == 200:
            out_path = os.path.join(OUTPUT_DIR, f"{protein_label}_TRUE_{pdb_id.upper()}.pdb")
            with open(out_path, "w") as f:
                f.write(pdb_response.text)
            print(f"  Downloaded to {out_path}")
            results.append({"protein_label": protein_label, "uniprot_id": uniprot_id, "pdb_id": pdb_id, "chain_id": chain_id, "coverage": coverage, "resolution": resolution, "status": "SUCCESS"})
        else:
            print(f"  FAILED to download {pdb_id}")
            results.append({"protein_label": protein_label, "uniprot_id": uniprot_id, "pdb_id": pdb_id, "status": "DOWNLOAD_FAILED"})
    except Exception as e:
        print(f"  FAILED: {e}")
        results.append({"protein_label": protein_label, "uniprot_id": uniprot_id, "pdb_id": "NA", "status": f"ERROR: {str(e)}"})
    time.sleep(0.5)

with open(LOG_CSV, "w", newline="") as f:
    fieldnames = ["protein_label", "uniprot_id", "pdb_id", "chain_id", "coverage", "resolution", "status"]
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    for row in results:
        writer.writerow({k: row.get(k, "NA") for k in fieldnames})

print(f"\nDone. Log: {LOG_CSV}")
