import pandas as pd
import subprocess, sys, os
from itertools import product
from random import random
import json

USALIGN_PATH = "USalign"

def run_USalign(input_1:str, input_2:str, dryrun:bool=False, render_out:str=None, aligned_length_only:bool=False):
    cmd = [USALIGN_PATH, "-split", "2", input_1, input_2]
    if render_out is not None:
        cmd.extend(["-chimerax",render_out])
    if dryrun:
        print(cmd)
        return random()
    result = subprocess.check_output(cmd).decode('UTF-8').strip().split("\n")
    #print(result)
    tm_score = -1
    ref_length = -1
    aligned_length = -1
    for i in result:
        if tm_score == -1 and i.startswith('TM-score'):
            tm_parts=i.strip().replace(",","").split(" ")
            tm_score=float(tm_parts[1])
            ref_length=float(tm_parts[7].split("=")[1])
            print(f"TM Score: {tm_score} | Ref Length: {ref_length}")
        elif aligned_length == -1 and i.startswith('Aligned'):
            aligned_length = int(i.strip().replace(",","").split(" ")[2])
    if aligned_length_only:
        if aligned_length == -1:
            print("!Warning: Running in aligned length mode but failed to find aligned length.")
        else:
            tm_score = tm_score * ref_length / aligned_length
            print(f"Aligned length: {aligned_length}")
            print(f"Aligned region only TM score: {tm_score}")
    return tm_score

excel_sheet = str(sys.argv[1])
    
def process_protein_pairs(excel_path:str, dryrun=False):
    out_dict = {}
    protein_table = pd.read_excel(excel_path)
    if not dryrun:
        try:
            os.mkdir("renders")
        except:
            pass
    for i in range(len(protein_table['ID'])):
        prot_id = protein_table['ID'][i]
        print(prot_id)
        result_dict = {}
        compare_dict = {}
        protein_data = dict(protein_table.iloc[i])
        protein_id = protein_data['ID']
        for j in protein_data:
            try_path = str(protein_data[j])
            if dryrun:
                if try_path.startswith("/data"):
                    compare_dict[j]=try_path
            else:
                if os.path.exists(try_path):
                    compare_dict[j]=try_path
        combos = list(product(list(compare_dict.keys()), list(compare_dict.keys())))

        for k in combos:
            pair_1 = k[0]
            pair_2 = k[1]
            if pair_1 != pair_2:
                path_1 = compare_dict[pair_1]
                path_2 = compare_dict[pair_2]
                out_name = f"{prot_id}_{pair_1.replace('_Path','')}_x_{pair_2.replace('_Path','')}"
                try:
                    os.mkdir(f"renders/{prot_id}")
                except:
                    pass
                result = run_USalign(path_1, path_2, dryrun = dryrun, render_out=f"renders/{prot_id}/{out_name}", aligned_length_only=False)
                result_dict[out_name]=result
                print(f'{out_name} : {result}')
        out_dict[protein_id]=result_dict
        
        with open('protein_results.json','w') as out_json:
            out_json.write(json.dumps(out_dict))
            
    return out_dict

result_dict = process_protein_pairs(excel_sheet, False)

with open('protein_results.json','w') as out_json:
    out_json.write(json.dumps(result_dict))


