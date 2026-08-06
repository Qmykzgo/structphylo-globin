#!/usr/bin/env python3
"""
StructPhylo — Data Collection and QC Script
Downloads FASTA sequences from UniProt and PDB structures from AlphaFold DB
for the specified accessions in config/accessions.csv.
Applies QC criteria (length and mean pLDDT).
"""

import os
import sys
import csv
import json
import urllib.request
import urllib.error
import yaml

def load_params(params_path):
    """Load configuration parameters from yaml."""
    with open(params_path, 'r') as f:
        return yaml.safe_load(f)

def download_file(url, dest_path):
    """Download a file from a URL to a local destination."""
    try:
        urllib.request.urlretrieve(url, dest_path)
        return True
    except Exception as e:
        print(f"Error downloading {url} to {dest_path}: {e}")
        return False

def get_uniprot_fasta(accession, dest_dir):
    """Download FASTA sequence from UniProt."""
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    dest_path = os.path.join(dest_dir, f"{accession}.fasta")
    print(f"Downloading FASTA for {accession}...")
    if download_file(url, dest_path):
        return dest_path
    return None

def get_alphafold_model(accession, dest_dir, api_template):
    """
    Query AlphaFold DB, parse the PDB URL from the response, 
    download the structure file and get model metadata.
    """
    url = api_template.format(uniprot_accession=accession)
    print(f"Querying AlphaFold DB for {accession}...")
    
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req) as response:
            data = json.loads(response.read().decode())
            if not data or not isinstance(data, list):
                print(f"No prediction data found for {accession}")
                return None
            
            model_info = data[0]
            pdb_url = model_info.get("pdbUrl")
            mean_plddt = model_info.get("globalMetricValue")
            seq_len = len(model_info.get("sequence", ""))
            
            if not pdb_url:
                print(f"No PDB URL found in AlphaFold response for {accession}")
                return None
            
            dest_path = os.path.join(dest_dir, f"{accession}.pdb")
            print(f"Downloading PDB structure from {pdb_url}...")
            if download_file(pdb_url, dest_path):
                return {
                    "pdb_path": dest_path,
                    "mean_plddt": mean_plddt,
                    "length": seq_len
                }
    except Exception as e:
        print(f"Error fetching AlphaFold model for {accession}: {e}")
    return None

def main():
    # Paths
    project_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    config_dir = os.path.join(project_dir, "config")
    params_path = os.path.join(config_dir, "params.yaml")
    accessions_path = os.path.join(config_dir, "accessions.csv")
    
    raw_data_dir = os.path.join(project_dir, "data", "raw")
    processed_data_dir = os.path.join(project_dir, "data", "processed")
    os.makedirs(raw_data_dir, exist_ok=True)
    os.makedirs(processed_data_dir, exist_ok=True)
    
    # Load config and accessions
    params = load_params(params_path)
    qc_thresholds = params.get("qc_thresholds", {})
    min_plddt = qc_thresholds.get("min_mean_plddt", 70)
    min_length = qc_thresholds.get("min_seq_length_aa", 100)
    
    alphafold_api = params.get("structure_branch", {}).get(
        "alphafold_api", "https://alphafold.ebi.ac.uk/api/prediction/{uniprot_accession}"
    )
    
    print("--- Starting Data Retrieval and QC ---")
    print(f"QC Thresholds: min_plddt={min_plddt}, min_length={min_length}")
    
    accessions = []
    with open(accessions_path, mode='r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            accessions.append(row)
            
    passed_accessions = []
    failed_accessions = []
    
    # Output file to combine all sequences
    combined_fasta_path = os.path.join(processed_data_dir, "all_globins.fasta")
    
    with open(combined_fasta_path, "w") as out_fasta:
        for entry in accessions:
            acc = entry["uniprot_accession"]
            name = entry["common_name"]
            org = entry["organism"]
            print(f"\nProcessing {acc} ({name} | {org})...")
            
            # 1. Fetch sequence
            fasta_path = get_uniprot_fasta(acc, raw_data_dir)
            if not fasta_path:
                print(f"[-] Failed to download sequence for {acc}. Skipping.")
                failed_accessions.append((acc, "FASTA download failed"))
                continue
                
            # 2. Fetch structure
            struct_info = get_alphafold_model(acc, raw_data_dir, alphafold_api)
            if not struct_info:
                print(f"[-] Failed to download structure for {acc}. Skipping.")
                failed_accessions.append((acc, "Structure download failed"))
                continue
                
            # 3. Apply QC checks
            mean_plddt = struct_info["mean_plddt"]
            length = struct_info["length"]
            print(f"[+] Retrieved structure. Mean pLDDT: {mean_plddt:.2f}, Sequence Length: {length}")
            
            if mean_plddt < min_plddt:
                print(f"[-] QC FAILED: Mean pLDDT ({mean_plddt:.2f}) < {min_plddt}. Skipping.")
                failed_accessions.append((acc, f"Mean pLDDT ({mean_plddt:.2f}) < {min_plddt}"))
                continue
                
            if length < min_length:
                print(f"[-] QC FAILED: Length ({length}) < {min_length}. Skipping.")
                failed_accessions.append((acc, f"Length ({length}) < {min_length}"))
                continue
                
            print(f"[+] QC PASSED for {acc}")
            passed_accessions.append(entry)
            
            # Append FASTA content to combined file
            with open(fasta_path, "r") as f_in:
                # Add organism details to fasta header for cleaner tree visualizations later
                lines = f_in.readlines()
                if lines:
                    header = lines[0].strip()
                    # Reformat header: >ACCESSION_OrganismName
                    clean_org = org.replace(" ", "_").replace("(", "").replace(")", "").replace("/", "_")
                    new_header = f">{acc}_{clean_org}"
                    out_fasta.write(new_header + "\n")
                    out_fasta.writelines(lines[1:])
                    
    print("\n--- Data Retrieval Summary ---")
    print(f"Total Accessions: {len(accessions)}")
    print(f"Passed QC: {len(passed_accessions)}")
    print(f"Failed QC: {len(failed_accessions)}")
    for acc, reason in failed_accessions:
        print(f"  - {acc}: {reason}")
        
    if not passed_accessions:
        print("Error: No accessions passed QC. Exiting.")
        sys.exit(1)
        
    # Write passed accessions list to processed directory for downstream steps
    passed_csv_path = os.path.join(processed_data_dir, "passed_accessions.csv")
    with open(passed_csv_path, mode='w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=accessions[0].keys())
        writer.writeheader()
        writer.writerows(passed_accessions)
        
    print(f"\n[+] Combined FASTA written to {combined_fasta_path}")
    print(f"[+] QC passed accessions CSV written to {passed_csv_path}")

if __name__ == "__main__":
    main()
