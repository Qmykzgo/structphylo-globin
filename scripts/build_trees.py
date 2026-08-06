#!/usr/bin/env python3
"""
StructPhylo — Alignment and Tree Building Script
Performs:
1. Sequence alignment (MAFFT) -> Trimming (TrimAl) -> IQ-TREE ML tree
2. Structure Tree Method A: Foldseek all-vs-all structural alignment -> NJ tree
3. Structure Tree Method B: Foldseek 3Di sequence extraction -> MAFFT alignment -> IQ-TREE 3Di ML tree
"""

import os
import sys
import csv
import shutil
import subprocess
import yaml
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio import Phylo

def load_params(params_path):
    """Load configuration parameters from yaml."""
    with open(params_path, 'r') as f:
        return yaml.safe_load(f)

def run_cmd(cmd, shell=False):
    """Execute a system command and print output."""
    print(f"Running command: {' '.join(cmd) if not shell else cmd}")
    try:
        res = subprocess.run(cmd, shell=shell, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
        return res.stdout
    except subprocess.CalledProcessError as e:
        print(f"Error executing command: {e}")
        print(f"stdout: {e.stdout}")
        print(f"stderr: {e.stderr}")
        raise e

def main():
    project_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    config_dir = os.path.join(project_dir, "config")
    params_path = os.path.join(config_dir, "params.yaml")
    
    # Load config parameters
    params = load_params(params_path)
    seq_cfg = params.get("sequence_branch", {})
    struct_cfg = params.get("structure_branch", {})
    
    # Input/Output directories
    raw_data_dir = os.path.join(project_dir, "data", "raw")
    processed_data_dir = os.path.join(project_dir, "data", "processed")
    passed_csv_path = os.path.join(processed_data_dir, "passed_accessions.csv")
    combined_fasta = os.path.join(processed_data_dir, "all_globins.fasta")
    
    seq_tree_dir = os.path.join(project_dir, "results", "trees", "sequence_tree")
    struct_tree_dir = os.path.join(project_dir, "results", "trees", "structure_tree")
    
    os.makedirs(seq_tree_dir, exist_ok=True)
    os.makedirs(struct_tree_dir, exist_ok=True)
    
    # 1. Read passed accessions and set up structure folder
    if not os.path.exists(passed_csv_path):
        print(f"Error: Passed accessions list not found at {passed_csv_path}. Run fetch_data.py first.")
        sys.exit(1)
        
    accessions = []
    with open(passed_csv_path, mode='r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            accessions.append(row)
            
    print(f"Loaded {len(accessions)} QC-passed accessions.")
    
    # Copy passed PDB files to a dedicated folder for foldseek
    pdb_passed_dir = os.path.join(processed_data_dir, "pdb_passed")
    if os.path.exists(pdb_passed_dir):
        shutil.rmtree(pdb_passed_dir)
    os.makedirs(pdb_passed_dir, exist_ok=True)
    
    acc_to_leafname = {}
    for entry in accessions:
        acc = entry["uniprot_accession"]
        org = entry["organism"]
        clean_org = org.replace(" ", "_").replace("(", "").replace(")", "").replace("/", "_")
        leaf_name = f"{acc}_{clean_org}"
        acc_to_leafname[acc] = leaf_name
        
        src_pdb = os.path.join(raw_data_dir, f"{acc}.pdb")
        dst_pdb = os.path.join(pdb_passed_dir, f"{acc}.pdb")
        if os.path.exists(src_pdb):
            shutil.copy(src_pdb, dst_pdb)
        else:
            print(f"Warning: PDB for {acc} missing at {src_pdb}")

    # ==========================================
    # SEQUENCE BRANCH
    # ==========================================
    print("\n=== RUNNING SEQUENCE BRANCH ===")
    
    # Align sequences
    seq_aligned_fasta = os.path.join(processed_data_dir, "all_globins_aligned.fasta")
    print("Aligning sequences with MAFFT...")
    # Using localpair mode (equivalent to linsi) as specified in config
    run_cmd(["mafft", "--localpair", "--maxiterate", "1000", combined_fasta], shell=False)
    # Note: subprocess stdout redirect is cleaner using shell or python write:
    with open(seq_aligned_fasta, "w") as f_out:
        res = subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", combined_fasta], 
                             stdout=f_out, text=True, check=True)
        
    # Trim alignment
    seq_trimmed_fasta = os.path.join(processed_data_dir, "all_globins_trimmed.fasta")
    print("Trimming sequence alignment with TrimAl...")
    run_cmd(["trimal", "-in", seq_aligned_fasta, "-out", seq_trimmed_fasta, "-automated1"])
    
    # Build ML tree
    print("Inferring sequence tree with IQ-TREE...")
    seq_tree_prefix = os.path.join(seq_tree_dir, "seq_tree")
    run_cmd(["iqtree2", "-s", seq_trimmed_fasta, "-m", seq_cfg.get("model", "TEST"), 
             "-B", str(seq_cfg.get("bootstrap", 1000)), "--prefix", seq_tree_prefix, "-redo"])
    print("[+] Sequence branch completed successfully.")

    # ==========================================
    # STRUCTURE BRANCH: METHOD A (Distance NJ)
    # ==========================================
    print("\n=== RUNNING STRUCTURE BRANCH: METHOD A (Neighbor-Joining on Distance Matrix) ===")
    
    fs_results_tsv = os.path.join(processed_data_dir, "foldseek_results.tsv")
    fs_tmp_dir = os.path.join(processed_data_dir, "fs_tmp")
    os.makedirs(fs_tmp_dir, exist_ok=True)
    
    print("Running Foldseek easy-search all-vs-all structural alignment...")
    run_cmd(["foldseek", "easy-search", pdb_passed_dir, pdb_passed_dir, fs_results_tsv, fs_tmp_dir, 
             "--format-output", "query,target,alntmscore,lddt"])
    
    # Parse Foldseek results and build distance matrix
    print("Parsing Foldseek TM-scores and constructing distance matrix...")
    pairwise_tm = {}
    with open(fs_results_tsv, 'r') as f:
        reader = csv.reader(f, delimiter='\t')
        for row in reader:
            if len(row) < 3:
                continue
            # Strip file extension (.pdb) from name
            query = os.path.splitext(row[0])[0]
            target = os.path.splitext(row[1])[0]
            try:
                tm_score = float(row[2])
            except ValueError:
                continue
            
            if query not in pairwise_tm:
                pairwise_tm[query] = {}
            pairwise_tm[query][target] = tm_score
            
    # Calculate symmetric distance matrix
    # D(A, B) = 1.0 - mean(TM-score(A->B), TM-score(B->A))
    acc_list = [entry["uniprot_accession"] for entry in accessions]
    leaf_names = [acc_to_leafname[acc] for acc in acc_list]
    
    n = len(acc_list)
    matrix = []
    for i in range(n):
        row = []
        for j in range(i + 1):
            if i == j:
                row.append(0.0)
            else:
                acc_i = acc_list[i]
                acc_j = acc_list[j]
                
                # Fetch scores
                s_ij = pairwise_tm.get(acc_i, {}).get(acc_j, 0.0)
                s_ji = pairwise_tm.get(acc_j, {}).get(acc_i, 0.0)
                
                # Use mean if both alignment directions exist, otherwise fallback
                if s_ij > 0 and s_ji > 0:
                    s_avg = (s_ij + s_ji) / 2.0
                elif s_ij > 0:
                    s_avg = s_ij
                else:
                    s_avg = s_ji
                    
                # Distance metric
                dist = 1.0 - s_avg
                # Clamp between 0.0 and 1.0
                dist = max(0.0, min(1.0, dist))
                row.append(dist)
        matrix.append(row)
        
    print("Constructing Neighbor-Joining structure tree...")
    dm = DistanceMatrix(leaf_names, matrix)
    constructor = DistanceTreeConstructor()
    nj_tree = constructor.nj(dm)
    
    # Save the Newick tree file
    struct_nj_path = os.path.join(struct_tree_dir, "struct_nj_tree.newick")
    Phylo.write(nj_tree, struct_nj_path, "newick")
    print(f"[+] Structure NJ Tree written to {struct_nj_path}")

    # ==========================================
    # STRUCTURE BRANCH: METHOD B (3Di ML)
    # ==========================================
    print("\n=== RUNNING STRUCTURE BRANCH: METHOD B (ML on 3Di alignment) ===")
    
    # 1. Create Foldseek database of structures
    fs_db_prefix = os.path.join(processed_data_dir, "passed_db")
    print("Creating Foldseek database...")
    run_cmd(["foldseek", "createdb", pdb_passed_dir, fs_db_prefix])
    
    # 2. Link database headers
    print("Linking database headers...")
    run_cmd(["foldseek", "lndb", f"{fs_db_prefix}_h", f"{fs_db_prefix}_ss_h"])
    
    # 3. Convert 3Di states to FASTA
    fs_ss_fasta = f"{fs_db_prefix}_ss.fasta"
    print("Converting database to 3Di FASTA...")
    run_cmd(["foldseek", "convert2fasta", f"{fs_db_prefix}_ss", fs_ss_fasta])
    
    # 4. Parse 3Di sequences, rename headers to match seq_tree leaf names, and output aligned structure input
    all_3di_fasta = os.path.join(processed_data_dir, "all_globins_3di.fasta")
    print("Renaming 3Di FASTA headers to match sequence tree leaf names...")
    
    current_header = None
    sequences_3di = {}
    with open(fs_ss_fasta, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                # Header format is e.g. ">P9WN25.pdb ..."
                raw_id = line[1:].split()[0]
                acc = os.path.splitext(raw_id)[0]
                current_header = acc_to_leafname.get(acc)
                if current_header:
                    sequences_3di[current_header] = []
            elif current_header and line:
                sequences_3di[current_header].append(line)
                
    with open(all_3di_fasta, 'w') as f_out:
        for header, seq_parts in sequences_3di.items():
            full_seq = "".join(seq_parts)
            f_out.write(f">{header}\n{full_seq}\n")
            
    # 5. Align 3Di sequences with MAFFT
    aligned_3di_fasta = os.path.join(processed_data_dir, "all_globins_3di_aligned.fasta")
    print("Aligning 3Di sequences with MAFFT...")
    with open(aligned_3di_fasta, "w") as f_out:
        subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", all_3di_fasta], 
                       stdout=f_out, text=True, check=True)
        
    # 6. Build maximum likelihood tree with IQ-TREE using the 3Di substitution matrix
    print("Inferring 3Di ML tree with IQ-TREE...")
    struct_ml_prefix = os.path.join(struct_tree_dir, "struct_ml_tree")
    
    # Try Q.3Di.AF model first (which is the preferred 3Di empirical substitution model).
    # If not supported in the installed version, fallback to model finder MFP.
    try:
        print("Attempting to run IQ-TREE with the Q.3Di.AF model...")
        run_cmd(["iqtree2", "-s", aligned_3di_fasta, "-m", "Q.3Di.AF", 
                 "-B", str(seq_cfg.get("bootstrap", 1000)), "--prefix", struct_ml_prefix, "-redo"])
    except Exception:
        print("[!] Q.3Di.AF model failed. Falling back to ModelFinder (MFP) on the 3Di alignment...")
        run_cmd(["iqtree2", "-s", aligned_3di_fasta, "-m", "MFP", 
                 "-B", str(seq_cfg.get("bootstrap", 1000)), "--prefix", struct_ml_prefix, "-redo"])
        
    print("[+] Structure branch Method B completed successfully.")
    
    # Clean up foldseek database temp files to keep the repo clean
    print("\nCleaning up temporary Foldseek database files...")
    for ext in [".dbtype", "_h", "_h.dbtype", "_h.index", "_ss", "_ss.dbtype", "_ss.index", "_ss_h", "_ss_h.dbtype", "_ss_h.index"]:
        filepath = fs_db_prefix + ext
        if os.path.exists(filepath):
            os.remove(filepath)
    if os.path.exists(fs_ss_fasta):
        os.remove(fs_ss_fasta)
    if os.path.exists(fs_tmp_dir):
        shutil.rmtree(fs_tmp_dir)
        
    print("\n=== TREE BUILDING COMPLETED SUCCESSFULLY ===")

if __name__ == "__main__":
    main()
