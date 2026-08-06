#!/usr/bin/env bash
# StructPhylo Pipeline Driver
# Orchestrates data fetching, tree building, and congruence analysis out-of-the-box.

set -euo pipefail

# Ensure we are in the script's directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

CONDA_EXE="/home/yer_kanat/miniconda3/bin/conda"
ENV_NAME="structphylo-globin"

echo "================================================"
echo "      StructPhylo Globin Pipeline Driver        "
echo "================================================"
echo "Using conda at: $CONDA_EXE"
echo "Target environment: $ENV_NAME"
echo "================================================"

# Check if conda is present
if [ ! -f "$CONDA_EXE" ]; then
    echo "Error: Conda executable not found at $CONDA_EXE"
    exit 1
fi

# Step 1: Fetch data and run QC
echo -e "\n[Step 1/3] Fetching sequences & structures + running QC..."
"$CONDA_EXE" run -n "$ENV_NAME" python3 scripts/fetch_data.py

# Step 2: Align sequences/structures and build trees
echo -e "\n[Step 2/3] Building sequence & structure trees..."
"$CONDA_EXE" run -n "$ENV_NAME" python3 scripts/build_trees.py

# Step 3: Run congruence analysis and draw cophylogeny plot
echo -e "\n[Step 3/3] Running congruence analysis & rendering tangram..."
# Wrap in xvfb-run if display issues occur, although matplotlib uses headless 'Agg' backend.
"$CONDA_EXE" run -n "$ENV_NAME" python3 scripts/analyze_congruence.py

echo -e "\n================================================"
echo "Pipeline completed successfully!"
echo "Find trees in results/trees/"
echo "Find tangram plots in results/figures/"
echo "Find congruence report in results/comparison/"
echo "================================================"
