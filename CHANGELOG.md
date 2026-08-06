# Changelog

## 2026-08-06
- Sourced and curated 30 reviewed Swiss-Prot sequences across diverse taxonomy (Metazoa, Viridiplantae, Fungi, Protista, Bacteria) and 2 structural fold classes (3/3 standard and 2/2 truncated globins) in `config/accessions.csv`.
- Implemented `scripts/fetch_data.py` to programmatically retrieve FASTA sequences from UniProt and PDB models from AlphaFold DB with structural QC filtering.
- Implemented `scripts/build_trees.py` to handle sequence alignments (MAFFT), alignment trimming (TrimAl), and parallel tree building (IQ-TREE 2 ML, Foldseek symmetric TM-score distance NJ, and Foldseek 3Di sequence ML).
- Implemented `scripts/analyze_congruence.py` to mid-point root trees, perform Robinson-Foulds congruence calculations via ETE3, and plot taxonomically-colored cophylogeny tangrams.
- Added pipeline execution driver script `run_pipeline.sh` and resolved conda environment lock file `envs/environment.lock.yml`.
- Populated `config/checksums.txt` with SHA256 checksums of configuration files.

## 2026-07-31
- Initial project scaffold created.
- Customized from the generic scaffold: methods spec, accessions, Dockerfile,
  and decisions log written for the globin structure-vs-sequence comparison.
