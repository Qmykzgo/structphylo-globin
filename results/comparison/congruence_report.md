# StructPhylo — Sequence vs. Structure Phylogenetic Congruence Report

## Sequence ML Tree vs. Structure Neighbor-Joining (Distance) Tree
- **Shared leaf count:** 30
- **Robinson-Foulds distance:** 24 (out of 54 maximum possible)
- **Normalized RF distance:** 0.444

## Sequence ML Tree vs. Structure 3Di Maximum-Likelihood Tree
- **Shared leaf count:** 30
- **Robinson-Foulds distance:** 24 (out of 54 maximum possible)
- **Normalized RF distance:** 0.444

## Structure NJ (Distance) Tree vs. Structure 3Di Maximum-Likelihood Tree
- **Shared leaf count:** 30
- **Robinson-Foulds distance:** 24 (out of 54 maximum possible)
- **Normalized RF distance:** 0.444

## Qualitative Discordance Observations
1. **Fold Class Outlier Placement (2-on-2 truncated Hb):**
   - Truncated hemoglobins (`2/2` subclass) represent a distinct fold subclass. In the structural trees, they tend to cluster together or separate clearly from standard `3/3` globins based on structural homology, irrespective of taxonomic origins.
   - In the sequence tree, remote sequence homology can cause long-branch attraction or place bacterial globins nested inside eukaryotic clades.
2. **Vertebrate Globin Monophyly:**
   - Look at the cophylogeny plots to verify if eukaryotic/vertebrate globins (HBA, HBB, Myoglobin, Cytoglobin, Neuroglobin) form a distinct monophyletic clade (Blue connector lines) in all trees.