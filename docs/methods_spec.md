# Methods Spec — structphylo-globin

## 1. Grounding / prior art

This project is not a reproduction of one paper. It's grounded in, and designed to independently test, a live disagreement between two 2024–2025 works on whether protein-structure-based phylogenetics beats sequence-based phylogenetics:

- **Moi D, Bernard C, Steinegger M, Nevers Y, Langleib M, Dessimoz C (2025).** "Structural phylogenetics unravels the evolutionary diversification of communication systems in gram-positive bacteria and their viruses." *Nature Structural & Molecular Biology* 32:2492–2502. doi:10.1038/s41594-025-01649-8 (preprint: bioRxiv 2023.09.19.558401). Introduces the "FoldTree" method: structure-based trees (via Foldseek's structural-alphabet distances) that the authors report outperform sequence-based ML trees even at short evolutionary distances, demonstrated on the RRNPPA quorum-sensing receptor family in gram-positive bacteria and their phages.
- **Mutti G, Ocaña-Pallarès E, Gabaldón T (2025).** "Newly developed structure-based methods do not outperform standard sequence-based methods for large-scale phylogenomics." *Molecular Biology and Evolution* msaf149 (preprint: bioRxiv 2024.08.02.606352). A genome-wide benchmark (the human phylome) finding sequence-based ML trees still outperform several structure-based methods (FoldTree/FT, 3Di+IQ-TREE, GTR20-on-3Di, AlphaFold-distance) for gene-tree reconstruction accuracy at scale. Open-source benchmark pipeline: github.com/Gabaldonlab/structural_phylome (Snakemake).
- **Illergård K, Ardell DH, Elofsson A (2009).** "Structure is three to ten times more conserved than sequence — a study of structural response in protein cores." *Proteins* 77:499–508. The general "structure more conserved than sequence" claim both papers above build on.
- **van Kempen M, et al. (2024).** "Fast and accurate protein structure search with Foldseek." *Nature Biotechnology* 42:243–246. The structural-alphabet (3Di) search/alignment tool both papers above use.

**Neither paper used the globin superfamily.** That's the gap this project fills: a small, independent, taxonomically broad test case, run as a fully reproducible Dockerized pipeline rather than a one-off benchmark script.

## 2. Biological system

Globin superfamily — Pfam PF00042, InterPro IPR000971 — across bacteria, plants, and animals.

Grounding for the biological framing:
- **Vinogradov SN, Hoogewijs D, Bailly X, Arredondo-Peter R, Guertin M, Gough J, Dewilde S, Moens L, Vanfleteren JR (2005).** "Three globin lineages belonging to two structural classes in genomes from the three kingdoms of life." *PNAS* 102:11385–11389.
- **Vinogradov SN, Hoogewijs D, Bailly X, Arredondo-Peter R, Gough J, Dewilde S, Moens L, Vanfleteren JR (2006).** "A phylogenomic profile of globins." *BMC Evolutionary Biology* 6:31. doi:10.1186/1471-2148-6-31.

Two structural subclasses are deliberately both present in the seed set:
- **3-on-3 α-helical sandwich** (the canonical globin fold) — most of the seed set.
- **2-on-2 α-helical sandwich** (truncated hemoglobins, "Family T") — represented by *M. tuberculosis* GlbN/trHbN. This is a genuine fold-*class* outlier, not just a divergent sequence — it's included on purpose as an internal stress test. If the sequence tree and the structure tree disagree about where it belongs, that disagreement is itself a data point, not noise to filter out.

## 3. Seed data set

See `config/accessions.csv`. 8 UniProt-verified entries:

| Common name | Organism | Fold class | UniProt |
|---|---|---|---|
| Hemoglobin subunit alpha | *Homo sapiens* | 3/3 | P69905 |
| Hemoglobin subunit beta | *Homo sapiens* | 3/3 | P68871 |
| Myoglobin | *Physeter macrocephalus* | 3/3 | P02185 |
| Neuroglobin | *Homo sapiens* | 3/3 | Q9NPG2 |
| Cytoglobin | *Homo sapiens* | 3/3 | Q8WWM9 |
| Leghemoglobin C2 | *Glycine max* | 3/3 | P02236 |
| Vitreoscilla hemoglobin | *Vitreoscilla stercoraria* | 3/3 | P04252 |
| Truncated hemoglobin N (GlbN) | *Mycobacterium tuberculosis* | 2/2 | P9WN25 |

**This is a starting set, not a final one.** Before running the real analysis, expand it to ~25–40 sequences via the Pfam/InterPro Globin entry cross-referenced against UniProt — the phylogenetics skill's own guidance (accurate MAFFT modes like `linsi`/`einsi` are recommended under ~200 sequences) still leaves plenty of room to grow this. Keep the fold-class imbalance intentional: don't drown the one 2/2 outlier in so many 3/3 sequences that its signal disappears, but don't add so many 2/2 sequences that it stops being a minority stress-test case either.

## 4. Structure acquisition

- AlphaFold DB REST API: `GET https://alphafold.ebi.ac.uk/api/prediction/{uniprot_accession}` → JSON with `cifUrl`/`pdbUrl` and confidence summary. Current AlphaFold DB release is **v4** (file names end `model_v4.cif`/`.pdb`).
- QC gate: exclude or flag models with mean pLDDT < 70 before structural alignment — low-confidence regions (often disordered termini or genuinely poorly-predicted folds) can introduce structural-alignment artifacts that look like evolutionary signal but aren't.

## 5. Two parallel tree-building branches

### Sequence branch
1. MAFFT, `linsi` mode (seed set is small; switch to `fftnsi`/`auto` if the expanded set grows past ~200 sequences)
2. TrimAl, `automated1`
3. IQ-TREE, model `TEST` (automatic protein model selection), ≥1000 ultrafast bootstrap replicates
4. Open decision: IQ-TREE 2 vs IQ-TREE 3 — see `docs/decisions.md`

### Structure branch
1. Foldseek, structural-alphabet (3Di) mode, all-vs-all → pairwise structural distance matrix
2. Tree from that matrix — **open decision, not resolved here**: neighbor-joining directly on the distance matrix (closer to the original FoldTree approach) vs. an ML tree on 3Di-recoded sequences via IQ-TREE with a 3Di substitution matrix (the "3Di" method benchmarked in Mutti et al. 2025). The two source papers don't agree on which is better — this project can reasonably try both, since that's precisely the contested question. See `docs/decisions.md`.

## 6. Congruence analysis

- **Robinson-Foulds distance** (ETE3 `Tree.robinson_foulds()`), normalized, computed on the shared leaf set between the two trees.
- **Concordance factors** (gCF/sCF, IQ-TREE 3 only) if that branch of the open decision in §5 is taken — gives per-branch disagreement, not just one whole-tree number.
- **Taxonomy overlay** (ETE3 `NCBITaxa`) — for each discordant clade, check whether the disagreement tracks a deep taxonomic split (a candidate long-branch-attraction signature in the sequence tree) or looks scattered/random.

## 7. What "validating against the literature" means here

There's no single paper's reported number to match, so validation means checking each tree — independently — against well-established globin relationships, and against the two source papers' own qualitative claims:

- All vertebrate O2-transport globins (hemoglobin, myoglobin) should form a clade in both trees.
- The bacterial 2/2 truncated hemoglobin is *predicted* to land differently between the sequence and structure trees. That's the finding of interest, not a bug.
- Compare which tree's errors (relative to the Vinogradov 2005/2006 structural classification) look more like long-branch attraction (sequence-tree signature) vs. more like genuine fold-class conflation (structure-tree failure mode) — this is the actual test of the FoldTree vs. Mutti-et-al. disagreement, replayed on new data.

## 8. Open questions, explicitly deferred to the user

- Full accession-list expansion (target ~25–40 sequences)
- IQ-TREE 2 vs 3
- Structure-tree construction method (NJ-on-distance-matrix vs ML-on-3Di-alignment)
- Bootstrap/support thresholds for calling a clade "confidently discordant" between the two trees
