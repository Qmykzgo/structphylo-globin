Nextflow pipeline lives here. (Intentionally left as a stub - this is your
own workflow-engine layer, same as the ChIP-seq/NRSF project. Use the
nextflow and bio-paper-to-pipeline skills for that layer.)

Suggested module breakdown (not implemented - structure is your call):
- fetch_sequences / fetch_structures   (accessions -> FASTA + AlphaFold models)
- align_sequences (MAFFT) -> trim (TrimAl) -> sequence_tree (IQ-TREE)
- structural_align (Foldseek, 3Di) -> structure_tree
- compare_trees (Robinson-Foulds, concordance factors, taxonomy overlay)

Open decision (docs/decisions.md): Nextflow, for consistency with the
ChIP-seq/NRSF project, vs Snakemake - the Gabaldon lab's own benchmark
pipeline (github.com/Gabaldonlab/structural_phylome) is Snakemake-based,
if a close reference implementation is worth having on hand.
