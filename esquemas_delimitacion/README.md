# Delimitation schemes (deliverable 2.4)

Each figure is provided as PDF (vector; zoom in to read the tip labels) and PNG.

**`esquema_16S`, `esquema_28Sa`, `esquema_28Sb`, `esquema_COI`.** Maximum-likelihood tree (IQ-TREE 2) of each marker, rooted with *Rhysida longipes* (28S-1 has no outgroup and is rooted at the midpoint); the outgroup is removed after rooting. Tip labels give the GenBank accession and the nominal species after re-identification (binomial level). The columns to the right show, for each sequence, its nominal species (colour changes at every change of species) and its MOTU under each delimitation method: consecutive sequences in the same MOTU share a shade, and the shade alternates between dark and light at every MOTU boundary, so a long block of one shade is one MOTU and a run of alternating thin bands is a series of small MOTUs. Methods marked with an asterisk were not used in the catalogue for that marker because they collapse species (fewer MOTUs than half the nominal species). In COI and 16S, sequences flagged as misidentified by BLAST appear in the tree as "[excluded: misidentified]" with empty method columns.

- bPTP: Bayesian Poisson tree processes on the ML tree (500,000 generations).
- ASAP: assemble species by automatic partitioning, K80 distances, best-scoring partition. Not shown for 16S, where it split 317 sequences into 241 groups.
- GMYC: single-threshold generalized mixed Yule coalescent on the ultrametric tree of unique haplotypes. Shown only for 28S-2, the only marker where it was informative.

**`esquema_resumen_metodos`.** Left: for each marker and method, number of nominal species that are congruent (one exclusive MOTU), split (several exclusive MOTUs), lumped (MOTU shared with other species) or both. Right: number of MOTUs against number of nominal species (log scale).

COI bPTP comes from the 500,000-generation run (ESS 141). These figures will be redrawn with the 2,000,000-generation run.

Scripts: `Scripts/esquemas_delimitacion.R` and `Scripts/esquema_resumen.py`.
