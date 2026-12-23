# Scolopendra-filogenia-delimitacion

Phylogenetic analyses and molecular species delimitation of *Scolopendra* (Chilopoda: Scolopendromorpha) from public 16S rRNA, 28S rRNA and COI sequences.

Postdoctoral project of Judith Tabullo-de Robles (IBt-UNAM), advisor Ayixon Sánchez-Reyes. This repository holds deliverables 1.1, 2.1, 2.2, 2.3 and 2.4 of the 2026 annual report.

Related repositories:

- [Scolopendra-barcoding-taxonomia](https://github.com/jtabderob/Scolopendra-barcoding-taxonomia): sequence curation, re-identification of GenBank labels, barcoding gap and the table of mutational distances (deliverable 1.3).
- [Scolopendra-tipos-morfogeneticos-putativos](https://github.com/jtabderob/Scolopendra-tipos-morfogeneticos-putativos): catalogue of putative morpho-genetic types (deliverable 1.2).

## Versions

| Version | Where | Data |
|---|---|---|
| **v4 (this branch, `main`)** | `main` | GenBank download of 18 December 2026 (broad query, 1201 records) |
| v3 | tag/release `v0-pipeline-v3` | GenBank download of 23 April 2026 |
| Preprint | branch/release `v1.0-preprint` (to be added) | Analysis files of the submitted preprint |

**Why v4.** The April search looked for marker names in record titles and missed three groups of records: 16S/28S records titled only "large subunit ribosomal RNA", 24 mitochondrial genomes whose titles do not name genes, and a few COI records. The v4 download uses a broad Entrez query, extracts each marker from the GenBank annotation, and locates the markers in unannotated (UNVERIFIED) mitogenomes by local alignment to MN642577. Four species without data in v3 now enter the analysis: *S. alcyona*, *S. heros*, *S. gigantea* and *S. angulata*. Records that were checked and not used are listed in `Alignment/raw/auditoria_secuencias_no_descargadas.tsv`.

## Data (v4)

Outgroup: *Rhysida longipes*. 28S is split into two homologous blocks defined by windows on the reference DQ666181 (*S. mutilans*): 28S-1 = `28Sa` (positions 382–1083) and 28S-2 = `28Sb` (positions 998–1350). A sequence enters a block when it covers at least 70% of the window.

| Marker | Raw records | Sequences in ML tree | Nominal species | Aligned sites | Parsimony-informative | Model (BIC) |
|---|---|---|---|---|---|---|
| 16S | 369 | 317 + 1 outgroup | 30 | 410 | 267 | GTR+F+R5 |
| 28S-1 (`28Sa`) | 189 (28S) | 90 | 14 | 634 | 155 | GTR+F+R2 |
| 28S-2 (`28Sb`) | 189 (28S) | 69 + 1 outgroup | 14 | 301 | 52 | TIM3+F+G4 |
| COI | 661 | 545 + 1 outgroup | 36 | 617 | 324 | TIM2+F+R8 |

Six COI sequences identified as probable misidentifications by BLAST are kept in the tree but excluded from MOTU reconciliation (539 ingroup sequences). See `Scolopendra-barcoding-taxonomia/reidentificacion/`.

## Pipeline

1. Download: `Scripts/descargar_genbank_v4.py` (query in `Alignment/raw/consulta.txt`).
2. Curation: `Scripts/curar_COI.py` (COI) and `Scripts/curar_rRNA.py` (16S, 28S): length, ambiguity, homology and orientation checks, outliers, name harmonization.
3. Alignment: MAFFT v7 `--auto`; trimming with trimAl: 16S `-gappyout`, 28S `-gt 0.8`, COI `-gt 0.6`.
4. ML trees: IQ-TREE 2 (`-m MFP -B 1000 -alrt 1000`, rooted with the outgroup).
5. Delimitation:
   - bPTP: 500,000 MCMC generations (2,000,000 for COI), thinning 100, burn-in 0.1, seed 1234. Convergence checked with `Scripts/convergencia_bPTP.py` (ESS > 200, |Geweke z| < 2).
   - ASAP: K80 distances, partition with the best ASAP score.
   - GMYC: single threshold on ultrametric haplotype trees (`Scripts/hacer_ultrametrico.R`, `Scripts/GMYC_corregido.R`, R package `splits`).
6. MOTU reconciliation (`Scripts/reconciliar_motus2.py`) at two taxonomic levels: binomial (subspecies merged into species) and trinomial. Name equivalences and re-identifications: `Scripts/equivalencias_nombres*.tsv`.
7. Comparative and integrative analysis (`Scripts/analisis_filogenetico_integrador.sh`, `Scripts/motor_filogenetico.py`): congruence between gene trees on shared taxa (nRF, quartets), MRP supertree, marker jackknife and unstable taxa.

`Scripts/correr_v4.sh` runs steps 4–7 (variables `HILOS`, `PASOS`, `SIN_GMYC`, `SIN_ASAP`). `Scripts/registro_v4.log` is the log of the run.

## Contents by deliverable

| Report | Folder / file | Content |
|---|---|---|
| 1.1 Compendium of markers in FASTA | `Alignment/` | `raw/` GenBank download and query; `curated/` curated sequences and curation reports; `outgroup/`; `aligned/` MAFFT alignments; `trimmed/` trimmed alignments used for trees and delimitation; `harmonized_data/` alignments and trees with harmonized names (input of the integrator) |
| 2.1 Updated species hypotheses | `Trees/` | `gene_trees/`: ML trees of 16S, 28S-1, 28S-2 and COI (and of the COI haplotypes) with `.iqtree` reports; `species_tree/`: integrative hypothesis (MRP supertree) |
| 2.2 Delimitation by method | `delimitacion_metodos.zip` | Folders `bPTP/`, `ASAP/`, `GMYC/` and `MOTUs/` (also uploaded unzipped) |
| 2.3 Summary of delimitation | `resumen_delimitacion.csv`, `resumen_delimitacion.xlsx` | MOTUs, congruence with nominal species, agreement between methods, bPTP convergence and model per marker and method; the xlsx adds the status of each species |
| 2.4 Delimitation schemes | `esquemas_delimitacion/` | One figure per marker (ML tree with species and MOTU columns per method) and a summary figure, in PDF and PNG, with legends |
| 5.2 Pipeline | `Scripts/`, this README | |

Other folders: `MOTUs/` (MOTU per sequence, status per species, taxa sharing a MOTU, concordance between methods; binomial and trinomial levels) and `Integrative_analysis/` (QC, overlap between markers, congruence, supertree, figures F01–F10, `05_resumen/resumen_hallazgos.txt`).

### About the "species tree"

The markers do not share the same specimens, so they were not concatenated and no coalescent species tree was estimated. The tree in `Trees/species_tree/` is an MRP supertree that summarizes the four gene trees at species level; each node is traced back to the markers that support it (`hipotesis_integradora_trazabilidad_nodal.tsv`).

## Main results (v4, binomial level)

| Marker | Method | MOTUs | Nominal species | Used in catalogue |
|---|---|---|---|---|
| 16S | bPTP | 97 | 30 | yes |
| 16S | ASAP | 241 | 30 | no: over-split |
| 28S-1 | bPTP / ASAP | 4 / 2 | 14 | no: lumps most species |
| 28S-2 | bPTP / ASAP / GMYC | 23 / 2 / 12 | 14 | bPTP and GMYC |
| COI | bPTP / ASAP | 160 / 166 | 36 | yes (Rand index 0.988) |

A method is used for the catalogue only when it gives at least half as many MOTUs as nominal species. GMYC was informative only for 28S-2.

Gene-tree congruence (jackknife of markers, nRF): 16S 0.194, 28S-1 0.057, 28S-2 0.086, COI 0.150.

bPTP converged for all markers (ESS 247–3750). For COI, the 500,000-generation run gave ESS 141, so it was repeated with 2,000,000 generations (ESS 434, Geweke z 1.01). Both runs give the same maximum-likelihood partition, which is the one used for the MOTUs, so the results did not change.

## Taxonomic decisions

- *S. mutilans* is treated as a valid species following Han et al. (2018, Entomological Research 48: 559–566, doi:10.1111/1748-5967.12331), although Siriwut et al. (2016, ZooKeys 590: 1–124, doi:10.3897/zookeys.590.7950) placed it in synonymy and ChiloBase lists it as a subspecies of *S. subspinipes*. JF700178–JF700179 are re-identified as *S. mutilans*.
- *S. cf. amazonica* is merged with *S. morsitans* at binomial level (synonym per Würmli 1975 and ChiloBase) and kept separate at trinomial level.
- Reference species list: ChiloBase (102 species up to 2015) plus *S. lufengia*, *S. mojiangica* and *S. mutilans*.

## Software

MAFFT 7.5, trimAl 1.5, IQ-TREE 2.0.7, bPTP (PTP, Zhang et al. 2013), ASAP (Puillandre et al. 2021), R 4 with ape, phangorn and splits, Python 3 with Biopython and pandas.

## License

MIT (see `LICENSE`). GenBank sequences keep their original terms.

## Citation

Tabullo-de Robles J., Sánchez-Reyes A. (2026). Scolopendra-filogenia-delimitacion, v4. GitHub: https://github.com/jtabderob/Scolopendra-filogenia-delimitacion
Tabullo-de Robles J., Sánchez-Reyes A. (2026). Scolopendra-filogenia-delimitacion (v4). Zenodo. https://doi.org/10.5281/zenodo.25466241
