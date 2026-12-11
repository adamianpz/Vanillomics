# Vanillomics

Scripts for the phylogenomic and figure analyses of:

> Damián-Parizaca A, Pérez-Escobar OA, Karremans AP, Antonelli A, Janovec JP, Mitidieri-Rivera N, Fitzpatrick OJ, Barona-Colmenares AA, Wu X, Engels ME, Rodrigues Miranda M, de la Cruz W, Carnevali G, Salazar G, Hágsater E, Pappas MCR, Coayla D, Tamayo-Cen I, Menchaca R, Smidt E, Lozano-Rodriguez MA, Ruiz Y, Vélez L, Garzón H, Baquero L, Iturralde G, Pérez ÁJ, Jiménez M, Oliva S, Cameron KM. **Disentangling the vine: phylogenomics and historical biogeography of *Vanilla* (Orchidaceae).** *Molecular Phylogenetics and Evolution* (in review).

- Preprint: https://doi.org/10.64898/2026.04.07.716943
- Data (Dryad): https://doi.org/10.5061/dryad.xsj3tx9zn
- Raw reads (NCBI SRA): BioProject [PRJNA – to be added]

## Background

*Vanilla* is a pantropical orchid genus known for its aromatic fruits and its economic importance. Its taxonomy and phylogeny have long been hard to resolve, and the roles of incomplete lineage sorting (ILS) and hybridization in its evolution were poorly understood. This study used Angiosperms353 target-capture data from 204 accessions, covering 54 *Vanilla* species (about 43% of the genus) plus Vanilloideae and other orchid outgroups. It analysed two datasets: 349 low-copy nuclear genes and 76 plastid coding genes.

The study combined coalescent and concatenation (supermatrix) approaches to build an evolutionary framework for the genus. It tested cyto-nuclear and gene-tree discordance, looked for signals of ILS and hybridization, and reconstructed the biogeographic history of *Vanilla*. Its main findings are:

- **Relationships:** major clades and species-level relationships are resolved, including the placements of *V. planifolia* and the monospecific *V.* subg. *Gondwana*.
- **ILS:** ILS is the main source of discordance, especially in the vanillin-producing clade (*V.* subg. *Vanilla*).
- **Hybridization:** there is evidence of both ancient and recent hybridization.
- **Biogeography:** the genus originated in the Guiana Shield about 30 million years ago, with Amazonia as a core of diversification.

The work is part of the orchid phylogenomics research of the Centro de Investigación de Estudios Amazónicos y Biodiversidad (CIEAB), Universidad Tecnológica del Perú, Iquitos, Peru (https://orchidomics.github.io).

## Repository contents

| File | What it does |
|---|---|
| `Vanillomics_Hybpiper.R` | The nuclear pipeline, taking raw reads to gene trees and species trees |
| `Vanillomics_Figures.R` | Plots the trees and the discordance and hybridization analyses shown in the figures |

Each script begins with a header that gives the citation, its contents and the software it uses.

### `Vanillomics_Hybpiper.R`: nuclear phylogenomic pipeline

These are the step-by-step commands used to process the Angiosperms353 reads and infer the nuclear trees (Methods 2.3, 2.4 and 2.8):

1. **Trim Galore:** adapter and quality trimming (Q30).
2. **HybPiper 2.3.3:** locus assembly with the Mega353 target file. This step also covers recovery statistics, sequence retrieval, a 40% length filter, removal of paralogs flagged by `paralog_retriever`, and removal of poorly recovered samples.
3. **MAFFT:** per-locus alignment.
4. **trimAl:** alignment trimming (`-automated1`).
5. **IQ-TREE 3:** gene trees with ModelFinder and 1,000 ultrafast bootstraps (RAxML is shown as an alternative). Branches with bootstrap ≤ 20 are then collapsed with Newick Utilities.
6. **ASTRAL-IV (ASTER):** the multispecies-coalescent species tree (ASTRAL-III is shown as an alternative), followed by renaming sample codes to taxon names.
7. **AMAS + IQ-TREE:** the concatenated, partitioned nuclear ML tree.
8. **SortaDate:** selects the 20 most clock-like, least discordant genes for BEAST dating.

### `Vanillomics_Figures.R`: figures

This script builds the figures of the article:

| Section | Analysis | Figures |
|---|---|---|
| FIGURE_1 | ASTRAL species tree, quartet pie charts, SplitsTree network | Fig. 2; S1, S2, S11 |
| FIGURE_2 | Nuclear vs. plastid tanglegrams (cophylo) | Fig. 3; S6 |
| FIGURE_3 | MDS of K2P genetic distances | S4 |
| FIGURE_4 | Gene and site concordance factors | S7, S8 |
| FIGURE_5 | PhyTop analysis of ILS and introgression | Fig. 4; S12 |
| FIGURE_6 | PhyloNet networks and slope-heuristic plots | Fig. 5; S13 |
| — | Polytomy test; LPP and quartet-support trees | S10; S9 |

## Important notes

- **These files are working notebooks, not scripts to `source()`.** Despite the `.R` extension, `Vanillomics_Hybpiper.R` contains only shell (bash/zsh) and Python commands. `Vanillomics_Figures.R` is mostly R, with some shell, Python and Julia blocks. Run them step by step in a terminal or in RStudio, in the environment shown in the comments.
- **Embedded helper scripts** (for example the paralog filter, `trimal_2.sh` and `iqtree_run.sh`) must be saved to their own files before you run them, as the comments explain.
- **Platform:** the pipeline was run on macOS (Intel and Apple silicon) with Conda. Some programs needed extra steps to install on Apple silicon. Those steps are noted in the script.
- **Input data:** all intermediate and final files (HybPiper loci, alignments, gene trees, species trees, networks and biogeography inputs) are in the Dryad dataset, in `Nuclear_data.zip` and `Plastome_data.zip`. Library codes (e.g. `OAD01b_L0001`) are matched to taxon labels in `sample_key.csv`.
- **Plastid data:** the plastid dataset was assembled with CAPTUS (see the article and the Dryad README).

## Software

- **Read processing and assembly:** Trim Galore 0.6.4; HybPiper 2.3.3 (with BWA, DIAMOND and SPAdes).
- **Alignment and trimming:** MAFFT 7; trimAl.
- **Tree inference:** IQ-TREE 3; RAxML 8.2.13; Newick Utilities; ASTER (ASTRAL-IV); ASTRAL-III 5.7.8.
- **Concatenation and gene selection:** AMAS; Phyx; SortaDate.
- **Networks and discordance:** SplitsTree 6; PhyTop; PhyloNet 3.8.2.
- **Julia packages:** PhyloNetworks, PhyloPlots and RCall.
- **R packages:** ape, treeio, ggtree, ggimage, phytools, phangorn, ggplot2, ggrepel, ggthemes, dplyr, tidyr, tidyverse, viridis, scales and gridExtra.

## Citation

If you use these scripts, please cite the article above. A full reference will be added here on publication.

## License

[To be added]

## Contact

Alexander Damián-Parizaca: ldamianp@utp.edu.pe
Centro de Investigación de Estudios Amazónicos y Biodiversidad (CIEAB), Universidad Tecnológica del Perú, Iquitos, Peru
