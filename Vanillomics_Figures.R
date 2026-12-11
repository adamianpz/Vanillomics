################################################################################
#  Vanillomics_Figures.R
#
#  Code used to produce the figures of:
#
#  Damián-Parizaca A, Pérez-Escobar OA, Karremans AP, Antonelli A, Janovec JP,
#  Mitidieri-Rivera N, Fitzpatrick OJ, Barona-Colmenares AA, Wu X, Engels ME,
#  Rodrigues Miranda M, de la Cruz W, Carnevali G, Salazar G, Hágsater E,
#  Pappas MCR, Coayla D, Tamayo-Cen I, Menchaca R, Smidt E, Lozano-Rodriguez MA,
#  Ruiz Y, Vélez L, Garzón H, Baquero L, Iturralde G, Pérez ÁJ, Jiménez M,
#  Oliva S, Cameron KM. Disentangling the vine: phylogenomics and historical
#  biogeography of Vanilla (Orchidaceae). Molecular Phylogenetics and
#  Evolution (manuscript MPE-D-26-00439; in review).
#
#  Preprint:   https://doi.org/10.64898/2026.04.07.716943
#  Data:       Dryad, https://doi.org/10.5061/dryad.xsj3tx9zn
#  Raw reads:  NCBI BioProject [PRJNA – to be added]
#
#  Corresponding author: Alexander Damián-Parizaca (ldamianp@utp.edu.pe)
#  Centro de Investigación de Estudios Amazónicos y Biodiversidad (CIEAB),
#  Universidad Tecnológica del Perú, Iquitos, Peru
#
#  Last updated: December 2026
#  License: [add license, e.g., MIT]
#
# ------------------------------------------------------------------------------
#  STUDY OVERVIEW
#  Angiosperms353 target-capture data for 204 accessions (54 Vanilla species,
#  ~43% of the genus, plus Vanilloideae and other orchid outgroups). Two
#  datasets were analysed: 349 low-copy nuclear genes (HybPiper) and 76 plastid
#  coding genes (CAPTUS). This script plots the trees and the discordance,
#  hybridization and genetic-distinctness analyses described in the paper.
#
# ------------------------------------------------------------------------------
#  CONTENTS (section of this script -> figure in the article)
#   FIGURE_1  ASTRAL species tree, quartet pie charts and SplitsTree network
#             (Fig. 2; Figs. S1, S2, S11)
#   FIGURE_2  Cophylo tanglegrams of nuclear (ASTRAL / concatenated ML) and
#             plastid trees (Fig. 3; Fig. S6)
#   FIGURE_3  MDS of K2P genetic distances (Fig. S4)
#   FIGURE_4  Gene and site concordance factors (Figs. S7, S8)
#   FIGURE_5  PhyTop analysis of ILS and introgression (Fig. 4; Fig. S12)
#   FIGURE_6  PhyloNet networks and slope-heuristic plots (Fig. 5; Fig. S13)
#   Polytomy test tree (Fig. S10) and LPP / quartet-support trees (Fig. S9)
#
# ------------------------------------------------------------------------------
#  INPUT FILES
#  All input trees and alignments are in the Dryad dataset above
#  (Nuclear_data.zip, Plastome_data.zip). Accession codes can be matched to
#  taxon labels with sample_key.csv. The tip-label corrections in each section
#  replace provisional field names with the final identifications used in the
#  paper.
#
# ------------------------------------------------------------------------------
#  SOFTWARE
#  R packages: ape, treeio, ggtree, ggimage, phytools, phangorn, ggplot2,
#              ggrepel, ggthemes, dplyr, tidyr, tidyverse, viridis, scales,
#              gridExtra
#  External programs called in comments or shell blocks: IQ-TREE 3, ASTRAL-IV
#  (ASTER), AMAS, SplitsTree 6, PhyTop, Phyx, PhyloNet 3.8.2, Julia
#  (PhyloNetworks, PhyloPlots, RCall).
#
#  NOTE: This file is a working notebook. Besides R code, it contains shell,
#  Python and Julia commands (marked in comments) that must be run in their own
#  environments. Run it section by section rather than with source().
################################################################################

Vanilla phylogenomics
Sept. 29, 2025

#################################################
FIGURE_1::ASTRAL TREE & NETWORK#########################################
################################################

################### Astral_tree ###############
##############################################
rm(list=ls())

#loading the required packacges
library(treeio)
library(ggtree)
library(ape)
library(ggplot2)


# Load annotated ASTRAL tree
#the astral tree should be the one with full annotation -u 3

tree <- read.astral("Vanilla_iqtrees_bs20_astral4_u3_LABELS.trees")
ggtree(tree)

#editing the tip labels
tree@phylo$tip.label<- gsub("_", " ", tree@phylo$tip.label)
tree@phylo$tip.label <- gsub("^V ", "Vanilla ", tree@phylo$tip.label)

tree@phylo$tip.label

#replacing some of the tip labels
tree@phylo$tip.label[tree@phylo$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree@phylo$tip.label[tree@phylo$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree@phylo$tip.label[tree@phylo$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree@phylo$tip.label[tree@phylo$tip.label == "V_sp_nov_212"] <- "Vanilla sp VEN 212"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree@phylo$tip.label[tree@phylo$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree@phylo$tip.label[tree@phylo$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree@phylo$tip.label[tree@phylo$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree@phylo$tip.label[tree@phylo$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla guianensis 240"] <- "Vanilla acuta 240"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla guianensis 217"] <- "Vanilla sp 217"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla columbiana 163"] <- "Vanilla calyculata 163"

# Base tree plot
p <- ggtree(tree, ladderize = TRUE, layout="circular") +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 1)

# Now add expand_limits based on p$data
p <- p + expand_limits(x = max(p$data$x, na.rm = TRUE) * 1.3)

#exporting a tree with all lp values
jpeg("Vanilla_astral_fullLPP.jpeg", width = 4000, height = 5000, res = 450)
p +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 1) +
  geom_text2(aes(label = round(localPP, 2), subset = !isTip),
             hjust = -0.3, size = 2)
dev.off()

####inclduing black dots for node support
# Base tree plot
p <- ggtree(tree, ladderize = TRUE, layout="circular") +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 1)


p <- p +
  geom_point2(
    aes(
      subset = !isTip,
      fill = localPP == 0.75
    ),
    shape = 21,
    size = 2,
    color = "black"   # outline
  ) +
  scale_fill_manual(
    values = c("TRUE" = "black", "FALSE" = "grey70"),
    guide = "none"
  )

jpeg("Vanilla_astral_LPPdots_0.75_2.jpeg", width = 4000, height = 5000, res = 500)

p +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 1) +
  geom_point2(
    aes(subset = !isTip, fill = localPP >= 0.75),
    shape = 21,
    size = 2,
    color = "black"
  ) +
  scale_fill_manual(
    values = c("TRUE" = "black", "FALSE" = "grey70"),
    guide = "none"
  )

dev.off()

#########
###smae branch lenght

# Base circular dendrogram with equal branch lengths
p <- ggtree(tree, ladderize = TRUE, layout = "fan", branch.length = "none", open.angle=90) +
  geom_tree(size = 0.8)+
  geom_tiplab(size = 3.5, linesize = 0.8, fontface = 1, align = TRUE) +
  geom_point2(
    aes(subset = !isTip, fill = localPP >= 0.75),
    shape = 21,       # filled circle with black outline
    size = 2.5,
    color = "black"
  ) +
  scale_fill_manual(
    values = c("TRUE" = "black", "FALSE" = "grey70"),
    guide = "none"
  )
p <- p + expand_limits(x = max(p$data$x, na.rm = TRUE) * 1.3)


# Export as high-res JPEG
png("Vanilla_astral_circular_dendrogram_LPP__.png", width = 6000, height = 6000, res = 500)
p
dev.off()

ggsave(
  filename = "Vanilla_astral_circular_dendrogram_LPP.png",  # output file
  plot = p,       # your ggtree object
  width = 8,      # width in inches
  height = 10,    # height in inches
  dpi = 500       # resolution in dpi
)


###inverting colors?
p <- p +
  theme(
    panel.background = element_rect(fill = "black"), # background black
    plot.background  = element_rect(fill = "black"),
    legend.background = element_rect(fill = "black"),
    legend.key = element_rect(fill = "black"),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  ) +
  geom_tiplab(color = "white")  # tip labels white


geom_point2(
  aes(subset = !isTip, fill = localPP >= 0.75),
  shape = 21,
  size = 2,
  color = "white"
) + 
  scale_fill_manual(
    values = c("TRUE" = "white", "FALSE" = "grey80"),
    guide = "none"
  )

ggsave(
  filename = "Vanilla_astral_circular_negative.png",
  plot = p,
  width = 8,
  height = 10,
  dpi = 500,
  bg = "black"  # ensures the PNG background is black
)






#######

#exporting a tree only with lpp values <0.75
jpeg("Vanilla_astral_lpp0.75.jpeg",width = 4000,height=5000,res  = 450)
p +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 3) +
  geom_text2(aes(label = round(localPP, 2), subset = !isTip & localPP < 0.75),
             hjust = -0.3, size = 3)
dev.off()


#######Including quarter pie charts
# Extract and format quartet support data
QS_data <- data.frame(
  Q1 = as.numeric(tree@data$q1) * 100,
  Q2 = as.numeric(tree@data$q2) * 100,
  Q3 = as.numeric(tree@data$q3) * 100,
  node = tree@data$node
)

#base tree
p <- ggtree(tree, ladderize = TRUE) +
  geom_tiplab(size = 2.5,linesize = 0.8, fontface = 3)+
  expand_limits(x = max(p$data$x) * 1.3)+
geom_treescale(x = 0, y = -1.5, width = 0.02)   # add scale bar

# Add pie charts to internal nodes
pies <- nodepie(QS_data, cols = 1:3, color = c(Q1 = "#f5aa83", Q2 = "#fdf9d4", Q3 = "#b0cfe4"), outline.colo = "black", outline.size =0.3)
p_with_pies <- inset(p, pies, width = 0.04, height = 0.04)

p_labeled <- p_with_pies %<+% QS_data +
  geom_nodelab(aes(label = label), size = 3, vjust = -0.5)

#exporting the astral tree with all quartet pie chrarts
jpeg("Vanilla_all_quartet.jpeg", width = 4000,height=6000,res  = 450)
print(p_labeled)
dev.off()

#####plotting quartet pie charts for only the major nodes

###exporting all nodes numbers
p1 <- ggtree(tree, ladderize = TRUE) +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 3) +  # tip labels
  geom_text2(aes(label = node), hjust = -0.1, vjust = -0.1, size = 1.5)

jpeg("Vanilla_nodes.jpeg", width = 4000,height=6000,res  = 450)
p1
dev.off()

#selecting the major nodes to plot
major_nodes <- c(210, 191, 190, 189, 230, 188, 247, 187, 266, 186, 185, 
                 184, 183, 182, 289, 301, 309, 303, 312, 173, 181, 180, 172,
                 170, 166, 315, 165, 322)


QS_major <- QS_data[QS_data$node %in% major_nodes, ]

p <- ggtree(tree, ladderize = TRUE,) +
  geom_tiplab(size = 2.5,linesize = 0.8, fontface = 3)+
  expand_limits(x = max(p$data$x) * 1.3)+
geom_treescale(x = 0, y = -1.5, width = 0.02)   # add scale bar


# Add pie charts to internal nodes
pies <- nodepie(QS_major, cols = 1:3, color = c(Q1 = "#f5aa83", Q2 = "#fdf9d4", Q3 = "#b0cfe4"), outline.colo = "black", outline.size =0.3)
p_with_pies <- inset(p, pies, width = 0.04, height = 0.04)

p_labeled <- p_with_pies %<+% QS_data +
  geom_nodelab(aes(label = label), size = 3, vjust = -0.5)

jpeg("Vanilla_quartet_major_nodes_scale.jpeg", width = 4000,height=6000,res  = 500)
print(p_labeled)
dev.off()

####including lpp<0.75 as well

p <- ggtree(tree, ladderize = TRUE) +
  geom_tiplab(size = 2.5, linesize = 1, fontface = 3) +
  expand_limits(x = max(p$data$x) * 1.3)

pies <- nodepie(
  QS_major, 
  cols = 1:3, 
  color = c(Q1 = "#f5aa83", Q2 = "#fdf9d4", Q3 = "#b0cfe4"),
  outline.colo = "black", 
  outline.size = 0.3,
  alpha=1)  # x and y offset relative to the node

p_with_pies <- inset(p, pies, width = 0.04, height = 0.04)
p_with_qs_labels <- p_with_pies %<+% QS_major 

##including lPP!
p_final <- p_with_qs_labels +
  geom_text2(aes(label = round(localPP, 2), subset = !isTip & localPP < 0.75),
             hjust = 1.2, 
             vjust = -0.5, 
             size = 2)

#exporting
jpeg("Vanilla_quartet_major+lpp.jpeg", width = 4000,height=6000,res  = 450)
p_final
dev.off()

#####################################
#Finally, I've used Photoshop and Vanilla_quartet_major_nodes.jpeg to add the major LPP values in Vanilla_quartet_major+lpp.jpeg


################### Splits_tree ###############
##############################################
#download splitstree https://software-ab.cs.uni-tuebingen.de/download/splitstree6/welcome.html

#the input is a concatenated fasta file, I used AMAS for constructing mine
#make sure to replace all "?" characters with "N" otherwise Splitstree woudl not be able to recongize the fasta file
sed 's/\?/N/g' concatenated.fasta > output.fasta

#Splitstree would generate automatically the network using p-distance, you can also run bootstrap values
#I exported this witough tip names into Photoshop for edditing


#################################################
FIGURE_2:COPHYLO NUCLEAR AND PLASTID TREE#########################################
################################################
rm(list=ls())

#Tantelgram ASTRAL nuclear tree vs plastid tree
######Astral tree
#I've used the -u3 generated by astral4

tree <- read.astral("Vanilla_astral4_labels_u3.trees")

#editing the tip labels
tree@phylo$tip.label<- gsub("_", " ", tree@phylo$tip.label)
tree@phylo$tip.label <- gsub("^V ", "Vanilla ", tree@phylo$tip.label)

tree@phylo$tip.label

#replacing some of the tip labels
tree@phylo$tip.label[tree@phylo$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree@phylo$tip.label[tree@phylo$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree@phylo$tip.label[tree@phylo$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree@phylo$tip.label[tree@phylo$tip.label == "V_sp_nov_212"] <- "Vanilla sp VEN 212"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree@phylo$tip.label[tree@phylo$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree@phylo$tip.label[tree@phylo$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree@phylo$tip.label[tree@phylo$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree@phylo$tip.label[tree@phylo$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla guianensis 240"] <- "Vanilla acuta 240"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla guianensis 217"] <- "Vanilla sp 217"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla columbiana 163"] <- "Vanilla calyculata 163"

tips_to_drop <- c(
  "Eriaxis rigida 241",
  "Phragmipedium lindleyanum",
  "Apostasia wallichii",
  "Selenipedium aequinoctiale",
  "Phragmipedium lindleyanum",
  "Duckeella pauciflora",
  "Erythrorchis cassythoides",
  "Vanilla sp nov 212",
  "Vanilla guianensis 217",
  "Vanilla  pilifera 179",
  "Vanilla atropogon",
  "V palmarum 99",
  "Vanilla trigonocarpa",
  "Vanilla pompona",
  "Vanilla odorata",
  "V cribbiana 84",
  "Vanilla dressleri",
  "Vanilla hartii",
  "Vanilla trigonocarpa 61",
  "Vanilla corinneae 22",
  "Vanilla sp VEN 212",
  "Vanilla sp 217",
  "Vanilla pilifera 179",
  "Vanilla appendiculata 22",
  "Vanilla palmarum 99")

# 1️⃣ Number internal nodes before pruning
tree@phylo$node.label <- 1:Nnode(tree)

# 2️⃣ Drop tips using treeio::drop.tip
pruned_tree <- treeio::drop.tip(tree, tips_to_drop)

# 3️⃣ Convert to phylo
pruned_phy <- as.phylo(pruned_tree)

# 4️⃣ Root the phylo object first
pruned_phy_rooted <- root(pruned_phy, 
                          outgroup = "Phragmipedium warszewiczianum 157", 
                          resolve.root = TRUE)

# 5️⃣ Map LPP values from treedata to the rooted phylo node labels
# First, make a named vector of LPP values using original node numbers
lpp_map <- setNames(tree@data$localPP, tree@phylo$node.label)

# Assign LPP values to internal nodes AFTER rooting
pruned_phy_rooted$node.label <- round(lpp_map[as.character(pruned_tree@phylo$node.label)], 2)




#######PLASTID tree
##################

tree2 <- read.tree("Vanilla_concat_plastid.trees")        # Replace with your file
#tree2 <- read.tree("Vanilla_concat_plastid.trees")        # Replace with your file

tree2$tip.label

tree2$tip.label<- gsub("_", " ", tree2$tip.label)
tree2$tip.label<- gsub("^V ", "Vanilla ", tree2$tip.label)

tree2$tip.label[tree2$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree2$tip.label[tree2$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree2$tip.label[tree2$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree2$tip.label[tree2$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree2$tip.label[tree2$tip.label == "Vanilla sp nov 212"] <- "Vanilla sp VEN 212"
tree2$tip.label[tree2$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree2$tip.label[tree2$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree2$tip.label[tree2$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree2$tip.label[tree2$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree2$tip.label[tree2$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree2$tip.label[tree2$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree2$tip.label[tree2$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree2$tip.label[tree2$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree2$tip.label[tree2$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree2$tip.label[tree2$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree2$tip.label[tree2$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree2$tip.label[tree2$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree2$tip.label[tree2$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree2$tip.label[tree2$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree2$tip.label[tree2$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree2$tip.label[tree2$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree2$tip.label[tree2$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree2$tip.label[tree2$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree2$tip.label[tree2$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree2$tip.label[tree2$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree2$tip.label[tree2$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree2$tip.label[tree2$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree2$tip.label[tree2$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree2$tip.label[tree2$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"
tree2$tip.label[tree2$tip.label == "Vanilla guianensis 240"] <- "Vanilla acuta 240"
tree2$tip.label[tree2$tip.label == "Vanilla guianensis 217"] <- "Vanilla sp 217"
tree2$tip.label[tree2$tip.label == "Vanilla columbiana 163"] <- "Vanilla calyculata 163"

#####droping nodes
tips_to_drop <- c(
  "Eriaxis rigida 241",
  "Vanilla bicolor 15",
  "Vanilla espondae 20",
  "Vanilla cribbiana 17",
  "Vanilla insignis 104",
  "Vanilla guianensis 10",
  "Vanilla palmarum 148",
  "Vanilla palmarum 99",
  "Vanilla bicolor 88",
  "Vanilla moonii 182",
  "Vanilla vitoc 127",
  "Vanilla planifolia 106",
  "Vanilla armoriquensis 161",
  "Vanilla cameroniana 158",
  "Cleistesiopsis divaricata 191",
  "Vanilla appendiculata 22")

pruned_tree_con <- drop.tip(tree2, tips_to_drop)

#rooting the tree
rooted_ptd <- root(pruned_tree_con, outgroup = "Phragmipedium warszewiczianum 157", resolve.root = TRUE)

############# using cophylo
library(phytools)

concat_nuclear <- as.phylo(pruned_phy_rooted)
concat_plastid <- as.phylo(rooted_ptd)

concat_nuclear <- ladderize(concat_nuclear, right = FALSE)
concat_plastid <- ladderize(concat_plastid, right = FALSE)


obj <- cophylo(concat_nuclear, concat_plastid,rotate=TRUE)
plot(obj)

#filtering branch nodes <0.90

###for nuclear and plastid
# Filter nuclear nodes with localPP < 0.90
nuclear_labels <- as.numeric(obj$trees[[1]]$node.label)
# Identify nodes with localPP < 0.90, ignoring NAs
lowPP_nuclear <- which(!is.na(nuclear_labels) & nuclear_labels < 0.9)
# Adjust for internal node numbering
plot_nodes_nuclear <- lowPP_nuclear + Ntip(obj$trees[[1]])

# Filter plastid nodes with localPP < 0.90
plastid_labels <- as.numeric(obj$trees[[2]]$node.label)
# Identify nodes with localPP < 0.90, ignoring NAs
lowPP_plastid <- which(!is.na(plastid_labels) & plastid_labels < 90)
# Adjust for internal node numbering
plot_nodes_plastid <- lowPP_plastid + Ntip(obj$trees[[1]])

#exporting version_1 with lpp <90 values labeled 
jpeg("Vanilla_COPHYLO_2026.jpeg", width = 10000, height = 9000, res = 600)

plot(obj,part=0.45,tip.len=0,
     link.lwd = 2,                # Thickness of connecting lines
     link.col = "gray60",         # Gray connectors
     link.type = "curved",        # Curved links, as in image
     link.lty = "solid",          # Solid line type
     fsize = 0.6,                 # Font size for tip labels (slightly larger for clarity)
     ftype = "i",                 # Italic labels (if desired, can be "r" for regular)
     pts = FALSE, tangle="both")              # Hide internal node points (for a cleaner look)

# Add node labels to the left tree
nodelabels.cophylo(
  obj$trees[[1]]$node.label[lowPP_nuclear],  # Replace with actual node labels or values
  plot_nodes_nuclear,                              # Node positions to label
  frame = "none",
  cex = 0.5,                                # Size of node labels
  adj = c(1, -0.4),                         # Label position adjustment
  which = "left"                           # Tree side
)

# Add node labels to the right tree
nodelabels.cophylo(
  obj$trees[[2]]$node.label[lowPP_plastid],
  plot_nodes_plastid,
  frame = "none",
  cex = 0.5,
  adj = c(0, 1.4),
  which = "right"
)

dev.off()


>>>>>>>>>>>>>>>OPTION TIPO BING!!!
####################################

# Example: named vectors mapping tips to clades
# Example: replace with your real taxa and clades
library(ape)

tree <- obj$trees[[1]]  # both trees have same tips, so one is enough

# Define each clade by a few anchor taxa
clade_nodes <- list(
  CladeI = getMRCA(tree, c("Vanilla odorata 94", "Vanilla insignis 107")),
  CladeII = getMRCA(tree, c("Vanilla planifolia 70", "Vanilla ribeiroi 142")),
  CladeIII = getMRCA(tree, c("Vanilla weberbaueriana 225", "Vanilla dressleri 47")),
  CladeIV = getMRCA(tree, c("Vanilla pompona 238", "Vanilla calyculata 163")),
  CladeV = getMRCA(tree, c("Vanilla appendiculata 87", "Vanilla rupicola 244")),
  CladeVI = getMRCA(tree, c("Vanilla decaryana 187", "Vanilla siamesis 186")),
  CladeVII = getMRCA(tree, c("Vanilla mexicana 68", "Vanilla inodora 160")),
  CladeVIII = getMRCA(tree, c("Vanilla oroana 50", "Vanilla armoriquensis 122")),
  CladeIX = getMRCA(tree, c("Vanilla dietschiana 151", "Vanilla parvifolia 150")),
  CladeX = getMRCA(tree, c("Cyrtosia javanica 171", "Pseudovanilla foliata 201")),
  CladeXI = getMRCA(tree, c("Lecanorchis multiflora 197", "Lecanorchis kiusiana 167")),
  CladeXII = getMRCA(tree, c("Epistephium elatum 177", "Clematepistephium smilocifolium 169")),
  CladeXIII = getMRCA(tree, c("Pogonia minor  198", "Duckella adolphii 196"))
)


# Initialize clade vector
tips <- tree$tip.label
clade <- setNames(rep(NA_character_, length(tips)), tips)

# Fill clade membership by traversing descendants
for (cn in names(clade_nodes)) {
  node <- clade_nodes[[cn]]
  desc <- extract.clade(tree, node)$tip.label
  clade[desc] <- cn
}


clade_cols <- c(
  CladeI   = "#fffd79",
  CladeII  = "#f2d466",
  CladeIII = "#e07344",
  CladeIV  = "#e3964c",
  CladeV   = "#e42121",
  CladeVI   = "#baadca",
  CladeVII   = "#d1db62",
  CladeVIII   = "#48882a",
  CladeIX   = "#036502",
  CladeX   = "grey40",
  CladeXI   = "grey40",
  CladeXII   = "grey40",
  CladeXIII   = "black"
)

bg_left  <- clade_cols[ clade[ obj$trees[[1]]$tip.label ] ]
bg_right <- clade_cols[ clade[ obj$trees[[2]]$tip.label ] ]

# Optional: default color for unassigned tips
bg_left[is.na(bg_left)]   <- "#2ba1b5"
bg_right[is.na(bg_right)] <- "#2ba1b5"

jpeg("Vanilla_COPHYLO_2026.jpeg", width = 10000, height = 9000, res = 600)

plot(obj, part = 0.45, tip.len = 0,
     link.lwd = 2,
     link.col = "gray60",
     link.type = "curved",
     link.lty = "solid",
     fsize = 0.6,
     ftype = "i",
     pts = FALSE,
     tangle = "both")

# ================================
# 6. Add circles at tips (colored by clade)
# ================================
tiplabels.cophylo(
  pch = 21,          # filled circle
  bg  = bg_left,     # fill by clade
  col = "black",     # outline
  cex = 1.5,
  which = "left",
  lwd=0.5
)

tiplabels.cophylo(
  pch = 21,
  bg  = bg_right,
  col = "black",
  cex = 1.5,
  which = "right",
  lwd=0.5
)

# ================================
# 7. Add your node labels (unchanged)
# ================================
nodelabels.cophylo(
  obj$trees[[1]]$node.label[lowPP_nuclear],
  plot_nodes_nuclear,
  frame = "none",
  cex = 0.5,
  adj = c(1, -0.4),
  which = "left"
)

nodelabels.cophylo(
  obj$trees[[2]]$node.label[lowPP_plastid],
  plot_nodes_plastid,
  frame = "none",
  cex = 0.5,
  adj = c(0, 1.4),
  which = "right"
)

dev.off()













######################################

#FINAL FIGURE
#exporting version_4 with lpp black circles colored only for >90, only TOPOLOGY
library(ape)
library(phytools)

# Make copies of the trees
t1 <- obj$trees[[1]]
t2 <- obj$trees[[2]]

# Remove branch lengths → cladogram topology only
t1$edge.length <- NULL
t2$edge.length <- NULL


# Build cophylo object but IGNORE edge lengths completely
obj_ladder <- cophylo(t1, t2, rotate = TRUE, use.edge.length = FALSE)

# High-resolution output
jpeg("Vanilla_COPHYLO_nodes_circles90_ladder_cladogram222.jpeg",
     width = 10000, height = 9000, res = 600)

plot(
  obj_ladder,
  part = 0.45,
  tip.len = 0,         # <-- KEY: push labels right at branch tips
  link.lwd = 4,
  link.col = "gray60",
  link.type = "curved",
  link.lty = "solid",
  fsize = 0.6,
  ftype = "i",
  pts = FALSE,
  tangle = "both",
  edge.width = 10,
  lwd = 1.5
)

### LEFT TREE: highlight nodes with support ≥ 0.90
nuclear_labels <- as.numeric(obj_ladder$trees[[1]]$node.label)
plot_nodes_nuclear <- which(nuclear_labels >= 0.9) + Ntip(obj_ladder$trees[[1]])

nodelabels.cophylo(
  labels = "",
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "left"
)

### RIGHT TREE: highlight nodes with support ≥ 90
plastid_labels <- as.numeric(obj_ladder$trees[[2]]$node.label)
plot_nodes_plastid <- which(plastid_labels >= 90) + Ntip(obj_ladder$trees[[2]])

nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "right"
)

dev.off()


####################
#labeling every tip labels
#####################

# CO-PHYLO: Color linking lines based on MRCA of clades
library(ape)
library(phytools)

# -----------------------
# Step 0: Prepare trees
# -----------------------
t1 <- obj$trees[[1]]
t2 <- obj$trees[[2]]

# Remove branch lengths → cladogram topology only
t1$edge.length <- NULL
t2$edge.length <- NULL

# -----------------------
# Step 1: Define clades and colors
# -----------------------
clade_representatives_left <- list(
  clade1 = c("Vanilla odorata 94", "Vanilla insignis 107"),
  clade2 = c("Vanilla planifolia 70", "Vanilla ribeiroi 142"),
  clade3 = c("Vanilla weberbaueriana 225", "Vanilla dressleri 47"),
  clade4 = c("Vanilla pompona 238", "Vanilla calyculata 163"),
  clade5 = c("Vanilla appendiculata 87", "Vanilla rupicola 244")
)

clade_colors <- c("#fffd7a", "#f2d46a", "#e4974f", "#df7040", "#e52624")

# -----------------------
# Step 2: Find all tips under each clade (MRCA)
# -----------------------
clade_tips_list <- list()

for (i in seq_along(clade_representatives_left)) {
  reps <- clade_representatives_left[[i]]
  
  # Ensure representative tips exist
  if(!all(reps %in% t1$tip.label)) stop("Some representatives not in tree")
  
  # Get MRCA of the representative tips
  mrca_node <- getMRCA(t1, reps)
  
  # Extract all descendant tips of that MRCA
  clade_tips <- extract.clade(t1, mrca_node)$tip.label
  clade_tips_list[[i]] <- clade_tips
}

# -----------------------
# Step 3: Build association matrix for linking lines
# -----------------------
# Associate all tips of the MRCA clades
assoc_left <- unlist(clade_tips_list)
assoc_right <- assoc_left  # assuming 1:1 matching for simplicity

assoc <- data.frame(left = assoc_left, right = assoc_right, stringsAsFactors = FALSE)

# -----------------------
# Step 4: Assign link colors based on MRCA clade
# -----------------------
link_colors <- rep(NA, nrow(assoc))
for (i in seq_along(clade_tips_list)) {
  tips <- clade_tips_list[[i]]
  link_colors[assoc$left %in% tips] <- clade_colors[i]
}

# -----------------------
# Step 5: Create cophylo object
# -----------------------
obj_cophylo <- cophylo(t1, t2, assoc = assoc, rotate = TRUE, use.edge.length = FALSE)

# -----------------------
# Step 6: Export high-resolution JPEG
# -----------------------
jpeg("Vanilla_COPHYLO_colored_links_MRCA.jpeg",
     width = 10000, height = 9000, res = 600)

par(lend = 3)  # round line ends

# Plot cophylo with colored linking lines
plot(
  obj_cophylo,
  link.col = link_colors,
  link.lwd = 4,
  link.type = "curved",
  link.lty = "solid",
  fsize = c(0.8, 0.8)
)

dev.off()

##########

# FINAL FIGURE: MRCA-based colored linking lines + high-support node circles
library(ape)
library(phytools)

# -----------------------
# Step 0: Prepare trees
# -----------------------
t1 <- obj$trees[[1]]
t2 <- obj$trees[[2]]

# Remove branch lengths → cladogram topology only
t1$edge.length <- NULL
t2$edge.length <- NULL

# -----------------------
# Step 1: Define clades and colors
# -----------------------
clade_representatives_left <- list(
  clade1 = c("Vanilla odorata 94", "Vanilla insignis 107"),
  clade2 = c("Vanilla planifolia 70", "Vanilla ribeiroi 142"),
  clade3 = c("Vanilla weberbaueriana 225", "Vanilla dressleri 47"),
  clade4 = c("Vanilla pompona 238", "Vanilla calyculata 163"),
  clade5 = c("Vanilla appendiculata 87", "Vanilla rupicola 244")
)

clade_colors <- c("#fffd7a", "#f2d46a", "#e4974f", "#df7040", "#e52624")

# -----------------------
# Step 2: Find all tips under each clade (MRCA)
# -----------------------
clade_tips_list <- list()

for (i in seq_along(clade_representatives_left)) {
  reps <- clade_representatives_left[[i]]
  
  # Ensure representative tips exist
  if(!all(reps %in% t1$tip.label)) stop("Some representatives not in tree")
  
  # Get MRCA of the representative tips
  mrca_node <- getMRCA(t1, reps)
  
  # Extract all descendant tips of that MRCA
  clade_tips <- extract.clade(t1, mrca_node)$tip.label
  clade_tips_list[[i]] <- clade_tips
}

# -----------------------
# Step 3: Build association matrix for linking lines
# -----------------------
assoc_left <- unlist(clade_tips_list)
assoc_right <- assoc_left  # assuming 1:1 matching
assoc <- data.frame(left = assoc_left, right = assoc_right, stringsAsFactors = FALSE)

# -----------------------
# Step 4: Assign link colors based on MRCA clade
# -----------------------
link_colors <- rep(NA, nrow(assoc))
for (i in seq_along(clade_tips_list)) {
  tips <- clade_tips_list[[i]]
  link_colors[assoc$left %in% tips] <- clade_colors[i]
}

# -----------------------
# Step 5: Build cophylo object
# -----------------------
obj_cophylo <- cophylo(t1, t2, assoc = assoc, rotate = TRUE, use.edge.length = FALSE)

# -----------------------
# Step 6: High-resolution output
# -----------------------

##makein the colors more tranapraent

link_colors_trans <- adjustcolor(link_colors, alpha.f = 0.5)

jpeg("Vanilla_COPHYLO_nodes_circles90_links_MRCA.jpeg",
     width = 10000, height = 9000, res = 600)

# Base plot: cophylo with colored linking lines
par(lend = 3)  # round line ends
plot(
  obj_cophylo,
  part = 0.45,
  tip.len = 0,        # push labels right at branch tips
  link.col = link_colors_trans,
  link.lwd = 6,
  link.type = "curved",
  link.lty = "solid",
  fsize = 0.6,
  ftype = "i",
  pts = FALSE,
  tangle = "both",
  edge.width = 10,
  lwd = 1.5
)

# -----------------------
# Step 7: Highlight high-support nodes
# -----------------------
# LEFT TREE: nodes with support ≥ 0.90
nuclear_labels <- as.numeric(obj_cophylo$trees[[1]]$node.label)
plot_nodes_nuclear <- which(nuclear_labels >= 0.9) + Ntip(obj_cophylo$trees[[1]])
nodelabels.cophylo(
  labels = "",
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "left"
)

# RIGHT TREE: nodes with support ≥ 90
plastid_labels <- as.numeric(obj_cophylo$trees[[2]]$node.label)
plot_nodes_plastid <- which(plastid_labels >= 90) + Ntip(obj_cophylo$trees[[2]])
nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "right"
)

dev.off()



#####complementing with specific lines

library(ape)
library(phytools)

# -----------------------
# Step 1: Define clades (MRCA-based)
# -----------------------
clade_representatives_left <- list(
  clade1 = c("Vanilla odorata 94", "Vanilla insignis 107"),
  clade2 = c("Vanilla planifolia 70", "Vanilla ribeiroi 142"),
  clade3 = c("Vanilla weberbaueriana 225", "Vanilla dressleri 47"),
  clade4 = c("Vanilla pompona 238", "Vanilla calyculata 163"),
  clade5 = c("Vanilla appendiculata 87", "Vanilla rupicola 244"),
  clade6 = c("Vanilla decaryana 187","Vanilla siamesis 186"),
  clade7 = c("Vanilla mexicana 68","Vanilla inodora 160"),
  clade8 = c("Vanilla oroana 50","Vanilla armoriquensis 122"),
  clade9 = c("Vanilla dietschiana 151","Vanilla parvifolia 150"),
  clade10 = c("Cyrtosia javanica 171","Pseudovanilla foliata 201"),
  clade11 = c("Lecanorchis multiflora 197","Lecanorchis kiusiana 167"),
  clade12 = c("Epistephium elatum 177","Clematepistephium smilocifolium 169"),
  clade13 = c("Pogonia minor  198","Duckella adolphii 196"))
  
clade_colors <- c("#fffd7a", "#f2d46a", "#e4974f", "#df7040", "#e52624","#baadc9","#d1dc64","#49892c","#0a6608","grey30","grey30","grey30","grey30")

# -----------------------
# Step 1b: Define specific tips to highlight (no MRCA)
# -----------------------
manual_tips_left <- list(
  special1 = c("Vanilla penicillata 239", "Vanilla trigonocarpa 80", "Vanilla trigonocarpa 236",
               "Vanilla trigonocarpa 97", "Vanilla trigonocarpa 53", "Vanilla trigonocarpa 77",
               "Vanilla bicolor 229", "Vanilla bicolor 95", "Vanilla bicolor 207",
               "Vanilla sprucei 233", "Vanilla sprucei 232", "Vanilla palmarum 230",
               "Vanilla palmarum 82"),
  special2 = c("Phragmipedium warszewiczianum 157"))

manual_colors <- c("#0072B2","grey30","grey30")  # blue for manual group

# -----------------------
# Step 2: Find all tips under each clade (MRCA)
# -----------------------
clade_tips_list <- list()

for (i in seq_along(clade_representatives_left)) {
  reps <- clade_representatives_left[[i]]
  
  # Ensure representative tips exist
  if(!all(reps %in% t1$tip.label)) stop("Some representatives not in tree")
  
  # Get MRCA of the representative tips
  mrca_node <- getMRCA(t1, reps)
  
  # Extract all descendant tips of that MRCA
  clade_tips <- extract.clade(t1, mrca_node)$tip.label
  clade_tips_list[[i]] <- clade_tips
}

# -----------------------
# Step 3: Build association matrix (including manual tips)
# -----------------------
assoc_left <- unlist(c(clade_tips_list, manual_tips_left))
assoc_right <- assoc_left  # assuming 1:1 matching
assoc <- data.frame(left = assoc_left, right = assoc_right, stringsAsFactors = FALSE)

# -----------------------
# Step 4: Assign link colors based on MRCA clade
# -----------------------
link_colors <- rep(NA, nrow(assoc))

# Color MRCA-based clades
for (i in seq_along(clade_tips_list)) {
  tips <- clade_tips_list[[i]]
  link_colors[assoc$left %in% tips] <- clade_colors[i]
}

# -----------------------
# Step 4b: Add manual highlights (specific tips)
# -----------------------
for (i in seq_along(manual_tips_left)) {
  tips_to_color <- manual_tips_left[[i]]
  link_colors[assoc$left %in% tips_to_color] <- manual_colors[i]
}

# -----------------------
# Step 5: Build cophylo object
# -----------------------
obj_cophylo <- cophylo(t1, t2, assoc = assoc, rotate = TRUE, use.edge.length = FALSE)

# -----------------------
# Step 6: High-resolution output
# -----------------------
link_colors_trans <- adjustcolor(link_colors, alpha.f = 0.9)

jpeg("Vanilla_COPHYLO_nodes_circles90_links_MRCA_manual.jpeg",
     width = 10000, height = 9000, res = 600)

par(lend = 3)  # round line ends
plot(
  obj_cophylo,
  part = 0.45,
  tip.len = 0,
  link.col = link_colors_trans,
  link.lwd = 10,
  link.type = "curved",
  link.lty = "solid",
  fsize = 0.6,
  ftype = "i",
  pts = FALSE,
  tangle = "both",
  edge.width = 10,
  lwd = 1.5,
  tip.adj = 0.9        # move tip labels slightly away from lines
)

# -----------------------
# Step 7: Highlight high-support nodes
# -----------------------
# LEFT TREE (support ≥ 0.90)
nuclear_labels <- as.numeric(obj_cophylo$trees[[1]]$node.label)
plot_nodes_nuclear <- which(nuclear_labels >= 0.9) + Ntip(obj_cophylo$trees[[1]])
nodelabels.cophylo(
  labels = "",
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "left"
)

# RIGHT TREE (support ≥ 90)
plastid_labels <- as.numeric(obj_cophylo$trees[[2]]$node.label)
plot_nodes_plastid <- which(plastid_labels >= 90) + Ntip(obj_cophylo$trees[[2]])
nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "right"
)

dev.off()

####exporting png!!PNG PNG
#################################
png("Vanilla_COPHYLO_nodes_circles90_links_MRCA_manual.png",
    width = 10000, height = 7000, res = 600, bg = "transparent")

par(lend = 3)  # round line ends

plot(
  obj_cophylo,
  part = 0.45,
  tip.len = 0,
  link.col = link_colors_trans,
  link.lwd = 10,
  link.type = "curved",
  link.lty = "solid",
  fsize = 0.6,
  ftype = "i",
  pts = FALSE,
  tangle = "both",
  edge.width = 10,
  lwd = 1.5,
  tip.adj = 0.9)

# -----------------------
# Step 7: Highlight high-support nodes
# -----------------------

# LEFT TREE (support ≥ 0.90)
nuclear_labels <- as.numeric(obj_cophylo$trees[[1]]$node.label)
plot_nodes_nuclear <- which(nuclear_labels >= 0.9) + Ntip(obj_cophylo$trees[[1]])
nodelabels.cophylo(
  labels = "",
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "left"
)

# RIGHT TREE (support ≥ 90)
plastid_labels <- as.numeric(obj_cophylo$trees[[2]]$node.label)
plot_nodes_plastid <- which(plastid_labels >= 90) + Ntip(obj_cophylo$trees[[2]])
nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "right"
)

dev.off()


###witouth tips labels
############

png("Vanilla_COPHYLO_nodes_circles90_links_MRCA_manual.png",
    width = 10000, height = 9000, res = 600, bg = "transparent")

par(lend = 3)  # round line ends

plot(
  obj_cophylo,
  part = 0.45,
  tip.len = 0,
  link.col = link_colors_trans,
  link.lwd = 10,
  link.type = "curved",
  link.lty = "solid",
  ftype = "off",   # disables tip labels
  pts = FALSE,
  tangle = "both",
  edge.width = 10,
  lwd = 1.5,
  tip.adj = 0.9)

# -----------------------
# Step 7: Highlight high-support nodes
# -----------------------

# LEFT TREE (support ≥ 0.90)
nuclear_labels <- as.numeric(obj_cophylo$trees[[1]]$node.label)
plot_nodes_nuclear <- which(nuclear_labels >= 0.9) + Ntip(obj_cophylo$trees[[1]])
nodelabels.cophylo(
  labels = "",
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "left"
)

# RIGHT TREE (support ≥ 90)
plastid_labels <- as.numeric(obj_cophylo$trees[[2]]$node.label)
plot_nodes_plastid <- which(plastid_labels >= 90) + Ntip(obj_cophylo$trees[[2]])
nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "right"
)

dev.off()










##############################
###tips tranasparent?
#only tips
##plotting only the tips transaprent to later modify the photoshop


#####

library(ape)
library(phytools)

# Extract the two trees from the cophylo object
t_left  <- obj_cophylo$trees[[1]]
t_right <- obj_cophylo$trees[[2]]

# Save with transparent background
png("Vanilla_BOTH_TREES_TIPS_transparent.png",
    width = 10000, height = 9000, res = 600, bg = "transparent")

# Set up layout: 1 row, 2 columns
par(mfrow = c(1, 2), mar = c(0,0,0,0))  # no margins for a clean look

# --- Left tree ---
plot(
  t_left,
  type = "phylogram",
  show.tip.label = TRUE,
  edge.color = adjustcolor("black", alpha.f = 0),  # invisible edges
  edge.width = 1,
  tip.color = adjustcolor("black", alpha.f = 0.8),
  cex = 0.6,
  no.margin = TRUE
)

# --- Right tree ---
plot(
  t_right,
  type = "phylogram",
  show.tip.label = TRUE,
  edge.color = adjustcolor("black", alpha.f = 0),
  edge.width = 1,
  tip.color = adjustcolor("black", alpha.f = 0.8),
  cex = 0.6,
  no.margin = TRUE
)

dev.off()

####




###########
##justify to the right and left
png("Vanilla_BOTH_TREES_TIPS_transparent_justified.png",
    width = 10000, height = 9000, res = 600, bg = "transparent")

# Set up layout: 1 row, 2 columns
par(mfrow = c(1, 2), mar = c(0,0,0,0))  # no margins

# --- Left tree (right-justified labels) ---
plot(
  t_left,
  type = "phylogram",
  show.tip.label = TRUE,
  edge.color = adjustcolor("black", alpha.f = 0),  # invisible edges
  edge.width = 1,
  tip.color = adjustcolor("black", alpha.f = 0.8),
  cex = 0.6,
  adj = 1,        # right-justify tip labels
  no.margin = TRUE
)

# --- Right tree (left-justified labels) ---
plot(
  t_right,
  type = "phylogram",
  show.tip.label = TRUE,
  edge.color = adjustcolor("black", alpha.f = 0),
  edge.width = 1,
  tip.color = adjustcolor("black", alpha.f = 0.8),
  cex = 0.6,
  adj = 0,        # left-justify tip labels
  no.margin = TRUE
)

dev.off()








###############################


#FINAL FIGURE
#exporting version_4 with lpp black circles colored only for >90, only TOPOLOGY
library(ape)
library(phytools)

# Make copies of the trees
t1 <- obj$trees[[1]]
t2 <- obj$trees[[2]]

# Remove branch lengths → cladogram topology only
t1$edge.length <- NULL
t2$edge.length <- NULL


# Build cophylo object but IGNORE edge lengths completely
obj_ladder <- cophylo(t1, t2, rotate = TRUE, use.edge.length = FALSE)

# High-resolution output
jpeg("Vanilla_COPHYLO_nodes_circles90_ladder_cladogram222.jpeg",
     width = 10000, height = 9000, res = 600)

plot(
  obj_ladder,
  part = 0.45,
  tip.len = 0,         # <-- KEY: push labels right at branch tips
  link.lwd = 4,
  link.col = "gray60",
  link.type = "curved",
  link.lty = "solid",
  fsize = 0.6,
  ftype = "i",
  pts = FALSE,
  tangle = "both",
  edge.width = 10,
  lwd = 1.5
)

### LEFT TREE: highlight nodes with support ≥ 0.90
nuclear_labels <- as.numeric(obj_ladder$trees[[1]]$node.label)
plot_nodes_nuclear <- which(nuclear_labels >= 0.9) + Ntip(obj_ladder$trees[[1]])

nodelabels.cophylo(
  labels = "",
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "left"
)

### RIGHT TREE: highlight nodes with support ≥ 90
plastid_labels <- as.numeric(obj_ladder$trees[[2]]$node.label)
plot_nodes_plastid <- which(plastid_labels >= 90) + Ntip(obj_ladder$trees[[2]])

nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "right"
)

dev.off()





####################################################
#Tantelgram concat nuclear tree vs plastid tree
#I only included tips which were present in both the plastid and nuclear tree
#####################################################

#######NUCLEAR tree
##################

tree1 <- read.tree("nuclear_labels.trees")        # Replace with your file
#tree1 <- read.tree("vanilla_nuclear_concat.trees")        # Replace with your file

tree1$tip.label

tree1$tip.label<- gsub("_", " ", tree1$tip.label)
tree1$tip.label<- gsub("^V ", "Vanilla ", tree1$tip.label)

tree1$tip.label[tree1$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree1$tip.label[tree1$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree1$tip.label[tree1$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree1$tip.label[tree1$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree1$tip.label[tree1$tip.label == "Vanilla sp nov 212"] <- "Vanilla sp VEN 212"
tree1$tip.label[tree1$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree1$tip.label[tree1$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree1$tip.label[tree1$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree1$tip.label[tree1$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188" #### corregir!!
tree1$tip.label[tree1$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree1$tip.label[tree1$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"##excluding
tree1$tip.label[tree1$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree1$tip.label[tree1$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree1$tip.label[tree1$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree1$tip.label[tree1$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree1$tip.label[tree1$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree1$tip.label[tree1$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree1$tip.label[tree1$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree1$tip.label[tree1$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree1$tip.label[tree1$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree1$tip.label[tree1$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree1$tip.label[tree1$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree1$tip.label[tree1$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree1$tip.label[tree1$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree1$tip.label[tree1$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree1$tip.label[tree1$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree1$tip.label[tree1$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree1$tip.label[tree1$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree1$tip.label[tree1$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree1$tip.label[tree1$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree1$tip.label[tree1$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree1$tip.label[tree1$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree1$tip.label[tree1$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree1$tip.label[tree1$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree1$tip.label[tree1$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree1$tip.label[tree1$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree1$tip.label[tree1$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree1$tip.label[tree1$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree1$tip.label[tree1$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree1$tip.label[tree1$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"
tree1$tip.label[tree1$tip.label == "Vanilla guianensis 240"] <- "Vanilla acuta 240"
tree1$tip.label[tree1$tip.label == "Vanilla guianensis 217"] <- "Vanilla sp 217"
tree1$tip.label[tree1$tip.label == "Vanilla columbiana 163"] <- "Vanilla calyculata 163"

#####droping nodes not present in the plastid tree
tips_to_drop <- c(
  "Eriaxis rigida 241",
  "Phragmipedium lindleyanum",
  "Apostasia wallichii",
  "Selenipedium aequinoctiale",
  "Phragmipedium lindleyanum",
  "Duckeella pauciflora",
  "Erythrorchis cassythoides",
  "Vanilla sp nov 212",
  "Vanilla guianensis 217",
  "Vanilla  pilifera 179",
  "Vanilla atropogon",
  "V palmarum 99",
  "Vanilla trigonocarpa",
  "Vanilla pompona",
  "Vanilla odorata",
  "V cribbiana 84",
  "Vanilla dressleri",
  "Vanilla hartii",
  "Vanilla trigonocarpa 61",
  "Vanilla corinneae 22",
  "Vanilla sp VEN 212",
  "Vanilla sp 217",
  "Vanilla pilifera 179",
  "Vanilla appendiculata 22",
  "Vanilla palmarum 99")

nuclear_tree1 <- drop.tip(tree1, tips_to_drop)

#rooting the tree
nuclear_tree1 <- root(tree1, outgroup = "Phragmipedium warszewiczianum 157", resolve.root = TRUE)
nuclear_tree1 <- root(tree1, outgroup = "Apostasia wallichii", resolve.root = TRUE)

#plotting
p_nuclear <- ggtree(nuclear_tree1, ladderize = TRUE) +
  geom_tiplab(size = 2, linesize = 1, fontface = 3)+
  geom_treescale(x = 0, y = -2, width = 0.02)   # add scale bar

###all lpp values
p_bs_nuclear <- p_nuclear +
  geom_text2(
    aes(subset = !isTip, label = round(as.numeric(label), 0)),
    hjust = -0.3,
    size = 2,
    color = "black"
  )

jpeg("Vanilla_concat_nuclear_full.jpeg", width = 6000, height = 5000, res = 600)
p_bs_nuclear
dev.off()

#######PLASTID tree
##################

tree2 <- read.tree("plastid_labels.trees")        # Replace with your file
#tree2 <- read.tree("Vanilla_concat_plastid.trees")        # Replace with your file

tree2$tip.label

tree2$tip.label<- gsub("_", " ", tree2$tip.label)
tree2$tip.label<- gsub("^V ", "Vanilla ", tree2$tip.label)

tree2$tip.label[tree2$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree2$tip.label[tree2$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree2$tip.label[tree2$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree2$tip.label[tree2$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree2$tip.label[tree2$tip.label == "Vanilla sp nov 212"] <- "Vanilla sp VEN 212"
tree2$tip.label[tree2$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree2$tip.label[tree2$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree2$tip.label[tree2$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree2$tip.label[tree2$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree2$tip.label[tree2$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree2$tip.label[tree2$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree2$tip.label[tree2$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree2$tip.label[tree2$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree2$tip.label[tree2$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree2$tip.label[tree2$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree2$tip.label[tree2$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree2$tip.label[tree2$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree2$tip.label[tree2$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree2$tip.label[tree2$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree2$tip.label[tree2$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree2$tip.label[tree2$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree2$tip.label[tree2$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree2$tip.label[tree2$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree2$tip.label[tree2$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree2$tip.label[tree2$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree2$tip.label[tree2$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree2$tip.label[tree2$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree2$tip.label[tree2$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree2$tip.label[tree2$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"
tree2$tip.label[tree2$tip.label == "Vanilla guianensis 240"] <- "Vanilla acuta 240"
tree2$tip.label[tree2$tip.label == "Vanilla guianensis 217"] <- "Vanilla sp 217"
tree2$tip.label[tree2$tip.label == "Vanilla columbiana 163"] <- "Vanilla calyculata 163"

concat_rooted <- root(tree2, outgroup = "Phragmipedium warszewiczianum 157", resolve.root = TRUE)

#####droping nodes
tips_to_drop <- c(
  "Eriaxis rigida 241",
  "Vanilla bicolor 15",
  "Vanilla espondae 20",
  "Vanilla cribbiana 17",
  "Vanilla insignis 104",
  "Vanilla guianensis 10",
  "Vanilla palmarum 148",
  "Vanilla palmarum 99",
  "Vanilla bicolor 88",
  "Vanilla moonii 182",
  "Vanilla vitoc 127",
  "Vanilla planifolia 106",
  "Vanilla armoriquensis 161",
  "Vanilla cameroniana 158",
  "Cleistesiopsis divaricata 191",
  "Vanilla appendiculata 22")

pruned_tree_con <- drop.tip(concat_rooted, tips_to_drop)

#rooting the tree
tree2 <- root(tree2, outgroup = "Phragmipedium warszewiczianum 157", resolve.root = TRUE)
######

p_plastid <- ggtree(tree2, ladderize = TRUE) +
  geom_tiplab(size = 2.5, linesize = 1, fontface = 3)+
geom_treescale(x = 0, y = -2, width = 0.02)   # add scale bar

###all lpp values
p_bs_plastid <- p_plastid +
  geom_text2(
    aes(subset = !isTip, label = round(as.numeric(label), 0)),
    hjust = -0.3,
    size = 2.5,
    color = "black"
  )

jpeg("Vanilla_concat_plastid.jpeg", width = 6000, height = 5000, res = 600)
p_bs_plastid
dev.off()


############# using cophylo
library(phytools)

# Ladderize both trees to enforce increasing order (not decreasing = FALSE)
concat_nuclear <- as.phylo(nuclear_tree1)
concat_plastid <- as.phylo(tree2)

concat_nuclear <- ladderize(concat_nuclear, right = FALSE)
concat_plastid <- ladderize(concat_plastid, right = FALSE)


obj <- cophylo(concat_nuclear, concat_plastid,rotate=TRUE)
plot(obj)

#filtering branch nodes <0.90

###for nuclear and plastid
# Filter nuclear nodes with localPP < 0.90
nuclear_labels <- as.numeric(obj$trees[[1]]$node.label)
# Identify nodes with localPP < 0.90, ignoring NAs
lowPP_nuclear <- which(!is.na(nuclear_labels) & nuclear_labels < 90)
# Adjust for internal node numbering
plot_nodes_nuclear <- lowPP_nuclear + Ntip(obj$trees[[1]])

# Filter plastid nodes with localPP < 0.90
plastid_labels <- as.numeric(obj$trees[[2]]$node.label)
# Identify nodes with localPP < 0.90, ignoring NAs
lowPP_plastid <- which(!is.na(plastid_labels) & plastid_labels < 90)
# Adjust for internal node numbering
plot_nodes_plastid <- lowPP_plastid + Ntip(obj$trees[[1]])


#exporting version_1 with lpp <90 values labeled 
jpeg("Vanilla_COPHYLO.jpeg", width = 10000, height = 9000, res = 600)

plot(obj,part=0.45,tip.len=0,
     link.lwd = 2,                # Thickness of connecting lines
     link.col = "gray60",         # Gray connectors
     link.type = "curved",        # Curved links, as in image
     link.lty = "solid",          # Solid line type
     fsize = 0.6,                 # Font size for tip labels (slightly larger for clarity)
     ftype = "i",                 # Italic labels (if desired, can be "r" for regular)
     pts = FALSE, tangle="both")              # Hide internal node points (for a cleaner look)

# Add node labels to the left tree
nodelabels.cophylo(
  obj$trees[[1]]$node.label[lowPP_nuclear],  # Replace with actual node labels or values
  plot_nodes_nuclear,                              # Node positions to label
  frame = "none",
  cex = 0.5,                                # Size of node labels
  adj = c(1, -0.4),                         # Label position adjustment
  which = "left"                           # Tree side
)

# Add node labels to the right tree
nodelabels.cophylo(
  obj$trees[[2]]$node.label[lowPP_plastid],
  plot_nodes_plastid,
  frame = "none",
  cex = 0.5,
  adj = c(0, 1.4),
  which = "right"
)

dev.off()


#exporting version_2 with lpp black circles colored by support value
jpeg("Vanilla_COPHYLO_nodes_circles.jpeg", width = 10000, height = 9000, res = 600)

# Plot the cophylo tanglegram
plot(obj,
     part = 0.45,
     tip.len = 0,
     link.lwd = 2,
     link.col = "gray60",
     link.type = "curved",
     link.lty = "solid",
     fsize = 0.6,
     ftype = "i",
     pts = FALSE,
     tangle = "both")

# LEFT TREE: circle nodes colored by support
nuclear_labels <- as.numeric(obj$trees[[1]]$node.label)
left_colors <- ifelse(!is.na(nuclear_labels) & nuclear_labels >= 90, "black", "grey")
plot_nodes_nuclear <- 1:Nnode(obj$trees[[1]]) + Ntip(obj$trees[[1]])

nodelabels.cophylo(
  labels = "",               # no text, just circles
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,                  # filled circle
  cex = 0.7,                 # circle size (adjust as needed)
  col = left_colors,
  which = "left"
)

# RIGHT TREE: circle nodes colored by support
plastid_labels <- as.numeric(obj$trees[[2]]$node.label)
right_colors <- ifelse(!is.na(plastid_labels) & plastid_labels >= 90, "black", "grey")
plot_nodes_plastid <- 1:Nnode(obj$trees[[2]]) + Ntip(obj$trees[[2]])

nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 0.7,
  col = right_colors,
  which = "right"
)

dev.off()


#exporting version_3 with lpp black circles colored only for >90
jpeg("Vanilla_COPHYLO_nodes_circles90_2.jpeg", width = 10000, height = 9000, res = 600)

# Plot the cophylo tanglegram
plot(obj,#type="cladogram",
     part = 0.45,
     tip.len = 0,
     link.lwd = 2,
     link.col = "gray60",
     link.type = "curved",
     link.lty = "solid",
     fsize = 0.6,
     ftype = "i",
     pts = FALSE,
     tangle = "both")

### LEFT TREE: only nodes with support >= 90
nuclear_labels <- as.numeric(obj$trees[[1]]$node.label)
plot_nodes_nuclear <- which(nuclear_labels >= 90) + Ntip(obj$trees[[1]])

nodelabels.cophylo(
  labels = "",               
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,                 
  cex = 0.7,                 
  col = "black",
  which = "left"
)

### RIGHT TREE: only nodes with support >= 90
plastid_labels <- as.numeric(obj$trees[[2]]$node.label)
plot_nodes_plastid <- which(plastid_labels >= 90) + Ntip(obj$trees[[2]])

nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 0.7,
  col = "black",
  which = "right"
)

dev.off()


#FINAL FIGURE
#exporting version_4 with lpp black circles colored only for >90, only TOPOLOGY
library(ape)
library(phytools)

# Make copies of the trees
t1 <- obj$trees[[1]]
t2 <- obj$trees[[2]]

# Remove branch lengths → cladogram topology only
t1$edge.length <- NULL
t2$edge.length <- NULL


# Build cophylo object but IGNORE edge lengths completely
obj_ladder <- cophylo(t1, t2, rotate = TRUE, use.edge.length = FALSE)

# High-resolution output
jpeg("Vanilla_COPHYLO_nodes_circles90_ladder_cladogram222.jpeg",
     width = 10000, height = 9000, res = 600)

plot(
  obj_ladder,
  part = 0.45,
  tip.len = 0,         # <-- KEY: push labels right at branch tips
  link.lwd = 2,
  link.col = "gray60",
  link.type = "curved",
  link.lty = "solid",
  fsize = 0.6,
  ftype = "i",
  pts = FALSE,
  tangle = "both"
)

### LEFT TREE: highlight nodes with support ≥ 90
nuclear_labels <- as.numeric(obj_ladder$trees[[1]]$node.label)
plot_nodes_nuclear <- which(nuclear_labels >= 90) + Ntip(obj_ladder$trees[[1]])

nodelabels.cophylo(
  labels = "",
  node = plot_nodes_nuclear,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "left"
)

### RIGHT TREE: highlight nodes with support ≥ 90
plastid_labels <- as.numeric(obj_ladder$trees[[2]]$node.label)
plot_nodes_plastid <- which(plastid_labels >= 90) + Ntip(obj_ladder$trees[[2]])

nodelabels.cophylo(
  labels = "",
  node = plot_nodes_plastid,
  frame = "none",
  pch = 16,
  cex = 1,
  col = "black",
  which = "right"
)

dev.off()


#################################################
FIGURE_3: MDS#########################################
################################################
rm(list=ls())

library(ape)      # for distance calculations
library(ggplot2)  # for nicer visualization
library(ggrepel)
library(ggplot2)
library(dplyr)

#reading the concat alignment
alignment <- read.dna("vanilla_renamed.fasta", format = "fasta")

dist_matrix <- dist.dna(
  alignment,
  model = "K80",            # Kimura 2-parameter
  pairwise.deletion = TRUE  # handle missing data
)


# Run classical MDS (k=8 like in the paper)
mds_result <- cmdscale(dist_matrix, k = 8, eig = TRUE)

mds_result$eig

eig_vals <- mds_result$eig
variance_explained <- eig_vals / sum(eig_vals[eig_vals > 0])  # only positive values
variance_explained

barplot(variance_explained[1:8],
        names.arg = paste0("Axis ", 1:8),
        ylab = "Proportion of variance explained",
        main = "MDS scree plot")


# Extract first two axes
mds_df <- data.frame(
  Taxon = rownames(mds_result$points),
  Axis1 = mds_result$points[,1],
  Axis2 = mds_result$points[,2]
)


####labeling clades
clade1 <- c("Vanilla_roscheri", "Vanilla_phalaenopsis", "Vanilla_madagascariensis", "Vanilla_decaryana","Vanilla_imperialis","Vanilla_polylepys","Vanilla_spimperialis","Vanilla_poitaei","Vanilla_claviculata","Vanilla_coursii","Vanilla_atropogon","Vanilla_pilifera","Vanilla_siamesis", 
            "Vanilla_espondae", "Vanilla_helleri", "Vanilla_cristatocallosa","Vanilla_marowynensis", "Vanilla_odorata","Vanilla_labellopapillata", "Vanilla_insignis",
            "Vanilla_karenchristinae", "Vanilla_ribeiroi", "Vanilla_phaeantha","Vanilla_spinsignis","Vanilla_planifolia",
            "Vanilla_sekut", "Vanilla_guianensis", "Vanilla_weberbaueriana","Vanilla_spnovcribbiana","Vanilla_affsekut",
            "Vanilla_chamissonis", "Vanilla_calyculata", "Vanilla_pompona",
            "Vanilla_hartii", "Vanilla_appendiculata", "Vanilla_rupicola",
            "Vanilla_martinezii", "Vanilla_mexicana", "Vanilla_acuta", "Vanilla_jj","Vanilla_yanesha","Vanilla_inodora","Vanilla_costaricensis","Vanilla_oroana","Vanilla_andina","Vanilla_amoriquensis","Vanilla_dietschiana","Vanilla_parvifolia","Vanilla_venspnov",
            "Cyrtosia_integra","Cyrtosia_javanica","Cyrtosia_lindleyana","Galeola_nudifolia","Erythorchis_ochobiensis","Erythorchis_cassythoides",
            "Pseudovanilla_foliata","Lecanorchis_kiusiana","Lecanorchis_multiflora","Epistephium_duckei","Epistephium_elatum","Epistephium_sp",
            "Clematepistephium_smilocifolium","Vanilla_trigonocarpa","Vanilla_dressleri","Vanilla_palmarum","Vanilla_bicolor","Vanilla_armoriquensis",
            "Vanilla_madagacariensis","Vanilla_penicillata","Vanilla_sprucei")


clade2 <- c("Isotria_verticillata","Isotria_medeoloides","Pogonia_japonica","Pogonia_minor","Cleistes_rosea","Cleistes_cipoana",
            "Duckella_adolphii","Duckella_pauciflora")

clade3 <- c("Phragmipedium_warcs","Phragmipedium_lindleyanum","Selenipedium_aequinoctiale","Apostasia_wallichii")

mds_df$Clade[mds_df$Taxon %in% clade1] <- "Clade 1"            
mds_df$Clade[mds_df$Taxon %in% clade2] <- "Clade 2"
mds_df$Clade[mds_df$Taxon %in% clade3] <- "Clade 3"

# Compute convex hulls for each clade
hull_points <- mds_df %>%
  group_by(Clade) %>%
  slice(chull(Axis1, Axis2))

clade_colors <- c(
  "Clade 1" = "grey",  # red
  "Clade 2" = "grey",  # blue
  "Clade 3" = "grey"  # green
)

# Plot
ggplot(mds_df, aes(x = Axis1, y = Axis2, color = Clade, label = Taxon)) +
  geom_polygon(
    data = hull_points,
    aes(fill = Clade, group = Clade), alpha = 0.6, color = "black",linewidth = 0.2
  ) +
  geom_point(color="black",size = 5,alpha=1) +
  #geom_text_repel(aes(label = Taxon), color = "black", size = 2.5, max.overlaps = 50) +  # force black labels
  #geom_text_repel(size = 2.5, max.overlaps = 50) +
  scale_color_manual(values = clade_colors) +   # apply colors to points/text
  scale_fill_manual(values = clade_colors) + 
  theme(
    panel.grid = element_blank(),  # remove grid lines
    panel.background = element_rect(fill = "white"),  # white background
    plot.background = element_rect(fill = "white"),   # also white outside the panel
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text = element_text(size = 14)       # <-- axis numbers (tick labels)
  ) +
  labs(
    title = "MDS with convex hulls around clades",
    x = "MDS Axis 1 (41%)",
    y = "MDS Axis 2 (14.5%)"
  )


#exporting FIG3_A
jpeg("Vanilla_mdsn1.jpeg",width = 5000,height=4000,res  = 450)
ggplot(mds_df, aes(x = Axis1, y = Axis2, color = Clade, label = Taxon)) +
  geom_polygon(
    data = hull_points,
    aes(fill = Clade, group = Clade), alpha = 0.6, color = "black",linewidth = 0.2
  ) +
  geom_point(color="black",size = 5,alpha=1) +
  #geom_text_repel(aes(label = Taxon), color = "black", size = 2.5, max.overlaps = 50) +  # force black labels
  #geom_text_repel(size = 2.5, max.overlaps = 50) +
  scale_color_manual(values = clade_colors) +   # apply colors to points/text
  scale_fill_manual(values = clade_colors) + 
  theme(
    panel.grid = element_blank(),  # remove grid lines
    panel.background = element_rect(fill = "white"),  # white background
    plot.background = element_rect(fill = "white"),   # also white outside the panel
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text = element_text(size = 20),
    axis.title = element_text(size = 20)      # <-- axis titles (x, y labels)
  ) +
  labs(
    title = "MDS with convex hulls around clades",
    x = "MDS Axis 1 (41%)",
    y = "MDS Axis 2 (14.5%)"
  )
dev.off()


##################subseting the data for figure 3B
###################################################

cluster_df <- subset(mds_df, grepl("Vanilla|V_", Taxon))

x_range <- range(cluster_df$Axis1)
y_range <- range(cluster_df$Axis2)

# Optionally add some padding around the points
padding <- 0.05 * (x_range[2] - x_range[1])
x_limits <- x_range + c(-padding, padding)
y_limits <- y_range + c(-padding, padding)

ggplot(cluster_df, aes(x = Axis1, y = Axis2, label = Taxon)) +
  geom_point(size = 3) +
  geom_text_repel(size = 2.5) +
  coord_cartesian(xlim = x_limits, ylim = y_limits) +
  theme_minimal() +
  labs(
    title = "Zoomed MDS around selected cluster",
    x = "MDS Axis 1",
    y = "MDS Axis 2"
  )

####labeling clades
clade1 <- c("Vanilla_roscheri", "Vanilla_phalaenopsis", "Vanilla_madagacariensis", "Vanilla_decaryana","Vanilla_imperialis","Vanilla_polylepys","Vanilla_spimperialis","Vanilla_poitaei","Vanilla_claviculata","Vanilla_coursii","Vanilla_atropogon","Vanilla_pilifera","Vanilla_siamesis")

clade2 <- c("Vanilla_espondae", "Vanilla_helleri", "Vanilla_cristatocallosa","Vanilla_marowynensis", "Vanilla_odorata","Vanilla_labellopapillata", "Vanilla_insignis",
            "Vanilla_karenchristinae", "Vanilla_ribeiroi", "Vanilla_phaeantha","Vanilla_spinsignis","Vanilla_planifolia",
            "Vanilla_sekut", "Vanilla_guianensis", "Vanilla_weberbaueriana","Vanilla_spnovcribbiana","Vanilla_affsekut",
            "Vanilla_chamissonis", "Vanilla_calyculata", "Vanilla_pompona",
            "Vanilla_hartii", "Vanilla_appendiculata", "Vanilla_rupicola","Vanilla_trigonocarpa","Vanilla_dressleri","Vanilla_palmarum","Vanilla_bicolor",
            "Vanilla_penicillata","Vanilla_sprucei")

clade3 <- c("Vanilla_martinezii", "Vanilla_mexicana", "Vanilla_acuta", "Vanilla_jj","Vanilla_yanesha","Vanilla_inodora","Vanilla_costaricensis","Vanilla_oroana","Vanilla_andina","Vanilla_armoriquensis","Vanilla_dietschiana","Vanilla_parvifolia","Vanilla_venspnov")


cluster_df$Clade <- "Other"  # default

cluster_df$Clade[cluster_df$Taxon %in% clade1] <- "Clade 1"
cluster_df$Clade[cluster_df$Taxon %in% clade2] <- "Clade 2"
cluster_df$Clade[cluster_df$Taxon %in% clade3] <- "Clade 3"

# Keep only the defined clades, exclude "Other"
cluster_df_filtered <- cluster_df %>%
  filter(Clade != "Other")

# Compute convex hulls for each clade
hull_points <- cluster_df_filtered %>%
  group_by(Clade) %>%
  slice(chull(Axis1, Axis2))

#
clade_colors <- c(
  "Clade 1" = "#c481cb",  # red
  "Clade 2" = "gold",  # blue
  "Clade 3" = "#89e871"  # green
)

clade_colors <- c(
  "Clade 1" = "#c481cb",  # red
  "Clade 2" = "gold",  # blue
  "Clade 3" = "green3"  # green
)

# Plot
ggplot(cluster_df_filtered, aes(x = Axis1, y = Axis2, color = Clade, label = Taxon)) +
  geom_polygon(
    data = hull_points,
    aes(fill = "grey", group = Clade), alpha = 0.2, color = "black",linewidth = 0.2
  ) +
  geom_point(size = 5,alpha=1) +
  #geom_text_repel(aes(label = Taxon), color = "black", size = 2.5, max.overlaps = 50) +  # force black labels
  #geom_text_repel(size = 2.5, max.overlaps = 50) +
  scale_color_manual(values = clade_colors) +   # apply colors to points/text
  scale_fill_manual(values = clade_colors) + 
  theme(
    panel.grid = element_blank(),  # remove grid lines
    panel.background = element_rect(fill = "white"),  # white background
    plot.background = element_rect(fill = "white"),   # also white outside the panel
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text = element_text(size = 20),     # <-- axis numbers (tick labels)
    axis.title = element_text(size = 20)      # <-- axis titles (x, y labels)
  ) +
  labs(
    title = "MDS with convex hulls around clades",
    x = "MDS Axis 1 (41%)",
    y = "MDS Axis 2 (14.5%)"
  )

#exporting
jpeg("Vanilla_mdsn2.jpeg",width = 5000,height=4000,res  = 450)
ggplot(cluster_df_filtered, aes(x = Axis1, y = Axis2, color = Clade, label = Taxon)) +
  geom_polygon(
    data = hull_points,
    aes(fill = "grey", group = Clade), alpha = 0.1, color = "black",linewidth = 0.2
  ) +
  geom_point(size = 5,alpha=1) +
  #geom_text_repel(aes(label = Taxon), color = "black", size = 2.5, max.overlaps = 50) +  # force black labels
  #geom_text_repel(size = 2.5, max.overlaps = 50) +
  scale_color_manual(values = clade_colors) +   # apply colors to points/text
  scale_fill_manual(values = clade_colors) + 
  theme(
    panel.grid = element_blank(),  # remove grid lines
    panel.background = element_rect(fill = "white"),  # white background
    plot.background = element_rect(fill = "white"),   # also white outside the panel
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text = element_text(size = 20),     # <-- axis numbers (tick labels)
    axis.title = element_text(size = 20)      # <-- axis titles (x, y labels)
  ) +
  labs(
    title = "MDS with convex hulls around clades",
    x = "MDS Axis 1 (41%)",
    y = "MDS Axis 2 (14.5%)"
  )
dev.off()


#################################################
FIGURE_4:::CONCORDANCE FACTORS#########################################
################################################
rm(list=ls())

#following iqtree tutorial https://iqtree.github.io/doc/Concordance-Factor

#calculating gCF
iqtree3 -t Vanilla_collapsedBS20_astral4.tree --gcf all_gene_trees.tre --prefix gcf
#-t is the species tree and --gcf all the gene trees

#calculating sCF
iqtree3 -te Vanilla_collapsedBS20_astral4.tree -s output_trimal --scfl 100 --prefix concord -nt AUTO
#-s is my alignments directory, this can take several hours to run
#once i got the astral_tree_ids_with_LPP.tre (see below) I run it again, make sure to chedk the tutorial above to reudce the running time on this one
iqtree3 -te astral_tree_ids_with_LPP.tre -s output_trimal --scfl 100 --prefix concord -nt AUTO -blfix -m ....

library(ape)      # For tree manipulation
library(ggtree)   # For visualization
library(viridis)
library(scales)

#loading the tree
tree <- read.tree("Vanilla_collapsedBS20_astral4.tree")
tree$node.label

ntips <- Ntip(tree)
nnodes <- Nnode(tree)

node_ids <- paste0("N", (ntips+1):(ntips+nnodes))
tree$node.label <- paste0(node_ids, "|", tree$node.label)

##tree with node labels
write.tree(tree, "astral_tree_ids_with_LPP.tre")
#I used this tree to run the sCF again (see above)

####################################
###the sCF nodes ID are different than the one on my astral tree, so i had to reoder and match these to correctly plot the graph

tree <- read.tree("astral_tree_ids_with_LPP.tre")
scf <- read.table("concord.cf.stat", header = TRUE, sep = "\t")
head(scf)

# Split the node.label column into ID and LPP
node_info <- do.call(rbind, strsplit(tree$node.label, "\\|"))
node_map <- data.frame(
  NodeID = node_info[,1],
  LPP = as.numeric(node_info[,2]),
  PostOrder = (Ntip(tree)+1):(Ntip(tree)+Nnode(tree))
)

# Remove any LPP part from IQ-TREE labels if present
scf$NodeID <- sapply(strsplit(as.character(scf$Label), "\\|"), `[`, 1)

# Merge sCF with your mapping
scf_mapped <- merge(scf, node_map, by="NodeID", all.x=TRUE)

# Optional: reorder by PostOrder to match tree structure
scf_mapped <- scf_mapped[order(scf_mapped$PostOrder),]

#checking
plot(tree)
nodelabels(text = node_map$NodeID, frame="none", adj=c(1.2,-0.2))


##loading GFC data
gcf_data <- read.table("gcf.cf.stat", header = TRUE, sep = "\t")
#transofrming
# Split Label into two parts: NodeID and LPP
split_label <- do.call(rbind, strsplit(as.character(gcf_data$Label), "\\|"))

# Add as new columns
gcf_data$NodeID <- split_label[,1]
gcf_data$LPP <- as.numeric(split_label[,2])

###loading SFC data
scf_data <- scf_mapped

#transofrming
# Suppose your table is called df
scf_data$NodeID <- gsub("^N", "", scf_data$NodeID)  # Remove leading "N"
scf_data$ID <- scf_data$NodeID                      # Rename NodeID to ID
scf_data$NodeID <- NULL                        # Remove old NodeID column
scf_data$ID_column <- NULL                     # If there is still the old ID column, remove it

# Keep only Node and CF columns
gcf_short <- gcf_data %>% select(ID, gCF)
scf_short <- scf_data %>% select(ID, sCF)

# Merge datasets by Node
cf_data <- merge(gcf_short, scf_short, by = "ID")

# Scatterplot of gCF vs sCF with node labels
ggplot(cf_data, aes(x = gCF, y = sCF, label = ID)) +
  geom_point(color = "steelblue", size = 3, alpha = 0.7) +
  geom_text_repel(size = 3, color = "black", max.overlaps = 20) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Relationship between gCF and sCF",
    x = "Gene Concordance Factor (gCF)",
    y = "Site Concordance Factor (sCF)"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.minor = element_blank()
  )


#colored every dot by its LPP value
gcf_data$gCF <- as.numeric(gcf_data$gCF)
scf_data$sCF <- as.numeric(scf_data$sCF)
gcf_data$LPP <- as.numeric(gcf_data$LPP)
scf_data$LPP <- as.numeric(scf_data$LPP)

plot_data <- merge(
  gcf_data[, c("ID", "gCF")],
  scf_data[, c("ID", "sCF", "LPP")],
  by = "ID"
)

install.packages("ggthemes")
library(ggthemes)

ggplot(plot_data, aes(x = gCF, y = sCF, label = ID, color = LPP)) +
  geom_point(size = 5, alpha = 0.9) +
  geom_text_repel(size = 3, color = "black", max.overlaps = 50) +
  scale_color_gradientn(
    colors = c("yellow", "green", "steelblue", "darkblue"),
    values = rescale(c(0.5, 0.7, 0.85, 1.0)),
    limits = c(0.5, 1.0),
    name = "Local PP"
  ) +
  theme_linedraw(base_size = 20) +
  labs(
    x = "Gene Concordance Factor (gCF)",
    y = "Site Concordance Factor (sCF)"
  ) 

###additonal options of colors
jpeg("CONCORDANCE_all3.jpeg", width = 10000, height = 9000, res = 700)
ggplot(plot_data, aes(x = gCF, y = sCF, label = ID, color = LPP)) +
  geom_point(size = 7, alpha = 0.9) +
  geom_text_repel(
    size = 3,
    color = "black",
    max.overlaps = 50,
    point.padding = 0.8,  # extra space around points
    box.padding = 0.8,    # extra space around labels
    segment.size = 0.5    # thin lines connecting labels to points
  ) +
  scale_colour_viridis(direction = -1
  )+
  labs(
    x = "Gene Concordance Factor (gCF)",
    y = "Site Concordance Factor (sCF)"
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  coord_equal(xlim = c(0, 100), ylim = c(0, 100), expand = TRUE)+
  theme(
    axis.title.x = element_text(size = 30),  # increase x-axis label
    axis.title.y = element_text(size = 30)   # increase y-axis label
  )
dev.off()


###plotting the tree
#before reading the tree make sure to relabel the tips
tree <- read.tree("Vanilla_iqtrees_bs20_astral4_LABELS.trees")
tree$tip.label

# 1. Replace prefix "V_" with "Vanilla "
tree$tip.label <- gsub("^V_", "Vanilla ", tree$tip.label)

# 2. Replace "V." (if some names have dot instead of underscore)
tree$tip.label <- gsub("^V\\.", "Vanilla ", tree$tip.label)

# 3. Replace remaining underscores with spaces
tree$tip.label <- gsub("_", " ", tree$tip.label)

# Check a few cleaned labels
head(tree$tip.label, 20)

tree$tip.label

ggtree(tree, layout = "rectangular")+
  geom_tiplab(size = 3, linesize = 0.5, fontface = 3) 

##replacing tip labels
tree$tip.label[tree$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree$tip.label[tree$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree$tip.label[tree$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree$tip.label[tree$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree$tip.label[tree$tip.label == "V_sp_nov_212"] <- "Vanilla sp VEN 212"
tree$tip.label[tree$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree$tip.label[tree$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree$tip.label[tree$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree$tip.label[tree$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree$tip.label[tree$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree$tip.label[tree$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree$tip.label[tree$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree$tip.label[tree$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree$tip.label[tree$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree$tip.label[tree$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree$tip.label[tree$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree$tip.label[tree$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree$tip.label[tree$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree$tip.label[tree$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree$tip.label[tree$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree$tip.label[tree$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree$tip.label[tree$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree$tip.label[tree$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree$tip.label[tree$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree$tip.label[tree$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree$tip.label[tree$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree$tip.label[tree$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree$tip.label[tree$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree$tip.label[tree$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree$tip.label[tree$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree$tip.label[tree$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree$tip.label[tree$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"

ggtree(tree)+
  geom_tiplab(size = 3, linesize = 0.5, fontface = 3) 

ggtree(tree) +
  geom_tiplab(size = 3, linesize = 0.5, fontface = 3) +  # tip labels
  geom_text2(aes(label=node), hjust=-0.3, vjust=-0.3, size=3, color="red") +
  theme_tree2()  # ensures enough space for labels

jpeg("astral_tree_nodes.jpeg",width = 11000,height=8000,res  = 700)
ggtree(tree) +
  geom_tiplab(size = 3, linesize = 0.5, fontface = 3) +  # tip labels
  geom_text2(aes(label=node), hjust=-0.3, vjust=-0.3, size=3, color="red") +
  theme_tree2()  # ensures enough space for labels
dev.off()

ggtree(tree) +
  geom_tiplab(size = 3, linesize = 0.5, fontface = 3) +
  geom_label2(aes(label=node), hjust=-0.1, color="blue", size=2.5)

#####plotting only internal nodes:
library(ggtree)  # must be loaded

# Extract ggtree data
tree_plot <- ggtree(tree)
tree_data <- tree_plot$data

# Plot tree with tip labels
p <- tree_plot +
  geom_tiplab(size = 5, linesize = 0.5, fontface = 3)

# Add internal node numbers
p + geom_label2(
  data = subset(tree_data, !isTip),  # only internal nodes
  aes(x = x, y = y, label = node),
  hjust = -0.1,
  vjust = -0.1,
  size = 3,
  color = "red"
)

jpeg("astral_tree_nodes.jpeg", width = 8000, height = 9000, res = 700)
p + geom_label(
  data = subset(tree_data, !isTip),   # only internal nodes
  aes(x = x, y = y, label = node),
  hjust = -0.1,
  vjust = -0.1,
  size = 2,
  fill = "grey90",      # square color
  color = "black",    # text color
  label.size = 0.3    # border thickness
)
dev.off()

#### make it a cladogram
# Make the cladogram (equal branch lengths, aligned tips)
p <- ggtree(tree, layout = "rectangular", branch.length = "none") +
  geom_tiplab(size = 2.3, align = TRUE,fontface = 3)+  
  coord_cartesian(clip = "off") +
  xlim(0, max(p$data$x) + 8)

# Extract updated data AFTER branch.length = "none"
tree_data <- p$data

# Add node labels in grey boxes at internal nodes
##exporting
jpeg("astral_tree_nodes.jpeg", width = 10000, height = 12000, res = 900)
p + geom_label(
  data = subset(tree_data, !isTip),   # internal nodes only
  aes(x = x, y = y, label = node),
  size = 2.5,
  fill = "grey",
  color = "black",
  label.size = 0.3
)
dev.off()


#################################################
FIGURE_5:::::PHYTOP#########################################
###############################################
rm(list=ls())

#following te tutorial https://github.com/zhangrengang/phytop

##plotting the species tree, the input file is the astral4 tree file generated with the -a command, only one accession per species
#make sure to use the -u 2 annotation

# Load required packages
library(treeio)
library(ggtree)
library(ggimage)  # for nodepie
library(gridExtra)  # for plotting

# Load annotated ASTRAL tree
tree <- read.astral("Vanilla_iqtrees_bs20_astral4_species.trees")
ggtree(tree)

tree@phylo$tip.label<- gsub("_", " ", tree@phylo$tip.label)
tree@phylo$tip.label

# Extract and format quartet support data
QS_data <- data.frame(
  Q1 = as.numeric(tree@data$q1) * 100,
  Q2 = as.numeric(tree@data$q2) * 100,
  Q3 = as.numeric(tree@data$q3) * 100,
  node = tree@data$node
)

tree@data

p <- ggtree(tree, ladderize = TRUE) +
  geom_tiplab(size = 5,linesize = 0.8, fontface = 3)+
  scale_x_continuous(expand = expansion(mult = c(0, 0.4)))  # add 20% extra space to right

# Add pie charts to internal nodes
pies <- nodepie(QS_data, cols = 1:3, color = c(Q1 = "#2886bc", Q2 = "#ff7f26", Q3 = "#3fa746"), outline.colo = "black", outline.size =0.3,alpha = 1)
p_with_pies <- inset(p, pies, width = 0.04, height = 0.04)

# Optional: add Q-score labels
#QS_data$label <- with(QS_data, paste0(round(Q1), "_", round(Q2), "_", round(Q3)))

p_labeled <- p_with_pies %<+% QS_data +
  geom_nodelab(aes(label = label), size = 3, vjust = -0.5)

jpeg("Vanilla_quartet3.jpeg", width = 6000,height=7000,res  = 450)
print(p_labeled)
dev.off()

####running phytop
conda activate phytop
phytop Vanilla_iqtrees_bs20_astral4_species.trees

#make sure to read phytop documentation for interpreting the results specially the ILS and IH indexes

#################################################
FIGURE_6::::PHYLONET#########################################
###############################################
rm(list=ls())

###root the gene trees
#the input tree filesa re those after nw_ed <20
./phyx-1.3.2/src/pxrr -t Vanilla_iqtrees_bs20_labels.trees -g Apostasia_wallichii -o trees.rooted.tre

#extract only the tips of intersted using pxrmt, the input file is the previous rooted tree and a txt file with the tips labels to keep
./phyx-1.3.2/src/pxrmt -t trees.rooted_.tre -f sample.list_I.txt -c -o trees.phylonet.tre

#now lets build the nexus file required by phylonet, you can run this simple script to convert the pxrmt output tree into nexus

nano newick_to_nexus.py

#paste this
#!/usr/bin/env python3

import sys

def convert_to_nexus(input_file, output_file, prefix="t"):
  trees = []
with open(input_file, "r") as infile:
  for i, line in enumerate(infile, start=1):
  line = line.strip()
if not line:
  continue
if not line.endswith(";"):
  line += ";"
trees.append(f"    TREE {prefix}{i} = {line}")

with open(output_file, "w") as out:
  out.write("#NEXUS\n\n")
out.write("BEGIN TREES;\n")
out.write("\n".join(trees))
out.write("\nEND;\n\n")
out.write("BEGIN PHYLONET;\n")
for i in range(7):  # 0 to 6
  out.write(f"    InferNetwork_MPL (all) {i} -x 10 -pl 6 -di network_exon_MPL_output.nex;\n")
out.write("END;\n")

if __name__ == "__main__":
  if len(sys.argv) != 3:
  print("Usage: python newick_to_nexus.py input.tre output.nex")
sys.exit(1)
convert_to_nexus(sys.argv[1], sys.argv[2])

#use it, and modify the output.nex name as you pleased
python newick_to_nexus.py trees.phylonet.tre output.nex

#if you open the nex file in TextEdit youll see this

BEGIN PHYLONET;
InferNetwork_MPL (all) 0 -x 10 -pl 6 -di network_exon_MPL_output.nex;
InferNetwork_MPL (all) 1 -x 10 -pl 6 -di network_exon_MPL_output.nex;
InferNetwork_MPL (all) 2 -x 10 -pl 6 -di network_exon_MPL_output.nex;
InferNetwork_MPL (all) 3 -x 10 -pl 6 -di network_exon_MPL_output.nex;
InferNetwork_MPL (all) 4 -x 10 -pl 6 -di network_exon_MPL_output.nex;
InferNetwork_MPL (all) 5 -x 10 -pl 6 -di network_exon_MPL_output.nex;
InferNetwork_MPL (all) 6 -x 10 -pl 6 -di network_exon_MPL_output.nex;
END;

#see the phylonet for details of this commands https://phylogenomics.rice.edu/html/commands/InferNetwork_MPL.html
#the numbers after (all) are the reticulation events from 0 to 6 in my case, the -x determines the number of runs and -pl the number of processors 
#and -di produce a network to see in dendroscope (this last one is optional)

#download phylonet https://phylogenomics.rice.edu/html/phylonet.html
#and run
mkdir results
java -Xmx12g -jar PhyloNetv3_8_2.jar Vanilla_pruned_phaeantha_2.nex > results/full_run.out 2>&1

#depending of the dataset this woudl take hours, in my case with 10-14 taxa and ~300 gene trees it took aprox 6h using InferNetwork_MPL
#the first part of the command expand the ram allocated to java for running phylonet, in this case to 12GB, modify accordingly

#once you have the output we can run a set of commands to extract the best log prob for every run and R
awk '/Inferred Network #[1-5]/{c=3} c&&c--' full_run.out > all_networks.txt

awk '/Total log/' all_networks.txt \
| sed 's/Total log probability: //g' \
| awk '{printf "%d\t%s\n", int((NR-1)/5), $0}' \
> all_networks_scores.txt 

##now we can plot the values and decide the best network
#before that make sure to add the headers "R" and "log_prob" to the all_networks_scores.txt
data <- read.table("all_networks_scores.txt", header = TRUE)

# Quick check
head(data)

# Scatterplot
plot(data$R, data$log_prob, 
     xlab = "Number of Reticulations (r)", 
     ylab = "Log Probability", 
     main = "Phylogenetic Network Scores",
     pch = 19, col = "black")

# Calculate best log probability per r
best_log <- tapply(data$log_prob, data$R, max)

# Connect the best points with a line
lines(as.numeric(names(best_log)), best_log, col = "red", lwd = 2, type = "b")

# Exporting
jpeg("phylo_network_scores_Run6_r3.jpg", width=3200, height=4000, res=500)
plot(data$R, data$log_prob, 
     xlab="Number of Reticulations (r)", 
     ylab="Log Probability", 
     main="Phylogenetic Network Scores",
     pch=19, col="black")

best_log <- tapply(data$log_prob, data$R, max)

lines(as.numeric(names(best_log)), best_log, col="red", lwd=2, type="b")

dev.off()

#We can now use JULIA for plotting the network
https://solislemuslab.github.io/snaq-tutorial/lecture-notes/set-up.html

julia
using Pkg # to use functions that manage packages
Pkg.add("PhyloNetworks") # to download & install package PhyloNetworks
Pkg.add("SNaQ")
Pkg.add("PhyloTraits")
Pkg.add("PhyloPlots")
Pkg.add("RCall")      # packaage to call R from within julia
Pkg.add("CSV")        # to read from / write to text files, e.g. csv files
Pkg.add("DataFrames") # to create & manipulate data frames
Pkg.add("StatsModels")# for regression formulas
using PhyloNetworks   # may take some time: pre-compiles functions in that package
using PhyloPlots # to visualize networks
using RCall      # to send additional commands to R like this: R"..."

#loading the phylonet tree
net4= readMultiTopology("all_networks.txt",false)

R"pdf"("plot-net_R2.pdf", width=12, height=10);
R"par(mar=c(5, 0, 4, 5))";
plot(net4[11], showgamma=true, arrowlen=0.1, style=:majortree,xlim=(-0.4,22),majorhybridedgecolor="darkblue");
R"dev.off()";

R"pdf"("plot-net_R2v2.pdf", width=12, height=10);
R"par(mar=c(5, 0, 4, 5))";
plot(net4[11], showgamma=true, arrowlen=0.1,xlim=(-0.4,22),majorhybridedgecolor="darkblue");
R"dev.off()";

exit()


###################POLYTOMY TEST
##########################
library(ape)
library(ggtree)
library(ggplot2)
library(tidyverse)

===================
  
  tree2 <- read.tree("Vanilla_iqtrees_bs20_labels_ASTRAL.trees")        # Replace with your file
#tree2 <- read.tree("Vanilla_concat_plastid.trees")        # Replace with your file

tree2$tip.label

tree2$tip.label<- gsub("_", " ", tree2$tip.label)
tree2$tip.label<- gsub("^V ", "Vanilla ", tree2$tip.label)

tree2$tip.label[tree2$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree2$tip.label[tree2$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree2$tip.label[tree2$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree2$tip.label[tree2$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree2$tip.label[tree2$tip.label == "Vanilla sp nov 212"] <- "Vanilla sp VEN 212"
tree2$tip.label[tree2$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree2$tip.label[tree2$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree2$tip.label[tree2$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree2$tip.label[tree2$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree2$tip.label[tree2$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree2$tip.label[tree2$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree2$tip.label[tree2$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree2$tip.label[tree2$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree2$tip.label[tree2$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree2$tip.label[tree2$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree2$tip.label[tree2$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree2$tip.label[tree2$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree2$tip.label[tree2$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree2$tip.label[tree2$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree2$tip.label[tree2$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree2$tip.label[tree2$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree2$tip.label[tree2$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree2$tip.label[tree2$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree2$tip.label[tree2$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree2$tip.label[tree2$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree2$tip.label[tree2$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree2$tip.label[tree2$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree2$tip.label[tree2$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree2$tip.label[tree2$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree2$tip.label[tree2$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree2$tip.label[tree2$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree2$tip.label[tree2$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"
tree2$tip.label[tree2$tip.label == "Vanilla guianensis 240"] <- "Vanilla acuta 240"
tree2$tip.label[tree2$tip.label == "Vanilla guianensis 217"] <- "Vanilla sp 217"
tree2$tip.label[tree2$tip.label == "Vanilla columbiana 163"] <- "Vanilla calyculata 163"


#rooting the tree
rooted_ptd <- root(tree2, outgroup = "Apostasia wallichii", resolve.root = TRUE)

#exporting

jpeg("Vanilla_polytomy_test.jpeg", width = 5000, height = 8000, res = 600)
p <- ggtree(rooted_ptd)
p +
  # Tip labels: italicized species names
  geom_tiplab(aes(label = label),
              fontface = "italic",
              size = 2.5) +          # ← increased size for print clarity
  xlim(0, max(p$data$x) + 6)+
  
  # Internal node labels: p-values (numeric)
  geom_text2(aes(subset = !isTip,
                 label = round(as.numeric(label), 3)),
             hjust = -0.3,
             size = 2,             # ← slightly smaller to avoid overlap
             color = "black")

# optional global text scaling for legends, etc.
dev.off()



####highlightin those p-value>0.05
library(ggtree)
library(ggplot2)

jpeg("Vanilla_polytomy_test.jpeg", width = 5000, height = 8000, res = 600)

p <- ggtree(rooted_ptd)

p +
  # Tip labels: italicized species names
  geom_tiplab(aes(label = label),
              fontface = "italic",
              size = 2.5) +
  xlim(0, max(p$data$x) + 6) +
  
  # Internal node labels: p-values (numeric)
  geom_text2(aes(subset = !isTip,
                 label = round(as.numeric(label), 3),
                 color = as.numeric(label) > 0.05),   # ← condition for coloring
             hjust = -0.3,
             size = 2) +
  
  # Define color scale manually
  scale_color_manual(values = c("black", "red"), 
                     name = "p > 0.05",
                     labels = c("≤ 0.05", "> 0.05")) +
  
  theme(legend.position = "right")

dev.off()

##################concordance factors TREEE!!!

#################################################
FIGURE_4:::CONCORDANCE FACTORS#########################################
################################################
rm(list=ls())

#following iqtree tutorial https://iqtree.github.io/doc/Concordance-Factor

#calculating gCF
iqtree3 -t Vanilla_collapsedBS20_astral4.tree --gcf all_gene_trees.tre --prefix gcf
#-t is the species tree and --gcf all the gene trees

#calculating sCF
iqtree3 -te Vanilla_collapsedBS20_astral4.tree -s output_trimal --scfl 100 --prefix concord -nt AUTO
#-s is my alignments directory, this can take several hours to run
#once i got the astral_tree_ids_with_LPP.tre (see below) I run it again, make sure to chedk the tutorial above to reudce the running time on this one
iqtree3 -te astral_tree_ids_with_LPP.tre -s output_trimal --scfl 100 --prefix concord -nt AUTO -blfix -m ....

library(ape)      # For tree manipulation
library(ggtree)   # For visualization
library(viridis)
library(scales)

#loading the tree
tree <- read.tree("Vanilla_iqtrees_bs20_astral4_alltaxa_u1.trees")
tree$node.label

ntips <- Ntip(tree)
nnodes <- Nnode(tree)

node_ids <- paste0("N", (ntips+1):(ntips+nnodes))
tree$node.label <- paste0(node_ids, "|", tree$node.label)

##tree with node labels
write.tree(tree, "astral_tree_ids_with_LPP.tre")
#I used this tree to run the sCF again (see above)

####################################
###the sCF nodes ID are different than the one on my astral tree, so i had to reoder and match these to correctly plot the graph

tree <- read.tree("astral_tree_ids_with_LPP.tre")
scf <- read.table("concord.cf.stat", header = TRUE, sep = "\t")
head(scf)

# Split the node.label column into ID and LPP
node_info <- do.call(rbind, strsplit(tree$node.label, "\\|"))
node_map <- data.frame(
  NodeID = node_info[,1],
  LPP = as.numeric(node_info[,2]),
  PostOrder = (Ntip(tree)+1):(Ntip(tree)+Nnode(tree))
)

# Remove any LPP part from IQ-TREE labels if present
scf$NodeID <- sapply(strsplit(as.character(scf$Label), "\\|"), `[`, 1)

# Merge sCF with your mapping
scf_mapped <- merge(scf, node_map, by="NodeID", all.x=TRUE)

# Optional: reorder by PostOrder to match tree structure
scf_mapped <- scf_mapped[order(scf_mapped$PostOrder),]

library(ape)
#checking
plot(tree)
nodelabels(text = node_map$NodeID, frame="none", adj=c(1.2,-0.2))


##loading GFC data
gcf_data <- read.table("gcf.cf.stat", header = TRUE, sep = "\t")
#transofrming
# Split Label into two parts: NodeID and LPP
split_label <- do.call(rbind, strsplit(as.character(gcf_data$Label), "\\|"))

# Add as new columns
gcf_data$NodeID <- split_label[,1]
gcf_data$LPP <- as.numeric(split_label[,2])

###loading SFC data
scf_data <- scf_mapped

#transofrming
# Suppose your table is called df
scf_data$NodeID <- gsub("^N", "", scf_data$NodeID)  # Remove leading "N"
scf_data$ID <- scf_data$NodeID                      # Rename NodeID to ID
scf_data$NodeID <- NULL                        # Remove old NodeID column
scf_data$ID_column <- NULL                     # If there is still the old ID column, remove it

# Keep only Node and CF columns
gcf_short <- gcf_data %>% select(ID, gCF)
scf_short <- scf_data %>% select(ID, sCF)

# Merge datasets by Node
cf_data <- merge(gcf_short, scf_short, by = "ID")

library(ggrepel)

head(cf_data)

############plotting my tree with CFs

library(ape)
library(ggtree)
library(dplyr)
library(tidyr)

tree <- read.tree("astral_tree_ids_with_LPP.tre")

tree$tip.label

# 1. Replace prefix "V_" with "Vanilla "
tree$tip.label <- gsub("^V_", "Vanilla ", tree$tip.label)

# 2. Replace "V." (if some names have dot instead of underscore)
tree$tip.label <- gsub("^V\\.", "Vanilla ", tree$tip.label)

# 3. Replace remaining underscores with spaces
tree$tip.label <- gsub("_", " ", tree$tip.label)

# Check a few cleaned labels
head(tree$tip.label, 20)

tree$tip.label

ggtree(tree, layout = "rectangular")+
  geom_tiplab(size = 3, linesize = 0.5, fontface = 3) 

##replacing tip labels
tree$tip.label[tree$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree$tip.label[tree$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree$tip.label[tree$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree$tip.label[tree$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree$tip.label[tree$tip.label == "V_sp_nov_212"] <- "Vanilla sp VEN 212"
tree$tip.label[tree$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree$tip.label[tree$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree$tip.label[tree$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree$tip.label[tree$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree$tip.label[tree$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree$tip.label[tree$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree$tip.label[tree$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree$tip.label[tree$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree$tip.label[tree$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree$tip.label[tree$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree$tip.label[tree$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree$tip.label[tree$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree$tip.label[tree$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree$tip.label[tree$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree$tip.label[tree$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree$tip.label[tree$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree$tip.label[tree$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree$tip.label[tree$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree$tip.label[tree$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree$tip.label[tree$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree$tip.label[tree$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree$tip.label[tree$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree$tip.label[tree$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree$tip.label[tree$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree$tip.label[tree$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree$tip.label[tree$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree$tip.label[tree$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree$tip.label[tree$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree$tip.label[tree$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"

# Extract node IDs and LPP values from the node labels
node_info <- data.frame(
  node = (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode),
  label = tree$node.label
) %>%
  mutate(
    ID = as.numeric(gsub("N(\\d+)\\|.*", "\\1", label)),
    LPP = as.numeric(gsub(".*\\|(.*)", "\\1", label))
  )


cf_annot <- left_join(node_info, cf_data, by = "ID")


head(cf_data)
head(cf_annot)


p <- ggtree(tree) %<+% cf_annot +
  geom_tiplab(size = 3) +  # show tip labels
  geom_text(
    aes(
      label = paste0(
        "\ngCF=", ifelse(is.na(gCF), "", round(gCF, 1)),
        "\nsCF=", ifelse(is.na(sCF), "", round(sCF, 1))
      )
    ),
    hjust = -0.1,
    size = 2.5,
    na.rm = TRUE
  ) 

p

##exporting
jpeg("astral_CFs.jpeg", width = 10000, height = 12000, res = 900)
p <- ggtree(tree) %<+% cf_annot +
  geom_tiplab(size = 3) +  # show tip labels
  geom_text(
    aes(
      label = paste0(
        #"LPP=", ifelse(is.na(LPP), "", round(LPP, 2)),
        "\ngCF=", ifelse(is.na(gCF), "", round(gCF, 1)),
        "\nsCF=", ifelse(is.na(sCF), "", round(sCF, 1))
      )
    ),
    hjust = -0.1,
    size = 2.5,
    na.rm = TRUE
  ) 
p
dev.off()


##another

###this is the order "LPP/gCF/sCF"

jpeg("astral_CFs.jpeg", width = 5000, height = 8000, res = 600)

p <- ggtree(tree,layout = "rectangular", branch.length = "none") %<+% cf_annot +
  geom_tiplab(size = 2.5) +  # tip labels
  xlim(0, max(p$data$x) + 6) +
  geom_text(
    aes(
      label = paste0(
        ifelse(is.na(LPP), "", round(LPP, 2)), " / ",
        ifelse(is.na(gCF), "", round(gCF, 1)), " / ",
        ifelse(is.na(sCF), "", round(sCF, 1))
      )
    ),
    hjust = -0.1,
    size = 2,
    na.rm = TRUE
  )
p
dev.off()

##only CFS no LPP
jpeg("astral_CFs.jpeg", width = 5000, height = 8000, res = 600)
p <- ggtree(tree, layout = "rectangular", branch.length = "none") %<+% cf_annot +
  geom_tiplab(size = 2.5,fontface = "italic") +  # show tip labels
  xlim(0, max(p$data$x) + 6) +
  geom_text(
    aes(
      label = paste0(
        ifelse(is.na(gCF), "", round(gCF, 1)), " / ",
        ifelse(is.na(sCF), "", round(sCF, 1))
      )
    ),
    hjust = -0.1,
    size = 2,
    na.rm = TRUE
  ) 
print(p)
dev.off()


#coloring gcf, scf<30
node_info <- data.frame(
  node = (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode),
  label = tree$node.label
) %>%
  mutate(
    ID = as.numeric(gsub("N(\\d+)\\|.*", "\\1", label)),
    LPP = as.numeric(gsub(".*\\|(.*)", "\\1", label))
  )

# -----------------------
# 2. Merge node info with CF data
# -----------------------
cf_annot <- left_join(node_info, cf_data, by = "ID") %>%
  mutate(
    low_support = ifelse(gCF < 30 | sCF < 30, "low", "high")
  )

# -----------------------
# 3. Plot and save as JPEG
# -----------------------
jpeg("astral_CFs_low.jpeg", width = 5000, height = 8000, res = 600)

p <- ggtree(tree, layout = "rectangular", branch.length = "none") %<+% cf_annot +
  geom_tiplab(size = 2.5, fontface = "italic") +  # show tip labels
  xlim(0, max(p$data$x) + 6) +
  geom_text(
    aes(
      label = paste0(
        ifelse(is.na(gCF), "", round(gCF, 1)), " / ",
        ifelse(is.na(sCF), "", round(sCF, 1))
      ),
      color = low_support
    ),
    hjust = -0.1,
    size = 2,
    na.rm = TRUE
  ) +
  scale_color_manual(values = c("low" = "red", "high" = "black")) +
  guides(color = "none")  # remove legend

print(p)
dev.off()





###########################plotting LPP and QS
library(ape)
library(ggtree)
library(dplyr)
library(tidyr)
library(ggplot2)
library(phangorn)  # for Descendants()
library(treeio)

tree <- read.astral("Vanilla_iqtrees_bs20_astral4_alltaxa_u2.trees")
ggtree(tree)

#editing the tip labels
tree@phylo$tip.label<- gsub("_", " ", tree@phylo$tip.label)
tree@phylo$tip.label <- gsub("^V ", "Vanilla ", tree@phylo$tip.label)

tree@phylo$tip.label

#replacing some of the tip labels
tree@phylo$tip.label[tree@phylo$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree@phylo$tip.label[tree@phylo$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree@phylo$tip.label[tree@phylo$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree@phylo$tip.label[tree@phylo$tip.label == "V_sp_nov_212"] <- "Vanilla sp VEN 212"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree@phylo$tip.label[tree@phylo$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree@phylo$tip.label[tree@phylo$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree@phylo$tip.label[tree@phylo$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree@phylo$tip.label[tree@phylo$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla guianensis 240"] <- "Vanilla acuta 240"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla guianensis 217"] <- "Vanilla sp 217"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla columbiana 163"] <- "Vanilla calyculata 163"

# Base tree plot
p <- ggtree(tree, ladderize = TRUE) +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 3)

# Now add expand_limits based on p$data
p <- p + expand_limits(x = max(p$data$x, na.rm = TRUE) * 1.3)

#exporting a tree with all lp values
jpeg("Vanilla_astral_fullLPP.jpeg", width = 4000, height = 5000, res = 450)
p +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 3) +
  geom_text2(aes(label = round(q1, 2), subset = !isTip),
             hjust = -0.3, size = 2)
dev.off()



# Fortify tree data
tree_data <- p$data

node_labels <- tree_data %>%
  filter(!isTip) %>%  # internal nodes only
  select(node, localPP, q1)


# Merge label_text back into tree_data
cf_annot <- left_join(tree_data, node_labels, by = "node")


jpeg("astral_LPP_QS.jpeg", width = 5000, height = 8000, res = 600)

p <- ggtree(tree,layout = "rectangular", branch.length = "none") %<+% cf_annot +
  geom_tiplab(size=2.5,fontface="italic") +  # tip labels
  xlim(0, max(p$data$x) + 6) +
  geom_text(
    aes(
      label = paste0(
        #ifelse(is.na(LPP), "", round(LPP, 2)), " / ",
        ifelse(is.na(localPP), "", round(localPP, 2)),
        ifelse(is.na(q1), "", round(q1, 2))
      )
    ),
    hjust = -0.1,
    size = 2,
    na.rm = TRUE
  )
p
dev.off()


######################

LPP AN QS_COLORED
#########################


library(ape)
library(ggtree)
library(dplyr)
library(tidyr)
library(ggplot2)
library(phangorn)  # for Descendants()
library(treeio)

tree <- read.astral("Vanilla_iqtrees_bs20_astral4_alltaxa_u2.trees")
ggtree(tree)

#editing the tip labels
tree@phylo$tip.label<- gsub("_", " ", tree@phylo$tip.label)
tree@phylo$tip.label <- gsub("^V ", "Vanilla ", tree@phylo$tip.label)

tree@phylo$tip.label

#replacing some of the tip labels
tree@phylo$tip.label[tree@phylo$tip.label == "Phragmipedium 157"] <- "Phragmipedium warszewiczianum 157"
tree@phylo$tip.label[tree@phylo$tip.label == "Isotria Verticillata 173"] <- "Isotria verticillata 173"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla madagascariensis 192"] <- "Pogonia japonica 192"
tree@phylo$tip.label[tree@phylo$tip.label == "Pogonia japonica 195"] <- "Vanilla madagascariensis 195"
tree@phylo$tip.label[tree@phylo$tip.label == "V_sp_nov_212"] <- "Vanilla sp VEN 212"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-C9 Vanillasp5 80"] <- "Vanilla trigonocarpa 80"
tree@phylo$tip.label[tree@phylo$tip.label == "V.rupicola  244"] <- "Vanilla rupicola 244"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla sp nov 188"] <- "Vanilla hartii 188"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla ruiziana 96"] <- "Vanilla pompona 188"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla javieri 231"] <- "Vanilla appendiculata 231"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla corinneae 22"] <- "Vanilla appendiculata 22"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cf 114"] <- "Vanilla spnov 114"
tree@phylo$tip.label[tree@phylo$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 223"] <- "Vanilla sp 223"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 84"] <- "Vanilla spnov 84"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowynensis 220"] <- "Vanilla spnov 220"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 226"] <- "Vanilla spnov 226"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla kichwa spnov 59"] <- "Vanilla sekut 59"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 159"] <- "Vanilla guianensis 159"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla planifolia 110"] <- "Vanilla guianensis 110"
tree@phylo$tip.label[tree@phylo$tip.label == "V.cribbiana  224"] <- "Vanilla guianensis 224"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla cribbiana 225"] <- "Vanilla weberbaueriana 225"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 100"] <- "Vanilla weberbaueriana 100"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 120"] <- "Vanilla weberbaueriana 120"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 121"] <- "Vanilla weberbaueriana 121"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 54"] <- "Vanilla weberbaueriana 54"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla hostmannii 119"] <- "Vanilla weberbaueriana 119"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla sotoarenasii 136"] <- "Vanilla planifolia 136"
tree@phylo$tip.label[tree@phylo$tip.label == "P2-H3 Vanillasp2 113"] <- "Vanilla planifolia 113"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla inodora 105"] <- "Vanilla planifolia 105"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla karenchristianae 237"] <- "Vanilla karen-christianae 237"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 72"] <- "Vanilla karen-christianae 72"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-H2 Vanillasp4 117"] <- "Vanilla karen-christianae 117"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-A9 Vanillasp3 117"] <- "Vanilla karen-christianae"
tree@phylo$tip.label[tree@phylo$tip.label == "P1-D12 Vanillasp1 113"] <- "Vanilla marowynensis 164"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowynensis 219"] <- "Vanilla marowynensis 219"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla marrowyensis 141"] <- "Vanilla cristato-callosa 141"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla pompona 92"] <- "Vanilla espondae 92"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 128"] <- "Vanilla labellopapillata 128"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla odorata 91"] <- "Vanilla labellopapillata 91"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla affodorata"] <- "Vanilla odorata"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla guianensis 240"] <- "Vanilla acuta 240"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla guianensis 217"] <- "Vanilla sp 217"
tree@phylo$tip.label[tree@phylo$tip.label == "Vanilla columbiana 163"] <- "Vanilla calyculata 163"

# Base tree plot
p <- ggtree(tree, ladderize = TRUE) +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 3)

# Now add expand_limits based on p$data
p <- p + expand_limits(x = max(p$data$x, na.rm = TRUE) * 1.3)

#exporting a tree with all lp values
jpeg("Vanilla_astral_fullLPP.jpeg", width = 4000, height = 5000, res = 450)
p +
  geom_tiplab(size = 2.5, linesize = 0.8, fontface = 3) +
  geom_text2(aes(label = round(q1, 2), subset = !isTip),
             hjust = -0.3, size = 2)
dev.off()



# Fortify tree data
tree_data <- p$data

node_labels <- tree_data %>%
  filter(!isTip) %>%  # internal nodes only
  select(node, localPP, q1)


# Merge label_text back into tree_data
cf_annot <- left_join(tree_data, node_labels, by = "node")


jpeg("astral_LPP_QS.jpeg", width = 5000, height = 8000, res = 600)

p <- ggtree(tree,layout = "rectangular", branch.length = "none") %<+% cf_annot +
  geom_tiplab(size=2.5,fontface="italic") +  # tip labels
  xlim(0, max(p$data$x) + 6) +
  geom_text(
    aes(
      label = paste0(
        #ifelse(is.na(LPP), "", round(LPP, 2)), " / ",
        ifelse(is.na(localPP), "", round(localPP, 2)), " / ",
        ifelse(is.na(q1), "", round(q1, 2))
      )
    ),
    hjust = -0.1,
    size = 2,
    na.rm = TRUE
  )
p
dev.off()


###coloring q1<0.7
jpeg("astral_LPP_QS_colored.jpeg", width = 5000, height = 8000, res = 600)

p <- ggtree(tree, layout = "rectangular", branch.length = "none") %<+% cf_annot +
  geom_tiplab(size = 2.5, fontface = "italic") +  # tip labels
  xlim(0, max(p$data$x) + 6) +
  
  # ---- Node labels (localPP / q1) ----
geom_text(
  aes(
    label = paste0(
      ifelse(is.na(localPP), "", round(localPP, 2)), " / ",
      ifelse(is.na(q1), "", round(q1, 2))
    ),
    color = ifelse(q1 < 0.35, "low", "high")  # color based on q1
  ),
  hjust = -0.1,
  size = 2,
  na.rm = TRUE
) +
  scale_color_manual(values = c("low" = "red", "high" = "black")) +
  theme(legend.position = "none")

print(p)
dev.off()







