################################################################################
#  Vanillomics_Hybpiper.R
#
#  Nuclear (Angiosperms353) data-processing and tree-inference pipeline used in:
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
#  OVERVIEW
#  Step-by-step commands used to go from raw Angiosperms353 target-capture
#  reads to nuclear gene trees and species trees. The final nuclear dataset
#  comprises 349 low-copy nuclear genes (Materials and Methods, sections
#  2.3, 2.4 and 2.8 of the article). The plastid (CAPTUS) workflow and the
#  figure code are in a separate file (Vanillomics_Figures.R).
#
# ------------------------------------------------------------------------------
#  CONTENTS (section of this script -> step in the article)
#   [1] Trim Galore      Adapter and quality trimming of raw reads (Q30)
#   [2] HybPiper         Locus assembly with the Mega353 target file; stats;
#                        sequence retrieval; length filter (40%); paralog
#                        removal; removal of poorly recovered samples
#   [3] MAFFT            Per-locus alignment
#   [4] trimAl           Alignment trimming (-automated1)
#   [5] IQ-TREE/RAxML    Maximum-likelihood gene trees; collapsing of
#                        branches with bootstrap <= 20 (Newick Utilities)
#   [6] ASTRAL-IV        Multispecies-coalescent species tree (ASTRAL-III
#                        alternative also shown); renaming codes to taxa
#   [7] AMAS + IQ-TREE   Concatenated nuclear maximum-likelihood tree
#   [8] SortaDate        Selection of the 20 most clock-like genes for BEAST
#
# ------------------------------------------------------------------------------
#  INPUT / OUTPUT
#  Raw reads are deposited in NCBI (see above). The outputs of each step
#  (HybPiper loci, alignments, gene trees, species trees, SortaDate tables)
#  are in Nuclear_data.zip on Dryad, in folders numbered as in the article.
#  Library codes (e.g. OAD01b_L0001) are matched to taxon labels in
#  sample_key.csv.
#
# ------------------------------------------------------------------------------
#  SOFTWARE (installed with Conda on macOS, Intel and Apple-silicon machines)
#  Trim Galore v0.6.4, HybPiper v2.3.3 (Diamond, BWA, SPAdes), MAFFT v7,
#  trimAl v1.2, IQ-TREE 3, RAxML v8.2.13, Newick Utilities, ASTER (ASTRAL-IV),
#  ASTRAL-III v5.7.8, AMAS, Phyx, SortaDate, GNU parallel, Python 3.
#
#  NOTE: Despite the .R extension, this file contains shell (bash/zsh) and
#  Python commands, not R code. Run each command in a terminal, step by step,
#  in the environment indicated. Embedded scripts (Python, bash) must be saved
#  to their own files as described before running them.
################################################################################

Vanilla phylogenomics
Sept. 29, 2025

#############################################################
VANILLA PHYLOGENOMICS
#############################################################

#the following script was used using a macOS machine and Conda
#install conda here https://docs.conda.io/projects/conda/en/stable/user-guide/install/macos.html
#some of the programs might have different installation settings depending of the macos system you have (e.g. M1)
#I've used these in both in Intel and M1 macos and had to troubleshoot the installation for some of them
#refer to the documentation of every program for details of how to deal with this
#In some cases the python version used for some of the programs immght have to be adjust as well


[1]##############_Trim_galore

#Install Trim-galore from github https://github.com/FelixKrueger/TrimGalore
conda install bioconda::trim-galore
#running for a single sample
trim_galore -q 30 --paired OAD01_L0096_1.fastq.gz OAD01_L0096_2.fastq.gz
#running for a set of fastq fles
mkdir trimmed
trim_galore -q 30 -o trimmed --paired *.fastq -j 5
#use -j to set up the number of threads, any value <8 works fine


[2]##############_Hybpiper

#Install hybpiper from github https://github.com/mossmatters/HybPiper
conda create -n hybpiper hybpiper
conda activate hybpiper

########hybpiper_assemble
#for a single sample, modify cpu depending of the threads you have and -t_dna with your target reference file
hybpiper assemble -t_dna mega353.fasta -r *.fq.gz --prefix OAD01_L0096_ --bwa --cov_cutoff 8 --timeout_assemble 500 --timeout_extract_contigs 500 --cpu 10

#creating a name_file.txt file for all my samples
ls *1.fq.gz | sed 's/_R1_val_1.fq.gz//' > namefile.hybpiper.txt

#running hybpiper using parallel
#I've used --diamond here which recover more genes and better lenght values, however is way slower than --bwa,
#I recommend use bwa first and see the stats before going to diamond
#modify --cpu according to your own computer

while read F; do hybpiper assemble -t_dna mega353.fasta -r ${F}* --prefix $F --diamond --cov_cutoff 6 --timeout_assemble 900 --timeout_extract_contigs 900 --cpu 23; done <namefile.hybpiper.txt 

########hybpiper stats
#collecting the stats for every sample
hybpiper stats -t_dna mega353.fasta gene namefile.hybpiper.txt
hybpiper recovery_heatmap seq_lengths.tsv

#######hybpiper_seq
#retrieveing the gene fasta files
hybpiper retrieve_sequences dna -t_dna mega353.fasta --sample_names namefile.hybpiper.txt

######filtering data

######1_filtering by lenght
#by default hybpiper assemble get rid of all below 20%, if you pefer a more specific value ypu can set up that using filter_by_length
#you'll need the files produce by hybpiper stats and hybpiper retrieve_sequences
hybpiper filter_by_length dna --seq_lengths_file seq_lengths.tsv --percent_filter 0.40

######2_filtering out paralogs
#the input file is the directories produce by hybpiper assemble
hybpiper paralog_retriever namefile.hybpiper_reduced_3.txt -t_dna  mega353.fasta

#now, lets filter out all genes flagged as paralogs by hybpiper paralog_retriever,
#lets first produce a txt file with all samples and its paralog genes, the input file is paralog_report.tsv produce by hybpiper paralog_retriever
awk -F'\t' '
BEGIN {OFS="\t"}
NR==1 {
  for (i=2; i<=NF; i++) gene[i]=$i
  next
}
{
  for (i=2; i<=NF; i++) {
    if ($i+0 > 1) {
      print $1, gene[i]
    }
  }
}
' paralog_report.tsv > species_gene_skiplist.tsv

##now create an exclusion tmp file
#this would generate txt files for every gene including the samples that need to be excluded (=paralogs)
mkdir -p filtered_fastas
while read species gene; do
# Build exclusion list per gene
echo "$species" >> "tmp_exclude_${gene}.txt"
done < species_gene_skiplist.tsv

##now lets filter the sequences using a python script, into the filtered_fastas directory, 
#make sure to have the seq files filtered in the previous step (1_filtering by lenght)
#into a directory named hybpiper_seq_all, the script will go though this direct and filtered out all paralogs and paste those into filtered_fasta 

#create the script
nano excluded_all_fastas.py

#paste this code
import os
import shutil

# Paths
input_fasta_dir = "hybpiper_seq_all"
output_dir = "filtered_fastas"

# Create output directory if it doesn't exist
os.makedirs(output_dir, exist_ok=True)

# Loop over all fasta files
for fasta_file in os.listdir(input_fasta_dir):
  if fasta_file.endswith(".FNA"):
  fasta_path = os.path.join(input_fasta_dir, fasta_file)

# Extract number from fasta filename (e.g., 5434)
num = ''.join(filter(str.isdigit, fasta_file))
exclude_file = f"tmp_exclude_{num}.txt"  # in current directory
output_file = os.path.join(output_dir, fasta_file.replace(".FNA", ".filtered.FNA"))

# If exclusion file does not exist or is empty, just copy the fasta
if not os.path.exists(exclude_file) or os.path.getsize(exclude_file) == 0:
  shutil.copy(fasta_path, output_file)
print(f"No exclusions for {fasta_file}, copied to {output_file}")
continue

# Read taxa to exclude
with open(exclude_file) as f:
  exclude_taxa = set(line.strip() for line in f)

# Process FASTA
write_seq = True
with open(fasta_path) as fin, open(output_file, "w") as fout:
  for line in fin:
  if line.startswith(">"):
  header = line[1:].strip()
if any(taxon in header for taxon in exclude_taxa):
  write_seq = False
else:
  write_seq = True
fout.write(line)
else:
  if write_seq:
  fout.write(line)

print(f"Filtered {fasta_file} -> {output_file}")

#run the script
python excluded_all_fastas.py


######3_filtering out poor seq
#Here I filter out all genes with >5 samples, you can directly open files using seaview, TexEdit or geneious
#optional
  #I filter out a set of samples that had unusual positions on my astral tree, which after a close look into the hybpiper stats file had low %coverage per gene
  #I've created this script that goes though all the gene files and delete all selected samples
  #create a excluded_taxa.txt with all sample names that you want to exclude
  #create the script
  nano exclude_poor.sh
  #paste this
  #!/bin/bash
  
  EXCLUDE="excluded_taxa.txt"
  OUTDIR="filtered_fastas"
  
  mkdir -p "$OUTDIR"
  
  for fasta in *.FNA; do
  base=$(basename "$fasta")
  awk -v excl="$EXCLUDE" '
        BEGIN {
            while ((getline < excl) > 0) {
                exclude[$1]=1
            }
        }
        /^>/ {
            header=$0
            # taxon name is first word after ">"
            split(substr($0,2), parts, /[ \t]/)
            name=parts[1]
            keep = !(name in exclude)
        }
        keep { print }
    ' "$fasta" > "$OUTDIR/$base"
  done
  
  #run the script
  chmod +x exclude_poor.sh
  ./exclude_poor.sh
  

[3]##############_alignment

#once you have your filtered gene files, let align them using mafft
#mafft is install as part of hybpiper, so make sure to be on that environment
conda activate hybpiper

mkdir align
parallel 'mafft --maxiterate 1000 --localpair --adjustdirectionaccurately --reorder {} > align/{.}.FNA' ::: *.FNA

##lets doble check that everythin went right, sometimes mafft would produce "_R_" files that mess up the gene tree inference
grep -l "_R_" *.FNA

#if you see any files flagged with this, make sure to get rid of those using TextEdit

[4]##############_alignment trimming
#download trimal https://github.com/inab/trimal/releases/tag/v1.5.0

#you can use a simple script for going thourh all alignments using trimal
mkdir input_fasta
#paste here all the genes alignments
mkdir output_trimal

nano trimal_2.sh

#paste this code:
INPUT_DIR="input_fasta"
OUTPUT_DIR="output_trimal"

# Create output directory if it doesn't exist
mkdir -p $OUTPUT_DIR

# Loop over each .fasta file in the input directory
for file in $INPUT_DIR/*.FNA; do
# Extract the filename without the path
filename=$(basename "$file")

# Specify the output file
output_file="$OUTPUT_DIR/trimmed_$filename"

# Run TrimAl on the file
./trimal -in "$file" -out "$output_file" -automated1

echo "Trimmed $file -> $output_file"
done

#this use the -automated1 feature of trimal which trim the alignments depending of the dataset, you can also modify it for
-resoverlap 0.75 -seqoverlap 0.90 -gt 0.90
#make sure to read the trimal documentation for deciding which one might be better for your dataset

#run the script
chmod +x trimal_2.sh
./trimal_2.sh

[5]##############_gene trees_IQ TREE
#install iqtree
conda install -c bioconda iqtree

#using iqtree
#a simple script will let you run iqtree in severla files at the same time
#the input directory here is called "output_trimal"
nano iqtree_run.sh

#paste this code:
#!/bin/bash

# Directories
INPUT_DIR="output_trimal"
OUTPUT_DIR="iqtree_results"

# Make sure output directory exists
mkdir -p "$OUTPUT_DIR"

# Run IQ-TREE3 on all .fna files in parallel
ls "$INPUT_DIR"/*.FNA | parallel -j 3 '
    filename=$(basename {});
    prefix=${filename%.fna};
    echo "Processing $filename..."
    iqtree3 -s {} -m MFP -B 1000 -T 2 --wbtl -pre '"$OUTPUT_DIR"'/$prefix
'

echo "All analyses completed! Results are in $OUTPUT_DIR/"

#you can modify it as ou pleased, including the -j value for setting up the threads you have for running every single job
#this one below is the iqtree commands we are passing to the script, using --wbtl is optional, and might be usefull if you plan
#later to run Hyde or any other program that need bootstrap trees and branch lenghts (better have it and not need it than need it and not have it)
#make sure to check iqtree3 -h for details on all commands

iqtree3 -s {} -m MFP -B 1000 -T AUTO --wbtl -pre '"$OUTPUT_DIR"'/$prefix

#run the script
chmod +x iqtree_run.sh
./iqtree_run.sh

#depending on your dataset and how many threads and computer you have this might take several hours, running this step into CIPRESS or any CHTC is highly recomeneded to reduce the running time

##optionally you can also run raxml, instead of iqtree if thats the case you can use this command, but you have first to download raxml
parallel ./standard-RAxML-8.2.13/raxmlHPC -f a -m GTRGAMMA -n {.}.tre -s {} -x 4321 -p 4321

#I prefer Iqtree since it selects the best substitution model per gene automatically for me, rather than applying a generalize GTR moddel in RAXML

######Once IQTREE finished it would generated a bunch of files per gene alignment.
#we are insterested in those with the ".treefile" extension, lets extract those into a seprate directory
mkdir iqtree_trees
mv *.treefile iqtree_trees
cd iqtree_trees

#lets merge all into a single tree file
cat *.treefile > Vanilla_iqtree_selected.trees

#collapsing those with bootstrap <20 (recomended for running astral)
  #first install newick utils
conda install bioconda::newick_utils

#if you have a m1 mac and have problems during installation, follow this one:
conda create -n nwxenv_osx64 python=3.10
conda activate nwxenv_osx64
CONDA_SUBDIR=osx-64 conda install -c bioconda newick_utils

##deactivate hybpiper first using “condo deactivate”
nw_ed Vanilla_iqtree_selected.trees 'i & b<=20' o > Vanilla_iqtree_selected_bs20.tree


[6]##############_ASTRAL, species tree

###ASTRALIV (produce a species tree with subsitution units)
  #installing conda install aster
conda install aster

#this will install a set of tools, we would use astralIV here https://github.com/chaoszhang/ASTER/blob/master/tutorial/astral4.md
#check the commands with astral4 -h, -u 1 calculate the lpp values, if you want a more detail annotation you can select -u3
astral4 -i Vanilla_iqtrees_bs20_labels.trees -u 1 --root SRR4343844 -o Vanilla_output.tre

#once you have the species tree, you might want to replace the codes with the actual species names

awk -F',' 'NR==FNR {map[$1]=$2; next} {for (i in map) gsub(i, map[i]); print}' coding_species.txt Vanilla_output.tre >Vanilla_output_labels.tre

#for running this you would need to have a txt file like the one below with two columns, the first one with the codes in this case arbor codes, and in the second one separated by "," the replacing name
#in my case I used the table provided by arbor to construct this txt file

code,ID_species_Sample
OAD01b_L0001,V_cribbiana_49
OAD01b_L0002,V_hartii_71
OAD01b_L0003,V_odorata_86
OAD01b_L0004,V_planifolia_102
OAD01b_L0005,V_pompona_52
OAD01b_L0006,V_karen-christianae_67
OAD01b_L0007,V_insignis_107
OAD01b_L0008,V_andina_60
.......

##you can also have a species tree with a single accession per species, youll have to used the -a command and have a txt mapping file like this one:
V_hartii_71 Vanilla_hartii
V_planifolia_102 Vanilla_planifolia2
V_pompona_52 Vanilla_pompona2
V_insignis_107 Vanilla_insignis
V_andina_60 Vanilla_andina
V_trigonocarpa_61 Vanilla_trigonocarpa
V_helleri_65 Vanilla_helleri
.......

#in this case I already replace the code names for the actual species name into the iqtree file and then use the following command in astral
astral4 -i Vanilla_iqtrees_bs20_labels.trees -u 1 --root Apostasia_wallichii -a species_list_2.txt -o Vanilla_output_label.tre

###ASTRALIII (produce species trees in coalescent units)
https://github.com/smirarab/ASTRAL?tab=readme-ov-file
#If you opt for using astralIII, download the astral jar file and then run
java -jar astral.5.7.8.jar -i Vanilla_collapsedBS20.trees -t 1 -o Vanilla_astral_20bs.trees


[7]##############_concatenated nuclear tree
#following this tutorial https://github.com/marekborowiec/AMAS
python AMAS.py concat -f fasta -d dna -i output_trimal/*.FNA -u fasta -t concatenated.fasta --part-format nexus
#this would create the concat fasta file and the partition required for running iqtree

#running iqtree
iqtree2 -s concatenated.fasta -p partitions.txt -m MFP+MERGE -B 1000 --prefix my_analysis













[8]##############_SORTDATE
#following https://github.com/FePhyFoFum/sortadate?tab=readme-ov-file

#install phyx https://github.com/FePhyFoFum/phyx

##rooting the gene trees
mkdir -p output_trees

for f in iqtree_trees/*.treefile; do
base=$(basename "$f" .tre)
src/pxrr -t "$f" -g SRR4343844 > "output_trees/${base}_pxrr.tre"

##all gene trees witouth the outgroup will be excluded

#using sortDATE
git clone https://github.com/FePhyFoFum/SortaDate.git

python src/get_var_length.py output_trees_rooted --flend .tre --outf var.txt --outg SRR4343844
python src/get_bp_genetrees.py output_trees_rooted  Vanilla_collapsedBS20_astral4.tree --flend .tre --outf bp.txt
python src/combine_results.py var.txt bp.txt --outf comb.txt
python src/get_good_genes.py comb.txt --max 20 --order 1,3,2 --outf gg.txt

#this produce the best 20 genes sorted by 1 (root to tip variaiton=cloclkiness), 3 (bipartition=similar al species tree, topology), and 2(tree lenght=phylogenetic information)

#after this we can filter out the best genes into our trimal_output directory
#use AMAS to concatnated the gene alignments
#run IQTREE (partially) without partition to figure out whats the best subsitution model, which in my case was GTR+F+I+R5



















    
  









