# Pipeline-Analysis
## Introduction
The purpose of this pipeline is to perform bioinformatic analysis on a compressed .zip file containing a series of unknown protein-coding sequences to ultimately produce a series of protein-translated open reading frames, ready for downstream BLASTp searches and phylogenetic analysis. Steps in this pipeline include data-processing, data analysis in R (including PCoA, K-means clustering, silhouette analysis, and K-medoid selection), and protein translation in python.

## Methodology
### data pre-processing in Bash
Click here to download the example compressed .zip file. This will contain 100 Fasta files, each of which contains an unknown protein coding DNA sequence : https://github.com/Joseph-Mcerlean/Pipeline-Analysis/blob/main/sequences_by_outlet_01.zip

To download the script for each section, click here: https://github.com/Joseph-Mcerlean/Pipeline-Analysis/blob/main/Data%20preparation%20in%20Bash%20step.md

1-In bash, unzip the file to unpackage its contents, in the form of a directory entitled "sequences_by_outlet". This directory will have eight subdirectories entitled "outlet_0[1-8]", each of which contains our sequences. The original .zip file will still be present, and can be safely removed so that we can work tidily
```
# Extract the contents of the file
unzip sequences_by_outlet.zip

# Remove the original zip file
rm sequences_by_outlet.zip

```
2-To keep track of which outlet each sequence has come from later in the analysis pipeline, move into the directory and add the name of the outlet to each sequence. This code was adapted from: https://stackoverflow.com/questions/54546502/add-name-of-each-directory-to-files-inside-the-corresponding-directory-in-linux
```
# Move into the directory and append the name of the outlet to every file
cd sequences_by_outlet
for p in */*; do [ -f "$p" ] && mv -i "$p" "${p%/*}/${p/\//.}"; done

```
3- To keep all the files in a single place, create a new directory in sequences_by_outlet, and move the files into it. This code was adapted from: https://stackoverflow.com/questions/19880246/move-only-files-recursively-from-multiple-directories-into-one-directory-with-mv
```
# Move the files from each outlet subdirectory into a single working directory, entitled "combined_sequences")

mkdir combined_outlets.dir
cd ..
find sequences_by_outlet -type f -exec mv -nv -t 'sequences_by_outlet/combined_outlets.dir' -- {} +

```
4- Now add the name of the outlet to the FASTA header for each FASTA file in the new directory. Again, this helps us to keep track of where each sequence comes from in later analysis. Code adapted from: https://stackoverflow.com/questions/71588737/how-to-rename-fasta-header-based-on-filename-in-multiple-files
```
# Move into the new sub-directory and add the name of the outlet to the fasta header of each file

cd sequences_by_outlet

cd combined_outlets.dir

for file in ./*.fasta;
do
    name="${file##*/}"
    name="${name%.fasta}"
    sed -i "s/^>.*/&_${name}/" "$file"
done

```
5- In R, we will be performing sequence alignment. To minimize the steps needed to carry that out in R, we will concatenate the files into a single, large, multi-FASTA file.

```
# create a multi-fasta file for downstream sequence alignment in R
cat *.fasta > complete_fasta.1

```
6- For the sake of tidiness, we can remove the original outlet sub-directories
```
#remove the original outlet sub-directories
cd ..
rm -r outlet_01 outlet_02 outlet_03 outlet_04 outlet_05 outlet_06 outlet_07 outlet_08
```
### PCoA, K-means Clustering and K-medoid selection in R

To download the script for this section, click here: https://github.com/Joseph-Mcerlean/Pipeline-Analysis/blob/main/PCoA%2Ck-means%2Csilhouette-analysis%20in%20R-final.Rmd

1- Once this has been done, OPEN R-studio, go to file > open file and select the downloaded markdown. From here, load the libraries. If you do not already have the packages downloaded, each package will start installing itself.

```
# Loading in the libraries

library(ape)
library(Biostrings)
library(cluster)
library(dplyr)
library(ggplot2)
library(muscle)
library(stringr)

```
2- Once this has been done, load in the dataset. Manually move the multi-FASTA file into the file containing your R workspace, to allow for easier access. To read in the DNA sequences in each .FASTA file, we can use the readDNA stringset function from the Biostrings package. Inside the argument, copy in the files pathway. 

```
complete_fasta.1 <- readDNAStringSet("~/Example 1-R workshop/combined_together.fasta")
```

3- Currently, our sequences are unaligned, and so pairwise distances cannot be measured between each sequence accurately. To align our sequences, we can used the muscle function in the Muscle package. 
```
# Performing sequence alignment for downstream PCoA with the muscle package
sequence_alignment <- muscle(complete_fasta.1)
```
4- From here, pairwise distances can be calculated with the ape package, which represent the evolutionary distances between different seuquences. To do so, the aligned sequence file must first be converted from a aligned sequence object to a DNAbin object. For the pairwise distances measurement, we are using the Jukes-Cantor model to account for any unaccounted for substitutions. 

```
# Converting the sequence alignment to the DNAbin format in ape
sequence_bin <- as.DNAbin(as.matrix(sequence_alignment))

# Calculating the pairwise distances between sequences
JC69_dist <- ape::dist.dna(sequence_bin, model = "JC69")
```

5- To then visualize this data within as few dimensions as possible, we can perform principle coordinate analysis. Once this has been accomplished, we will plot the first two axis together, which will account for the majority (86.7%) of the variation in the data. Plotting the third and fourth axis will account for only 16.9%. Each point should also be coloured by the outlet they have been derived from, which will help visualize the similarity or dissimilarity between sequences from different outlets. Plots can be produced with the ggplot2 package.

```
 Performing PCoA by calculating eigenvalues from the pairwise distances, and fitting the results into a dataframe

pcoa_data <- cmdscale(JC69_dist, k = 10,
  eig = TRUE)
pcoa_coordinates <- as.data.frame(pcoa_data$points)
# Plotting the first two PCoA axes, colouring the points by the outlet each sequence was derived from

p1 <- ggplot(pcoa_coordinates, aes(x = PCoA1, y = PCoA2, colour = outlet)) +
  geom_point(size = 3, alpha = 0.3) +
  labs(x = paste0("PcoA1 (", round(variance[1], 1), "%"), y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA: Axes 1 and 2") + theme_classic() 
p1

```
6- To group these sequences together based on genetic similarity, we can then perform K-means clustering, which can be performed with the clusters package. To do so we first extract the data from each PCOA axis, and extract the euclidean distances from them. 
```
#Extract the PCoA axes 
pcoa_extract <- pcoa_coordinates[, paste0("PCoA", 1:10)]
Finding the euclidean distances from the PCoA values
pcoa_Eucdis <- dist(pcoa_extract)

```

7-From here, we can perform silhouette analysis to determine an optimal number of clusters. This involves plotting a series of datasets with between 2-10 clusters. For each cluster, the silhouette width is calculated, a value between -1 to +1 which is a measure of how well fit the data is within its assigned cluster; A mean cluster width is calculated for each simulated dataset, and plotted on a graph. The highest mean silhouette width (i.e. that closest to +1) is selected and then plotted on the PCOA graph, where we can colour each point by the cluster it was assigned to.

```
#Finding the euclidean distances from the PCoA values
pcoa_Eucdis <- dist(pcoa_extract)
# Creating data-sets that have 2-10 clusters to examine how well each clustering solution account for the data
k_values <- 2:10
mean_sillhouette <- numeric(length(k_values))

for (i in seq_along(k_values)) {

  km_test <- kmeans(
    pcoa_extract,
    centers = k_values[i],
    nstart = 25
  )

  sil <- silhouette(km_test$cluster, pcoa_Eucdis)

  mean_sillhouette[i] <- mean(sil[, "sil_width"])
}
#plotting the results 
plot(
  k_values,
  mean_sillhouette,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Mean silhouette width",
  main = "Choosing the Number of Clusters"
)

#Finding the optimal number of clusters, based on the silhouette analysis
optimal_k <- k_values[which.max(mean_sillhouette)]
performing K-means clustering again, this time with the optimal number of clusters selected
set.seed(123)

km_optimal <- kmeans(pcoa_Eucdis, centers = optimal_k,
  nstart = 25)
# Assigning the new clusters to each sequence
pcoa_extract$Clusters <- factor(km_optimal$cluster)
# plotting the PCoA values based on the new cluster assignments
ggplot(pcoa_extract, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "K-means Clustering of Unknown Bacterial Sequences",
    colour = "Cluster"
  ) +
  theme_classic()
```
8- Based on extensive overlap observed between two clusters, four clusters were assigned instead of the optimal 5 clusters

```
#Based on overlap between two clusters, four clusters were assigned instead of 5
pcoa_refined <- pcoa_extract
km_optimal.1 <- kmeans(pcoa_Eucdis, centers = 4,
  nstart = 25)
pcoa_refined$Clusters <- factor(km_optimal.1$cluster)

ggplot(pcoa_refined, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "K-means Clustering of Unknown Bacterial Sequences",
    colour = "Cluster"
  ) +
  theme_classic()
```

9-For our downstream analysis, we want to select representative sequences from each cluster. To do so, we will find the cluster medoid which is the sequence found in the cluster center, which has minimal pairwise distances between every other sequence, therefore making it the most suitable to represent the cluster. To find the medoid, we can use the partition-around-the-medoid function, which is apart of the clusters package. We can then view the output, which will show the sequences that were selected for each cluster.

```
#Selecting representatitve sequences by finding the cluster medoid

pam_result <- pam(JC69_dist, k = 4, diss = TRUE, metric = "euclidean")
pam_result
```
### Protein translation in Python
To download the script for this section, click here: https://github.com/Joseph-Mcerlean/Pipeline-Analysis/blob/main/Protein%20translation%20in%20python.txt

1-Manually find the original .FASTA files for each representative sequence and copy the path into the first line of code, which stores the file into an object, ready for translation

```
#  Loading a representative file for translation
representative_files = [
    "C:\\Users\\josep\\OneDrive\\Documents\\combined_sequences\\outlet_05_seq074.fasta"
```

2- From here, open reading frames are identified for the given DNA sequence and translated into an amino acid sequence. The longest ORF, which is the most likely to encode a real protein, is selected and together with the original sequence header is pasted out in a FASTA file entitled "translated.fas"

```
# For the DNA sequence stored in "sequences", translate each ORF into protein sequences 

for record in sequences:
    dna_seq = record.seq
#Creat an empty object to store the best, or the longest, open reading frame (ORF)
best_orf = ""
best_frame = None
# For each ORF in the DNA sequence, translate them into a protein sequence.
for frame in range(3):
    protein = dna_seq[frame:].translate(to_stop=False)
print("total sequences", len(protein))
fragments = str(protein).split("*")
longest_in_frame = max(fragments, key=len)
# Record the contents of the header in the FASTA file being processed
start = record.description.find("[organism=") + len("[organism=")
end = record.description.find("]", start)
latin_name = record.description[start:end].replace(" ", "_")

# For each translated ORF, select the longest one and store it in "best_orf" along with its corresponding frame in "best_frame"
if len(longest_in_frame) > len(best_orf):
    best_orf = longest_in_frame
    best_frame = frame
best_protein = Seq(best_orf)
aa_record = SeqRecord(
    best_protein,
    id=record.id, name=latin_name, description=record.description, annotations={
        "type": "longest ORF",
        "frame": best_frame}
)
# add the best ORF to aa_sequences and transcribe it to a FASTA file with the original header contents, entitled "translated.fas"
aa_sequences.append(aa_record)
SeqIO.write(aa_sequences, "translated.fas", "fasta")
print("Translated sequences", len(aa_sequences))
```
## Software Pre-requisites
Before the scripts can be run, the following software is required:

### Bash
Git Bash version 2.56.0

### R 
R-Studio version 10.1

Packages: 

ape

Biostrings

cluster

dplyr

ggplot2

muscle

stringr

### Visual Studio Code (Python)

Visual Studio Code version 1.147

Python version 3.15.2

Anaconda

Biopython

## references


### ape

Paradis E, Schliep K (2019). “ape 5.0: an environment
  for modern phylogenetics and evolutionary analyses in
  R.” _Bioinformatics_, *35*, 526-528.
  doi:10.1093/bioinformatics/bty633
  <https://doi.org/10.1093/bioinformatics/bty633>.

### Biostrings
Pagès H, Aboyoun P, Gentleman R, DebRoy S (2026).
  _Biostrings: Efficient manipulation of biological
  strings_. R package version 2.80.2,
  <https://bioconductor.org/packages/Biostrings>.

### cluster
Maechler, M., Rousseeuw, P., Struyf, A., Hubert, M.,
  Hornik, K.(2026).  cluster: Cluster Analysis Basics
  and Extensions. R package version 2.1.8.2.
  
### dplyr
Wickham H, François R, Henry L, Müller K, Vaughan D
  (2026). _dplyr: A Grammar of Data Manipulation_.
  doi:10.32614/CRAN.package.dplyr
  <https://doi.org/10.32614/CRAN.package.dplyr>. R
  package version 1.2.1,
  <https://CRAN.R-project.org/package=dplyr>.

### ggplot2
H. Wickham. ggplot2: Elegant Graphics for Data
  Analysis. Springer-Verlag New York, 2016.

### muscle

Edgar, R.C. (2004) MUSCLE: multiple sequence
  alignment with high accuracy and high throughput.
  Nucleic Acids Res 32:1792-1797.

### stringr
Wickham H (2025). _stringr: Simple, Consistent
  Wrappers for Common String Operations_.
  doi:10.32614/CRAN.package.stringr
  <https://doi.org/10.32614/CRAN.package.stringr>. R
  package version 1.6.0,
  <https://CRAN.R-project.org/package=stringr>.

### Biopython

Chapman B, Chang J: Biopython: Python tools for computational biology. ACM SIGBIO Newslett. 2000, 20: 15-19. 10.1145/360262.360268.
