# rna-charr

These are scripts and information on data preprocessing related to the paper: 

Horta-Lacueva, Q.J.-B., Jónsson, Z.O., Thorholludottir, D.A. V, Hallgrímsson, B. & Kapralova, K.H. (2023) Rapid and biased evolution of canalization during adaptive divergence revealed by dominance in gene expression variability during Arctic charr early development. Communications Biology, 6, 897. https://doi.org/10.1038/s42003-023-05264-5 


## Scripts

DE.R : R script for differential expression analyses of mRNAs

GOscript.R : R script for Gene Onthology analyses

LG.R :  script for identifying the physical location of genes of interest on the charr genome

Phenotype.R : R script for analyses on the jaw lever system

RUdominant.R : R function for estimating dominance in every gene

STAR-align-script.rtf : mRNA sequencing data pre-processing and read alignment

config.txt : config file for miRDeep2

gene_noise_github500_all_genes.csv : output of LCV algorithm, from modified script from Simonovsky et al. (2019) https://github.com/eyalsim/LCV

hybridsCharrDataFrameDagny.csv : total rna samples metadata

miRNA-de.R : R script for miRNA differential expression analysis

nonredundant.miRNA.names.txt : output from CD-IT EST

remove-redundant-miRNA.rtf : removing miRNA with high sequence similarity

samples-group-charr.txt : metadata for LCV algorithm

table-normalized-counts-charr.txt : read counts for LCV estimation algorithm

## Data

STAR-logfiles : Alignment log files
