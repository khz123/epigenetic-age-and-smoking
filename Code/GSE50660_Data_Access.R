## Install Packages from Bioconductor

# Load necessary libraries
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("GEOquery")

## Load the GEOquery package
library(GEOquery)

## The below function will access the data associated with GSE50660:
## first create an indicator label for your data
geo_accession <- "GSE50660" 
gset <- getGEO(geo_accession, GSEMatrix = TRUE, AnnotGPL = TRUE)

# Extract the DNA methylation data
methy <- exprs(gset[[1]])

# Extract the phenotype data
pheno <- pData(gset[[1]])

# Extract the annotation data
annot  <- fData(gset[[1]])

# Explore the dimensions of the methylation data
dim(methy)
# Look at the first few rows and columns of methylation data
methy[1:10,1:10]

# Explore the dimensions of the phenotypic data
dim(pheno)
# Look at the first few rows and columns of phenotypic data
pheno[1:10,1:10]

# Explore the dimensions of the annotation data
dim(annot)
# Look at the first few rows and columns of annotation data
annot[1:10,1:10]


## Check to make sure your different objects are aligned with each other

# Rows of pheno should match columns of methy
table(ifelse(rownames(pheno)==colnames(methy),"Match","-Check-")) 
# should get 464

# Rows of methy should match rows of annot
table(ifelse(rownames(methy)==rownames(annot),"Match","-Check-")) 
## Should get 482739

## Save a single RData file with everything
here::i_am("FinalProject/Code/GSE50660_Data_Access.R")
save(annot, methy, pheno, gset, 
     file = here::here("FinalProject/Data/GSE50660_Processed.RData")) 
