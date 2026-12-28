# 02_load_and_check.R
# Purpose: load and check the counts table and modify it for DESeq2 analysis.
# input: data/GSE202853/GSE202853_allSample_RSEM_genes_ExpReadCount.txt.gz
# output: data/processed/modified_counts.rds


library(tidyverse)
library(dplyr)

# used readLines("data/GSE202853/GSE202853_allSample_RSEM_genes_ExpReadCount.txt.gz") to check the file before 
# loading.

# reads the tab separated text file as a data frame
counts <- read.delim("data/GSE202853/GSE202853_allSample_RSEM_genes_ExpReadCount.txt.gz")

# number of rows and columns 
dim(counts)

# first 6 rows 
head(counts)

# check if there are any repeating genes
table(duplicated(counts$gene_symbol))             # no duplicates found 

# assign gene_symbol as rowname 
rownames(counts) <- counts$gene_symbol

# remove the gene_symbol column 
counts <- select(counts, -gene_symbol)

head(counts)
dim(counts)               # 23207    20 


# DESeq2 needs whole numbers as counts of the reads, so round them to the whole number

counts <- round(counts, digits = 0)

# convert the counts table to matrix 

counts <- as.matrix(counts)

class(counts)
dim(counts)


# missing values check
table(is.na(counts))                             # no missing values 

# range of the numbers in counts
range(counts)                                    # 0 3420010


# check if all values are rounded 
table(counts == round(counts, digits = 0))      # all are whole numbers


# create new directory to save the modified counts table 
dir.create("data/processed", showWarnings = TRUE, recursive = FALSE)

# save the modified counts table in the directory created 
saveRDS(counts, file="data/processed/modified_counts.rds")

# saveRDS() save the file as R format and keep the table exactly as the matrix without changing it.
# Also compresses it so reloading is faster. the object can be later read with readRDS().

# Used saved_counts <- readRDS("data/processed/modified_counts.rds") to read the object and 
# identical(saved_counts, counts) to check if both the counts and the saved_counts were same. 
# Result both were identical.