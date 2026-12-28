# 03_check_sample_labels.R
# Purpose: Analyse the metadata associated with the expression data (cleaned_matrix) and resolve the conflict
#          between labels in metadata.
# input: the GEO metadata in data/ and data/processed/modified_counts.rds
# output: none

library(GEOquery)
library(dplyr)

gse <- getGEO("GSE202853", GSEMatrix = TRUE, destdir = "data")

# gives the two series of data
names(gse)

# there are two series of data (first one) 
eset1 <- gse[[1]]

# metadata associated with the platform id GPL11154 (16 samples)
pheno_GPL11154 <- pData(eset1)

# inspect the metadata 
head(pheno_GPL11154)
dim(pheno_GPL11154)                 # 16 41

colnames(pheno_GPL11154)
# Viewed the table using View(pheno_GPL11154)

# there are two series of data (second one)
eset2 <- gse[[2]]

# metadata associated with the platform id GPL21290 (4 samples)
pheno_GPL21290 <- pData(eset2)

# inspect the metadata
head(pheno_GPL21290)
dim(pheno_GPL21290)                # 4 41

colnames(pheno_GPL21290)

# inspect specific columns
pheno_GPL11154 %>% select("title", "geo_accession", "tissue:ch1", "gender:ch1", "platform_id", "instrument_model")

pheno_GPL21290 %>% select("title", "geo_accession", "tissue:ch1", "gender:ch1", "platform_id", "instrument_model")

# The title suffix says _N = normal and _T = tumour, but GEO's tissue:ch1 column says the opposite (_N = hepatocellular carcinoma, _T = normal liver).
# Test: compare CPM of known liver-cancer marker genes between the _N and _T samples to decide which labelling is correct.

# load modified counts 
cleaned_matrix <- readRDS("data/processed/modified_counts.rds")

# performing CPM 
cpm <- sweep(cleaned_matrix, 2, colSums(cleaned_matrix), "/") *1000000  

# CPM (counts per million): divide each sample's counts by its own column total, 
# then scale to one million, so samples sequenced at different depths can be compared.

cpm[c("TOP2A",  "MKI67",  "GPC3",  "AFP",  "ALB",  "CYP2E1"),]

# From general knowledge expression of TOP2A, MKI67, GPC3 and AFP genes expression should be higher in tumor
# samples which is mostly consistent with slight exceptions except AFP, and ALB and CYP2E1 genes expression should be lower, which
# is true for ALB but not CYP2E1 as it gives mixed results.

pheno_GPL11154 %>% select("title", "geo_accession", "tissue:ch1", "characteristics_ch1", "gender:ch1", "source_name_ch1")
pheno_GPL21290 %>% select("title", "geo_accession", "tissue:ch1", "characteristics_ch1", "gender:ch1", "source_name_ch1")

# Author claims around 3.5 fold increase in ITGA6 in tumor.
cpm["ITGA6",]       

# ITGA6 CPM values, one per sample
itga6 <- cpm["ITGA6", ]

# split by the suffix of the sample name
itga6_N <- itga6[endsWith(names(itga6), "_N")]
itga6_T <- itga6[endsWith(names(itga6), "_T")]

mean(itga6_N)                                      # 33.55961
mean(itga6_T)                                      # 151.3528
mean(itga6_T) / mean(itga6_N)                      # 4.509969

# based on the results authors claim is correct that expression of ITGA6 increase in tumor (per-patient range: about 1.3-fold to 14.7-fold) but the
# expression does not always increase 3.5 folds in all samples. 

# Therefore, title column seems to be consistent with the biology, however the other columns seems to 
# have their labels swapped.