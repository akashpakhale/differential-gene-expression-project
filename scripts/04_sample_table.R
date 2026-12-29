# 04_sample_table.R
# Purpose: Combining the metadata table with the colnames of the cleaned_matrix table for DESeq2.
# input: data/processed/modified_counts.rds
# output: data/processed/combined_sample_table.rds

library(GEOquery)
library(tidyverse)

# load modified matrix counts
cleaned_matrix <- readRDS("data/processed/modified_counts.rds")

# create a character vector from column names of the cleaned_matrix
sample <- colnames(cleaned_matrix)

# turn the vector into a dataframe 
sample_table <- as.data.frame(sample)

# Split the sample at "_"
separated_characters <- strsplit(sample, split="_")
separated_characters                                      # a list

# create character vector to pick patients ids from the separated_characters
IDs <- sapply(separated_characters, `[`, 2)                      # gets the second character
cond <- sapply(separated_characters, `[`, 3)                     # gets the last character 

# create columns containing sample ids and condition separately
sample_table$patient_id <- IDs
sample_table$condition <- cond


# Set rownames 
rownames(sample_table) <- sample_table$sample


sample_table <- sample_table %>% select(-sample)


# Check if the columns match 
table(colnames(cleaned_matrix) == rownames(sample_table))

# Check the class of columns
str(sample_table$patient_id)                       # character
is.factor(sample_table$patient_id)                 # FALSE

str(sample_table$condition)                        # character
is.factor(sample_table$condition)                  # FALSE


# Convert patient_id and condition to factor as we need them to define levels

sample_table$condition <- factor(sample_table$condition, levels = c("N", "T"), labels = c("ADJ_Non_Tumor", "Tumor"))
sample_table$patient_id <- factor(sample_table$patient_id)

levels(sample_table$condition)                    # "ADJ_Non_Tumor"        "Tumor"
# ADJ_Non_Tumor becomes the reference

levels(sample_table$patient_id)


# Check 
str(sample_table)


# Load the gse 
gse <- getGEO("GSE202853", GSEMatrix = TRUE, destdir = "data")

# load series 
eset1 <- gse[[1]]
eset2 <- gse[[2]]

# load metadata
pheno_GPL11154 <- pData(eset1)
pheno_GPL21290 <- pData(eset2)

# retrieve title and platform_id columns
GPL11154_pheno_table <- pheno_GPL11154 %>% select("title", "platform_id")

GPL21290_pheno_table <- pheno_GPL21290 %>% select("title", "platform_id")

# combining the tables 
combined_table <- rbind(GPL11154_pheno_table, GPL21290_pheno_table)

# check 
dim(combined_table)                                                           # 20  2
table(combined_table$platform_id)                                             # GPL11154 GPL21290 
                                                                              #       16        4 


# Add platform column to the sample_table
sample_table$platform <- combined_table$platform_id[match(rownames(sample_table), combined_table$title)]

# convert platform column to factor
sample_table$platform <- factor(sample_table$platform)

# First match the tables with title column of combined table to rownames of sample_table, then take the platform_id 
# from combined table which is matched and add to the sample_table creating a new column platform.

# Additional checks
sample_table
str(sample_table)
levels(sample_table$condition)
table(sample_table$platform, sample_table$condition)
table(rownames(sample_table) == colnames(cleaned_matrix))        # All 20 TRUE


# save the table (sample_table is saved for further use in performing DESeq2)
saveRDS(sample_table, file="data/processed/combined_sample_table.rds")

# sample_table was built by combining the colnames of cleaned_matrix with the platform_id column of pheno_GPL11154 and 
# pheno_GPL21290 table, where the title column was first matched with the colnames of the cleaned_matrix.

# Used combined_sample_table <- readRDS("data/processed/combined_sample_table.rds") to read the object and 
# identical(combined_sample_table, sample_table) to check if both the combined_sample_table and the sample_table were same. 
# Result both were identical.
