# 06_filter_genes.R
# Purpose: Identify the genes with total reads across 20 samples equal 0 or less than 10 and filter the cleaned_matrix 
#          table to keep only genes with at least 10 total reads across all 20 samples.
# Input: data/processed/modified_counts.rds
# Output: data/processed/filtered_matrix.rds


# Read the gene expression table
cleaned_matrix <- readRDS("data/processed/modified_counts.rds")

# look for missing values
table(is.na(cleaned_matrix))                                   # no missing values

# Check if any gene has 0 counts or very low counts 
counts_per_gene <- rowSums(cleaned_matrix, na.rm = FALSE)

# number of genes with counts 0                                
table(counts_per_gene == 0)                                    # FALSE  TRUE 
                                                               # 20335  2872 

# 2872 genes have zero counts across samples 


# gene names with 0 counts
# counts_per_gene[counts_per_gene == 0]

# genes with total counts less than 10 across samples 
table(rowSums(cleaned_matrix) < 10)                            # FALSE  TRUE 
                                                               # 18479  4728 


table(duplicated(rownames(cleaned_matrix)))                    # no duplicates

# percentage of genes with zero counts
(sum(counts_per_gene == 0)/nrow(cleaned_matrix))*100           # 12.37558
  
# percentage of genes with counts less than 10
(sum(counts_per_gene < 10)/nrow(cleaned_matrix))*100           # 20.37316


# Filtering: keep genes that have a total of at least 10 reads across all 20 samples
filtered_matrix <- cleaned_matrix[(rowSums(cleaned_matrix) >= 10),]

dim(filtered_matrix)                                           # 18479    20
  
# lowest read for genes in filtered_matrix
min(rowSums(filtered_matrix))                                  # 10

# genes with less than total 10 reads across 20 samples will not provide any valuable information leading to noise in the 
# background. 4,728 − 2,872 = 1,856 genes had between 1 and 9 reads. Moreover, removing the genes with low reads reduce the multiple
# testing burden.

# save the table 
saveRDS(filtered_matrix, "data/processed/filtered_matrix.rds")

# Used filtered_table <- readRDS("data/processed/filtered_matrix.rds") to read the object and 
# identical(filtered_matrix, filtered_table) to check if both the filtered_matrix and filtered_table were same. 
# Result both were identical.





