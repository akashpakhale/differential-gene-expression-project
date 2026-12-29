# 05_qc.R
# Purpose: Analyze sequencing depth and check differences between samples by condition (tumor, adjacent non-tumor), and 2 platforms used.
# Input: data/processed/modified_counts.rds and data/processed/combined_sample_table.rds.
# Output: none


# Read the gene expression table
cleaned_matrix <- readRDS("data/processed/modified_counts.rds")

# Read the combined sample table 
combined_sample_table <- readRDS("data/processed/combined_sample_table.rds")


# First check 
table(colnames(cleaned_matrix) == rownames(combined_sample_table))

# Counting the library size of each sample (sample's total counts)
sample_labsize <- colSums(cleaned_matrix)/1000000

round(sample_labsize, 1)
min(sample_labsize)                                               #  17.98833
max(sample_labsize)                                               #  37.00124
max(sample_labsize)/min(sample_labsize)                           #  2.056958
  
# library size ranges from 18.0 to 37.0 million, (doesn't look like there are any outliers)

# Calculate the CPM (counts per million)
cpm <- sweep(cleaned_matrix, 2, colSums(cleaned_matrix), "/") *1000000                # 2 accounts for column and colSums(cleaned_matrix) gives a total per column (sample). So, a column is divided (/) by its colSum

# CPM (counts per million): divide each sample's counts by its own column total, 
# then scale to one million, so samples sequenced at different depths can be compared.


# Compare mean library size per condition and per platform, to check that sequencing depth is not confounded with the 
# tumor vs non-tumor comparison or with the platform. This is done to check sequencing depth bias both by condition and the platforms used. 

# library size per condition (raw counts)
round(tapply(colSums(cleaned_matrix), combined_sample_table$condition, mean), 1)              # ADJ_Non_Tumor         Tumor 
                                                                                              #      23952486      25980225 

# library size per platform  (raw counts)
round(tapply(colSums(cleaned_matrix), combined_sample_table$platform, mean), 1)               # GPL11154 GPL21290 
                                                                                              # 23375536 31329632 

# Depth is balanced between tumor and non-tumor. The platform difference (GPL21290 mean library size is about 1.34 times that of GPL11154) 
# is large and noted, and it will be analysed again in the PCA. DESeq2's normalisation handles depth differences between samples.
# only 4 samples were sequenced using GPL21290 and the remaining using GPL11154; patient 77 holds the two highest library sizes 
# (35.0 and 37.0 million), so a platform effect can't be separated from that patient here.




