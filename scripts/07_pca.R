# 07_pca.R
# Purpose: Performing PCA to check what separates the samples (condition or platform)
# Input: data/processed/filtered_matrix.rds and data/processed/combined_sample_table.rds
# Output: figures/pca_screeplot.png and figures/pca_plot.png

library(tidyverse)
library(ggplot2)

# Load the tables 
combined_sample_table <- readRDS("data/processed/combined_sample_table.rds")
filtered_matrix <- readRDS("data/processed/filtered_matrix.rds")

# Check if the colnames of filtered_matrix match to rownames of combined_sample_table 
table(colnames(filtered_matrix) == rownames(combined_sample_table))                        # matches


# compute the CPM
filtered_cpm <- sweep(filtered_matrix, 2, colSums(filtered_matrix), "/") *1000000

# perform log transformation 
log_cpm <- log2(filtered_cpm + 1)                       # +1 to handle 0, because log2(0) is undefined

dim(log_cpm)                                            # 18479    20
min(log_cpm)                                            # 0


# Perform pca 
pca <- prcomp(t(log_cpm), center = TRUE, scale. = FALSE)

# pca needs samples as row and genes as columns, so transpose is performed here.
# Centre each gene (subtract its mean across samples) so the PCA reflects differences between samples, 
# not overall expression level.
# Do not scale: the values are all log-CPM (same unit), and scaling would give noisy, 
# low-expressed genes the same weight as strongly varying genes.

# looking at the components 
summary(pca)


# Create a scree plot to see how much variance each PC accounts for. And save it.
pca.var <- pca$sdev^2                                                 # variance is the square of standard deviation of PCs. 

pca.var.per <- round(pca.var/sum(pca.var)*100, 1)

png("figures/pca_screeplot.png", width = 6, height = 4, units = "in", res = 300)
barplot(pca.var.per, main = "Scree Plot", xlab = "Principal Component",
        ylab = "Variation explained in %", names.arg = colnames(pca$x))
dev.off()


# Check if the rownames of the pca$x are same as combined_sample_table

table(rownames(pca$x) == rownames(combined_sample_table))                 # TRUE

first_2_pcs <- pca$x[,c("PC1", "PC2")]


# combine the tables 
combined_dataframe <- cbind(combined_sample_table, first_2_pcs)


# str(combined_dataframe)


# Plot PC1 against PC2 
pca_plot <- combined_dataframe %>%
               ggplot(aes(x = PC1, y = PC2, group = patient_id))+
               geom_point(aes(color = condition, shape = platform), size = 4, alpha = 0.5)+
               labs(x= paste0("Principal Component 1", " ","(", pca.var.per[1],"%",")"), 
                    y = paste0("Principal Component 2", " ", "(", pca.var.per[2],"%",")"),
                    title = "PCA of log2-CPM")+
               geom_line() +
               theme_bw()


# save the plot 
ggsave("figures/pca_plot.png", 
       plot = pca_plot,
       width = 6, 
       height = 4,
       dpi = 300)


# PCA conclusion (log2-CPM, PC1 vs PC2):
# PC2 (20.7%) accounts for the differences between samples based largely (not completely) on the condition of the
# patients, where 6 tumor samples clearly separate from the adjacent non-tumor samples. However, not all tumor
# samples separate from the adjacent non-tumor samples (4 tumors overlap with them). Additionally, in 8 out of 10
# patients the tumor sample sits higher on the y-axis (PC2) than its corresponding adjacent non-tumor sample.
# PC1 (26.6%) does not separate tumor from adjacent non-tumor samples. What drives PC1 is not yet identified.
# The shape of the point shows the sequencing platforms used for the sample. There is no obvious separation by
# platform on PC1 and PC2, which suggests no major sequencing bias caused by the different platforms. However, only
# 4 samples were sequenced on GPL21290, so a small platform effect cannot be excluded.






