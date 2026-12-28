# 01_download_data.R
# Purpose: Download and save GEO data (GSE202853) from GEO.
# input: Data is from GEO website
# output: differential-gene-expression-project/data/GSE202853/GSE2902853_allSample_RSEM_genes_ExpReadCount.tst.gz

library(GEOquery)

gse <- getGEO("GSE202853", GSEMatrix = TRUE, destdir = "data")  # destdir defines the destination directory


# Here the assay count is 0, which means the expression data needs to be downloaded separately.

getGEOSuppFiles("GSE202853", baseDir = "data", filter_regex = "GSE202853_allSample_RSEM_genes_ExpReadCount.txt.gz")

# baseDir is where the file get saved, and the file we got is from the GEO website.


