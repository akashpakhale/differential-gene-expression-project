# Differential gene expression in Hepatocellular carcinoma (tumor tissue vs adjacent non-tumor liver tissue)

Identifying differentially expressed genes in paired samples from 10 patients.
The data set is GSE202853, where 10 patients contribute tumor and adjacent non-tumor tissue, total 20 samples, profiled by
RNA-seq.

## Data

- Dataset: GEO (Gene Expression Omnibus), accession number: [GSE202853](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202853), Human liver samples.

- Study Design: Paired tumor and adjacent non-tumor samples from 10 patients were sequenced using
two sequencing platforms. GPL11154 is Illumina HiSeq 2000 (16 samples) and GPL21290 is Illumina HiSeq 3000 (4 samples, patients 77 and 122). The batch effect was checked, and there was no obvious platform separation on PC1 and PC2.

- The gene counts file used was GSE202853_allSample_RSEM_genes_ExpReadCount.txt.gz, which is
RSEM expected counts per gene (estimates derived from the reads, not whole numbers)

- Citations: Zheng et al. 2022, Int J Cancer (PMID 35657344), "Integrin alpha 6 is upregulated and drives hepatocellular carcinoma progression through integrin α6β4 complex", and Torrez et al. 2024, Sci Rep (PMID 38830975), "STEAP2 promotes hepatocellular carcinoma progression via increased copper levels and stress-activated MAP kinase activity"

## Scripts 

- `01_download_data.R`: Download and save GEO data (GSE202853) from GEO.
- `02_load_and_check.R`: Load and check the counts table and modify it for DESeq2 analysis.
- `03_check_sample_labels.R`: Analyze the metadata and resolve the conflict between labels in metadata.
- `04_sample_table.R`: Combine the metadata table with the colnames of the counts table for DESeq2.
- `05_qc.R`: Analyze sequencing depth and check differences between samples by condition (tumor, adjacent non-tumor), and 2 platforms used.
- `06_filter_genes.R`: Identify the genes and filter the counts table to keep only genes with at least 10 total reads across all 20 samples.
- `07_pca.R`: Perform PCA to check what separates the samples (condition or platform), save PCA and Scree plots to figures/.

## Quality control

To verify the incorrect labels, counts per million (CPM) was performed. Library sizes were used to account for the sequencing depth of the samples. The library size ranged from about 18.0 to 37.0 million counts. Sequencing depth was similar between tumor and adjacent non-tumor samples (mean about 26.0 and 24.0 million), while samples from platform GPL21290 had about 1.34 times the mean library size of GPL11154 samples (only 4 samples were sequenced on GPL21290).

Genes with at least 10 total reads across all 20 samples were kept for further analysis to reduce the noise. This removed 4,728 genes and kept 18,479.

PCA was performed to explore what separates the samples. The scree plot shows the percentage of variance explained by each principal component.

![Scree plot](figures/pca_screeplot.png)

The PCA plot shows the differences between samples based on PC1 (26.6%) and PC2 (20.7%). PC2 separates 6 of the 10 tumor samples clearly from the adjacent non-tumor samples, and in 8 of 10 patients the tumor sample sits higher on PC2 than its own adjacent non-tumor sample. PC1 does not separate tumor from adjacent non-tumor samples, and what drives it is not yet identified. There is no obvious separation by sequencing platform on PC1 and PC2.

![PCA plot of PC1 against PC2](figures/pca_plot.png)

## Notes and limitations

- **Sample labels conflict.** The analysis of metadata showed that the tumor and normal labels in the columns `tissue:ch1`, `characteristics_ch1` and `source_name_ch1` were inconsistent with the
suffix of the `title` column (`_N`/`_T`). The labels in those three columns seemed to be swapped. Therefore, the Counts Per Million (CPM) was calculated
for all samples to verify the expression of some known genes. The results showed that 4 out of 6 genes (`TOP2A`, `MKI67`, `GPC3` and `ALB`) were mostly consistent
with their expected expression levels between tumor and adjacent non-tumor samples (from general knowledge), while `AFP` was uninformative and `CYP2E1` gave mixed results. Moreover, the authors reported
the expression of ITGA6 to be 3.5 fold higher in tumor samples in the same study. So, its expression was checked and the
expression of ITGA6 was indeed higher in tumor (mean ratio about 4.5; range in patients: 1.3-fold to 14.7-fold). This supports
that the `title` suffix has the correct labels and that there may have been an error in those three columns, where the labels
(tumor and normal) may have been swapped. **This analysis therefore uses the title suffix: `_T` = tumor and `_N` = adjacent non-tumor.**

- **Rounded counts.** The RSEM expected counts are fractional estimates, so they were rounded to whole numbers, as DESeq2 requires. This slightly changes the data.


## How to reproduce

1. Clone the repository and open `differential-gene-expression-project.Rproj` in RStudio (developed with R 4.5.2). Opening the project from its folder keeps all file paths correct.
2. Restore the package versions with `renv::restore()`.
3. Run the scripts in `scripts/` in order, from `01` to `07`. Script `01` downloads the data into `data/`, which is not stored in the repository. Intermediate results are saved to `data/processed/` and figures to `figures/`.







