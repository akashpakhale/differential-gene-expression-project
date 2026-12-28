# Differential gene expression in Hepatocellular carcinoma (tumor tissue vs adjacent non-tumor liver tissue)

Identifying differentially expressed genes in paired samples from 10 patients.
The data set is GSE202853, where 10 patients contribute tumor and adjacent non-tumor tissue, total 20 samples, profiled by
RNA-seq.

## Data

- Dataset: GEO (Gene Expression Omnibus), accession number: [GSE202853](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202853), Human liver samples.

- Study Design: Paired tumor and adjacent non-tumor samples from 10 patients were sequenced using
two sequencing platforms. GPL11154 is Illumina HiSeq 2000 (16 samples) and GPL21290 is Illumina HiSeq 3000 (4 samples, patients 77 and 122). The platform difference is a possible batch effect, which will be checked with PCA.

- The gene counts file used was GSE202853_allSample_RSEM_genes_ExpReadCount.txt.gz, which is
RSEM expected counts per gene (estimates derived from the reads, not whole numbers)

- Citations: Zheng et al. 2022, Int J Cancer (PMID 35657344), "Integrin alpha 6 is upregulated and drives hepatocellular carcinoma progression through integrin α6β4 complex", and Torres et al. 2024, Sci Rep (PMID 38830975)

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










