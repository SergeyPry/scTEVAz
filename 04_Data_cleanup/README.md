# single-cell Tissue Expression Values Aggregator in zebrafish - scTEVAz

## Data and gene filtering

### Detection of unreadable files, removal of very small files

To perform quality control on the summarized data, we first tested whether each data file can be read and if the resulting data frame contains at least 2 data points. Please check the script for details: [check_reading_and_dims.R](https://github.com/SergeyPry/scTEVAz/tree/main/04_Data_cleanup/check_reading_and_dims.R). After this script has finished running, the successfully filtered files were copied to their respective folders after removing the original files.

### Updating of the available gene catalog for each dataset

Since the above procedure reduces the number of genes whose pattern of tissue expression can be visualized by this tool, it is necessary to update the file, from which the set of available genes is derived. We use the following algorithm to achieve this goal:

1. Read filenames from both count-sums and cell-counts folders.
2. Extract processed gene names from both and make a union from both of them.
3. Subset the gene mapping data frame to this union of processed genes.
4. Store this gene mapping data frame for future use.

The script [extract_subset_names.R](https://github.com/SergeyPry/scTEVAz/tree/main/04_Data_cleanup/extract_subset_names.R) implements this algorithm for one of the ZCL datasets. For all other datasets, the code is identical except for the filenames of the gene tables. The resulting updated data frames were used in the app.

### Generating the data frames for all and filtered-out genes
The data frames for **all genes** were generated from compiled count-sum data used to estimate size factors. The **filtered-out genes** were a set difference between all genes and genes in the updated gene map. The following script computes and stores these filtered-out genes in separate files: [filtered_genes_dfs.R](https://github.com/SergeyPry/scTEVAz/tree/main/04_Data_cleanup/filtered_genes_dfs.R)