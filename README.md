# single-cell Tissue Expression Values Aggregator in zebrafish - scTEVAz

Multiple single-cell RNA sequencing (scRNAseq) atlases have been published for zebrafish and many other animal model species. Each such project has their own software tools, websites and interfaces to help make sense of the data. However, many of the visualizations for individual gene expression profiles are not very informative and concise enough to inform the researchers using these tools. Different atlases also understandably did not make their visualizations mutually consistent. Plots for quantitative expression comparisons across different classified cell types are also seriously lacking in many of these atlas projects.

Given these current limitations, we used three zebrafish scRNAseq datasets in a project to allow visualizing normalized expression values for all detectable genes in each dataset or gene-positive cell numbers across the tissues or cell types identified in that dataset. This allows cross-referencing information from different stages of development and adulthood across multiple datasets to obtain highly informative and reliable insights into tissue/lineage or expression patterns of genes, for which little experimental expression pattern evidence exists. However, these expression pattern plots should not be understood as the ultimate truth due to potential limitations of scRNAseq but rather as the guiding light for further experimental work.

## Description
The website that was developed in this project is available online: [scTEVAz](https://singlecellfish.shinyapps.io/scTEVAz/). The app has also been deposited on Zenodo: 

<a href="https://doi.org/10.5281/zenodo.24755475"><img src="https://zenodo.org/badge/github/1140289340.svg" alt="DOI"></a>

### Principle, structure and usage of single-cell Tissue Expression Value Aggregator for zebrafish (scTEVAz)
In developing scTEVAz, the main motivation was to use existing scRNA-seq datasets to visualize expression of multiple unstudied genes we were working on. The existing tools from the respective atlases were somewhat helpful but were not customizable and inconsistent between different atlases. This limitation led us to develop this tool to provide an easy access to valuable aggregated expression data derived from all available zebrafish scRNA-seq datasets. Integrating these datasets creates a more comprehensive overview since Daniocell, ZCL and Zebrahub provide different stages, cell types and levels of data aggregation.

![scTEVAz workflow](scTEVAz_workflow.png)

scTEVAz Workflow
An overview of the inputs for scTEVAz and its workflow. The program has the indicated on the figure inputs and options. It is essential to first choose the dataset. Dataset choice:

* Daniocell
* Zebrafish Cell Landscape
* Zebrahub

The user then needs to choose which Gene Symbol to focus on (**Please input gene symbol**) by pasting or typing the gene symbol. The field will automatically provide the most suitable options.

Grouping Method for Faceting in the plot (**Choose how to group the data:**) is a fundamental choice for this workflow and has the following options:
 * By tissue or lineage
 * By stage

Tissue Type (**Filter by tissue:**) and Developmental Stage (**Filter by stage:**) tickboxes do not need to be modified initially, but after the first run they can be narrowed down to the most relevant ones. For ZCL data, there is a choice between lineages or cell types.

The Data Type option (**Choose the type of data**) has the following options:
* Sum of normalized read counts
* Normalized cell counts

To facilitate visualization of values at different orders of magnitude, Y-axis scale option (**Choose the y-axis scale:**) has two choices:
* Linear
* Square root

The Sort Data option (**Choose how to sort the data:**) indicates whether to sort the tissue, lineages or cell types by the sum of all values for all stages or alphabetically:
* Sum of values
* Alphabetical

The data for the given combination of inputs is then plotted for the user to view and in the form of download buttons for the plot, data and code (Export Plot, Code and Data).

## Getting Started
To be able to reproduce the results described in this repository and project, a sufficiently modern and powerful PC or a laptop is strongly recommended with 64 GB of RAM and other appropriate specifications.


### Dependencies
All of the required packages and their installation are listed in the README files of the relevant sections of the project.


## Repository structure
This repository for the scTEVAz project describes all the relevant steps performed to obtain the publicly available zebrafish scRNAseq, calculate size factors for individual stages in each dataset, summarize the large datasets into more easily accessible data files for individual genes containing either normalized read count sums or normalized counts of gene-positive cells. These individual data files were further filtered to remove empty data frames or those containing only a single number.	

- [01_Loading_raw_data_and_sources](https://github.com/SergeyPry/scTEVAz/tree/main/01_Loading_raw_data_and_sources) - Description and links to the original data sources that were used in this project as well as the code to read the data files for subsequent data extraction and processing.

- [02_Size_factors_calculation](https://github.com/SergeyPry/scTEVAz/tree/main/02_Size_factors_calculation) - Data processing code with explanatory comments to generate summary files for each stage of each dataset. These summary files will then be used to calculate size factors for normalizing the aggregated scRNAseq values.

- [03_Data_summarizing](https://github.com/SergeyPry/scTEVAz/tree/main/03_Data_summarizing) - Detailed description and code for generating normalized and aggregated expression values or cell counts data frames for all three datasets.

- [04_Data_cleanup](https://github.com/SergeyPry/scTEVAz/tree/main/04_Data_cleanup) - Detailed description and code for filtering data frames to keep only those that contain more than a single number. After this filtering, the information on available genes for each dataset was updated.

- [05_Standalone_plotting_scripts](https://github.com/SergeyPry/scTEVAz/tree/main/05_Standalone_plotting_scripts) - The scripts that work with the original large data and allow custom coding to generate plots. 

- [06_Preparation_web_suitable_data](https://github.com/SergeyPry/scTEVAz/tree/main/06_Preparation_web_suitable_data) - The script in this section generates R objects containing all of the filtered data frames for each dataset subset.
- [07_scTEVAz_many_dfs](https://github.com/SergeyPry/scTEVAz/tree/main/07_scTEVAz_many_dfs) - The scTEVAz app version based on individual data frames as data inputs.
- [08_scTEVAz_final](https://github.com/SergeyPry/scTEVAz/tree/main/08_scTEVAz_final) - The web-suitable final version of scTEVAz. 


## Author
[Sergey Prykhozhij](https://github.com/SergeyPry)

