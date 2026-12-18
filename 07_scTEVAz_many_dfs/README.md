# single-cell Tissue Expression Values Aggregator in zebrafish - scTEVAz

## Original scTEVAz app version with individual data files

### Basic app workflow
This original version of the app uses individual CSV files for data import and the complete code is available at https://github.com/SergeyPry/scTEVAz/tree/main/07_scTEVAz_many_dfs. The application was implemented in R using the Shiny framework, with shinyjs for interface control and shinycssloaders for loading indicators. Data handling used readr, dplyr, tidyr, stringr and forcats. Plots were built with ggplot2 and made interactive with ggiraph; colour scales are from paletteer (colorBlindness::paletteMartin) and the viridis "turbo" palette. Figures are exported using ggplot2::ggsave (PNG at 300 dpi; PDF via the Cairo device).
When the user selects a gene and clicks Generate Plot, the application:
1.	Validates the input: a gene symbol must be present in the dataset's gene map, at least one tissue/lineage/cell type must be selected, and at least one stage must be selected. In case of a gene symbol not being present in the dataset gene map, it is also checked in the list of all and filtered-out genes.
2.	Gene symbols shown to the user are mapped to file-safe identifiers through a gene map table for each dataset, which is used to locate the per-gene file. 
3.	Locates the per-gene file for the chosen data type (sum of normalized read counts or normalized cell counts) and reads it.
4.	Sets stage and tissue as ordered factors following the dataset's canonical order, and relabels them for display.
5.	Subsets the table to the tissues and stages selected by the user.
6.	Orders tissues either by their total value summed over the selected stages (descending) or alphabetically.
7.	Plots the table and stores the plotted table for export.
No statistical testing, smoothing, scaling across genes or imputation is performed by the application; plotted values are the stored aggregated values, displayed unchanged (rounded to two decimals).
### Visualization
Values are displayed as bar charts in two arrangements:
- **Grouped by tissue/lineage/cell type**: one panel per group (five panels per row; shared y-axis across panels), with developmental stage on the x-axis.
- **Grouped by stage**: one panel per stage (two panels per row; independent y-axis per panel), with tissue on the x-axis.
The y-axis can be linear or square-root transformed (scale_y_sqrt). Interactive tooltips report stage, value and tissue. Plot dimensions are computed from the number of panels so that the exported figure matches what is displayed. The plot image can be exported in either PNG or PDF formats.

### Data and code export
The plotted table can be exported as CSV. The application can also export a standalone R script (generated from templates for each combination of data type, y-axis scale and grouping) in which the gene symbol, the exported CSV file name and the stage order are filled in, so the user can reproduce and modify the figure outside the application.

### Software availability
Software environment: R (v4.4.1; R Core Team, 2024) , shiny (v1.11.1), shinyjs (v2.1.0), ggplot2 (v3.5.2), ggiraph (v0.9.0), dplyr (v1.1.4), tidyr (v1.3.1), paletteer (v1.6.0), RColorBrewer (v1.1.3), pals (1.10), forcats (1.0.0), bsicons (0.1.2). 
Availability: https://singlecellfish.shinyapps.io/scTEVAz/; https://github.com/SergeyPry/scTEVAz/tree/main/06_scTEVAz_many_dfs; https://zenodo.org/records/24755476 
