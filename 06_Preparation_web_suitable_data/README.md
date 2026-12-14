# single-cell Tissue Expression Values Aggregator in zebrafish - scTEVAz

## Preparation of the web-suitable data
The file names in each data folder for packing into a list of data frames were listed and supplied to lapply function together with the read.csv function.
This resulted in a list of data frames. The names of this list were modified to remove the .csv extensions. The list was saved using a saveRDS function. 
The script is available here : [File combination script](https://github.com/SergeyPry/scTEVAz/tree/main/07_Preparation_web_suitable_data/file_combine.R).