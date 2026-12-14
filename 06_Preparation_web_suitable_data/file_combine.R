
#setwd("c:/Bioinformatics/00_Daniocell_data/scTEVAz_extra_files/")


#####################################################

# Daniocell single_genes_df

folder_path <- "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/Daniocell_dataset/single_genes_dfs/"
files <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

# 2. Read files into a list
df_list <- lapply(files, read.csv)

# 3. Use basename() to strip the folder path and set as list names
# Optional: use gsub() to remove the ".csv" extension for cleaner IDs
names(df_list) <- gsub("\\.csv$", "", basename(files))

# Access a specific data frame by its file name ID
# df_list$my_data_file

saveRDS(df_list, "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/Daniocell_count_sums.rds")

#####################################################

# Daniocell single_genes_df

folder_path <- "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/single_genes_cell_counts"
files <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

# 2. Read files into a list
df_list <- lapply(files, read.csv)

# 3. Use basename() to strip the folder path and set as list names
# Optional: use gsub() to remove the ".csv" extension for cleaner IDs
names(df_list) <- gsub("\\.csv$", "", basename(files))

# Access a specific data frame by its file name ID
# df_list$my_data_file

saveRDS(df_list, "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/Daniocell_cell_counts.rds")


#####################################################

# ZCL single_genes_df

folder_path <- "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/ZCL_dataset_celltypes/single_genes_dfs"
files <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

# 2. Read files into a list
df_list <- lapply(files, read.csv)

# 3. Use basename() to strip the folder path and set as list names
# Optional: use gsub() to remove the ".csv" extension for cleaner IDs
names(df_list) <- gsub("\\.csv$", "", basename(files))

# Access a specific data frame by its file name ID
# df_list$my_data_file

saveRDS(df_list, "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/ZCL_celltypes_count_sums.rds")

#####################################################

# ZCL single_genes_cell_counts

folder_path <- "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/ZCL_dataset_celltypes/single_genes_cell_counts"
files <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

# 2. Read files into a list
df_list <- lapply(files, read.csv)

# 3. Use basename() to strip the folder path and set as list names
# Optional: use gsub() to remove the ".csv" extension for cleaner IDs
names(df_list) <- gsub("\\.csv$", "", basename(files))

# Access a specific data frame by its file name ID
# df_list$my_data_file

saveRDS(df_list, "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/ZCL_celltypes_cell_counts.rds")

############################################ ZCL lineages ######################
################################################################################

# ZCL single_genes_df - ZCL_dataset_lineages

folder_path <- "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/ZCL_dataset_lineages/single_genes_dfs"
files <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

# 2. Read files into a list
df_list <- lapply(files, read.csv)

# 3. Use basename() to strip the folder path and set as list names
# Optional: use gsub() to remove the ".csv" extension for cleaner IDs
names(df_list) <- gsub("\\.csv$", "", basename(files))

# Access a specific data frame by its file name ID
# df_list$my_data_file

saveRDS(df_list, "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/ZCL_lineages_count_sums.rds")

#####################################################

# ZCL single_genes_cell_counts - ZCL_dataset_lineages

folder_path <- "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/ZCL_dataset_lineages/single_genes_cell_counts"
files <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

# 2. Read files into a list
df_list <- lapply(files, read.csv)

# 3. Use basename() to strip the folder path and set as list names
# Optional: use gsub() to remove the ".csv" extension for cleaner IDs
names(df_list) <- gsub("\\.csv$", "", basename(files))

# Access a specific data frame by its file name ID
# df_list$my_data_file

saveRDS(df_list, "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/ZCL_lineages_cell_counts.rds")


######################## Zebrahub #############################################

#####################################################

# Zebrahub single_genes_df

folder_path <- "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/Zebrahub_dataset/single_genes_dfs"
files <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

# 2. Read files into a list
df_list <- lapply(files, read.csv)

# 3. Use basename() to strip the folder path and set as list names
# Optional: use gsub() to remove the ".csv" extension for cleaner IDs
names(df_list) <- gsub("\\.csv$", "", basename(files))

# Access a specific data frame by its file name ID
# df_list$my_data_file

saveRDS(df_list, "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/zhub_count_sums.rds")

#####################################################

# Zebrahub single_genes_cell_counts

folder_path <- "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/Zebrahub_dataset/single_genes_cell_counts"
files <- list.files(path = folder_path, pattern = "\\.csv$", full.names = TRUE)

# 2. Read files into a list
df_list <- lapply(files, read.csv)

# 3. Use basename() to strip the folder path and set as list names
# Optional: use gsub() to remove the ".csv" extension for cleaner IDs
names(df_list) <- gsub("\\.csv$", "", basename(files))

# Access a specific data frame by its file name ID
# df_list$my_data_file

saveRDS(df_list, "c:/Bioinformatics/00_Daniocell_data/extra_files_scTEVAz/zhub_cell_counts.rds")

