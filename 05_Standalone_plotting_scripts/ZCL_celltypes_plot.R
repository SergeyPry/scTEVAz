# install and load packages

#install.packages("remotes")
#remotes::install_version("SeuratObject", "4.1.4", repos = c("https://satijalab.r-universe.dev", getOption("repos")))
#remotes::install_version("Seurat", "4.4.0", repos = c("https://satijalab.r-universe.dev", getOption("repos")))
#install.packages("paletteer")



library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggsci)
library(paletteer)
library(SeuratObject)
library(Seurat)
library(forcats)


# UPDATE THESE PATHS TO REFLECT WHERE YOU HAVE PUT THE FILES:
path.to.seurat.object <- "ZCDL.rdata"
path.to.annotations <- "ZCDL_cellinfo.csv"

# Load the ZCL Seurat object and the latest annotations
load(path.to.seurat.object)

ZCL_metadata <- read.csv(path.to.annotations)

rownames(ZCL_metadata) <- ZCL_metadata$barcodes

ZCL_metadata <- ZCL_metadata[,c("cluster", "stage", "cell_type", "cell_lineage", "tsne_x", "tsne_y" )]


nrow(pbmc@meta.data)
#[1] 1088106

nrow(ZCL_metadata)
#[1] 1082680


###############################################################################
############################## ZCL dataset ####################################


################################## isolation of gene-specific data ############

# collect the data
assay_data <- pbmc@assays

gene <- "akna"

gene_names <- as.vector(assay_data$RNA@data@Dimnames[[1]])
gene_data <- as.data.frame(assay_data$RNA@data[gene,])


# complete the data frame
colnames(gene_data) <- c("counts")

sum(gene_data$counts > 0)
# [1] 3058

gene_data$cell_id <- rownames(gene_data)

# assign all the relevant metadata
gene_data$cluster <- ZCL_metadata[rownames(gene_data),]$cluster
gene_data$stage <- ZCL_metadata[rownames(gene_data),]$stage
gene_data$cell_type <- ZCL_metadata[rownames(gene_data),]$cell_type

# filter out the empty cells
gene_data <- gene_data[gene_data$counts >= 1,] 

nrow(gene_data)
# [1] 3058

# prevent scientific notation in R
options(scipen=999)

sum(is.na(gene_data$cell_type))
# [1] 2


# remove the NA data
gene_data <- gene_data[!is.na(gene_data$cell_type),]



############################### Sum of counts expression distribution #########
###############################################################################


# adjust the count values by size factors

size_factors_df <- data.frame(stage = c("21Day" ,  "22Month", "24hpf",  "3Month", "72hpf"),
                              size_factors = c(0.7470865, 1.8293085, 0.2447139, 3.1254952, 0.9347619))


gene_data <- inner_join(gene_data, size_factors_df, by = "stage")

# adjust the counts by size factors
gene_data$counts_norm <- gene_data$counts/gene_data$size_factors

# order the stages
gene_data$stage <- factor(gene_data$stage, levels = c("24hpf", "72hpf","21Day", "3Month","22Month"))


gene_expression_summary <- gene_data |> 
  group_by(cell_type, stage) |> 
  summarise(counts_sum = sum(counts_norm)) |> 
  arrange(cell_type, stage, .by_group = TRUE)

# sorting by the sum of expression values
gene_expression_summary <- gene_expression_summary %>%
  group_by(cell_type) %>%
  mutate(Total_sum = sum(counts_sum)) %>%
  arrange(desc(Total_sum))

# reorder the cell_types by their total sum of counts
gene_expression_summary$cell_type <- fct_reorder(gene_expression_summary$cell_type, gene_expression_summary$Total_sum, .desc = TRUE)

############################### Visualization of the data ####################
# 

# redefine gene name if the official symbol is too weird
# gene <- "kmt2ca"

# subset tissues as required
# gene_expression_summary <- gene_expression_summary[gene_expression_summary$cell_type %in% c("Epithelial cell", "Erythrocyte", "Hepatocyte", "Mesenchymal cell", 
#                                                                                          "Neural cell", "Neural progenitor cell", "Osteoblast", "Primordial germ cell", 
#                                                                                          "Radial glia", "Retinal cell", "Retinal cone cell", "Spermatocyte", "T cell"),]

# sqrt-scaled plot
ggplot(gene_expression_summary, aes(x = stage, y = counts_sum, fill = stage)) +
  geom_col() +
  scale_y_sqrt(n.breaks = 5) +
  facet_wrap(~cell_type, scales = "free_x") +
  ylab("Normalized sum of read counts\nsqrt scale")+
  ggtitle(paste("Summarised expression plot for", gene , "in zebrafish"))+
  theme_bw() + paletteer::scale_fill_paletteer_d("colorBlindness::paletteMartin") +
  theme(plot.title = element_text(size = 12, face = "bold"),
        strip.text.x = element_text(size = 8, margin = margin(0.1,0,0.1,0, "cm")),
        axis.text.y = element_text(size = 8),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(angle = 70, vjust=0.6, colour="grey20", size= 9, face="plain"),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 8, face = "plain"),
        legend.key.size = unit(0.15, "cm"),
        panel.spacing = unit(0.1, "lines")) 


ggsave(paste0(gene, "_counts-sum-normalized_plot_sqrt_ZCL.png"), height = 12, width = 15)

# linear plot
ggplot(gene_expression_summary, aes(x = stage, y = counts_sum, fill = stage)) +
  geom_col() +
  scale_y_continuous(breaks = c(0, 20, 50, 100,200, 300, 400)) +
  facet_wrap(~cell_type, scales = "free_x") +
  ylab("Normalized sum of read counts")+
  ggtitle(paste("Summarised expression plot for", gene , "in zebrafish"))+
  theme_bw() + paletteer::scale_fill_paletteer_d("colorBlindness::paletteMartin") +
  theme(plot.title = element_text(size = 12, face = "bold"),
        strip.text.x = element_text(size = 8, margin = margin(0.1,0,0.1,0, "cm")),
        axis.text.y = element_text(size = 8),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(angle = 70, vjust=0.6, colour="grey20", size= 7.5, face="plain"),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 8, face = "plain"),
        legend.key.size = unit(0.15, "cm"),
        panel.spacing = unit(0.1, "lines")) 


ggsave(paste0(gene, "_counts-sum-normalized_plot_linear_ZCL.png"), height = 12, width = 15)


############################ Cell counts distribution ########################

# generate cell number factors to account for differences in cell abundance 
# between stages

ZCL_metadata$stage <- factor(ZCL_metadata$stage, levels = c("24hpf", "72hpf","21Day", "3Month","22Month"))
stage_cell_nums <- table(ZCL_metadata$stage)
stage_cell_nums

# 24hpf   72hpf   21Day  3Month 22Month 
# 44771  158848  121007  430420  327634 


# normalize by the median cell count
stage_cell_factors <- as.vector(stage_cell_nums/median(stage_cell_nums))

stage_cell_factors_df <- data.frame(stage = c("24hpf", "72hpf", "21Day", "3Month", "22Month"),
                                    size_factors = stage_cell_factors)

##################### cell counts per tissue and stage #######################

# cell-type level aggregation
gene_counts <- gene_data |> 
  group_by(cell_type, stage) |> 
  summarise(cell_count = n()) |> 
  arrange(cell_type, stage, .by_group = TRUE)


gene_counts <- inner_join(gene_counts , stage_cell_factors_df, by = "stage")

# order the stages
gene_counts$stage <- factor(gene_counts$stage, levels = c("24hpf", "72hpf","21Day", "3Month","22Month"))


# adjust the counts by size factors
gene_counts$cell_counts_norm <- gene_counts$cell_count/gene_counts$size_factors

# sorting by the sum of expression values
gene_counts <- gene_counts %>%
  group_by(cell_type) %>%
  mutate(Total_sum = sum(cell_counts_norm)) %>%
  arrange(desc(Total_sum))

# subset tissues as required
# gene_counts <- gene_counts[gene_counts$cell_type %in% c("Epithelial cell", "Erythrocyte", "Hepatocyte", "Immune cell", "Keratinocyte", "Mesenchymal cell", 
#                                                                                             "Neural cell", "Neural progenitor cell", "Osteoblast", "Primordial germ cell", 
#                                                                              "Radial glia", "Retinal cell", "Retinal cone cell", "Spermatocyte", "T cell"),]

# reorder the cell types by their total normalized cell counts
gene_counts$cell_type <- fct_reorder(gene_counts$cell_type, gene_counts$Total_sum, .desc = TRUE)



############################### Visualization of the data ####################

# linear data scale
ggplot(gene_counts, aes(x = stage, y = cell_counts_norm, fill = stage)) +
  geom_col() +
  scale_y_continuous()+
  facet_wrap(~cell_type, scales = "free_x") +
  ylab("Normalized Cell count")+
  theme_bw() + paletteer::scale_fill_paletteer_d("colorBlindness::paletteMartin") +
  theme(plot.title = element_text(size = 12, face = "bold"),
        strip.text.x = element_text(size = 8, margin = margin(0.1,0,0.1,0, "cm")),
        axis.text.y = element_text(size = 8),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(angle = 70, vjust=0.6, colour="grey20", size= 9, face="plain"),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 8, face = "plain"),
        legend.key.size = unit(0.15, "cm"),
        panel.spacing = unit(0.1, "lines")) 

# 
ggsave(paste0(gene, "_cell-counts-normalized_plot_linear_ZCL.png"), height = 12, width = 15)


# sqrt data scale
ggplot(gene_counts, aes(x = stage, y = cell_counts_norm, fill = stage)) +
  geom_col() +
  scale_y_sqrt()+
  facet_wrap(~cell_type, scales = "free_x") +
  ylab("Normalized Cell count\nsqrt scale")+
  theme_bw() + paletteer::scale_fill_paletteer_d("colorBlindness::paletteMartin") +
  theme(plot.title = element_text(size = 12, face = "bold"),
        strip.text.x = element_text(size = 8, margin = margin(0.1,0,0.1,0, "cm")),
        axis.text.y = element_text(size = 8),
        axis.title.y = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(angle = 70, vjust=0.6, colour="grey20", size= 7.5, face="plain"),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 8, face = "plain"),
        legend.key.size = unit(0.15, "cm"),
        panel.spacing = unit(0.1, "lines"))

# 
ggsave(paste0(gene, "_cell-counts-normalized_plot_sqrt_ZCL.png"), height = 12, width = 15)
