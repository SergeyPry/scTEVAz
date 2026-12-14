#setwd("c:/Bioinformatics/00_Daniocell_data/scTEVAz")

####################### Daniocell ####################################

all_genes <- read.csv("Daniocell_all_genes.csv")
selected_genes <- read.csv("daniocell_map_df.csv")


filtered_genes <- setdiff(all_genes$gene, selected_genes$orig_gene)

Daniocell_filtered <- data.frame(gene = filtered_genes)

write.csv(Daniocell_filtered, "Daniocell_filtered.csv", row.names = FALSE, quote = FALSE)

####################### ZCL ####################################

all_genes <- read.csv("ZCL_all_genes.csv")
selected_genes <- read.csv("ZCL_map_df.csv")

filtered_genes <- setdiff(all_genes$gene, selected_genes$orig_gene)

ZCL_filtered <- data.frame(gene = filtered_genes)

write.csv(ZCL_filtered, "ZCL_filtered.csv", row.names = FALSE, quote = FALSE)

####################### Zebrahub ####################################

all_genes <- read.csv("zhub_all_genes.csv")
selected_genes <- read.csv("zhub_map_df.csv")

filtered_genes <- setdiff(all_genes$gene, selected_genes$orig_gene)

zhub_filtered <- data.frame(gene = filtered_genes)

write.csv(zhub_filtered, "zhub_filtered.csv", row.names = FALSE, quote = FALSE)

  