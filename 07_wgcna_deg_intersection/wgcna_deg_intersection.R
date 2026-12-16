Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
library(ggvenn)
library(tidyverse)

kme <- read.csv("05_wgcna/module_membership_kME.csv",
                row.names = 1, check.names = FALSE)
module_map <- read.delim("05_wgcna/module_genes/all_modules.txt")

key_modules <- c("blue", "turquoise")
wgcna_genes <- unique(unlist(lapply(key_modules, function(m) {
  genes <- module_map$probe[module_map$module_color == m]
  kme_col <- paste0("kME.ME", m)
  genes[abs(kme[genes, kme_col]) > 0.6]
})))

deg_table <- read.csv("06_tumor_normal_deg/deg_significant.csv", check.names = FALSE)
deg_genes <- unique(deg_table$ID)

gene_list <- list(WGCNA = wgcna_genes, DEG = deg_genes)

p <- ggvenn(gene_list, show_percentage = TRUE,
            stroke_color = "white", stroke_size = 0.5,
            fill_color = c("#e28764", "#728fc6"),
            set_name_color = c("#e28764", "#728fc6"),
            set_name_size = 4, text_size = 3.5)
ggsave(p, filename = "07_wgcna_deg_intersection/wgcna_deg_venn.pdf",
       width = 8, height = 8)

union_genes <- Reduce(union, gene_list)
write.table(union_genes, "07_wgcna_deg_intersection/wgcna_deg_union.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
