Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
library(ggvenn)
library(tidyverse)

wgcna_deg <- read.table("07_wgcna_deg_intersection/wgcna_deg_union.tsv")[, 1]
wgcna_deg <- unique(trimws(wgcna_deg))
wgcna_deg <- wgcna_deg[wgcna_deg != ""]

target_table <- read.csv("01_target_venn_union/union_genes.csv", row.names = 1)
target_genes <- unique(trimws(target_table[, 1]))
target_genes <- target_genes[target_genes != ""]

gene_list <- list(Lung_cancer = wgcna_deg, Benzo_a_pyrene = target_genes)

p <- ggvenn(gene_list, show_percentage = TRUE,
            stroke_color = "white", stroke_size = 0.5,
            fill_color = c("#e28764", "#728fc6"),
            set_name_color = c("#e28764", "#728fc6"),
            set_name_size = 4, text_size = 3.5)
ggsave(p, filename = "08_module_target_intersection/module_target_venn.pdf",
       width = 8, height = 8)

intersection_genes <- intersect(target_genes, wgcna_deg)
write.csv(intersection_genes,
          "08_module_target_intersection/intersection_genes.csv",
          row.names = FALSE)
