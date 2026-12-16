Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
library(data.table)
library(ggvenn)
library(ggplot2)

chembl_gene <- read.csv("02_target_prediction/chembl/chembl_gene_last.csv")[, 2]
chembl_gene <- unique(trimws(chembl_gene))
chembl_gene <- chembl_gene[chembl_gene != ""]

pharmmapper_gene <- fread("02_target_prediction/pharmmapper/PharmMapper_gene.txt",
                         sep = "\t", header = FALSE)$V1
pharmmapper_gene <- unique(trimws(pharmmapper_gene))
pharmmapper_gene <- pharmmapper_gene[pharmmapper_gene != ""]

swiss_gene <- fread("02_target_prediction/swisstarget/swisstarget.txt",
                    sep = "\t", header = FALSE)$V1
swiss_gene <- unique(trimws(swiss_gene))
swiss_gene <- swiss_gene[swiss_gene != ""]

gene_list <- list(ChEMBL = chembl_gene, PharmMapper = pharmmapper_gene, Swiss = swiss_gene)

p <- ggvenn(gene_list, show_percentage = TRUE,
            stroke_color = "white", stroke_size = 0.5,
            fill_color = c("#e28764", "#728fc6", "#f3b670"),
            set_name_color = c("#e28764", "#728fc6", "#f3b670"),
            set_name_size = 4, text_size = 3.5)
ggsave(p, filename = "01_target_venn_union/target_venn.pdf", width = 8, height = 8)

union_genes <- Reduce(union, gene_list)
write.csv(union_genes, "01_target_venn_union/union_genes.csv")
