Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
library(GEOquery)
library(data.table)
library(dplyr)
library(stringr)
library(limma)

gse <- getGEO(filename = "02_lung_cancer_datasets/GSE151103/GSE151103_series_matrix.txt.gz", getGPL = FALSE)
expr_df <- as.data.frame(gse@assayData[["exprs"]])
pdata <- gse@phenoData@data
write.csv(pdata, "02_lung_cancer_datasets/GSE151103/GSE151103_pdata.csv")

anno <- fread("02_lung_cancer_datasets/GSE151103/GPL11532-32230.txt", sep = "\t", header = TRUE, data.table = FALSE)
gpl_gene <- anno[, c(1, 10)]
colnames(gpl_gene) <- c("ID", "RawSymbol")
gpl_gene <- filter(gpl_gene, RawSymbol != "---")
gpl_gene$GeneSymbol <- sapply(gpl_gene$RawSymbol,
  function(x) trimws(str_split(x, "//")[[1]][2]))
gpl_gene <- gpl_gene[, c("ID", "GeneSymbol")]

exp_anno <- merge(gpl_gene, expr_df, by.x = 1, by.y = 0)
mat <- as.matrix(exp_anno[, -(1:2)])
rownames(mat) <- exp_anno$GeneSymbol
storage.mode(mat) <- "numeric"
mat <- avereps(mat)
write.csv(as.data.frame(mat), "02_lung_cancer_datasets/GSE151103/GSE151103_exp.csv")
