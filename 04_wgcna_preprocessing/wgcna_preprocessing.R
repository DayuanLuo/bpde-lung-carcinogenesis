library(WGCNA)
library(limma)
library(tidyverse)

allowWGCNAThreads()

exp <- read.csv("03_data_integration/corrected_data.csv", row.names = 1)
mat <- as.matrix(exp)
storage.mode(mat) <- "numeric"
mat <- avereps(mat)
mat <- mat[rowMeans(mat) > 0, ]
mat <- mat[apply(mat, 1, sd) > 0, ]

datExpr0 <- t(mat)
gsg <- goodSamplesGenes(datExpr0, verbose = 3)
if (!gsg$allOK) {
  if (sum(!gsg$goodGenes) > 0)
    printFlush(paste("Removing genes:",
                     paste(names(datExpr0)[!gsg$goodGenes], collapse = ", ")))
  if (sum(!gsg$goodSamples) > 0)
    printFlush(paste("Removing samples:",
                     paste(rownames(datExpr0)[!gsg$goodSamples], collapse = ", ")))
  datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]
}

sample_tree <- hclust(dist(datExpr0), method = "average")
cut_height <- 115

pdf("04_wgcna_preprocessing/sample_clustering.pdf", width = 15, height = 9)
par(cex = 0.6, mar = c(0, 4, 2, 0))
plot(sample_tree, main = "Sample clustering to detect outliers", sub = "",
     xlab = "", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
abline(h = cut_height, col = "red")
dev.off()

clusters <- cutreeStatic(sample_tree, cutHeight = cut_height, minSize = 10)
keep_samples <- clusters == 1
datExpr <- datExpr0[keep_samples, ]

nGenes <- ncol(datExpr)
nSamples <- nrow(datExpr)
save(datExpr, nGenes, nSamples, file = "04_wgcna_preprocessing/wgcna_input.Rda")
