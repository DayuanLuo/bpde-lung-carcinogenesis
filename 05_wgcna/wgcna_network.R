library(WGCNA)
library(flashClust)
allowWGCNAThreads()

load("04_wgcna_preprocessing/wgcna_input.Rda")

powers <- c(1:10, seq(from = 12, to = 20, by = 2))
soft_threshold_table <- pickSoftThreshold(datExpr, powerVector = powers)[[2]]

pdf("05_wgcna/soft_threshold.pdf", width = 14)
par(mfrow = c(1, 2))
plot(soft_threshold_table[, 1],
     -sign(soft_threshold_table[, 3]) * soft_threshold_table[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n", main = "Scale independence")
text(soft_threshold_table[, 1],
     -sign(soft_threshold_table[, 3]) * soft_threshold_table[, 2],
     labels = powers, cex = 0.7, col = "red")
abline(h = 0.9, col = "red")
plot(soft_threshold_table[, 1], soft_threshold_table[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(soft_threshold_table[, 1], soft_threshold_table[, 5],
     labels = powers, cex = 0.7, col = "red")
dev.off()
write.table(soft_threshold_table, "05_wgcna/soft_threshold_table.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

soft_power <- 4
adjacency_mat <- adjacency(datExpr, power = soft_power)
TOM <- TOMsimilarity(adjacency_mat)
diss_TOM <- 1 - TOM

gene_tree <- flashClust(as.dist(diss_TOM), method = "average")
pdf("05_wgcna/gene_dendrogram_tom.pdf")
plot(gene_tree, xlab = "", sub = "", main = "Gene clustering on TOM-based",
     labels = FALSE, hang = 0.04)
dev.off()

min_module_size <- 30
dynamic_mods <- cutreeDynamic(dendrogram = gene_tree, distM = diss_TOM,
                              deepSplit = 2, pamRespectsDendro = FALSE,
                              minClusterSize = min_module_size)
dynamic_colors <- labels2colors(dynamic_mods)

pdf("05_wgcna/dynamic_tree_cut.pdf", width = 9, height = 5)
plotDendroAndColors(gene_tree, dynamic_colors, "Dynamic Tree Cut",
                    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE,
                    main = "Gene dendrogram and module colors")
dev.off()

ME_list <- moduleEigengenes(datExpr, colors = dynamic_colors)
MEs <- ME_list$eigengenes
me_diss <- 1 - cor(MEs)
me_tree <- flashClust(as.dist(me_diss), method = "average")
merge_threshold <- 0.25

merge_result <- mergeCloseModules(datExpr, dynamic_colors,
                                  cutHeight = merge_threshold, verbose = 3)
module_colors <- merge_result$colors
merged_MEs <- merge_result$newMEs

color_order <- c("grey", standardColors(50))
module_labels <- match(module_colors, color_order) - 1
MEs <- merged_MEs
me_tree_merged <- flashClust(as.dist(1 - cor(MEs)), method = "average")

pdf("05_wgcna/module_eigengene_clustering.pdf", width = 12, height = 5)
par(mfrow = c(1, 2))
plot(me_tree, xlab = "", sub = "", main = "Clustering of module eigengenes before merging")
abline(h = merge_threshold, col = "red")
plot(me_tree_merged, xlab = "", sub = "",
     main = "Clustering of module eigengenes after merging")
dev.off()

pdf("05_wgcna/merged_dynamics.pdf", width = 10, height = 4)
plotDendroAndColors(gene_tree, cbind(dynamic_colors, module_colors),
                    c("Dynamic Tree Cut", "Merged Dynamics"),
                    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE,
                    guideHang = 0.05, main = "Gene dendrogram and module colors")
dev.off()

write.table(table(module_colors), "05_wgcna/module_gene_count.txt",
            quote = FALSE, row.names = FALSE)
save(MEs, module_labels, module_colors, gene_tree,
     file = "05_wgcna/wgcna_network.Rda")

ordered_MEs <- orderMEs(MEs)
pdf("05_wgcna/eigengene_network.pdf", width = 5, height = 7.5)
par(cex = 0.9)
plotEigengeneNetworks(ordered_MEs, "", marDendro = c(0, 4, 1, 2),
                      marHeatmap = c(3, 4, 1, 2), cex.lab = 0.8,
                      xLabelsAngle = 90)
dev.off()

set.seed(10)
n_select <- 400
select <- sample(nGenes, size = n_select)
select_TOM <- diss_TOM[select, select]
select_tree <- hclust(as.dist(select_TOM), method = "average")
select_colors <- module_colors[select]
plot_diss <- select_TOM ^ 9
diag(plot_diss) <- NA
pdf("05_wgcna/tom_plot.pdf", width = 9, height = 9)
TOMplot(plot_diss, select_tree, select_colors,
        main = "Network heatmap plot, selected genes")
dev.off()

clinical <- read.csv("03_data_integration/merge_clinical.csv",
                     row.names = 1, check.names = FALSE)
same_sample <- intersect(rownames(clinical), rownames(MEs))
MEs <- MEs[same_sample, ]
datExpr <- datExpr[same_sample, ]
nSamples <- nrow(datExpr)
datTraits <- data.frame(
  normal_tissue = as.numeric(clinical[same_sample, "group"] == "Normal"),
  lung_cancer = as.numeric(clinical[same_sample, "group"] == "Tumor")
)
rownames(datTraits) <- same_sample

module_trait_cor <- cor(MEs, datTraits, use = "p")
module_trait_pvalue <- corPvalueStudent(module_trait_cor, nSamples)
text_matrix <- paste(signif(module_trait_cor, 2), "\n(",
                     signif(module_trait_pvalue, 1), ")", sep = "")
dim(text_matrix) <- dim(module_trait_cor)
pdf("05_wgcna/module_trait_relationships.pdf", width = 8, height = 12)
par(mar = c(5, 10, 3, 3))
labeledHeatmap(Matrix = module_trait_cor, xLabels = names(datTraits),
               yLabels = names(MEs), ySymbols = names(MEs),
               colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = text_matrix, setStdMargins = FALSE,
               cex.text = 0.8, zlim = c(-1, 1),
               main = "Module-trait relationships")
dev.off()

gene_info <- data.frame(probe = colnames(datExpr), module_color = module_colors)
gene_info <- gene_info[order(gene_info$module_color), ]
write.table(gene_info, "05_wgcna/module_genes/all_modules.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

for (module in names(table(module_colors))) {
  module_genes <- colnames(datExpr)[module_colors == module]
  write.table(module_genes,
              paste0("05_wgcna/module_genes/module_", module, ".txt"),
              sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
}
