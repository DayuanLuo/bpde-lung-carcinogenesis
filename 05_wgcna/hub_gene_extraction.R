library(WGCNA)
allowWGCNAThreads()

load("04_wgcna_preprocessing/wgcna_input.Rda")
load("05_wgcna/wgcna_network.Rda")

hub_genes <- chooseTopHubInEachModule(datExpr, module_colors)
write.table(hub_genes, "05_wgcna/top_hub_genes.txt",
            sep = "\t", quote = FALSE, col.names = FALSE)

kME <- signedKME(datExpr, MEs, outputColumnName = "kME.")
write.csv(kME, "05_wgcna/module_membership_kME.csv")
