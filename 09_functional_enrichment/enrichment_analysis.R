library(org.Hs.eg.db)
library(clusterProfiler)
library(openxlsx)
library(dplyr)

symbols <- read.csv("08_module_target_intersection/intersection_genes.csv",
                    check.names = FALSE)[, 1]

id_map <- bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
               OrgDb = "org.Hs.eg.db")

enrich_kegg <- enrichKEGG(gene = unique(id_map$ENTREZID), organism = "hsa",
                          pvalueCutoff = 0.5, qvalueCutoff = 0.5,
                          pAdjustMethod = "BH", minGSSize = 5, maxGSSize = 10000)
kegg_readable <- setReadable(enrich_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
kegg_result <- mutate(as.data.frame(kegg_readable),
                      RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)),
                      FoldEnrichment = parse_ratio(GeneRatio) / parse_ratio(BgRatio))
write.xlsx(kegg_result, "09_functional_enrichment/enrichment_kegg.xlsx")

enrich_go_bp <- enrichGO(gene = symbols, OrgDb = org.Hs.eg.db, ont = "BP",
                         keyType = "SYMBOL", pvalueCutoff = 0.1,
                         qvalueCutoff = 0.1, pAdjustMethod = "BH",
                         minGSSize = 5, maxGSSize = 10000, readable = FALSE)
go_simplified <- simplify(enrich_go_bp, cutoff = 0.7,
                          by = "p.adjust", select_fun = min)
write.xlsx(as.data.frame(go_simplified),
           "09_functional_enrichment/enrichment_go_bp.xlsx")

save(enrich_kegg, kegg_result, enrich_go_bp, go_simplified,
     file = "09_functional_enrichment/ora_results.Rda")
