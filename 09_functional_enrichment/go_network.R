library(enrichplot)
library(dplyr)

load("09_functional_enrichment/ora_results.Rda")

go_df <- as.data.frame(go_simplified@result)
go_df <- go_df[order(go_df$pvalue), ][1:100, ]

set.seed(123)
p <- enrichmentNetwork(go_df, colorBy = "pvalue", colorType = "pval",
                       nodeSize = "Count", fontSize = 3,
                       drawEllipses = FALSE, pCutoff = -10, verbose = TRUE)

ggsave("09_functional_enrichment/go_enrichment_network.pdf", p,
       width = 8, height = 8)
