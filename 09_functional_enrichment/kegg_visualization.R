library(readxl)
library(ggplot2)
library(stringr)
library(dplyr)

kegg <- as.data.frame(read_excel("09_functional_enrichment/enrichment_kegg.xlsx"))
dt <- kegg[order(kegg$Count, decreasing = TRUE), ][1:15, ]
dt$Description <- factor(dt$Description, levels = rev(dt$Description))

p <- ggplot(dt, aes(x = Description, y = Count, fill = -log10(pvalue))) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Number of genes",
       fill = bquote("-" ~ Log[10] ~ "(p-value)"),
       title = "KEGG pathway enrichment") +
  coord_flip() +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 30)) +
  theme_bw(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("09_functional_enrichment/kegg_barplot.pdf", p, width = 9, height = 8)
