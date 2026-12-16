library(tidyverse)
library(ggrepel)
library(cowplot)

load("06_tumor_normal_deg/deg_results.Rda")

core_genes <- c("MIF", "FABP4", "CA4", "CES1", "CFD", "RAPGEF4")

plot_df <- rownames_to_column(res_DEG, var = "gene") %>%
  select(gene, logFC, adj.P.Val) %>%
  mutate(adj.P.Val = replace_na(adj.P.Val, 1)) %>%
  mutate(direction = if_else(adj.P.Val > 0.05 | abs(logFC) < 1,
                             "non-significant",
                             if_else(logFC >= 1, "up-regulated", "down-regulated"))) %>%
  mutate(selected = gene %in% core_genes)

p <- ggplot(plot_df, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(size = 1.5, aes(color = direction), show.legend = FALSE) +
  geom_point(data = filter(plot_df, selected), shape = 21, size = 1.5,
             color = "black", stroke = 0.8) +
  geom_text_repel(data = filter(plot_df, selected), size = 6,
                  box.padding = 0.5, aes(label = gene)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotdash", color = "grey30") +
  geom_segment(x = -1, y = 0, xend = -1, yend = 150,
               linetype = "dotdash", color = "grey30") +
  geom_segment(x = 1, y = 0, xend = 1, yend = 150,
               linetype = "dotdash", color = "grey30") +
  scale_color_manual(values = c("#80B1D3", "#D9D9D9", "#FB8072")) +
  xlim(-3, 3) +
  ylim(0, 160) +
  labs(x = "Log2(fold change)", y = "-log10(adjusted p-value)") +
  theme_half_open()

ggsave("06_tumor_normal_deg/volcano_plot.pdf", p, width = 6, height = 6)
