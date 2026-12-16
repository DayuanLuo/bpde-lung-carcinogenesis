library(ggplot2)
library(ggrepel)
library(genefilter)

pca_plot <- function(expr, group, ntop = 500, show_name = FALSE) {
  expr <- as.matrix(expr)
  rv <- rowVars(expr)
  select <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
  pca <- prcomp(t(expr[select, ]))
  percent_var <- pca$sdev ^ 2 / sum(pca$sdev ^ 2)
  d <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                  group = group, name = colnames(expr))
  p <- ggplot(d, aes(x = PC1, y = PC2, color = group)) +
    geom_point(size = 2) +
    xlab(paste0("PC1: ", round(percent_var[1] * 100), "% variance")) +
    ylab(paste0("PC2: ", round(percent_var[2] * 100), "% variance")) +
    theme_bw()
  if (show_name) {
    p <- p + geom_text_repel(aes(label = name), size = 3, show.legend = FALSE)
  }
  p
}
