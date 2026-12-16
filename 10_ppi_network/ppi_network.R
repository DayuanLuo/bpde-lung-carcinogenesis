Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
library(dplyr)
library(ggraph)
library(igraph)

load("06_tumor_normal_deg/deg_results.Rda")
deg <- res_DEG

intersection <- read.csv("08_module_target_intersection/intersection_genes.csv",
                         check.names = FALSE)[, 1]
deg <- deg[rownames(deg) %in% intersection, ]
deg$group <- ifelse(deg$logFC > 0, "up", "down")

nodes <- data.frame(name = rownames(deg), Name = rownames(deg),
                    Group = deg$group)
links <- read.delim("10_ppi_network/string_interactions_short.tsv",
                    check.names = FALSE)[, c("node1", "node2")]

net <- graph_from_data_frame(d = links, vertices = nodes, directed = FALSE)

double_circle_layout <- function(graph) {
  vnames <- V(graph)$name
  groups <- V(graph)$Group
  radii <- c(down = 0.7, up = 1.0)
  layout <- matrix(NA, nrow = length(vnames), ncol = 2,
                   dimnames = list(vnames, NULL))
  for (g in unique(groups)) {
    g_nodes <- vnames[groups == g]
    angles <- seq(0, 2 * pi, length.out = length(g_nodes) + 1)[seq_along(g_nodes)]
    layout[g_nodes, 1] <- radii[[g]] * cos(angles)
    layout[g_nodes, 2] <- radii[[g]] * sin(angles)
  }
  layout
}

my_layout <- double_circle_layout(net)

p <- ggraph(net, layout = "manual", x = my_layout[, 1], y = my_layout[, 2]) +
  geom_edge_link(color = "gray", alpha = 0.6) +
  geom_node_point(aes(color = Group), size = 10) +
  geom_node_text(aes(label = name), size = 4, color = "black",
                 hjust = 0.5, vjust = 0.5) +
  scale_color_manual(values = c(down = "#ABCBDF", up = "#F0C284")) +
  theme_void()

ggsave("10_ppi_network/ppi_network.pdf", p, width = 7, height = 6)
