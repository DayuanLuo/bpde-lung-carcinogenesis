suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(ggplot2); library(patchwork)
  library(dplyr); library(harmony); library(data.table)
  library(SingleCellExperiment); library(scDblFinder); library(BiocParallel)
  library(circlize); library(wordcloud); library(MASS); library(scales)
})
options(future.globals.maxSize = 240 * 1024^3)
set.seed(123)

DIR_RAW <- "18_single_cell/data/main_cohort"
D_rds <- "18_single_cell/outputs/main_cohort/objects"
D_pdf <- "18_single_cell/outputs/main_cohort/figures"
D_dat <- "18_single_cell/outputs/main_cohort/tables"
D_tab <- "18_single_cell/outputs/main_cohort/tables"
for (d in c(D_rds, D_pdf, D_dat, D_tab)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
logmsg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n")

clusterCols <- c('#fc8452','#5470c6','#ee6666','#fac858','#91cc75','#73c0de',
                 '#3ba272','#008280FF','#9a60b4','#ea7ccc','#F39B7FFF','#8491B4FF',
                 '#FDAF91FF','#91D1C2FF','#DC0000FF','#E37222FF','#00B2A9FF',
                 '#2A6EBBFF','#E64B35FF','#0099B4FF')
primary_named <- c(
  'B cell'=clusterCols[1], 'Endothelial cell'=clusterCols[2],
  'Malignant epithelial cell'=clusterCols[3], 'Mast cell'=clusterCols[4],
  'Myeloid cell'=clusterCols[5],
  'NK cell'=clusterCols[7], 'Ciliated cell'=clusterCols[8],
  'pDC'=clusterCols[9], 'Plasma cell'=clusterCols[10],
  'Stromal cell'=clusterCols[11], 'T cell'=clusterCols[12])
lvl11 <- c('T cell','NK cell','B cell','Plasma cell','Myeloid cell',
           'Mast cell','pDC','Endothelial cell','Stromal cell',
           'Malignant epithelial cell','Ciliated cell')
ct_colors <- primary_named[lvl11]

sample_PATH <- paste0(DIR_RAW, "/NSCLC_", sprintf("%03d", 1:18), "/")
seu_list <- list()
for (i in seq_along(sample_PATH)) {
  logmsg("reading", sample_PATH[i])
  d <- Read10X_h5(paste0(sample_PATH[i], "filtered_feature_bc_matrix.h5"))
  seu_list[[i]] <- CreateSeuratObject(d, min.features = 500,
                                      project = basename(normalizePath(sample_PATH[i])))
  seu_list[[i]][["percent.mt"]] <- PercentageFeatureSet(seu_list[[i]], pattern = "^MT-")
}
data_merge <- merge(seu_list[[1]], seu_list[-1])
n_raw <- ncol(data_merge)
logmsg("merged raw cells:", n_raw)
rm(seu_list); gc()

so_mt <- subset(data_merge, subset = percent.mt < 20)
n_mt <- ncol(so_mt)
logmsg("after percent.mt<20:", n_mt)
rm(data_merge); gc()

objs <- SplitObject(so_mt, split.by = "orig.ident")
doublet_cells <- character(0); dbr_log <- list()
for (nm in names(objs)) {
  x <- JoinLayers(objs[[nm]])
  x <- NormalizeData(x, verbose = FALSE)
  sce <- as.SingleCellExperiment(x)
  set.seed(101)
  sce <- scDblFinder(sce, BPPARAM = SerialParam())
  d <- colnames(sce)[colData(sce)$scDblFinder.class == "doublet"]
  doublet_cells <- c(doublet_cells, d)
  dbr_log[[nm]] <- data.frame(sample = nm, cells = ncol(sce), doublets = length(d),
                              rate = round(length(d) / ncol(sce), 4))
  logmsg(sprintf("%s: %d cells, %d doublets (%.2f%%)", nm, ncol(sce), length(d),
                 100 * length(d) / ncol(sce)))
}
doublet_cells <- intersect(doublet_cells, colnames(so_mt))
write.csv(rbindlist(dbr_log), file.path(D_dat, "doublet_detection_per_sample.csv"), row.names = FALSE)
so <- subset(so_mt, cells = setdiff(colnames(so_mt), doublet_cells))
so <- JoinLayers(so)
n_final <- ncol(so)
logmsg("doublets removed:", length(doublet_cells), "| final cells:", n_final)
rm(objs, so_mt); gc()

qc_stat <- data.frame(stage = c("raw_h5_total", "after_percent.mt<20",
                                "scDblFinder_doublets", "final_retained"),
                      cells = c(n_raw, n_mt, length(doublet_cells), n_final))
write.csv(qc_stat, file.path(D_dat, "qc_summary.csv"), row.names = FALSE)
print(qc_stat)

so <- NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
so <- ScaleData(so, verbose = FALSE)
so <- RunPCA(so, npcs = 50, verbose = FALSE)
so <- RunHarmony(so, group.by.vars = "orig.ident", verbose = FALSE)
so <- FindNeighbors(so, reduction = "harmony", dims = 1:30, verbose = FALSE)
so <- FindClusters(so, resolution = 0.5, verbose = FALSE)
so <- RunUMAP(so, reduction = "harmony", dims = 1:30, verbose = FALSE)
logmsg("n clusters:", length(levels(so$seurat_clusters)))

lineage_panels <- list(
  "T cell"=c("CD3D","CD3E","TRAC","IL7R","CD4","CD8A","CD8B"),
  "NK cell"=c("NKG7","GNLY","KLRD1","KLRF1","PRF1","NCR1"),
  "B cell"=c("CD19","CD79A","MS4A1","CD79B"),
  "Plasma cell"=c("MZB1","JCHAIN","SDC1","XBP1"),
  "Myeloid cell"=c("LYZ","CD14","CD68","C1QA","APOE","FCGR3A","S100A8","S100A9","FCN1","CD1C","FCER1A"),
  "Mast cell"=c("TPSAB1","CPA3","KIT","MS4A2"),
  "pDC"=c("LILRA4","CLEC4C","GZMB"),
  "Endothelial cell"=c("PECAM1","CLDN5","VWF","ACKR1","KDR","CLEC14A"),
  "Stromal cell"=c("COL1A1","COL3A1","DCN","LUM","PDGFRB"),
  "Malignant epithelial cell"=c("EPCAM","KRT19","KRT18","KRT7","KRT5"),
  "Ciliated cell"=c("FOXJ1"))
annotate_clusters <- function(obj, panels, has_special = TRUE,
                              epi_name = "Malignant epithelial cell") {
  dl <- GetAssayData(obj, layer = "data"); cc <- GetAssayData(obj, layer = "counts")
  cl <- as.character(obj$seurat_clusters); cls <- sort(unique(cl))
  S <- matrix(NA_real_, length(panels), length(cls), dimnames = list(names(panels), cls))
  P <- function(g, i) if (g %in% rownames(cc)) mean(cc[g, i] > 0) else 0
  out <- setNames(character(length(cls)), cls)
  for (j in cls) { i <- which(cl == j)
    for (L in names(panels)) { g <- intersect(panels[[L]], rownames(obj))
      if (length(g) > 0) S[L, j] <- mean(Matrix::rowMeans(dl[g, i, drop = FALSE])) }
    out[j] <-
      if (P("FOXJ1", i) > 0.5) "Ciliated cell"
      else if (has_special && P("TPSAB1", i) > 0.5) "Mast cell"
      else if (has_special && P("CLDN5", i) > 0.5) "Endothelial cell"
      else if (has_special && P("LILRA4", i) > 0.5) "pDC"
      else if (P("MS4A1", i) > 0.5) "B cell"
      else if (P("MZB1", i) > 0.5) "Plasma cell"
      else if (P("COL1A1", i) > 0.7 && P("EPCAM", i) < 0.3) "Stromal cell"
      else if (P("KLRF1", i) > 0.25 || (P("GNLY", i) > 0.45 && P("KLRF1", i) > 0.15)) "NK cell"
      else if (P("CD3D", i) > 0.5 && P("KLRF1", i) < 0.25) "T cell"
      else if (P("EPCAM", i) > 0.5) epi_name
      else { v <- S[, j]; names(panels)[which.max(v[!is.na(v)])] }
  }
  list(percluster = out, percell = unname(out[cl]), data = dl, counts = cc)
}
ann <- annotate_clusters(so, lineage_panels, has_special = TRUE,
                         epi_name = "Malignant epithelial cell")
logmsg("cluster -> celltype:"); print(ann$percluster)
so$celltype <- factor(ann$percell, levels = lvl11)
Idents(so) <- so$celltype
data_l <- ann$data; counts <- ann$counts
logmsg("celltype counts:"); print(table(so$celltype))
stopifnot(setequal(levels(so$celltype), lvl11))

write.csv(so@meta.data, file.path(D_dat, "metadata.csv"))
write.csv(as.data.frame(table(so$celltype)), file.path(D_dat, "cell_type_counts.csv"), row.names = FALSE)
logmsg("saving rds (gzip, may take a while) ...")
saveRDS(so, file.path(D_rds, "main_cohort_seurat_object.rds"))
logmsg("rds saved.")

g6 <- c("MIF","FABP4","CA4","CES1","CFD","RAPGEF4")
ct <- as.character(so$celltype)
res <- data.frame()
for (g in g6) { x <- as.numeric(data_l[g, ]); xc <- as.numeric(counts[g, ])
  for (k in lvl11) { i <- which(ct == k)
    res <- rbind(res, data.frame(gene = g, celltype = k, n = length(i),
                                 avg_log = mean(x[i]), pct = mean(xc[i] > 0))) } }
write.csv(res, file.path(D_dat, "six_gene_celltype_expression.csv"), row.names = FALSE)

donor <- as.character(so$orig.ident)
pb <- data.frame()
for (g in g6) { x <- as.numeric(data_l[g, ])
  for (k in lvl11) for (dn in sort(unique(donor))) { i <- which(ct == k & donor == dn)
    if (length(i) >= 10) pb <- rbind(pb, data.frame(gene = g, celltype = k, donor = dn,
                                                    n = length(i), avg_log = mean(x[i]))) } }
write.csv(pb, file.path(D_dat, "six_gene_donor_pseudobulk.csv"), row.names = FALSE)
frac <- data.frame()
for (dn in sort(unique(donor))) { i <- which(donor == dn); tt <- table(ct[i])
  for (k in lvl11) frac <- rbind(frac, data.frame(donor = dn, celltype = k,
    n = as.integer(tt[k]), fraction = as.integer(tt[k]) / length(i))) }
write.csv(frac, file.path(D_dat, "donor_celltype_composition.csv"), row.names = FALSE)

mk <- FindAllMarkers(so, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(mk, file.path(D_tab, "all_markers.xls"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(mk %>% group_by(cluster) %>% slice_head(n = 10),
            file.path(D_tab, "top10_markers.xls"), sep = "\t", quote = FALSE, row.names = FALSE)

umap_theme <- function() {
  theme_classic() +
    theme(plot.title = element_text(size = 15, hjust = 0.5), legend.position = "right",
          legend.title = element_text(colour = "black", size = 10),
          legend.text = element_text(colour = "black", size = 9.5),
          legend.background = element_rect(fill = "white"),
          axis.title.x = element_text(size = 12), axis.title.y = element_text(size = 12),
          axis.text.x = element_text(size = 10), axis.text.y = element_text(size = 10))
}
qc_dt <- as.data.table(so@meta.data[, c("orig.ident","nCount_RNA","nFeature_RNA","percent.mt")])
qc_long <- melt(qc_dt, id.vars = "orig.ident", variable.name = "variable", value.name = "value")
qc_long$variable <- factor(qc_long$variable,
                           levels = c("nCount_RNA","nFeature_RNA","percent.mt"))
p_qc <- ggplot(qc_long, aes(x = orig.ident, y = value, fill = orig.ident)) +
  geom_violin(scale = "area") +
  scale_fill_manual(values = clusterCols) +
  facet_wrap(~ variable, ncol = 3, scales = "free_y") +
  xlab("Identity") + ylab("") +
  theme_classic() +
  theme(plot.title = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.title.x = element_text(size = 12),
        legend.position = "none")
ggsave(file.path(D_pdf, "qc.pdf"), p_qc, width = 15, height = 4.5)

p_umap <- DimPlot(so, group.by = "celltype", reduction = "umap", label = TRUE,
                  cols = ct_colors, raster = FALSE, repel = TRUE) + umap_theme()
ggsave(file.path(D_pdf, "umap_celltype.pdf"), p_umap, width = 6.5, height = 4)

canon <- list(T=c("CD3D","CD3E","TRAC","IL7R","CD4","CD8A","CD8B"),
  NK=c("NKG7","GNLY","KLRD1","KLRF1","PRF1"), B=c("CD19","CD79A","MS4A1"),
  Plasma=c("MZB1","JCHAIN","SDC1"), Myeloid=c("LYZ","CD14","CD68","C1QA","APOE","CD1C","FCER1A"),
  Mast=c("TPSAB1","CPA3","KIT","MS4A2"), pDC=c("LILRA4","CLEC4C","GZMB"),
  Endo=c("PECAM1","CLDN5","VWF","ACKR1","KDR"),
  Stromal=c("COL1A1","DCN","LUM","PDGFRB"), Epi=c("EPCAM","KRT19","KRT18","KRT7","SCGB1A1"),
  Ciliated=c("FOXJ1"), Cycling=c("MKI67","TOP2A","TYMS","AURKB"))
canon_v <- intersect(unique(unlist(canon)), rownames(so))
p_mk <- DotPlot(so, features = canon_v, group.by = "celltype") + coord_flip() + theme_bw() +
  theme(axis.title = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold")) +
  scale_color_gradient2(low = "#3B4CC0", mid = "#DDDDDD", high = "#B40426", midpoint = 0) +
  ggtitle("Canonical marker verification")
ggsave(file.path(D_pdf, "canonical_marker_dotplot.pdf"), p_mk, width = 11, height = 11)

redpal <- colorRampPalette(c("grey80","lemonchiffon1","indianred1","darkred"))(100)
p_dot <- DotPlot(so, features = g6, group.by = "celltype") + theme_bw() +
  theme(axis.title = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_color_gradientn(colors = redpal) + ggtitle("Six core genes across cell types")
ggsave(file.path(D_pdf, "six_gene_dotplot.pdf"), p_dot, width = 8.5, height = 7)
vlist <- lapply(g6, function(g) VlnPlot(so, features = g, cols = clusterCols, pt.size = 0, group.by = "celltype") +
  theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none"))
ggsave(file.path(D_pdf, "six_gene_violinplot.pdf"), wrap_plots(vlist, ncol = 3), width = 15, height = 9)
ggsave(file.path(D_pdf, "six_gene_featureplot.pdf"),
       FeaturePlot(so, features = g6, ncol = 3, order = TRUE), width = 15, height = 10)

p_frac <- ggplot(frac, aes(x = celltype, y = fraction * 100, fill = celltype)) +
  geom_boxplot(outlier.shape = NA, alpha = .7) + geom_jitter(width = .15, size = 1.2, color = "grey25") +
  theme_bw() + ylab("Percentage of cells per donor (%)") +
  theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") + ggtitle("Cell-type composition across 18 donors")
ggsave(file.path(D_pdf, "donor_celltype_composition.pdf"), p_frac, width = 10, height = 6)

writeLines(capture.output(sessionInfo()), file.path(D_dat, "session_info.txt"))
logmsg("ALL DONE.")

rand_color <- function(n) {
  if (n <= 0) return(character(0))
  grDevices::hcl(h = seq(0, 360, length.out = n + 1)[seq_len(n)], c = 100, l = 65)
}
transform_coordinates <- function(coord_data, zoom) {
  center_data <- coord_data - mean(c(min(coord_data), max(coord_data)))
  center_data * zoom / max(center_data)
}
get_metadata <- function(seu_obj, reductions = "umap", coord_scale = 0.8, color) {
  metadata <- seu_obj@meta.data; metadata$Cluster <- seu_obj@active.ident
  metadata$dim1 <- as.numeric(seu_obj[[reductions]]@cell.embeddings[, 1])
  metadata$dim2 <- as.numeric(seu_obj[[reductions]]@cell.embeddings[, 2])
  metadata$x <- transform_coordinates(metadata$dim1, zoom = coord_scale)
  metadata$y <- transform_coordinates(metadata$dim2, zoom = coord_scale)
  color_df <- data.frame(Cluster = levels(seu_obj), Colors = color)
  cellnames <- rownames(metadata); metadata$cells <- rownames(metadata)
  metadata <- merge(metadata, color_df, by = "Cluster")
  rownames(metadata) <- metadata$cells; metadata <- metadata[cellnames, ]; metadata
}
cell_order <- function(dat) {
  celltypes <- names(table(dat$Cluster)); new_dat <- list()
  for (i in seq_along(celltypes)) {
    dat$Cluster <- as.character(dat$Cluster)
    dat1 <- dat[dat$Cluster == celltypes[i], ]; dat1$x_polar <- seq_len(nrow(dat1)); new_dat[[i]] <- dat1
  }
  do.call("rbind", new_dat)
}
get_segment <- function(dat, group) {
  dat <- dat[order(dat[, group], decreasing = FALSE), ]; rownames(dat) <- seq_len(nrow(dat))
  dat <- dat[!duplicated(dat[, group]), ]; as.integer(rownames(dat))
}
prepare_circlize_data <- function(seu_obj, scale = 0.8) {
  celltypes <- levels(seu_obj); cell_colors <- scales::hue_pal()(length(celltypes))
  data_plot <- get_metadata(seu_obj, color = cell_colors, coord_scale = scale)
  data_plot <- cell_order(data_plot); data_plot$x_polar2 <- log10(data_plot$x_polar); data_plot
}
plot_circlize <- function(data_plot, do.label = TRUE, contour.levels = c(0.2, 0.3),
                          pt.size = 0.5, kde2d.n = 1000, contour.nlevels = 100,
                          bg.color = "white", col.use = NULL, label.cex = 0.5, repel = FALSE) {
  data_plot %>% dplyr::group_by(Cluster) %>%
    summarise(x = median(x), y = median(y)) -> centers
  z <- MASS::kde2d(data_plot$x, data_plot$y, n = kde2d.n)
  celltypes <- names(table(data_plot$Cluster)); cell_colors <- scales::hue_pal()(length(celltypes))
  if (!is.null(col.use)) {
    cell_colors <- col.use
    col_df <- data.frame(Cluster = celltypes, color2 = col.use)
    cells_order <- rownames(data_plot)
    data_plot <- merge(data_plot, col_df, by = "Cluster")
    rownames(data_plot) <- data_plot$cells; data_plot <- data_plot[cells_order, ]
    data_plot$Colors <- data_plot$color2
  }
  circos.clear(); par(bg = bg.color)
  circos.par(cell.padding = c(0, 0, 0, 0), track.margin = c(0.01, 0), "track.height" = 0.01,
             gap.degree = c(rep(2, length(celltypes) - 1), 12), points.overflow.warning = FALSE)
  circos.initialize(sectors = data_plot$Cluster, x = data_plot$x_polar2)
  circos.track(data_plot$Cluster, data_plot$x_polar2, y = data_plot$dim2, bg.border = NA,
    panel.fun = function(x, y) {
      circos.text(CELL_META$xcenter, CELL_META$cell.ylim[2] + mm_y(4), CELL_META$sector.index,
                  cex = 1.2, col = "black", facing = "bending.inside", niceFacing = TRUE)
      circos.axis(labels.cex = 0.3, col = "black", labels.col = "black")
  })
  for (i in seq_along(celltypes)) {
    dd <- data_plot[data_plot$Cluster == celltypes[i], ]
    circos.segments(x0 = min(dd$x_polar2), y0 = 0, x1 = max(dd$x_polar2), y1 = 0,
                    col = cell_colors[i], lwd = 3, sector.index = celltypes[i])
  }
  text(x = 1, y = 0.1, labels = "Cluster", cex = 0.4, col = "black", srt = -90)
  points(data_plot$x, data_plot$y, pch = 19, col = alpha(data_plot$Colors, 0.2), cex = pt.size)
  contour(z, drawlabels = FALSE, nlevels = 100, levels = contour.levels, col = "#ae9c76", add = TRUE)
  if (do.label) {
    if (repel) textplot(x = centers$x, y = centers$y, words = centers$Cluster,
                        cex = label.cex, new = FALSE, show.lines = FALSE)
    else text(centers$x, centers$y, labels = centers$Cluster, cex = label.cex, col = "black")
  }
}
add_track <- function(data_plot, group, track_num, track_lwd = 3, colors = NULL) {
  if (track_num < 2) stop("track_num must be >= 2")
  circos.track(data_plot$Cluster, data_plot$x_polar2, y = data_plot$dim2, bg.border = NA)
  celltypes <- names(table(data_plot$Cluster)); group_names <- names(table(data_plot[, group]))
  col_group <- if (is.null(colors)) scales::hue_pal()(length(group_names)) else colors
  names(col_group) <- group_names
  for (i in seq_along(celltypes)) {
    data_plot_cl <- data_plot[data_plot$Cluster == celltypes[i], ]
    group_names_cl <- names(table(data_plot_cl[, group]))
    col_group_cl <- as.character(col_group[group_names_cl])
    dat_seg <- get_segment(data_plot_cl, group = group)
    dat_seg2 <- c(dat_seg[-1] - 1, nrow(data_plot_cl))
    scale_factor <- max(data_plot_cl$x_polar2) / nrow(data_plot_cl)
    dat_seg <- scale_factor * dat_seg; dat_seg2 <- scale_factor * dat_seg2
    circos.segments(x0 = dat_seg, y0 = 0, x1 = dat_seg2, y1 = 0,
                    col = col_group_cl, sector.index = celltypes[i], lwd = track_lwd)
  }
  text(x = (1 - 0.03 * (track_num - 1)), y = 0.1, labels = group, cex = 0.4, col = "black", srt = -90)
}
make_circlize_pdfs <- function(obj, named_colors, out_dir) {
  circ_data <- prepare_circlize_data(obj, scale = 0.8)
  col_use <- unname(named_colors[levels(obj)])
  group_colors <- rand_color(length(unique(obj$seurat_clusters)))
  rep_colors <- rand_color(length(unique(obj$orig.ident)))
  pdf(file.path(out_dir, "circlize_plot.pdf"), width = 8, height = 8)
  plot_circlize(circ_data, do.label = TRUE, pt.size = 0.01, col.use = col_use,
                kde2d.n = 500, repel = TRUE, label.cex = 1.4)
  add_track(circ_data, group = "seurat_clusters", colors = group_colors, track_num = 2)
  add_track(circ_data, group = "orig.ident", colors = rep_colors, track_num = 3)
  dev.off()
  pdf(file.path(out_dir, "circlize_plot_clean.pdf"), width = 8, height = 8)
  plot_circlize(circ_data, do.label = FALSE, pt.size = 0.5, col.use = col_use,
                kde2d.n = 500, repel = TRUE, label.cex = 1.4)
  add_track(circ_data, group = "seurat_clusters", colors = group_colors, track_num = 2)
  add_track(circ_data, group = "orig.ident", colors = rep_colors, track_num = 3)
  dev.off()
}
make_circlize_pdfs(so, ct_colors, D_pdf)
logmsg("circlize done.")
