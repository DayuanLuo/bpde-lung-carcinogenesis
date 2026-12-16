Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
library(data.table)
library(dplyr)
library(stringr)
library(limma)
library(impute)
library(sva)
library(ggplot2)
library(RColorBrewer)

data_dir <- "02_lung_cancer_datasets"
out_dir <- "03_data_integration"

exp_GSE32863 <- read.csv(file.path(data_dir, "GSE32863/GSE32863_exp.csv"), row.names = 1)
exp_GSE168466 <- read.csv(file.path(data_dir, "GSE168466/GSE168466_exp.csv"), row.names = 1)
exp_GSE18842 <- read.csv(file.path(data_dir, "GSE18842/GSE18842_exp.csv"), row.names = 1)
exp_GSE32665 <- read.csv(file.path(data_dir, "GSE32665/GSE32665_exp.csv"), row.names = 1)
exp_GSE151103 <- read.csv(file.path(data_dir, "GSE151103/GSE151103_exp.csv"), row.names = 1)
exp_GSE67061_GPL17077 <- read.csv(file.path(data_dir, "GSE67061/GSE67061_exp.csv"), row.names = 1)
exp_GSE67061_GPL6480 <- read.csv(file.path(data_dir, "GSE67061/GSE67061-GPL6480_exp.csv"), row.names = 1)

quantiles <- quantile(exp_GSE67061_GPL6480, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE)
need_log <- (quantiles[5] > 100) || ((quantiles[6] - quantiles[1]) > 50 && quantiles[2] > 0)
if (need_log) {
  exp_GSE67061_GPL6480[exp_GSE67061_GPL6480 < 0] <- 0
  exp_GSE67061_GPL6480 <- log2(exp_GSE67061_GPL6480 + 1)
}

exp_GSE32863 <- as.data.frame(normalizeBetweenArrays(exp_GSE32863))
exp_GSE168466 <- as.data.frame(normalizeBetweenArrays(exp_GSE168466))
exp_GSE18842 <- as.data.frame(normalizeBetweenArrays(exp_GSE18842))
exp_GSE32665 <- as.data.frame(normalizeBetweenArrays(exp_GSE32665))
exp_GSE151103 <- as.data.frame(normalizeBetweenArrays(exp_GSE151103))
exp_GSE67061_GPL17077 <- as.data.frame(normalizeBetweenArrays(exp_GSE67061_GPL17077))
exp_GSE67061_GPL6480 <- as.data.frame(normalizeBetweenArrays(exp_GSE67061_GPL6480))

phe_GSE151103 <- read.csv(file.path(data_dir, "GSE151103/GSE151103_pdata.csv"),
                          row.names = 1, check.names = FALSE)
dp_123 <- "Gene expression data from the Affymetrix HuGene 1.1 ST array were available for a total of 123 samples from 69 patients with either adenocarcinoma or squamous cell carcinoma. Data were RMA-treated using Oligo (1.38.0) as part of a larger study and filtered. Specifically, transcript cluster intensity was required to exceed the data set median in 1 or more sample (genefilter 1.56.0), and be designated within the Affymetrix annotation (netaffx build 36) with a cross-hybridisation potential of 1 (unique), a non-missing mRNA assignment and as part of the main design probe set category."
dp_237 <- "Raw expression data for these 237 samples were RMA-treated using Oligo (1.38.0) as part of a larger study and filtered. Specifically, transcript cluster intensity was required to exceed the data set median in 1 or more sample (genefilter 1.56.0), and be designated within the Affymetrix annotation (netaffx build 36) with a cross-hybridisation potential of 1 (unique), a non-missing mRNA assignment and as part of the main design probe set category."
phe_151103_123 <- filter(phe_GSE151103, data_processing == dp_123)
phe_151103_237 <- filter(phe_GSE151103, data_processing == dp_237)

gene_inter <- Reduce(intersect, list(
  rownames(exp_GSE32863), rownames(exp_GSE168466), rownames(exp_GSE18842),
  rownames(exp_GSE32665), rownames(exp_GSE151103),
  rownames(exp_GSE67061_GPL17077), rownames(exp_GSE67061_GPL6480)))

datasets <- list(
  GSE32863 = exp_GSE32863,
  GSE168466 = exp_GSE168466,
  GSE18842 = exp_GSE18842,
  GSE32665 = exp_GSE32665,
  GSE151103_1 = exp_GSE151103[, rownames(phe_151103_123), drop = FALSE],
  GSE151103_2 = exp_GSE151103[, rownames(phe_151103_237), drop = FALSE],
  GSE67061_GPL17077 = exp_GSE67061_GPL17077,
  GSE67061_GPL6480 = exp_GSE67061_GPL6480
)

aligned <- lapply(datasets, function(m) m[gene_inter, , drop = FALSE])
merge_data <- do.call(cbind, aligned)
batch_type <- as.factor(unlist(lapply(names(aligned),
                                      function(nm) rep(nm, ncol(aligned[[nm]])))))

raw_mat <- as.matrix(merge_data)
storage.mode(raw_mat) <- "numeric"
imputed_mat <- impute.knn(raw_mat, k = 10, rowmax = 0.2)$data

corrected_data <- ComBat(imputed_mat, batch_type, par.prior = TRUE)
write.csv(corrected_data, file.path(out_dir, "corrected_data.csv"))

pca_batch_plot <- function(mat, batch, plot_title) {
  pca <- prcomp(t(mat), scale. = TRUE)
  var_exp <- pca$sdev ^ 2 / sum(pca$sdev ^ 2)
  pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                       Batch = factor(batch, levels = unique(batch)))
  n_batch <- length(unique(batch))
  palette <- colorRampPalette(brewer.pal(9, "Set1"))(n_batch)
  ggplot(pca_df, aes(x = PC1, y = PC2, color = Batch, fill = Batch)) +
    geom_point(size = 2, alpha = 0.9) +
    stat_ellipse(geom = "polygon", alpha = 0.14, linetype = 2, show.legend = FALSE) +
    scale_color_manual(values = palette) +
    scale_fill_manual(values = palette) +
    labs(title = plot_title,
         x = paste0("PC1 (", round(var_exp[1] * 100, 1), "%)"),
         y = paste0("PC2 (", round(var_exp[2] * 100, 1), "%)")) +
    theme_bw(base_size = 14)
}

ggsave(file.path(out_dir, "pca_before_combat.pdf"),
       pca_batch_plot(imputed_mat, batch_type, "PCA before batch correction"),
       width = 8, height = 6)
ggsave(file.path(out_dir, "pca_after_combat.pdf"),
       pca_batch_plot(corrected_data, batch_type, "PCA after batch correction"),
       width = 8, height = 6)

recode_group <- function(phe, column, mapping) {
  values <- phe[[column]]
  for (pattern in names(mapping)) {
    values <- gsub(pattern, mapping[[pattern]], values, fixed = TRUE)
  }
  data.frame(group = values, row.names = rownames(phe))
}

phe_GSE32863 <- recode_group(
  read.csv(file.path(data_dir, "GSE32863/GSE32863_pdata.csv"),
           row.names = 1, check.names = FALSE),
  "source_name_ch1",
  c("Lung adenocarcinoma" = "Tumor", "Adjacent non-tumor lung" = "Normal"))

phe_GSE168466 <- recode_group(
  read.csv(file.path(data_dir, "GSE168466/GSE168466_pdata.csv"),
           row.names = 1, check.names = FALSE),
  "source_name_ch1",
  c("Alveolar epithelial carcinoma" = "Tumor",
    "Bronchial epithelial carcinoma" = "Tumor",
    "Bronchoalveolar carcinoma" = "Tumor",
    "Mucinous adenocarcinoma" = "Tumor",
    "normal mucinous adenocarcinoma" = "Tumor",
    "secretory adenocarcinoma" = "Tumor",
    "normal alveolar epithelial" = "Normal",
    "normal bronchial epithelial" = "Normal",
    "normal secretory gland cells" = "Normal",
    "normal terminal bronchiolar epithelium" = "Normal"))

phe_GSE18842 <- recode_group(
  read.csv(file.path(data_dir, "GSE18842/GSE18842_pdata.csv"),
           row.names = 1, check.names = FALSE),
  "source_name_ch1",
  c("Human Lung Tumor" = "Tumor", "Human Lung Control" = "Normal"))

phe_GSE32665 <- recode_group(
  read.csv(file.path(data_dir, "GSE32665/GSE32665_pdata.csv"),
           row.names = 1, check.names = FALSE),
  "source_name_ch1",
  c("adenocarcinoma" = "Tumor", "uninvolved.tissue" = "Normal"))

phe_GSE151103 <- data.frame(group = phe_GSE151103$"tissue:ch1",
                            row.names = rownames(phe_GSE151103))

phe_GSE67061_GPL17077 <- recode_group(
  read.csv(file.path(data_dir, "GSE67061/GSE67061_pdata.csv"),
           row.names = 1, check.names = FALSE),
  "source_name_ch1",
  c("human airway epithelium cells from nonsmokers of malignant lung diseases" = "Tumor",
    "human airway epithelium cells from nonsmokers of benign lung diseases" = "Normal"))

phe_GSE67061_GPL6480 <- recode_group(
  read.csv(file.path(data_dir, "GSE67061/GSE67061-GPL6480_pdata.csv"),
           row.names = 1, check.names = FALSE),
  "source_name_ch1",
  c("lung squamous cell carcinoma tissue" = "Tumor"))

clinical_list <- list(
  phe_GSE32863, phe_GSE168466, phe_GSE18842, phe_GSE32665,
  phe_GSE151103, phe_GSE67061_GPL17077, phe_GSE67061_GPL6480)
merge_clinical <- do.call(rbind, clinical_list)
write.csv(merge_clinical, file.path(out_dir, "merge_clinical.csv"))
