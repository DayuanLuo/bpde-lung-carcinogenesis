library(tidyverse)
library(limma)
source("06_tumor_normal_deg/pca_functions.R")

targets <- read.csv("03_data_integration/merge_clinical.csv",
                    row.names = 1, check.names = FALSE)
targets <- filter(targets, rownames(targets) != "GSM810809")
targets$group <- factor(targets$group)

expr_raw <- read.csv("03_data_integration/corrected_data.csv", check.names = FALSE)
rownames(expr_raw) <- expr_raw[, 1]
expr_raw <- expr_raw[, -1]
expr_raw <- expr_raw[, rownames(targets)]

expr_mat <- as.matrix(expr_raw)
storage.mode(expr_mat) <- "numeric"
expr_mat <- avereps(expr_mat)
expr_mat <- expr_mat[rowMeans(expr_mat) > 0, ]
expr <- as.data.frame(expr_mat)

ggsave("06_tumor_normal_deg/sample_pca.pdf",
       pca_plot(expr, targets$group, show_name = TRUE),
       width = 8, height = 6)

design <- model.matrix(~ 0 + group, data = targets)
colnames(design) <- c("Normal", "Cancer")
contrasts <- makeContrasts(Cancer - Normal, levels = design)

fit <- lmFit(expr, design)
fit <- contrasts.fit(fit, contrasts)
fit <- eBayes(fit)

res_DEG <- topTable(fit, coef = "Cancer-Normal", number = Inf)
res_DEG_sig <- topTable(fit, coef = "Cancer-Normal", number = Inf,
                        p.value = 0.05, lfc = 1)

save(expr, targets, res_DEG, res_DEG_sig,
     file = "06_tumor_normal_deg/deg_results.Rda")

res_DEG_sig <- rownames_to_column(res_DEG_sig, var = "ID")
write.csv(res_DEG_sig, "06_tumor_normal_deg/deg_significant.csv", row.names = FALSE)
