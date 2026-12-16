Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
library(dplyr)
library(sva)

geo_dir <- "02_lung_cancer_datasets"
external <- list(
  GSE75037 = read.csv(file.path(geo_dir, "GSE75037/GSE75037_exp.csv"), row.names = 1),
  GSE19804 = read.csv(file.path(geo_dir, "GSE19804/GSE19804_exp.csv"), row.names = 1),
  GSE10072 = read.csv(file.path(geo_dir, "GSE10072/GSE10072_exp.csv"), row.names = 1)
)
main_exp <- read.csv("03_data_integration/corrected_data.csv",
                     row.names = 1, check.names = FALSE)

common_genes <- Reduce(intersect, c(lapply(external, rownames),
                                    list(rownames(main_exp))))
blocks <- list(
  GSE75037 = external$GSE75037[common_genes, ],
  GSE19804 = external$GSE19804[common_genes, ],
  GSE10072 = external$GSE10072[common_genes, ],
  main = main_exp[common_genes, ]
)
all_mat <- do.call(cbind, blocks)
batch <- as.factor(unlist(lapply(names(blocks),
                                 function(n) rep(n, ncol(blocks[[n]])))))
corrected <- ComBat(all_mat, batch, par.prior = TRUE)

selected <- read.csv("08_module_target_intersection/intersection_genes.csv",
                     check.names = FALSE)[, 1]
selected <- intersect(selected, rownames(corrected))
sample_by_gene <- t(corrected[selected, ])

train_samples <- colnames(main_exp)
train <- as.data.frame(sample_by_gene[train_samples, ])
clinical <- read.csv("03_data_integration/merge_clinical.csv",
                     row.names = 1, check.names = FALSE)
train$Type <- as.numeric(clinical[train_samples, "group"] == "Tumor")

test_label_map <- list(
  GSE75037 = c("Non-malignant lung" = 0, "Lung cancer" = 1),
  GSE19804 = c("frozen tissue of adjacent normal" = 0,
               "frozen tissue of primary tumor" = 1),
  GSE10072 = c("Normal Lung Tissue" = 0, "Adenocarcinoma of the Lung" = 1)
)

test_parts <- list()
for (g in names(external)) {
  samples <- colnames(external[[g]])
  pdata <- read.csv(file.path(geo_dir, g, paste0(g, "_pdata.csv")),
                    row.names = 1, check.names = FALSE)
  part <- as.data.frame(sample_by_gene[samples, ])
  part$Type <- as.numeric(test_label_map[[g]][pdata[samples, "source_name_ch1"]])
  test_parts[[g]] <- part
}
test <- do.call(rbind, test_parts)

write.csv(train, "11_ml_preprocessing/train.csv")
write.csv(test, "11_ml_preprocessing/test.csv")
