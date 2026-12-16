Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

DIR_DATA <- "14_shap/outputs/tables"
DIR_MODEL <- "14_shap/outputs/models"
DIR_FIG <- "14_shap/outputs/figures"
invisible(lapply(c(DIR_DATA, DIR_MODEL, DIR_FIG),
                 dir.create, showWarnings = FALSE, recursive = TRUE))

suppressPackageStartupMessages({
  library(caret)
  library(DALEX)
  library(ggplot2)
  library(randomForest)
  library(kernlab)
  library(kernelshap)
  library(pROC)
  library(shapviz)
  library(xgboost)
  library(klaR)
  library(RColorBrewer)
  library(pheatmap)
  library(future)
})

selected_genes <- c("MMP1", "CHEK1", "FABP4", "CFD", "MIF", "AHCY",
                    "TNNC1", "CES1", "MMP13", "MMP12", "KIF11",
                    "TYMS", "RAPGEF4", "CA4")

test_exp <- read.csv("11_ml_preprocessing/test.csv",
                     row.names = 1, check.names = FALSE)
train_exp <- read.csv("11_ml_preprocessing/train.csv",
                      row.names = 1, check.names = FALSE)

train_selected <- train_exp[, c(selected_genes, "Type")]
test_selected <- test_exp[, c(selected_genes, "Type")]
df_expr <- rbind(train_selected, test_selected)
colnames(df_expr)[ncol(df_expr)] <- "Group"
df_expr$Group <- ifelse(df_expr$Group == 0, "Control", "Treatment")
df_expr$Group <- as.factor(df_expr$Group)
df_expr <- na.omit(df_expr)

set.seed(123)
split_idx <- createDataPartition(y = df_expr$Group, p = 0.7, list = FALSE)
train_set <- df_expr[split_idx, ]
test_set <- df_expr[-split_idx, ]
test_labels <- test_set$Group
test_features <- test_set[, -ncol(test_set)]

ml_methods <- data.frame(
  ModelName = c("RF", "SVM", "XGB", "GBM", "KNN"),
  MethodID = c("rf", "svmRadial", "xgbTree", "gbm", "knn"))
color_palette <- c("#cb4936", "#5ac1b3", "#1616c8", "#A12568", "#F499C1",
                   "#F7C394", "#B2A157", "#ade87c", "#000000", "#03C4A1")
set.seed(123)
sub_train <- train_set[sample(seq_len(nrow(train_set)),
                             min(50, nrow(train_set))), ]
sub_ctrl <- trainControl(method = "cv", number = 3, classProbs = TRUE,
                         summaryFunction = twoClassSummary,
                         savePredictions = TRUE)

auc_results <- c(); plot_colors <- c(); first_plot <- TRUE
pdf(file.path(DIR_FIG, "model_roc_comparison.pdf"), width = 6, height = 6)
par(mar = c(5, 5, 4, 2) + 0.1)
for (i in seq_len(nrow(ml_methods))) {
  mid <- ml_methods$MethodID[i]
  mdl <- try(train(Group ~ ., data = sub_train, method = mid,
                   metric = "ROC", trControl = sub_ctrl, verbose = FALSE),
             silent = TRUE)
  if (inherits(mdl, "try-error")) next
  pred_prob <- try(predict(mdl, newdata = test_features, type = "prob"),
                   silent = TRUE)
  if (inherits(pred_prob, "try-error") ||
      !"Treatment" %in% colnames(pred_prob)) next
  roc_obj <- roc(as.numeric(test_labels) - 1,
                 as.numeric(pred_prob[, "Treatment"]), quiet = TRUE)
  auc_val <- as.numeric(roc_obj$auc); auc_ci <- ci.auc(roc_obj, conf.level = 0.95)
  auc_results <- c(auc_results,
                   sprintf("%s: %.03f [%.03f, %.03f]",
                           ml_methods$ModelName[i], auc_val,
                           auc_ci[1], auc_ci[3]))
  plot_colors <- c(plot_colors, color_palette[i])
  plot(roc_obj, print.auc = FALSE, legacy.axes = TRUE, main = "",
       col = color_palette[i], lwd = 3, add = !first_plot)
  first_plot <- FALSE
}
legend("bottomright", auc_results, col = plot_colors, lwd = 3,
       bty = "n", cex = 0.9)
dev.off()

ctrl <- trainControl(method = "repeatedcv", number = 5, classProbs = TRUE,
                     summaryFunction = twoClassSummary,
                     savePredictions = TRUE)
train_set$Group <- relevel(factor(train_set$Group), ref = "Treatment")
X_train <- train_set[, -ncol(train_set), drop = FALSE]

set.seed(123)
final_model <- train(
  Group ~ ., data = data.frame(X_train, Group = train_set$Group),
  method = "svmRadial", preProcess = c("center", "scale"),
  tuneLength = 10, metric = "ROC", trControl = ctrl, prob.model = TRUE)

pred_fun <- function(model, newdata) {
  as.numeric(predict(model, newdata = newdata, type = "prob")[, "Treatment"])
}

set.seed(123)
bg_size <- min(50, nrow(X_train))
bg_X <- X_train[sample(seq_len(nrow(X_train)), bg_size), , drop = FALSE]

plan(multicore)
shap_fit <- kernelshap(object = final_model, X = X_train, bg_X = bg_X,
                       pred_fun = pred_fun, seed = 123, parallel = TRUE)
plan(sequential)

shap_obj <- shapviz(shap_fit, X = X_train)

shap_importance <- sort(colMeans(abs(shap_obj$S)), decreasing = TRUE)
top_features <- names(shap_importance)
theme_bar <- theme_bw() +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "right")
theme_bee <- theme_classic() +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "right")
vir_magma <- list(option = "magma", begin = 0.4, end = 1,
                  direction = 1, alpha = 0.5)

pdf(file.path(DIR_FIG, "shap_importance_bar.pdf"), height = 6, width = 8)
print(sv_importance(shap_obj, kind = "bar", fill = "#cbc1af",
                    show_numbers = TRUE) + theme_bar)
dev.off()

pdf(file.path(DIR_FIG, "shap_importance_beeswarm.pdf"), height = 6, width = 8)
print(sv_importance(shap_obj, kind = "beeswarm", show_numbers = TRUE,
                    viridis_args = vir_magma) + theme_bee)
dev.off()

pdf(file.path(DIR_FIG, "shap_dependence_all.pdf"), height = 6, width = 12)
print(sv_dependence(shap_obj, v = top_features, viridis_args = vir_magma))
dev.off()

force_labels <- df_expr[rownames(X_train), "Group"]
force_probs <- pred_fun(final_model, X_train)
tumor_idx <- which(force_labels == "Treatment")
tumor_med <- median(force_probs[tumor_idx])
force_row <- tumor_idx[which.min(abs(force_probs[tumor_idx] - tumor_med))]

pdf(file.path(DIR_FIG, "shap_force.pdf"), height = 6, width = 8)
print(sv_force(shap_obj, row_id = force_row,
               fill_colors = c("#E75467", "#9B9998")) + theme_bee)
dev.off()

write.csv(df_expr, file.path(DIR_DATA, "working_data.csv"), fileEncoding = "UTF-8")
write.csv(shap_fit$S, file.path(DIR_DATA, "shap_values.csv"))
write.csv(data.frame(feature = names(shap_importance),
                     mean_abs_shap = as.numeric(shap_importance)),
          file.path(DIR_DATA, "shap_importance.csv"), row.names = FALSE)
write.csv(data.frame(baseline = shap_fit$baseline),
          file.path(DIR_DATA, "shap_baseline.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(X_train),
                    predicted_treatment_prob = pred_fun(final_model, X_train)),
          file.path(DIR_DATA, "sample_predicted_probabilities.csv"),
          row.names = FALSE)

saveRDS(final_model, file.path(DIR_MODEL, "svmradial_final_model.rds"))
saveRDS(shap_fit, file.path(DIR_MODEL, "kernelshap_object.rds"))
saveRDS(shap_obj, file.path(DIR_MODEL, "shapviz_object.rds"))

writeLines(capture.output(sessionInfo()),
           "14_shap/outputs/session_info.txt")
message("ALL DONE")
