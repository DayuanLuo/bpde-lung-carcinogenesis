Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
set.seed(123)

DIR_TAB <- "13_roc_dca_nomogram/outputs/tables"
DIR_MOD <- "13_roc_dca_nomogram/outputs/models"
DIR_FIG <- "13_roc_dca_nomogram/outputs/figures"
invisible(lapply(c(DIR_TAB, DIR_MOD, DIR_FIG),
                 dir.create, showWarnings = FALSE, recursive = TRUE))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyverse)
  library(rms)
  library(regplot)
  library(rmda)
  library(pROC)
  library(ggplot2)
})

selected_genes <- c("MMP1", "CHEK1", "FABP4", "CFD", "MIF", "AHCY", "TNNC1",
                    "CES1", "MMP13", "MMP12", "KIF11", "TYMS", "RAPGEF4", "CA4")
message("Signature size: ", length(selected_genes))

test_exp <- read.csv("11_ml_preprocessing/test.csv", row.names = 1)
train_exp <- read.csv("11_ml_preprocessing/train.csv", row.names = 1)

keep_cols <- c(selected_genes, "Type")
test_selected <- test_exp[, keep_cols, drop = FALSE]
train_selected <- train_exp[, keep_cols, drop = FALSE]

df_expr <- rbind(train_selected, test_selected)
colnames(df_expr)[ncol(df_expr)] <- "GroupType"
write.csv(df_expr, file.path(DIR_TAB, "working_data.csv"))

ddinfo <- datadist(df_expr)
options(datadist = "ddinfo")

model_vars <- setdiff(colnames(df_expr), "GroupType")
reg_formula <- as.formula(paste("GroupType ~",
                                paste(model_vars, collapse = " + ")))

lrm_fit <- rms::lrm(reg_formula, data = df_expr, x = TRUE, y = TRUE)
nomo_obj <- rms::nomogram(lrm_fit, fun = plogis,
                          fun.at = c(0.001, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99),
                          lp = FALSE, funlabel = "Disease Risk")
pdf(file.path(DIR_FIG, "nomogram.pdf"), height = 6, width = 8)
plot(nomo_obj)
dev.off()

calibrate_obj <- calibrate(lrm_fit, method = "boot", B = 1000)
pdf(file.path(DIR_FIG, "calibration.pdf"), height = 5, width = 5)
plot(calibrate_obj, xlab = "Predicted", ylab = "Observed", sub = FALSE)
dev.off()

df_expr$GroupType <- as.numeric(factor(df_expr$GroupType)) - 1
set.seed(123456)
dca_obj <- decision_curve(
  formula = reg_formula, data = df_expr,
  thresholds = seq(0, 1, by = 0.01),
  family = binomial(link = "logit"),
  bootstraps = 100)
pdf(file.path(DIR_FIG, "decision_curve.pdf"), height = 5, width = 5)
plot_decision_curve(dca_obj, xlab = "Threshold Probability", col = "orange",
                    confidence.intervals = TRUE, standardize = TRUE,
                    cost.benefit.axis = TRUE, legend.position = "bottomleft")
dev.off()

write.csv(df_expr, file.path(DIR_TAB, "filtered_expression_matrix.csv"), quote = FALSE)
write.csv(as.data.frame(dca_obj$derived.data),
          file.path(DIR_TAB, "decision_curve_data.csv"))

pred_probs <- predict(lrm_fit, newdata = df_expr, type = "fitted")
df_out <- data.frame(Sample = rownames(df_expr),
                     GroupType = df_expr$GroupType,
                     Predicted_Prob = pred_probs)
write.csv(df_out, file.path(DIR_TAB, "sample_predicted_probabilities.csv"))

coef_df <- as.data.frame(summary(lrm_fit))
if ("Effect" %in% names(coef_df) & "S.E." %in% names(coef_df)) {
  coef_df$Effect <- as.numeric(as.character(coef_df$Effect))
  coef_df$`S.E.` <- as.numeric(as.character(coef_df$`S.E.`))
  coef_df$OR <- exp(coef_df$Effect)
  coef_df$OR_low <- exp(coef_df$Effect - 1.96 * coef_df$`S.E.`)
  coef_df$OR_high <- exp(coef_df$Effect + 1.96 * coef_df$`S.E.`)
  write.csv(coef_df, file.path(DIR_TAB, "model_coefficients.csv"),
            row.names = FALSE)
  or_selected <- coef_df[!is.na(coef_df$OR) & coef_df$OR > 1, ]
  write.csv(or_selected, file.path(DIR_TAB, "model_or_gt1.csv"),
            row.names = FALSE)
  if ("P" %in% names(coef_df)) {
    sig_coef <- coef_df[!is.na(coef_df$P) & coef_df$P < 0.05, ]
    write.csv(sig_coef, file.path(DIR_TAB, "model_significant_coefficients.csv"),
              row.names = FALSE)
  }
}

median_point <- sapply(df_expr[, model_vars, drop = FALSE], median)
median_df <- as.data.frame(t(median_point))
median_df$GroupType <- 1
rownames(median_df) <- "AllMedian"

pdf(file.path(DIR_FIG, "regplot.pdf"), height = 7, width = 9)
regplot(lrm_fit, showP = TRUE, rank = "sd",
        observation = median_df, title = "Prediction Nomogram")
dev.off()

roc_y <- as.numeric(df_expr$GroupType)
roc_obj <- roc(roc_y, pred_probs, levels = c(0, 1), direction = "<")

my_cols <- c("#E64B35FF", "#5470c6", "#91cc75", "#fac858", "#ee6666", "#73c0de")
while (length(my_cols) < length(model_vars) + 1) {
  my_cols <- c(my_cols, rainbow(length(model_vars) + 1 - length(my_cols)))
}

auc_val <- as.numeric(auc(roc_obj))
auc_ci <- ci(roc_obj)
pdf(file.path(DIR_FIG, "model_roc.pdf"), height = 6, width = 8)
par(mar = c(5, 6, 4, 2) + 0.1, cex = 1.3)
plot(1 - roc_obj$specificities, roc_obj$sensitivities, type = "l",
     col = my_cols[1], lwd = 4, xlab = "1 - Specificity", ylab = "Sensitivity",
     main = "Model ROC Curve", cex.lab = 1.4, cex.axis = 1.15,
     cex.main = 1.45, xlim = c(0, 1), ylim = c(0, 1))
abline(0, 1, lty = 2, col = "gray70", lwd = 2)
legend("bottomright",
       legend = sprintf("AUC = %.3f (95%% CI: %.3f, %.3f)",
                        auc_val, auc_ci[1], auc_ci[2]),
       col = my_cols[1], lwd = 4, bty = "n", cex = 1.2)
dev.off()

expression_threshold <- median(as.matrix(df_expr[, model_vars, drop = FALSE]),
                               na.rm = TRUE)
roc_list <- list(); auc_list <- c(); leglab <- c()

pdf(file.path(DIR_FIG, "gene_roc.pdf"), height = 5, width = 5)
par(mar = c(5, 6, 4, 2) + 0.1, cex = 1.3)
plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "1 - Specificity", ylab = "Sensitivity",
     main = "Gene ROC Curves", cex.lab = 1.4, cex.axis = 1.15,
     cex.main = 1.45)
abline(0, 1, lty = 2, col = "gray70", lwd = 2)
lab <- df_expr$GroupType

for (i in seq_along(model_vars)) {
  g <- model_vars[i]
  gene_exp <- df_expr[[g]]
  keep <- !(is.na(gene_exp) | is.na(lab))
  gene_exp_i <- gene_exp[keep]
  lab_i <- lab[keep]
  if (length(gene_exp_i) < 5 || length(unique(lab_i)) < 2) {
    message("Skip ", g); next
  }
  mexp <- mean(gene_exp_i, na.rm = TRUE)
  roc_y_i <- if (mexp > expression_threshold)
    1 - as.numeric(lab_i) else as.numeric(lab_i)
  cur_roc <- pROC::roc(response = roc_y_i, predictor = gene_exp_i,
                       quiet = TRUE, na.rm = TRUE)
  if (is.null(cur_roc)) next
  cur_auc <- as.numeric(pROC::auc(cur_roc))
  if (!is.na(cur_auc) && cur_auc < 0.5) {
    cur_roc <- pROC::roc(response = roc_y_i, predictor = -gene_exp_i,
                         quiet = TRUE, na.rm = TRUE)
    cur_auc <- as.numeric(pROC::auc(cur_roc))
  }
  lines(1 - cur_roc$specificities, cur_roc$sensitivities,
        col = my_cols[i + 1], lwd = 3)
  roc_list[[g]] <- cur_roc
  auc_list <- c(auc_list, cur_auc)
  leglab <- c(leglab, sprintf("%s   AUC=%.3f", g, cur_auc))
}
legend("bottomright", legend = leglab,
       col = my_cols[seq_along(leglab) + 1], lwd = 3, cex = 0.7, bty = "n")
dev.off()

gene_auc_df <- data.frame(Gene = model_vars, AUC = auc_list)
write.csv(gene_auc_df, file.path(DIR_TAB, "individual_gene_auc.csv"),
          row.names = FALSE)

saveRDS(lrm_fit, file.path(DIR_MOD, "lrm_model.rds"))
saveRDS(dca_obj, file.path(DIR_MOD, "dca_object.rds"))
saveRDS(nomo_obj, file.path(DIR_MOD, "nomogram_object.rds"))

writeLines(capture.output(sessionInfo()),
           "13_roc_dca_nomogram/outputs/session_info.txt")
message("ALL DONE. Model AUC = ", round(auc_val, 4),
        " (", round(auc_ci[1], 4), "-", round(auc_ci[2], 4), ")")
