Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
set.seed(123)

DIR_TAB <- "12_machine_learning/outputs/tables"
DIR_MOD <- "12_machine_learning/outputs/models"
DIR_FIG <- "12_machine_learning/outputs/figures"
DIR_INFO <- "12_machine_learning/outputs"
invisible(lapply(c(DIR_TAB, DIR_MOD, DIR_FIG),
                 dir.create, showWarnings = FALSE, recursive = TRUE))

suppressPackageStartupMessages({
  library(dplyr); library(tidyverse); library(data.table); library(tgp)
  library(snowfall); library(seqinr); library(plyr); library(randomForestSRC)
  library(glmnet); library(plsRglm); library(gbm); library(mboost); library(e1071)
  library(BART); library(MASS); library(xgboost); library(caret); library(ggplot2)
  library(pheatmap); library(ComplexHeatmap); library(RColorBrewer); library(pROC)
  library(circlize)
})
classVar <- "Type"
cohorts <- c("GSE75037", "GSE19804", "GSE10072")

RF_NTREE <- 1000
RF_SEEDS <- 101:120
VIMP_CUT <- 0.01

RunLasso <- function(Train_set, Train_label, mode, classVar)
  RunEnet(Train_set, Train_label, mode, classVar, alpha = 1)

RunRidge <- function(Train_set, Train_label, mode, classVar)
  RunEnet(Train_set, Train_label, mode, classVar, alpha = 0)

RunEnet <- function(Train_set, Train_label, mode, classVar, alpha) {
  cv.fit <- cv.glmnet(Train_set, Train_label[[classVar]],
                      family = "binomial", alpha = alpha, nfolds = 10)
  fit <- glmnet(Train_set, Train_label[[classVar]], family = "binomial",
                alpha = alpha, lambda = cv.fit$lambda.min)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunStepglm <- function(Train_set, Train_label, mode, classVar, direction) {
  fit <- step(glm(Train_label[[classVar]] ~ ., family = "binomial",
                  data = as.data.frame(Train_set)),
              direction = direction, trace = 0)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunplsRglm <- function(Train_set, Train_label, mode, classVar) {
  cv.plsRglm.res <- cv.plsRglm(Train_label[[classVar]] ~ .,
                               as.data.frame(Train_set), nt = 10, verbose = FALSE)
  fit <- plsRglm(Train_label[[classVar]], as.data.frame(Train_set),
                 modele = "pls-glm-logistic", verbose = FALSE, sparse = TRUE)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunglmBoost <- function(Train_set, Train_label, mode, classVar) {
  data <- cbind(Train_set, Train_label[classVar])
  data[[classVar]] <- as.factor(data[[classVar]])
  fit <- glmboost(eval(parse(text = paste(classVar, "~."))),
                  data = data, family = Binomial())
  cvm <- cvrisk(fit, papply = lapply, folds = cv(model.weights(fit), type = "kfold"))
  fit <- glmboost(eval(parse(text = paste(classVar, "~."))), data = data,
                  family = Binomial(),
                  control = boost_control(mstop = max(mstop(cvm), 40)))
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunLDA <- function(Train_set, Train_label, mode, classVar) {
  data <- as.data.frame(Train_set)
  data[[classVar]] <- as.factor(Train_label[[classVar]])
  fit <- train(eval(parse(text = paste(classVar, "~."))), data = data, method = "lda",
               trControl = trainControl(method = "cv"))
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunNaiveBayes <- function(Train_set, Train_label, mode, classVar) {
  data <- cbind(Train_set, Train_label[classVar])
  data[[classVar]] <- as.factor(data[[classVar]])
  fit <- naiveBayes(eval(parse(text = paste(classVar, "~."))), data = data)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunRF <- function(Train_set, Train_label, mode, classVar) {
  Train_label[[classVar]] <- as.factor(Train_label[[classVar]])
  set.seed(RF_SEEDS[1])
  fit <- rfsrc(formula(paste0(classVar, "~.")),
               data = cbind(Train_set, Train_label[classVar]),
               ntree = RF_NTREE, nodesize = 5, importance = TRUE,
               proximity = TRUE, forest = TRUE)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunGBM <- function(Train_set, Train_label, mode, classVar) {
  fit <- gbm(Train_label[[classVar]] ~ ., as.data.frame(Train_set),
             distribution = "bernoulli", n.trees = 10000, interaction.depth = 3,
             n.minobsinnode = 10, shrinkage = 0.001, cv.folds = 10, n.cores = 6)
  best <- which.min(fit$cv.error)
  fit <- gbm(Train_label[[classVar]] ~ ., as.data.frame(Train_set),
             distribution = "bernoulli", n.trees = best, interaction.depth = 3,
             n.minobsinnode = 10, shrink = 0.001, n.cores = 8)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunXGBoost <- function(Train_set, Train_label, mode, classVar) {
  indexes <- createFolds(Train_label[[classVar]], k = 5, list = TRUE)
  CV <- unlist(lapply(indexes, function(pt) {
    dtrain <- xgb.DMatrix(Train_set[-pt, ], label = Train_label[-pt, ])
    dtest <- xgb.DMatrix(Train_set[pt, ], label = Train_label[pt, ])
    bst <- xgb.train(data = dtrain, max.depth = 2, eta = 1, nthread = 2,
                     nrounds = 10, watchlist = list(train = dtrain, test = dtest),
                     objective = "binary:logistic", verbose = FALSE)
    which.min(bst$evaluation_log$test_logloss)
  }))
  nround <- as.numeric(names(which.max(table(CV))))
  fit <- xgboost(Train_set, label = Train_label[[classVar]], max.depth = 2, eta = 1,
                 nthread = 2, nrounds = nround, objective = "binary:logistic",
                 verbose = FALSE)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunSVM <- function(Train_set, Train_label, mode, classVar) {
  data <- as.data.frame(Train_set)
  data[[classVar]] <- as.factor(Train_label[[classVar]])
  fit <- svm(eval(parse(text = paste(classVar, "~."))), data = data, probability = TRUE)
  fit$subFeature <- colnames(Train_set)
  if (mode == "Model") return(fit) else return(ExtractVar(fit))
}

RunML <- function(method, Train_set, Train_label, mode = "Model", classVar) {
  method <- gsub(" ", "", method)
  method_name <- gsub("(\\w+)\\[(.+)\\]", "\\1", method)
  method_param <- gsub("(\\w+)\\[(.+)\\]", "\\2", method)
  method_param <- switch(method_name,
    "Enet" = list(alpha = as.numeric(gsub("alpha=", "", method_param))),
    "Stepglm" = list(direction = method_param),
    NULL)
  message("Run ", method_name, " ", mode, " using ", ncol(Train_set), " variables")
  args <- list(Train_set = Train_set, Train_label = Train_label,
               mode = mode, classVar = classVar)
  do.call(paste0("Run", method_name), c(args, method_param))
}

ExtractVar <- function(fit) {
  Feature <- quiet(switch(class(fit)[1],
    "lognet" = rownames(coef(fit))[which(coef(fit)[, 1] != 0)],
    "glm" = names(coef(fit)),
    "svm.formula" = fit$subFeature,
    "train" = fit$coefnames,
    "glmboost" = names(coef(fit)[abs(coef(fit)) > 0]),
    "plsRglmmodel" = rownames(fit$Coeffs)[fit$Coeffs != 0],
    "rfsrc" = names(which(fit$importance[, 1] > VIMP_CUT)),
    "gbm" = { s <- summary.gbm(fit, plotit = FALSE)
              rownames(s)[s$rel.inf > 0] },
    "xgb.Booster" = fit$subFeature,
    "naiveBayes" = fit$subFeature))
  setdiff(Feature, c("(Intercept)", "Intercept"))
}

CalPredictScore <- function(fit, new_data, type = "lp") {
  new_data <- new_data[, fit$subFeature, drop = FALSE]
  RS <- quiet(switch(class(fit)[1],
    "lognet" = predict(fit, type = "response", as.matrix(new_data)),
    "glm" = predict(fit, type = "response", as.data.frame(new_data)),
    "svm.formula" = {
      prob <- attr(predict(fit, as.data.frame(new_data), probability = TRUE),
                   "probabilities")
      if ("1" %in% colnames(prob)) prob[, "1"] else prob[, 1] },
    "train" = {
      prob <- predict(fit, new_data, type = "prob")
      if ("1" %in% colnames(prob)) prob[, "1"] else prob[, 1] },
    "glmboost" = predict(fit, type = "response", as.data.frame(new_data)),
    "plsRglmmodel" = predict(fit, type = "response", as.data.frame(new_data)),
    "rfsrc" = {
      pred <- predict(fit, as.data.frame(new_data))$predicted
      if (is.matrix(pred)) pred[, "1"] else pred },
    "gbm" = predict(fit, type = "response", as.data.frame(new_data)),
    "xgb.Booster" = predict(fit, as.matrix(new_data)),
    "naiveBayes" = {
      prob <- predict(object = fit, type = "raw", newdata = new_data)
      if ("1" %in% colnames(prob)) prob[, "1"] else prob[, 1] }))
  RS <- as.numeric(RS)
  if (length(RS) != nrow(new_data)) RS <- rep(NA_real_, nrow(new_data))
  names(RS) <- rownames(new_data)
  RS
}

quiet <- function(..., messages = FALSE, cat = FALSE) {
  if (!cat) { sink(tempfile()); on.exit(sink()) }
  if (messages) eval(...) else suppressMessages(eval(...))
}

fit_scale <- function(mat) {
  ct <- colMeans(mat); sc <- apply(mat, 2, sd)
  sc[sc == 0 | is.na(sc)] <- 1
  list(center = ct, scale = sc)
}
apply_scale <- function(mat, sp) scale(mat, center = sp$center, scale = sp$scale)

build_models <- function(Train_set, Train_class, methods, preTrain.method, classVar) {
  set.seed(123)
  preTrain.var <- list()
  for (m in preTrain.method)
    preTrain.var[[m]] <- RunML(m, Train_set, Train_class, "Variable", classVar)
  preTrain.var[["simple"]] <- colnames(Train_set)

  model <- list()
  for (method in methods) {
    parts <- strsplit(method, "\\+")[[1]]
    if (length(parts) == 1) parts <- c("simple", parts)
    vars <- preTrain.var[[parts[1]]]
    if (length(vars) <= 2) {
      message("  SKIP ", method, " (", length(vars), " vars)"); next
    }
    fit <- RunML(parts[2], Train_set[, vars, drop = FALSE],
                 Train_class, "Model", classVar)
    if (length(ExtractVar(fit)) <= 2) message("  DROP ", method)
    else model[[method]] <- fit
  }
  model
}

SimpleHeatmap <- function(Cindex_mat, avg_Cindex, CohortCol, barCol,
                          cellwidth = 1, cellheight = 0.5,
                          cluster_columns, cluster_rows) {
  col_ha <- columnAnnotation(Cohort = colnames(Cindex_mat),
                             col = list(Cohort = CohortCol),
                             show_annotation_name = FALSE)
  row_ha <- rowAnnotation(bar = anno_barplot(avg_Cindex, bar_width = 0.8,
                          border = FALSE, gp = gpar(fill = barCol, col = NA),
                          add_numbers = TRUE, numbers_offset = unit(-10, "mm"),
                          axis_param = list(labels_rot = 0),
                          numbers_gp = gpar(fontsize = 9, col = "white"),
                          width = unit(3, "cm")),
                          show_annotation_name = FALSE)
  Heatmap(as.matrix(Cindex_mat), name = "AUC",
          right_annotation = row_ha, top_annotation = col_ha,
          col = c("#4195C1", "#FFFFFF", "#FFBC90"),
          rect_gp = gpar(col = "black", lwd = 1),
          cluster_columns = cluster_columns, cluster_rows = cluster_rows,
          show_column_names = FALSE, show_row_names = TRUE, row_names_side = "left",
          width = unit(cellwidth * ncol(Cindex_mat) + 2, "cm"),
          height = unit(cellheight * nrow(Cindex_mat), "cm"),
          column_split = factor(colnames(Cindex_mat), levels = colnames(Cindex_mat)),
          column_title = NULL,
          cell_fun = function(j, i, x, y, w, h, col)
            grid.text(format(Cindex_mat[i, j], digits = 3, nsmall = 3),
                      x, y, gp = gpar(fontsize = 10)))
}

fit_stabilized_rf <- function(Train_set, Train_class, classVar) {
  data <- as.data.frame(Train_set)
  data[[classVar]] <- as.factor(Train_class[[classVar]])
  fits <- list(); vimp_mat <- NULL
  for (sd.seed in RF_SEEDS) {
    f <- rfsrc(formula(paste0(classVar, "~.")), data = data,
               ntree = RF_NTREE, nodesize = 5, importance = TRUE,
               proximity = FALSE, forest = TRUE, seed = sd.seed)
    fits[[as.character(sd.seed)]] <- f
    vimp_mat <- cbind(vimp_mat, f$importance[, 1])
  }
  colnames(vimp_mat) <- paste0("seed", RF_SEEDS)
  rownames(vimp_mat) <- colnames(Train_set)
  mean_vimp <- rowMeans(vimp_mat)
  structure(list(fits = fits, vimp_mat = vimp_mat,
                 mean_vimp = mean_vimp,
                 subFeature = names(which(mean_vimp > VIMP_CUT))),
            class = "StabRF")
}

predict_stabilized_rf <- function(stab, new_set) {
  newdf <- as.data.frame(new_set)
  pmat <- sapply(stab$fits, function(f) {
    pr <- predict(f, newdf)$predicted
    if (is.matrix(pr)) pr[, "1"] else pr
  })
  p <- rowMeans(pmat); names(p) <- rownames(new_set); p
}

message("==== Read data ====")
Train_data <- read.table("11_ml_preprocessing/train.csv",
                         header = TRUE, sep = ",", check.names = FALSE,
                         row.names = 1, stringsAsFactors = FALSE)
Test_data <- read.table("11_ml_preprocessing/test.csv",
                        header = TRUE, sep = ",", check.names = FALSE,
                        row.names = 1, stringsAsFactors = FALSE)
Train_expr <- as.matrix(Train_data[, 1:(ncol(Train_data) - 1), drop = FALSE])
Train_class <- Train_data[, ncol(Train_data), drop = FALSE]
Test_expr0 <- as.matrix(Test_data[, 1:(ncol(Test_data) - 1), drop = FALSE])

load_pdata <- function(path, cohort) {
  x <- read.csv(path); x$Cohort <- cohort; x[, c(1, ncol(x))]
}
pdata_all <- rbind(
  load_pdata("02_lung_cancer_datasets/GSE75037/GSE75037_pdata.csv", "GSE75037"),
  load_pdata("02_lung_cancer_datasets/GSE19804/GSE19804_pdata.csv", "GSE19804"),
  load_pdata("02_lung_cancer_datasets/GSE10072/GSE10072_pdata.csv", "GSE10072"))
Test_class_raw <- Test_data[, ncol(Test_data), drop = FALSE]
Test_class <- merge(Test_class_raw, pdata_all, by.x = 0, by.y = 1)
rownames(Test_class) <- Test_class$Row.names
Test_class <- Test_class[, -1][, c("Cohort", "Type")]

comgene <- intersect(colnames(Train_expr), colnames(Test_expr0))
Train_expr <- Train_expr[, comgene, drop = FALSE]
Test_expr <- Test_expr0[, comgene, drop = FALSE]
sp_full <- fit_scale(Train_expr)
Train_set <- apply_scale(Train_expr, sp_full)
Test_set <- apply_scale(Test_expr, sp_full)

methodRT <- read.table("12_machine_learning/refer.txt", header = TRUE,
                      sep = "\t", check.names = FALSE)
methods <- gsub("-| ", "", methodRT$Model)
preTrain.method <- unique(unlist(lapply(strsplit(methods, "\\+"),
                                       function(x) rev(x)[-1])))
message("Model combinations: ", length(methods),
        "; selectors: ", length(preTrain.method))

message("==== Nested cross-validation ====")
K <- 5
folds <- createFolds(Train_class[[classVar]], k = K, list = TRUE)
oof_pred <- matrix(NA_real_, nrow = nrow(Train_set), ncol = length(methods),
                   dimnames = list(rownames(Train_set), methods))
perfold_rows <- list()

for (k in seq_len(K)) {
  message("---- Outer fold ", k, "/", K, " ----")
  ho_idx <- folds[[k]]
  tr_idx <- setdiff(seq_len(nrow(Train_set)), ho_idx)
  inner <- build_models(Train_set[tr_idx, , drop = FALSE],
                        Train_class[tr_idx, , drop = FALSE],
                        methods, preTrain.method, classVar)
  for (name in names(inner)) {
    p <- CalPredictScore(inner[[name]], Train_set[ho_idx, , drop = FALSE])
    oof_pred[ho_idx, name] <- p
    if (length(unique(Train_class[ho_idx, classVar])) == 2)
      perfold_rows[[length(perfold_rows) + 1]] <-
        data.frame(Fold = k, Method = name,
                   AUC = as.numeric(roc(Train_class[ho_idx, classVar],
                                        p, quiet = TRUE)$auc))
  }
}

nested_auc <- setNames(sapply(methods, function(name) {
  p <- oof_pred[, name]; ok <- !is.na(p)
  if (sum(ok) == 0) NA_real_
  else as.numeric(roc(Train_class[[classVar]][ok], p[ok], quiet = TRUE)$auc)
}), methods)

nested_df <- data.frame(Method = names(nested_auc), NestedCV_AUC = nested_auc)
perfold_df <- do.call(rbind, perfold_rows)
oof_df <- data.frame(id = rownames(oof_pred),
                     Type = Train_class[[classVar]], oof_pred,
                     check.names = FALSE)
write.table(nested_df, file.path(DIR_TAB, "nested_cv_auc.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(perfold_df, file.path(DIR_TAB, "nested_cv_per_fold_auc.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(oof_df, file.path(DIR_TAB, "nested_oof_predictions.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

message("==== Full final modeling ====")
final.model <- build_models(Train_set, Train_class, methods,
                           preTrain.method, classVar)

message("==== Stabilized random forest signature ====")
final.rf <- fit_stabilized_rf(Train_set, Train_class, classVar)
final.model[["RF"]] <- final.rf
saveRDS(final.model, file.path(DIR_MOD, "ml_models.rds"))

logisticmodel <- lapply(names(final.model), function(name) {
  fit <- final.model[[name]]
  genes <- if (inherits(fit, "StabRF")) fit$subFeature else ExtractVar(fit)
  tmp <- glm(Train_class[[classVar]] ~ ., family = "binomial",
             data = as.data.frame(Train_set[, genes, drop = FALSE]))
  tmp$subFeature <- genes; tmp
})
names(logisticmodel) <- names(final.model)
saveRDS(logisticmodel, file.path(DIR_MOD, "logistic_models.rds"))

gene_df <- do.call(rbind, lapply(names(final.model), function(name) {
  fit <- final.model[[name]]
  genes <- if (inherits(fit, "StabRF")) fit$subFeature else ExtractVar(fit)
  data.frame(Method = name, features = genes)
}))
write.table(gene_df, file.path(DIR_TAB, "model_genes.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

rf_tab <- data.frame(gene = rownames(final.rf$vimp_mat),
                     final.rf$vimp_mat, meanVIMP = final.rf$mean_vimp,
                     selected = rownames(final.rf$vimp_mat) %in%
                                final.rf$subFeature)
write.table(rf_tab, file.path(DIR_TAB, "rf_stabilized_importance.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

message("==== External independent validation ====")
rf_p_all <- predict_stabilized_rf(final.rf, Test_set)
rf_p <- as.numeric(rf_p_all[rownames(Test_class)])
ext_pred <- data.frame(id = rownames(Test_class),
                       Cohort = Test_class$Cohort,
                       Type = Test_class$Type, RF = rf_p,
                       stringsAsFactors = FALSE, check.names = FALSE)
rf_auc_rows <- lapply(cohorts, function(co) {
  ids <- rownames(Test_class)[Test_class$Cohort == co]
  ci <- as.numeric(ci.auc(roc(Test_class[ids, "Type"],
                              rf_p[Test_class$Cohort == co],
                              quiet = TRUE), method = "delong"))
  data.frame(Method = "RF", Cohort = co, AUC = ci[2],
             CI_low = ci[1], CI_high = ci[3])
})

ext_rows <- list()
for (name in setdiff(names(final.model), "RF")) {
  p <- CalPredictScore(final.model[[name]], Test_set)
  p <- as.numeric(p); names(p) <- rownames(Test_set)
  ext_pred[[name]] <- as.numeric(p[rownames(Test_class)])
  for (co in cohorts) {
    ids <- rownames(Test_class)[Test_class$Cohort == co]
    yy <- Test_class[ids, "Type"]; pp <- p[ids]
    ci <- as.numeric(ci.auc(roc(yy, pp, quiet = TRUE), method = "delong"))
    ext_rows[[length(ext_rows) + 1]] <-
      data.frame(Method = name, Cohort = co, AUC = ci[2],
                 CI_low = ci[1], CI_high = ci[3])
  }
}
ext_df <- do.call(rbind, c(rf_auc_rows, ext_rows))
write.table(ext_df, file.path(DIR_TAB, "external_auc_ci.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(ext_pred, file.path(DIR_TAB, "external_risk_matrix.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

message("==== Figures ====")
model_names <- names(final.model)
ext_mat <- matrix(NA_real_, nrow = length(model_names), ncol = 3,
                  dimnames = list(model_names, cohorts))
for (i in seq_len(nrow(ext_df)))
  ext_mat[ext_df$Method[i], ext_df$Cohort[i]] <- ext_df$AUC[i]
nested_vec <- setNames(ifelse(model_names %in% names(nested_auc),
                              nested_auc[model_names], NA_real_), model_names)
all4 <- cbind(Train = nested_vec, ext_mat)
avg4 <- rowMeans(all4, na.rm = TRUE)
ord4 <- names(sort(avg4, decreasing = TRUE)); all4 <- all4[ord4, ]
CohortCol <- brewer.pal(4, "Paired"); names(CohortCol) <- colnames(all4)
hm <- SimpleHeatmap(all4, as.numeric(format(avg4[ord4], digits = 3, nsmall = 3)),
                    CohortCol, "steelblue", 1, 0.5, FALSE, FALSE)
pdf(file.path(DIR_FIG, "auc_heatmap.pdf"),
    width = 1 * ncol(all4) + 6, height = 0.5 * nrow(all4) * 0.45)
draw(hm, heatmap_legend_side = "right",
     annotation_legend_side = "right"); dev.off()

roc_df <- do.call(rbind, lapply(cohorts, function(co) {
  ids <- rownames(Test_class)[Test_class$Cohort == co]
  yy <- Test_class[ids, "Type"]; pp <- rf_p[Test_class$Cohort == co]
  r <- roc(yy, pp, quiet = TRUE)
  data.frame(FPR = 1 - r$specificities, TPR = r$sensitivities, Cohort = co,
             lab = sprintf("%s AUC=%.3f (%.3f-%.3f)", co,
                           as.numeric(auc(r)), ci.auc(r)[1], ci.auc(r)[3]))
}))
p1 <- ggplot(roc_df, aes(FPR, TPR, color = Cohort)) +
  geom_line(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, lty = 2, color = "grey50") +
  labs(title = "Random forest", x = "1-Specificity", y = "Sensitivity") +
  coord_equal() + theme_bw()
ggsave(file.path(DIR_FIG, "rf_roc.pdf"), p1, width = 6, height = 6)

cal_curve <- function(yy, pp, nbin = 10) {
  br <- unique(quantile(pp, probs = seq(0, 1, length.out = nbin + 1),
                        na.rm = TRUE))
  bin <- cut(pp, breaks = br, include.lowest = TRUE)
  do.call(rbind, lapply(split(data.frame(yy = yy, pp = pp), bin), function(z)
    data.frame(pred = mean(z$pp), obs = mean(z$yy), n = nrow(z))))
}
cal_df <- do.call(rbind, lapply(cohorts, function(co) {
  d <- cal_curve(Test_class[Test_class$Cohort == co, "Type"],
                 rf_p[Test_class$Cohort == co])
  d$Cohort <- co; d
}))
p2 <- ggplot(cal_df, aes(pred, obs, color = Cohort)) +
  geom_point() + geom_line() +
  geom_abline(slope = 1, intercept = 0, lty = 2, color = "grey50") +
  xlim(0, 1) + ylim(0, 1) + coord_equal() +
  labs(x = "Predicted probability", y = "Observed fraction") + theme_bw()
ggsave(file.path(DIR_FIG, "rf_calibration.pdf"), p2, width = 6, height = 6)

dca_curve <- function(yy, pp, thr = seq(0.01, 0.99, 0.01)) {
  n <- length(yy); prev <- mean(yy)
  mb <- sapply(thr, function(t) {
    pr <- as.numeric(pp >= t)
    tp <- sum(pr == 1 & yy == 1); fp <- sum(pr == 1 & yy == 0)
    tp / n - (fp / n) * (t / (1 - t))
  })
  data.frame(threshold = thr, model = mb,
             treat_all = prev - (1 - prev) * (thr / (1 - thr)),
             treat_none = 0)
}
for (co in cohorts) {
  d <- dca_curve(Test_class[Test_class$Cohort == co, "Type"],
                 rf_p[Test_class$Cohort == co])
  long <- rbind(data.frame(thr = d$threshold, nb = d$model,
                           Strategy = "Model"),
                data.frame(thr = d$threshold, nb = d$treat_all,
                           Strategy = "Treat all"),
                data.frame(thr = d$threshold, nb = d$treat_none,
                           Strategy = "Treat none"))
  p3 <- ggplot(long, aes(thr, nb, color = Strategy)) + geom_line() +
    labs(x = "Threshold probability", y = "Net benefit", title = co) +
    theme_bw()
  ggsave(file.path(DIR_FIG, paste0("rf_dca_", co, ".pdf")),
         p3, width = 6, height = 6)
}

writeLines(capture.output(sessionInfo()),
           file.path(DIR_INFO, "session_info.txt"))
message("ALL DONE. Final random forest signature: ",
        paste(final.rf$subFeature, collapse = ", "))
