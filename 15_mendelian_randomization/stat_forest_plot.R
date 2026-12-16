suppressMessages({
  library(TwoSampleMR)
  library(forestploter)
  library(grid)
  library(dplyr)
})

BASE <- "15_mendelian_randomization/outputs"
FIG <- file.path(BASE, "figures")
load(file.path(BASE, "working/mr_all.Rdata"))

fmt_p <- function(p) ifelse(p < 1e-3, formatC(p, format = "e", digits = 2),
                            sprintf("%.3f", p))
method_order <- c("Wald ratio", "Inverse variance weighted", "Weighted median",
                  "MR Egger", "Simple mode", "Weighted mode")
genes <- sort(unique(mr_res$exposure))

for (g in genes) {
  d <- generate_odds_ratios(mr_res[mr_res$exposure == g, ]) %>%
    arrange(match(method, method_order))
  dt <- data.frame(
    Method = d$method, nSNP = d$nsnp, P = fmt_p(d$pval),
    CI = paste(rep(" ", 18), collapse = " "),
    `OR (95% CI)` = sprintf("%.3f (%.3f, %.3f)", d$or,
                            d$or_lci95, d$or_uci95),
    check.names = FALSE, stringsAsFactors = FALSE)
  xlim <- c(min(0.8, min(d$or_lci95) - 0.05),
            max(1.2, max(d$or_uci95) + 0.05))
  out_pdf <- file.path(FIG, g, paste0(g, "_stat_forest.pdf"))
  pdf(out_pdf, height = 3.6, width = 10)
  grid.newpage()
  gt <- forest(dt, est = d$or, lower = d$or_lci95, upper = d$or_uci95,
               sizes = 0.32, ci_column = 4, ref_line = 1, xlim = xlim,
               title = paste0(g, " - Lung cancer (ieu-a-987)"))
  grid.draw(gt)
  dev.off()
}

dt_list <- list(); est_v <- c(); lo_v <- c(); up_v <- c()
is_sum <- logical()
for (g in genes) {
  d <- generate_odds_ratios(mr_res[mr_res$exposure == g, ]) %>%
    arrange(match(method, method_order))
  dt_list[[length(dt_list) + 1]] <- data.frame(
    Method = g, nSNP = "", P = "",
    CI = paste(rep(" ", 18), collapse = " "), `OR (95% CI)` = "",
    check.names = FALSE, stringsAsFactors = FALSE)
  is_sum <- c(is_sum, TRUE)
  est_v <- c(est_v, NA); lo_v <- c(lo_v, NA); up_v <- c(up_v, NA)
  for (i in seq_len(nrow(d))) {
    dt_list[[length(dt_list) + 1]] <- data.frame(
      Method = d$method[i], nSNP = d$nsnp[i], P = fmt_p(d$pval[i]),
      CI = paste(rep(" ", 18), collapse = " "),
      `OR (95% CI)` = sprintf("%.3f (%.3f, %.3f)", d$or[i],
                              d$or_lci95[i], d$or_uci95[i]),
      check.names = FALSE, stringsAsFactors = FALSE)
    is_sum <- c(is_sum, FALSE)
    est_v <- c(est_v, d$or[i]); lo_v <- c(est_v, d$or_lci95[i])
    up_v <- c(up_v, d$or_uci95[i])
  }
}
dtm <- do.call(rbind, dt_list)
xlim_m <- c(min(0.8, min(lo_v, na.rm = TRUE) - 0.05),
            max(1.2, max(up_v, na.rm = TRUE) + 0.05))
out_m <- file.path(FIG, "combined_stat_forest.pdf")
pdf(out_m, height = 0.42 * nrow(dtm) + 1.4, width = 11)
grid.newpage()
gtm <- forest(dtm, est = est_v, lower = lo_v, upper = up_v,
              sizes = 0.32, ci_column = 4, ref_line = 1,
              xlim = xlim_m, is_summary = is_sum,
              title = "Four genes (all methods) - Lung cancer (ieu-a-987)")
grid.draw(gtm)
dev.off()
message("DONE")
