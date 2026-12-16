suppressMessages({
  library(TwoSampleMR)
  library(dplyr)
  library(openxlsx)
  library(ggplot2)
})

BASE <- "15_mendelian_randomization/outputs"
load(file.path(BASE, "working/mr_all.Rdata"))
CSV <- file.path(BASE, "tables")
FIG <- file.path(BASE, "figures")
dir.create(CSV, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

rnd <- function(x, d = 4) ifelse(is.na(x), NA, round(x, d))
add_ci <- function(d) d %>%
  mutate(lo_ci = b - 1.96 * se, up_ci = b + 1.96 * se,
         OR = exp(b), OR_lci = exp(lo_ci), OR_uci = exp(up_ci))

cis_main <- add_ci(mr_cis %>%
  filter(method == "Inverse variance weighted" | method == "Wald ratio"))

info <- data.frame(Item = c("Outcome", "Outcome description", "Ancestry",
    "Outcome sample", "Exposure", "Instrument criteria", "Main methods",
    "Multiple testing", "cis window", "Genes with no instrument", "Generated"),
  Description = c("ieu-a-987", "Lung cancer (TRICL; Wang et al., 2014)",
    "European", "29,863 cases / 55,586 controls", "OpenGWAS eQTL (eqtl-a)",
    "P<5e-8, clumped, F>10",
    "MR Egger, Weighted median, IVW, Simple/Weighted mode; Wald ratio for single-SNP",
    paste0("Bonferroni P<", round(bonf_thr, 5), "; Benjamini-Hochberg FDR"),
    "same chromosome, within gene +/-1 Mb",
    "FABP4 and RAPGEF4: no eligible instrument at P<5e-8, F>10",
    as.character(Sys.Date())))

main_all <- add_ci(mr_res) %>%
  left_join(main_est %>% select(exposure, method, p_BH),
            by = c("exposure", "method")) %>%
  transmute(Gene = exposure, Method = method, `SNP n` = nsnp, Beta = rnd(b),
            SE = rnd(se), `P value` = rnd(pval, 6), `BH FDR` = rnd(p_BH, 6),
            PVE = rnd(pve, 4), OR = rnd(OR), `OR lower` = rnd(OR_lci),
            `OR upper` = rnd(OR_uci))

main_cis <- add_ci(mr_cis) %>%
  transmute(Gene = exposure, Method = method, `SNP n` = nsnp, Beta = rnd(b),
            SE = rnd(se), `P value` = rnd(pval, 6), PVE = rnd(pve_cis, 4),
            OR = rnd(OR), `OR lower` = rnd(OR_lci),
            `OR upper` = rnd(OR_uci))

f_tab <- exp_all %>%
  arrange(exposure, SNP) %>%
  transmute(Gene = exposure, SNP = SNP, Chr = chr.exposure, Pos = pos.exposure,
            Type = ifelse(is_cis, "cis", "trans"),
            `Sample size` = samplesize.exposure, Beta = rnd(beta.exposure),
            `P exposure` = rnd(pval.exposure, 3),
            `F statistics` = rnd(F_statistics, 2))

q_tab <- heter_dat %>%
  transmute(Gene = exposure, Method = method, Q = rnd(Q), `Q df` = Q_df,
            `Q P` = rnd(Q_pval, 6))
p_tab <- pleio_dat %>%
  transmute(Gene = exposure, `Egger intercept` = rnd(egger_intercept),
            SE = rnd(se), `P` = rnd(pval, 6))
loo_tab <- add_ci(loo_dat %>% filter(SNP != "All")) %>%
  transmute(Gene = exposure, `Omitted SNP` = SNP, Beta = rnd(b),
            SE = rnd(se), `P` = rnd(p, 6), OR = rnd(OR),
            `OR lower` = rnd(OR_lci), `OR upper` = rnd(OR_uci))

wb <- createWorkbook()
sheet_map <- list(info = info, main_all = main_all, main_cis = main_cis,
                  instruments = f_tab, heterogeneity = q_tab,
                  pleiotropy = p_tab, leave_one_out = loo_tab)
for (nm in names(sheet_map)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheet_map[[nm]])
}
saveWorkbook(wb, file.path(BASE, "mr_results.xlsx"), overwrite = TRUE)

tabs <- list("0_info" = info, "1_main_all" = main_all, "2_main_cis" = main_cis,
             "3_instruments" = f_tab, "4_heterogeneity" = q_tab,
             "5_pleiotropy" = p_tab, "6_leave_one_out" = loo_tab)
for (nm in names(tabs))
  write.csv(tabs[[nm]], file.path(CSV, paste0(nm, ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")

save_pdf <- function(p, path) ggsave(path, plot = p, height = 4, width = 5,
                                    device = cairo_pdf)
for (g in sort(unique(harmonised_dat$exposure))) {
  gdir <- file.path(FIG, g)
  dir.create(gdir, showWarnings = FALSE, recursive = TRUE)
  mr_g <- mr_res[mr_res$exposure == g, ]
  harm_g <- harmonised_dat[harmonised_dat$exposure == g, ]
  tryCatch(save_pdf(mr_scatter_plot(mr_g, harm_g)[[1]],
                    file.path(gdir, paste0(g, "_scatter.pdf"))),
           error = function(e) NULL)
  rs <- mr_singlesnp(harm_g)
  tryCatch(save_pdf(mr_forest_plot(rs)[[1]],
                    file.path(gdir, paste0(g, "_forest.pdf"))),
           error = function(e) NULL)
  tryCatch(save_pdf(mr_funnel_plot(rs)[[1]],
                    file.path(gdir, paste0(g, "_funnel.pdf"))),
           error = function(e) NULL)
  tryCatch(save_pdf(mr_leaveoneout_plot(mr_leaveoneout(harm_g))[[1]],
                    file.path(gdir, paste0(g, "_leaveoneout.pdf"))),
           error = function(e) NULL)
}

sum_all <- main_est %>% mutate(Panel = "all instruments")
sum_cis <- cis_main %>% mutate(Panel = "cis-only", p_BH = NA, pass_Bonf = NA)
col_keep <- c("exposure", "b", "se", "pval", "OR", "OR_lci", "OR_uci", "Panel")
fd <- bind_rows(sum_all[, col_keep], sum_cis[, col_keep])
fd$exposure <- factor(fd$exposure,
                      levels = rev(sort(unique(fd$exposure))))
p_sum <- ggplot(fd, aes(x = OR, y = exposure, colour = Panel)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_point(position = position_dodge(width = 0.5), size = 2.2) +
  geom_errorbarh(aes(xmin = OR_lci, xmax = OR_uci), height = 0.15,
                 position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c("all instruments" = "#0072b5",
                                 "cis-only" = "#d55e00")) +
  labs(x = "Odds ratio (95% CI)", y = NULL,
       title = "MR against lung cancer (ieu-a-987)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "top")
ggsave(file.path(FIG, "summary_forest.pdf"), plot = p_sum,
       height = 4.5, width = 7, device = cairo_pdf)
message("DONE")
