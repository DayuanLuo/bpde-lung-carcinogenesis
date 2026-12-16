suppressMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(dplyr)
})

OUT_DIR <- "15_mendelian_randomization/outputs/working"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

gmap <- data.frame(
  SYMBOL = c("MIF", "FABP4", "CA4", "CES1", "CFD", "RAPGEF4"),
  ENSEMBL = c("ENSG00000240972", "ENSG00000170323", "ENSG00000167434",
              "ENSG00000198848", "ENSG00000197766", "ENSG00000091428"),
  chr = c(22, 8, 17, 16, 19, 2),
  gstart = c(24235000, 82440000, 58190000, 55770000, 6250000, 177900000),
  gend = c(24245000, 82470000, 58260000, 55880000, 6310000, 178400000),
  stringsAsFactors = FALSE)

exposure_id <- paste0("eqtl-a-", gmap$ENSEMBL)
exp_all <- extract_instruments(exposure_id, p1 = 5e-08, clump = TRUE)
stopifnot(nrow(exp_all) > 0)
exp_all$ENSEMBL <- sub("^eqtl-a-", "", exp_all$id.exposure)

R2a <- 2 * exp_all$beta.exposure ^ 2 * exp_all$eaf.exposure *
       (1 - exp_all$eaf.exposure)
R2b <- 2 * exp_all$se.exposure ^ 2 * exp_all$samplesize.exposure *
       exp_all$eaf.exposure * (1 - exp_all$eaf.exposure)
R2 <- R2a / (R2a + R2b)
exp_all$F_statistics <- R2 * (exp_all$samplesize.exposure - 2) / (1 - R2)
exp_all <- exp_all[exp_all$F_statistics > 10, ]

exp_all <- left_join(exp_all, gmap, by = "ENSEMBL")
exp_all$exposure <- exp_all$SYMBOL
exp_all$is_cis <- as.integer(exp_all$chr.exposure) == exp_all$chr &
  exp_all$pos.exposure >= (exp_all$gstart - 1e6) &
  exp_all$pos.exposure <= (exp_all$gend + 1e6)

outcome_dat <- extract_outcome_data(snps = exp_all$SNP, outcomes = "ieu-a-987")
exposure_dat <- exp_all[exp_all$SNP %in% outcome_dat$SNP, ]
harmonised_dat <- harmonise_data(exposure_dat, outcome_dat)

mr_res <- mr(harmonised_dat)
pve <- harmonised_dat %>%
  group_by(id.exposure) %>%
  summarise(pve = sum(beta.exposure ^ 2 /
                      (beta.exposure ^ 2 +
                       samplesize.exposure * se.exposure ^ 2)))
mr_res <- left_join(mr_res, pve, by = "id.exposure")

heter_dat <- mr_heterogeneity(harmonised_dat)
pleio_dat <- mr_pleiotropy_test(harmonised_dat)
loo_dat <- mr_leaveoneout(harmonised_dat)

exp_cis <- exp_all[exp_all$is_cis, ]
harm_cis <- harmonise_data(exp_cis[exp_cis$SNP %in% outcome_dat$SNP, ],
                           outcome_dat)
mr_cis <- mr(harm_cis)
pve_cis <- harm_cis %>%
  group_by(id.exposure) %>%
  summarise(pve_cis = sum(beta.exposure ^ 2 /
                          (beta.exposure ^ 2 +
                           samplesize.exposure * se.exposure ^ 2)))
mr_cis <- left_join(mr_cis, pve_cis, by = "id.exposure")

main_est <- mr_res %>%
  filter(method == "Inverse variance weighted" | method == "Wald ratio") %>%
  mutate(lo_ci = b - 1.96 * se, up_ci = b + 1.96 * se,
         OR = exp(b), OR_lci = exp(lo_ci), OR_uci = exp(up_ci))
main_est$p_BH <- p.adjust(main_est$pval, method = "BH")
bonf_thr <- 0.05 / nrow(main_est)
main_est$pass_Bonf <- main_est$pval < bonf_thr

save(gmap, exp_all, exposure_dat, outcome_dat, harmonised_dat, mr_res,
     heter_dat, pleio_dat, loo_dat, harm_cis, mr_cis, main_est, bonf_thr,
     file = file.path(OUT_DIR, "mr_all.Rdata"))
message("DONE")
