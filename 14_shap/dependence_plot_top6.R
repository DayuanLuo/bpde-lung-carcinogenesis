options(stringsAsFactors = FALSE)
library(shapviz)

shap_obj <- readRDS("14_shap/outputs/models/shapviz_object.rds")

top6 <- c("MIF", "FABP4", "CA4", "CES1", "CFD", "RAPGEF4")
vir_magma <- list(option = "magma", begin = 0.4, end = 1,
                  direction = 1, alpha = 0.5)

pdf("14_shap/outputs/figures/shap_dependence_top6.pdf", height = 7, width = 12)
print(sv_dependence(shap_obj, v = top6, viridis_args = vir_magma))
dev.off()
