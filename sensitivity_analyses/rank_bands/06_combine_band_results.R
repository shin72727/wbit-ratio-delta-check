# ICC-band dose-response, stage 6: combine the rule-based (03) and neural-network (05) 10-ratio band
# results into band_dose_response_combined.csv (delta AUROC vs conventional inputs with paired
# bootstrap 95% CIs), the data of Figure 3 and Supplemental Table 8. LFT bands: ranks 1-10, 11-20
# and the lowest ten (ranks 19-28 of 28 eligible; a 21-30 band does not exist). The figure is drawn
# by figures/figure3_supplemental_figure3.R.
LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages(library(data.table))

rule <- fread(file.path(OUT, "rule_dose_ci.csv"))
fnn <- fread(file.path(OUT, "fnn_dose_ci.csv"))
rule[, detector := "Simple rule-based delta check"]
fnn[, detector := "Neural network"]
cols <- c("site", "panel", "band", "detector", "icc_mean",
          "delta_auroc", "ci_lower", "ci_upper")
d <- rbind(rule[, ..cols], fnn[, ..cols])
fwrite(d, file.path(OUT, "band_dose_response_combined.csv"))
