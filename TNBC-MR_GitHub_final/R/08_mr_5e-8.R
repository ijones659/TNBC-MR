# Two-sample MR of immune-cell phenotypes and TNBC (P < 5e-8).

library(data.table)
library(TwoSampleMR)

out_folder <- "results/mr/p5e-8"
dir.create(out_folder, recursive = TRUE, showWarnings = FALSE)

# Labels for the selected immune-cell phenotypes.
labels <- c(
  GCST90001406 = "Memory B cell %B cell",
  GCST90001459 = "Myeloid DC %DC",
  GCST90001474 = "pDC %DC",
  GCST90001478 = "Treg %CD4",
  GCST90001530 = "Mo-MDSC absolute count",
  GCST90001543 = "Effector memory CD4+",
  GCST90001555 = "Effector memory CD8+",
  GCST90001586 = "Classical monocytes",
  GCST90001607 = "CD8+ %leukocyte",
  GCST90001644 = "B cell %lymphocyte",
  GCST90001647 = "NK %lymphocyte",
  GCST90001670 = "CD39+CD8+ %T cell",
  GCST90001671 = "CD39+CD8+ %CD8+",
  GCST90001672 = "CD39+CD8+ absolute count"
)

dat <- as.data.frame(fread("data/processed/harmonised/harmonised_5e-8.tsv"))
# Only SNPs retained after harmonization are used.
dat <- dat[dat$mr_keep == TRUE, ]

# At least 3 instruments are required per phenotype, as in Zhou et al.
n_snps <- table(dat$exposure)
print(n_snps)

dat <- dat[dat$exposure %in% names(n_snps)[n_snps >= 3], ]

# Bonferroni correction accounts for all 14 selected phenotypes.
bonferroni <- 0.05 / 14


# Compare five MR estimators with different assumptions about pleiotropy.
# The default IVW method uses multiplicative random effects.
results <- mr(dat)
# Convert log odds to odds ratios and 95% confidence intervals.
results_or <- generate_odds_ratios(results)
write.table(results_or, file.path(out_folder, "results.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# Cochran's Q tests for heterogeneity between SNP estimates.
het <- mr_heterogeneity(dat)
write.table(het, file.path(out_folder, "heterogeneity.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# The MR-Egger intercept tests for directional pleiotropy.
pleio <- mr_pleiotropy_test(dat)
write.table(pleio, file.path(out_folder, "pleiotropy.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# Estimate each SNP separately and check the effect of removing one at a time.
ssnp <- mr_singlesnp(dat)
write.table(ssnp, file.path(out_folder, "single_snp.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

loo <- mr_leaveoneout(dat)
write.table(loo, file.path(out_folder, "leave_one_out.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# MR-PRESSO requires at least 4 SNPs. Only the global test is reported.
# No outliers are removed from the MR analysis.
presso_dat <- dat[dat$exposure %in% names(n_snps)[n_snps >= 4], ]
presso <- run_mr_presso(presso_dat, NbDistribution = 1000)

# The results follow the exposure order in this version of TwoSampleMR.
presso_exposures <- unique(presso_dat$exposure)
presso_p <- data.frame(exposure = presso_exposures, presso_global_p = NA)

for (i in 1:length(presso)) {
  presso_p$presso_global_p[i] <- presso[[i]]$`MR-PRESSO results`$`Global Test`$Pvalue
}


# Combine IVW estimates and sensitivity tests into one table.
mr_summary <- results_or[results_or$method == "Inverse variance weighted",
                      c("exposure", "nsnp", "or", "or_lci95", "or_uci95", "pval")]

mr_summary$label <- labels[mr_summary$exposure]
mr_summary$bonferroni_significant <- mr_summary$pval < bonferroni

ivw_het <- het[het$method == "Inverse variance weighted", c("exposure", "Q_pval")]
mr_summary <- merge(mr_summary, ivw_het, by = "exposure")

egger_int <- data.frame(exposure = pleio$exposure, egger_intercept_p = pleio$pval)
mr_summary <- merge(mr_summary, egger_int, by = "exposure")

mr_summary <- merge(mr_summary, presso_p, by = "exposure", all.x = TRUE)

# Published IVW estimates for the three CD39 phenotypes (Zhou et al.).
zhou <- data.frame(
  exposure = c("GCST90001670", "GCST90001671", "GCST90001672"),
  zhou_nsnp = c(6, 6, 5),
  zhou_or = c(1.124, 1.133, 1.134),
  zhou_ci = c("1.060-1.191", "1.062-1.208", "1.064-1.207")
)

mr_summary <- merge(mr_summary, zhou, by = "exposure", all.x = TRUE)
mr_summary <- mr_summary[order(mr_summary$pval), ]

print(mr_summary)
write.table(mr_summary, file.path(out_folder, "summary_with_zhou.txt"), sep = "\t", quote = FALSE, row.names = FALSE)


# Save scatter, single-SNP forest and leave-one-out plots.
p1 <- mr_scatter_plot(results, dat)
pdf(file.path(out_folder, "scatter_plots.pdf"))
for (i in 1:length(p1)) print(p1[[i]])
dev.off()

p2 <- mr_forest_plot(ssnp)
pdf(file.path(out_folder, "forest_plots.pdf"))
for (i in 1:length(p2)) print(p2[[i]])
dev.off()

p3 <- mr_leaveoneout_plot(loo)
pdf(file.path(out_folder, "leave_one_out_plots.pdf"))
for (i in 1:length(p3)) print(p3[[i]])
dev.off()
