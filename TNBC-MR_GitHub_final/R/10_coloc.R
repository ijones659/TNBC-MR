# Colocalization of the three CD39+CD8+ T-cell traits with TNBC on chromosome 10.
# Each of the 9 trait-window combinations is tested with two prior settings.
# coloc documentation: https://chr1swallace.github.io/coloc/

library(data.table)
library(coloc)
library(openxlsx)

out_folder <- "results/coloc"
dir.create(out_folder, recursive = TRUE, showWarnings = FALSE)

# The %CD8+ phenotype is the main analysis (Orrù et al., 2020).
traits <- data.frame(
  gwas = c("GCST90001671", "GCST90001670", "GCST90001672"),
  description = c("CD39+ CD8+ T cell %CD8+ T cell", "CD39+ CD8+ T cell %T cell",
                  "CD39+ CD8+ T cell absolute count")
)

# Chromosome 10 windows (GRCh37), with 500 kb flanks.
# W1: lead ENTPD1 signal. W2: secondary CD39 signals.
# W3: full instrument region; descriptive because it may contain multiple signals.
windows <- data.frame(
  window = c("W1_lead", "W2_secondary", "W3_full"),
  start = c(97092297, 95133120, 95133120),
  end = c(98092297, 96345989, 99952494),
  locus = c("rs4917715_ENTPD1", "rs12778618_rs72812685", "chr10 MR instrument region"),
  cytoband = c("10q24.1", NA, NA),
  gene = c("ENTPD1", NA, NA)
)

# A lower p12 is tested to check sensitivity to the prior for a shared variant.
priors <- data.frame(
  priors = c("default", "conservative"),
  p1 = c(1e-4, 1e-4),
  p2 = c(1e-4, 1e-4),
  p12 = c(1e-5, 5e-6)
)

# Lead SNP positions for the regional plots.
lead_bp <- c(97592297, 95633120, 95845989)


# Load TNBC summary statistics and keep the region spanning all three windows.
tnbc <- fread(
  "data/raw/tnbc/GCST90454344.tsv",
  select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
             "beta", "standard_error", "effect_allele_frequency",
             "neg_log_10_p_value", "info")
)
tnbc <- tnbc[chromosome == 10 & base_pair_location >= min(windows$start) & base_pair_location <= max(windows$end)]

# Apply the MR allele and INFO filters; require positive standard errors.
tnbc <- tnbc[effect_allele %in% c("A", "C", "G", "T") & other_allele %in% c("A", "C", "G", "T")]
tnbc <- tnbc[info >= 0.6 & standard_error > 0]


results_list <- list()
# Save the %CD8+ runs with default priors for plotting.
main_runs <- list()

for (i in 1:nrow(traits)) {

  trait <- traits$gwas[i]
  cat("\nreading", trait, "\n")

  # Use the full cleaned GWAS from script 04, not just the MR instruments.
  orru <- fread(paste0("data/processed/orru_clean/", trait, "_clean.tsv.gz"))
  orru <- orru[chromosome == 10 & base_pair_location >= min(windows$start) & base_pair_location <= max(windows$end)]
  orru <- orru[MAF > 0]

  # rsIDs from script 05 are used only to label the top SNP.
  rsids <- fread(paste0("data/processed/rsids_1e-5/", trait, "_rsids.tsv.gz"),
                 select = c("chromosome", "base_pair_location", "rsid"))
  rsids <- rsids[chromosome == 10]

  # Match positions and retain allele pairs in either order.
  both <- merge(orru, tnbc, by = c("chromosome", "base_pair_location"), suffixes = c("_orru", "_tnbc"))

  same <- both$effect_allele_orru == both$effect_allele_tnbc & both$other_allele_orru == both$other_allele_tnbc
  swapped <- both$effect_allele_orru == both$other_allele_tnbc & both$other_allele_orru == both$effect_allele_tnbc
  both <- both[same | swapped]

  # TNBC beta is reversed for swapped alleles.
  flip <- both$effect_allele_orru != both$effect_allele_tnbc
  both$beta_tnbc[flip] <- -both$beta_tnbc[flip]

  # Keep one matched record per position.
  both <- both[!duplicated(base_pair_location)]
  both$snp <- paste0("10:", both$base_pair_location)

  # Retain the main phenotype for regional plots.
  if (trait == "GCST90001671") both_main <- both

  for (j in 1:nrow(windows)) {

    w <- both[base_pair_location >= windows$start[j] & base_pair_location <= windows$end[j]]
    cat(trait, windows$window[j], "- overlapping snps:", nrow(w), "\n")

    # Quantitative trait: coloc estimates the phenotype SD using N and MAF.
    dataset1 <- list(
      snp = w$snp,
      position = w$base_pair_location,
      beta = w$beta_orru,
      varbeta = w$standard_error_orru^2,
      type = "quant",
      N = median(w$N),
      MAF = w$MAF
    )

    # TNBC case-control data (Zhang et al., 2020).
    # N and s are based on 8,602 effective cases and 91,477 controls.
    dataset2 <- list(
      snp = w$snp,
      position = w$base_pair_location,
      beta = w$beta_tnbc,
      varbeta = w$standard_error_tnbc^2,
      type = "cc",
      N = 8602 + 91477,
      s = 8602 / (8602 + 91477)
    )

    for (k in 1:nrow(priors)) {

      res <- coloc.abf(dataset1, dataset2, p1 = priors$p1[k], p2 = priors$p2[k], p12 = priors$p12[k])
      s <- res$summary

      # Identify the top SNP conditional on H4 being true.
      top <- res$results[which.max(res$results$SNP.PP.H4), ]
      top_bp <- as.numeric(sub("10:", "", top$snp))
      top_rsid <- rsids$rsid[rsids$base_pair_location == top_bp]
      if (length(top_rsid) == 0) top_rsid <- top$snp

      # Follow the lab's supplementary table format and retain all five posteriors.
      results_list[[length(results_list) + 1]] <- data.frame(
        gwas1 = trait,
        trait1_description = traits$description[i],
        gwas_population1 = "EUR (Sardinian)",
        gwas2 = "GCST90454344",
        trait2_description = "Triple-negative breast cancer",
        gwas_population2 = "EUR",
        window = windows$window[j],
        locus = windows$locus[j],
        cytoband = windows$cytoband[j],
        coloc_snp = top_rsid[1],
        gene = windows$gene[j],
        pp_h4_abf = s[["PP.H4.abf"]],
        pp4_pp3 = s[["PP.H4.abf"]] / s[["PP.H3.abf"]],
        nsnps = s[["nsnps"]],
        pp_h0_abf = s[["PP.H0.abf"]],
        pp_h1_abf = s[["PP.H1.abf"]],
        pp_h2_abf = s[["PP.H2.abf"]],
        pp_h3_abf = s[["PP.H3.abf"]],
        snp_pp_h4 = top$SNP.PP.H4,
        priors = priors$priors[k],
        p1 = priors$p1[k],
        p2 = priors$p2[k],
        p12 = priors$p12[k],
        chr = 10,
        bp = top_bp
      )

      if (trait == "GCST90001671" & priors$priors[k] == "default") {
        main_runs[[windows$window[j]]] <- res
      }
    }
  }

  rm(orru)
  gc()
}


# Combine results from all 18 analyses.
coloc_table <- rbindlist(results_list)

print(coloc_table[, .(gwas1, window, priors, nsnps, pp_h1_abf, pp_h3_abf, pp_h4_abf, coloc_snp)])

fwrite(coloc_table, file.path(out_folder, "coloc_results.tsv"), sep = "\t")

# Save the main phenotype separately from the other two traits.
wb <- createWorkbook()
addWorksheet(wb, "Main")
writeData(wb, "Main", coloc_table[gwas1 == "GCST90001671"])
addWorksheet(wb, "Supplementary")
writeData(wb, "Supplementary", coloc_table[gwas1 != "GCST90001671"])
saveWorkbook(wb, file.path(out_folder, "coloc_results.xlsx"), overwrite = TRUE)


# Plot H0-H4 for the main phenotype with default priors.
pp <- as.matrix(coloc_table[gwas1 == "GCST90001671" & priors == "default",
                            .(pp_h0_abf, pp_h1_abf, pp_h2_abf, pp_h3_abf, pp_h4_abf)])
colnames(pp) <- c("H0", "H1", "H2", "H3", "H4")
rownames(pp) <- windows$window

pdf(file.path(out_folder, "posterior_probabilities.pdf"), width = 8, height = 5)
barplot(t(pp), beside = TRUE, ylim = c(0, 1), legend.text = TRUE,
        args.legend = list(x = "topright"), ylab = "Posterior probability",
        main = "Coloc: CD39+CD8+ %CD8+ T cells and TNBC (default priors)")
dev.off()

# Plot prior sensitivity for W1 and W2.
pdf(file.path(out_folder, "sensitivity_plots.pdf"), width = 10, height = 6)
for (name in c("W1_lead", "W2_secondary")) {
  sensitivity(main_runs[[name]], rule = "H4 > 0.8")
}
dev.off()

# Regional plots for %CD8+ and TNBC, one page per window.
# Recalculate -log10(P) from beta and SE because some P-values are stored as zero.
both_main$logp_orru <- -(log(2) + pnorm(abs(both_main$beta_orru / both_main$standard_error_orru),
                                        lower.tail = FALSE, log.p = TRUE)) / log(10)

pdf(file.path(out_folder, "regional_plots.pdf"), width = 8, height = 8)
for (j in 1:nrow(windows)) {

  w <- both_main[base_pair_location >= windows$start[j] & base_pair_location <= windows$end[j]]
  par(mfrow = c(2, 1))

  plot(w$base_pair_location / 1e6, w$logp_orru, pch = 20, cex = 0.6,
       xlab = "chr10 position (Mb, GRCh37)", ylab = "-log10(p)",
       main = paste("CD39+CD8+ %CD8+ (GCST90001671),", windows$window[j]))
  abline(h = -log10(5e-8), lty = 2, col = "red")
  abline(v = lead_bp / 1e6, lty = 3, col = "grey40")

  plot(w$base_pair_location / 1e6, w$neg_log_10_p_value, pch = 20, cex = 0.6,
       xlab = "chr10 position (Mb, GRCh37)", ylab = "-log10(p)",
       main = paste("TNBC (GCST90454344),", windows$window[j]))
  abline(h = -log10(5e-8), lty = 2, col = "red")
  abline(v = lead_bp / 1e6, lty = 3, col = "grey40")
}
dev.off()
