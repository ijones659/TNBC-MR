# Look up the CD39 instruments in the African-ancestry TNBC GWAS.
# Individual SNP associations are compared; no separate MR is performed.

library(data.table)
library(openxlsx)

dir.create("results/afr", recursive = TRUE, showWarnings = FALSE)

# Retain the primary CD39 instruments and keep the first record per rsID.
cd39_snps <- fread("data/processed/harmonised/harmonised_5e-8.tsv")
cd39_snps <- cd39_snps[mr_keep == TRUE & exposure %in% c("GCST90001671", "GCST90001670", "GCST90001672")]
cd39_snps <- cd39_snps[!duplicated(SNP)]

# GRCh38 positions and gene labels were obtained manually.
# Positions are retained as used in the original lookup.
grch38 <- data.table(
  SNP = c("rs12778618", "rs72812685", "rs2901833", "rs12778797", "rs12778837", "rs10736092",
          "rs10748649", "rs17111341", "rs11818051", "rs117648214", "rs146426185"),
  pos_grch38 = c(93873363, 94086232, 95238834, 95238931, 95238987, 95810558,
                 95841946, 96121274, 96212537, 97056677, 97692737),
  gene = c("SLC35G1 (nearest)", "PLCE1", "PDLIM1", "PDLIM1", "PDLIM1", "ENTPD1",
           "ENTPD1", "ZNF518A (nearest)", "BLNK", "SLIT1", "AVPI1 (nearest)")
)

cd39_snps <- merge(cd39_snps, grch38, by = "SNP")

# Keep the chromosome 10 positions of interest in the AFR GWAS.
afr_tnbc <- fread("data/raw/afr/GCST90296722.tsv")
afr_tnbc <- afr_tnbc[chromosome == 10 & base_pair_location %in% cd39_snps$pos_grch38]

# Match by position and allele pair, retaining unmatched positions as NA.
matched <- merge(cd39_snps, afr_tnbc, by.x = "pos_grch38", by.y = "base_pair_location", all.x = TRUE)
matched <- matched[is.na(beta) |
                   (effect_allele == effect_allele.exposure & other_allele == other_allele.exposure) |
                   (effect_allele == other_allele.exposure & other_allele == effect_allele.exposure)]
matched <- matched[!duplicated(SNP)]

# Reverse beta and allele frequency when the effect allele is swapped.
flip <- which(matched$effect_allele == matched$other_allele.exposure)
matched$beta[flip] <- -matched$beta[flip]
matched$effect_allele_frequency[flip] <- 1 - matched$effect_allele_frequency[flip]

# Record the aligned associations and compare EUR and AFR effect directions.
lookup_table <- data.table(
  rsID = matched$SNP,
  Gene = matched$gene,
  Effect_allele = matched$effect_allele.exposure,
  Sardinia_EAF = matched$eaf.exposure,
  CD39_beta = matched$beta.exposure,
  CD39_p = matched$pval.exposure,
  EUR_TNBC_beta = matched$beta.outcome,
  EUR_TNBC_p = matched$pval.outcome,
  In_AFR_GWAS = ifelse(is.na(matched$beta), "No", "Yes"),
  AFR_EAF = matched$effect_allele_frequency,
  AFR_TNBC_beta = matched$beta,
  AFR_TNBC_p = matched$p_value,
  Same_direction_as_EUR = ifelse(sign(matched$beta) == sign(matched$beta.outcome), "Yes", "No")
)

print(lookup_table)

write.xlsx(lookup_table, "results/afr/afr_instrument_lookup.xlsx")
