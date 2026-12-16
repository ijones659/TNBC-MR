# Harmonize the 5e-8 instruments with the European TNBC GWAS (GCST90454344).

library(data.table)
library(TwoSampleMR)

clump_folder <- "data/processed/clumped_5e-8"
out_file <- "data/processed/harmonised/harmonised_5e-8.tsv"

dir.create("data/processed/harmonised", recursive = TRUE, showWarnings = FALSE)

ids <- c(
  "GCST90001406",
  "GCST90001459",
  "GCST90001474",
  "GCST90001478",
  "GCST90001530",
  "GCST90001543",
  "GCST90001555",
  "GCST90001586",
  "GCST90001607",
  "GCST90001644",
  "GCST90001647",
  "GCST90001670",
  "GCST90001671",
  "GCST90001672"
)

# Lead SNPs from all 14 phenotypes are combined.
exposure_list <- list()

for (id in ids) {
  x <- fread(paste0(clump_folder, "/", id, "_leaders.tsv"))
  x$phenotype <- id
  exposure_list[[id]] <- x
}

exposure <- rbindlist(exposure_list)
exposure$chromosome <- as.character(exposure$chromosome)

# Exposure columns are formatted for TwoSampleMR.
exposure_dat <- format_data(
  as.data.frame(exposure),
  type = "exposure",
  phenotype_col = "phenotype",
  snp_col = "rsid",
  beta_col = "beta",
  se_col = "standard_error",
  eaf_col = "effect_allele_frequency",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  pval_col = "p_value",
  chr_col = "chromosome",
  pos_col = "base_pair_location"
)

# Only the required TNBC columns are loaded.
tnbc <- fread(
  "data/raw/tnbc/GCST90454344.tsv",
  select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
             "beta", "standard_error", "effect_allele_frequency",
             "neg_log_10_p_value", "info")
)

# Only standard alleles and INFO >= 0.6 are retained.
# INFO >= 0.8 left too few instruments for some phenotypes.
tnbc <- tnbc[effect_allele %in% c("A", "C", "G", "T") & other_allele %in% c("A", "C", "G", "T")]
tnbc <- tnbc[info >= 0.6]

# Both GWAS use GRCh37, so TNBC rsIDs are assigned by position.
tnbc$chromosome <- as.character(tnbc$chromosome)
snp_positions <- unique(exposure[, .(chromosome, base_pair_location, rsid)])
tnbc <- merge(tnbc, snp_positions, by = c("chromosome", "base_pair_location"))

# Check the number of matches and any repeated rsIDs.
cat("tnbc rows matched to our snps:", nrow(tnbc), "\n")
cat("positions with more than one tnbc row:", sum(duplicated(tnbc$rsid)), "\n")

# Convert the reported -log10(P) to P-values for TwoSampleMR.
tnbc$p_value <- 10^(-tnbc$neg_log_10_p_value)
tnbc$phenotype <- "TNBC"

outcome_dat <- format_data(
  as.data.frame(tnbc),
  type = "outcome",
  phenotype_col = "phenotype",
  snp_col = "rsid",
  beta_col = "beta",
  se_col = "standard_error",
  eaf_col = "effect_allele_frequency",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  pval_col = "p_value"
)

# Alleles are aligned using the default action = 2.
# Ambiguous palindromic SNPs are flagged for exclusion.
dat <- harmonise_data(exposure_dat, outcome_dat)

write.table(dat, out_file, sep = "\t", quote = FALSE, row.names = FALSE)

# Count instruments marked for retention in MR.
print(table(dat$exposure[dat$mr_keep == TRUE]))
