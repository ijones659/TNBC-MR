# GWAS cleaning and SNP selection (Orrù et al., 2020).

library(data.table)

# Run from the project root so the relative paths work.

clean_folder <- "data/processed/orru_clean"
folder_5e8 <- "data/processed/orru_5e-8"
folder_1e5 <- "data/processed/orru_1e-5"

dir.create(clean_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(folder_5e8, recursive = TRUE, showWarnings = FALSE)
dir.create(folder_1e5, recursive = TRUE, showWarnings = FALSE)
dir.create("results/qc/qq", recursive = TRUE, showWarnings = FALSE)

# GWAS accessions for the 14 selected phenotypes.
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

# Only the required columns are loaded. All files use GRCh37.
needed <- c("chromosome", "base_pair_location", "effect_allele", "other_allele", "N",
            "MAF", "effect_allele_frequency", "beta", "standard_error", "p_value")

qc_list <- list()

# Each phenotype is processed separately to limit memory use.
for (id in ids) {

  cat("\ncleaning", id, "\n")

  file <- list.files(paste0("data/raw/orru/", id), pattern = "_buildGRCh37(\\.tsv)?\\.gz$",
                     full.names = TRUE)

  gwas <- fread(file, select = needed)
  raw_n <- nrow(gwas)

  # Rows with missing values are removed.
  gwas <- gwas[complete.cases(gwas)]
  after_missing <- nrow(gwas)

  # Only standard nucleotide alleles are retained for SNP matching.
  gwas <- gwas[effect_allele %in% c("A", "C", "G", "T") & other_allele %in% c("A", "C", "G", "T")]
  after_alleles <- nrow(gwas)

  # Invalid P-values, allele frequencies and effect estimates are excluded.
  gwas <- gwas[p_value >= 0 & p_value <= 1]
  gwas <- gwas[effect_allele_frequency >= 0 & effect_allele_frequency <= 1]
  gwas <- gwas[standard_error > 0 & is.finite(standard_error) & is.finite(beta)]
  after_values <- nrow(gwas)

  # All rows at repeated positions are removed to avoid ambiguous matches.
  position <- paste(gwas$chromosome, gwas$base_pair_location)
  gwas <- gwas[!(duplicated(position) | duplicated(position, fromLast = TRUE))]
  clean_n <- nrow(gwas)

  # Median beta and lambda GC are checked for centring and inflation.
  median_beta <- median(gwas$beta)
  lambda_gc <- median((gwas$beta / gwas$standard_error)^2) / qchisq(0.5, 1)

  cat("median beta:", median_beta, " lambda gc:", lambda_gc, "\n")

  # A fixed sample of 100,000 non-zero P-values is used to keep plotting time down.
  set.seed(1)
  qq_p <- sort(sample(gwas$p_value[gwas$p_value > 0], 100000))

  png(paste0("results/qc/qq/", id, "_qq.png"))
  plot(-log10(ppoints(length(qq_p))), -log10(qq_p), pch = 20, cex = 0.5,
       xlab = "expected -log10(P)", ylab = "observed -log10(P)", main = id)
  abline(0, 1, lty = 2)
  dev.off()

  # Full cleaned GWAS files are saved for later colocalization.
  fwrite(gwas, paste0(clean_folder, "/", id, "_clean.tsv.gz"), sep = "\t")

  # The exploratory threshold also includes all genome-wide significant SNPs.
  sig <- gwas[p_value < 1e-5]

  # Instruments with F <= 10 are excluded to reduce weak instrument bias.
  sig$F_stat <- (sig$beta / sig$standard_error)^2
  sig <- sig[F_stat > 10]

  # Some P-values are stored as zero because they are too small to represent.
  # Their -log10(P) values are recalculated from Z so they can be ranked during clumping.
  sig$neg_log10_p <- -log10(sig$p_value)
  zero_p <- sig$p_value == 0
  z <- abs(sig$beta[zero_p] / sig$standard_error[zero_p])
  sig$neg_log10_p[zero_p] <- -(log(2) + pnorm(z, lower.tail = FALSE, log.p = TRUE)) / log(10)

  # Separate instrument files are saved for the two thresholds.
  fwrite(sig, paste0(folder_1e5, "/", id, "_1e-5.tsv.gz"), sep = "\t")
  fwrite(sig[p_value < 5e-8], paste0(folder_5e8, "/", id, "_5e-8.tsv.gz"), sep = "\t")

  # SNP losses and QC statistics are recorded for each phenotype.
  qc_list[[id]] <- data.frame(
    id = id,
    raw = raw_n,
    missing_removed = raw_n - after_missing,
    nonstandard_removed = after_missing - after_alleles,
    bad_values_removed = after_alleles - after_values,
    duplicate_removed = after_values - clean_n,
    clean = clean_n,
    p_5e8 = sum(sig$p_value < 5e-8),
    p_1e5 = nrow(sig),
    median_beta = median_beta,
    lambda_gc = lambda_gc
  )
}

# QC results are combined into one table.
qc <- rbindlist(qc_list)
print(qc)

fwrite(qc, "results/qc/orru_cleaning_qc.tsv", sep = "\t")
