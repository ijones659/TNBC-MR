# LD clumping for the primary analysis (P < 5e-8) using the OpenGWAS 1000 Genomes EUR panel.
# Clumping settings follow Zhou et al.: r2 = 0.001 within 10,000 kb.

library(data.table)

in_folder <- "data/processed/rsids_5e-8"
out_folder <- "data/processed/clumped_5e-8"
ld_ref <- "data/raw/opengwas_ld/EUR"
plink <- Sys.which("plink2")

dir.create(out_folder, recursive = TRUE, showWarnings = FALSE)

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

for (id in ids) {

  cat("\nclumping", id, "\n")

  gwas <- fread(paste0(in_folder, "/", id, "_rsids.tsv.gz"))

  # SNPs without rsIDs are removed.
  gwas <- gwas[!is.na(rsid) & rsid != ""]
  # The lowest P-value is kept for each rsID.
  gwas <- gwas[order(-neg_log10_p)]
  gwas <- gwas[!duplicated(rsid)]

  # PLINK uses -log10(P) to preserve the ranking of SNPs with P-values stored as zero.
  snp_file <- paste0(out_folder, "/", id, "_snps.txt")
  input_file <- paste0(out_folder, "/", id, "_input.tsv")

  writeLines(gwas$rsid, snp_file)
  fwrite(gwas[, .(ID = rsid, NEG_LOG10_P = neg_log10_p)], input_file, sep = "\t")

  # SNPs absent from the EUR reference panel cannot be clumped.
  # The -log10(P) cutoff is 7.30103 for P < 5e-8.
  system(paste(
    plink,
    "--bfile", ld_ref,
    "--extract", snp_file,
    "--clump", input_file,
    "--clump-log10 input-only",
    "--clump-log10-p1 7.30103",
    "--clump-log10-p2 7.30103",
    "--clump-r2 0.001",
    "--clump-kb 10000",
    "--out", paste0(out_folder, "/", id)
  ))

  # Only the lead SNP from each PLINK clump is retained for harmonization.
  clumps <- fread(paste0(out_folder, "/", id, ".clumps"))
  leaders <- gwas[rsid %in% clumps$ID]

  fwrite(leaders, paste0(out_folder, "/", id, "_leaders.tsv"), sep = "\t")

  cat(id, "lead snps:", nrow(leaders), "\n")
}
