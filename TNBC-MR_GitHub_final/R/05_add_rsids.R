# Assign rsIDs to SNPs at both P-value thresholds using 1000 Genomes Phase 3 (GRCh37).
# rsIDs are needed for matching SNPs to the LD reference panel during clumping.

library(data.table)

ref_file <- "data/raw/1000genomes/all_phase3.pvar.zst"
wanted <- "data/processed/1000genomes/wanted_positions_1e-5.tsv"
matched <- "data/processed/1000genomes/reference_matches_1e-5.tsv"

dir.create("data/processed/1000genomes", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed/rsids_5e-8", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed/rsids_1e-5", recursive = TRUE, showWarnings = FALSE)

# GWAS accession numbers for the 14 phenotypes.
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

# The full reference file is too large to load into my Mac's 8 GB of RAM.
# Only selected positions are extracted, using the existing matches if available.
if (!file.exists(matched)) {

  # The 1e-5 files contain all candidates from both thresholds.
  positions <- list()
  for (id in ids) {
    positions[[id]] <- fread(paste0("data/processed/orru_1e-5/", id, "_1e-5.tsv.gz"),
                             select = c("chromosome", "base_pair_location"))
  }
  positions <- unique(rbindlist(positions))

  fwrite(positions, wanted, sep = "\t", col.names = FALSE)

  awk_code <- 'NR==FNR { wanted[$1 ":" $2]=1; next } $1 !~ /^#/ && (($1 ":" $2) in wanted) { print $1, $2, $3, $4, $5 }'

  # The reference is decompressed and searched line by line using zstd and awk.
  command <- paste(
    "zstd -dc", shQuote(ref_file),
    "| awk -F '\\t' -v OFS='\\t'", shQuote(awk_code), shQuote(wanted), "-",
    ">", shQuote(matched)
  )

  cat("searching 1000 genomes for", nrow(positions), "positions\n")
  system(command)
}


# Read the subset of reference variants at the selected positions.
ref_matches <- fread(matched, header = FALSE,
                     col.names = c("chromosome", "base_pair_location", "rsid", "ref", "alt"))

# Reference variants without a valid rsID are excluded.
ref_matches <- ref_matches[grepl("^rs[0-9]+$", rsid)]

for (threshold in c("5e-8", "1e-5")) {
  for (id in ids) {

    gwas <- fread(paste0("data/processed/orru_", threshold, "/", id, "_", threshold, ".tsv.gz"))

    # SNPs are first matched by chromosome and position.
    x <- merge(gwas, ref_matches, by = c("chromosome", "base_pair_location"))

    # Both alleles must match the reference, regardless of allele order.
    normal <- (x$effect_allele == x$ref & x$other_allele == x$alt) | (x$effect_allele == x$alt & x$other_allele == x$ref)
    
    # Matches requiring a strand flip are counted but not retained.
    flip_effect <- chartr("ACGT", "TGCA", x$effect_allele)
    flip_other <- chartr("ACGT", "TGCA", x$other_allele)
    flipped <- (flip_effect == x$ref & flip_other == x$alt) | (flip_effect == x$alt & flip_other == x$ref)
    cat(threshold, id, "- strand flips needed:", sum(flipped & !normal), "\n")
    
    x <- x[normal]
    
    # All rows at repeated positions are removed to avoid ambiguous matches.
    position <- paste(x$chromosome, x$base_pair_location)
    x <- x[!(duplicated(position) | duplicated(position, fromLast = TRUE))]

    x$ref <- NULL
    x$alt <- NULL

    fwrite(x, paste0("data/processed/rsids_", threshold, "/", id, "_rsids.tsv.gz"), sep = "\t")

    cat(threshold, id, "- snps:", nrow(gwas), " with rsid:", nrow(x), "\n")
  }
}
