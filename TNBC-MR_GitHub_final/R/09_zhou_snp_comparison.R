# Compare the two CD39 phenotypes that gave different MR results from Zhou et al.

library(data.table)

# These comparison sets were supplied by my supervisor from Zhou's figures and Table S2.
zhou <- list(
  
  GCST90001670 = c("rs12778837","rs117648214","rs11818051","rs12778618","rs17111341","rs72812685"),
  
  GCST90001672 = c("rs12778797","rs11818051","rs12778618","rs17111341","rs72812685"))

# Use the primary instruments retained after harmonization.
h <- fread("data/processed/harmonised/harmonised_5e-8.tsv")[mr_keep == TRUE]

# Check for extra or missing instruments in my analysis.
for (id in names(zhou)) {
  
  mine <- h[exposure == id, SNP]
  
  cat(id, "| extra:", setdiff(mine, zhou[[id]]), "| missing:", setdiff(zhou[[id]], mine), "\n")
  
}

# Each phenotype had one additional SNP in my analysis.
extra_snps <- c(
  GCST90001670 = "rs10736092",
  GCST90001672 = "rs10748649"
)

single <- fread("results/mr/p5e-8/single_snp.txt")
loo <- fread("results/mr/p5e-8/leave_one_out.txt")

for (id in names(extra_snps)) {
  
  snp <- extra_snps[[id]]
  
  leaders <- fread(paste0("data/processed/clumped_5e-8/", id, "_leaders.tsv"))
  
  cat("\n", id, "-", snp, "\n")
  
  # Check how strongly the SNP is associated with the exposure.
  print(leaders[rsid == snp, .(rsid, beta, standard_error, F_stat)])
  
  # Check the single-SNP MR estimate.
  print(single[exposure == id & SNP == snp])
  
  # Compare the leave-one-out estimate with Zhou's result.
  print(loo[exposure == id & SNP == snp])
}