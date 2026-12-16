# TNBC Mendelian Randomization

Isaac Jones | LIFESCI 3RP3 | McMaster University

R scripts used to investigate the relationship between circulating immune cells and triple-negative breast cancer risk.

## Scripts

- 04: GWAS cleaning and quality control
- 05: rsID matching
- 06: LD clumping
- 07: Harmonization
- 08: Mendelian randomization and sensitivity analyses
- 09: Comparison with Zhou et al.
- 10: Colocalization
- 11: African-ancestry SNP lookup

## Running the analysis

- R packages: `data.table`, `TwoSampleMR`, `MRPRESSO`, `coloc`, `openxlsx`.
- Additional software: PLINK 2.0, `awk`, `zstd`.

Download the datasets listed in the final paper and place them in `data/raw/` using the paths specified in the scripts. Set the working directory to the repository folder and run the scripts in numerical order, including both significance threshold versions.
