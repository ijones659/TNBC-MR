# TNBC Mendelian randomization

Isaac Jones – LIFESCI 3RP3, McMaster University

This repository contains my R scripts and results for the analysis of circulating immune-cell traits and TNBC risk. The methods and dataset accessions are listed in the final paper (Table S1 for immune-cell traits).

- `R/`: analysis scripts, numbered in the order they were run.
- `data/processed/`: rsID-matched, clumped and harmonized SNPs.
- `results/`: selected outputs from the scripts.

## Running the scripts

Set the R working directory to the repository folder. I used R 4.5.3 with `data.table`, `TwoSampleMR`, `MRPRESSO`, `coloc` and `openxlsx`. Scripts 05–06 also require `awk`, `zstd` and PLINK 2.0 on the system PATH.

The raw files are not included. For a full rerun, download the files and place them as follows:

| Input | Path |
| --- | --- |
| [Orrù GWAS](https://www.ebi.ac.uk/gwas/) (GRCh37, compressed) | `data/raw/orru/<accession>/` |
| European TNBC (GRCh37) | `data/raw/tnbc/GCST90454344.tsv` |
| African TNBC (GRCh38) | `data/raw/afr/GCST90296722.tsv` |
| [1000 Genomes Phase 3 reference](https://www.cog-genomics.org/plink/2.0/resources#phase3_1kg) | `data/raw/1000genomes/all_phase3.pvar.zst` |
| [EUR LD panel](https://mrcieu.github.io/ieugwasr/articles/local_ld.html) | `data/raw/opengwas_ld/EUR.bed`, `.bim`, `.fam` |

Run scripts 04–11 in order, including both threshold versions. To repeat MR without downloading the raw data, start with scripts 08 using the included harmonized files. If changing the SNP set, delete the cached `data/processed/1000genomes/reference_matches_1e-5.tsv` before rerunning script 05.

Rerunning scripts may overwrite the saved results. MR-PRESSO P-values may vary between runs because no seed was set.
