# Input data

Place the following files in this folder before running the scripts. They are not tracked in git.

| File | Used by | Description |
| --- | --- | --- |
| `rawdata_vigor_all.csv` | `spatial_analysis_vigor.Rmd` | Plot-level UAV traits with field row and column coordinates, all environments |
| `blues.csv _phenotype.txt`, `blues.csv _genotype.hmp.txt` | `gwas_gapit_pipeline.Rmd` | Combined BLUEs in GAPIT format and genotypes in HapMap format |
| `vigor_numerical.txt`, `blues.csv _phenotype.csv` | `sven_gwas.R` | Genotypes in numeric format and BLUEs |
| `vigor_numerical.txt`, `blues.csv`, `sig_snps_3.csv` | `genomic_prediction_analysis.R` | Numeric genotypes, BLUEs and significant SNPs used as fixed effects |

Genotype data aligned to the Weilv-9 reference genome are available from the [Legume Information System](https://data.legumeinfo.org/Vigna/radiata/genomes/Weilv-9.gnm1.5TZZ/).
