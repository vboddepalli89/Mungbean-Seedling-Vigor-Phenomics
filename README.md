# Mungbean Seedling Vigor Phenomics

Code accompanying the manuscript **"UAV-based high-throughput phenotyping enables genetic dissection and genomic prediction of early seedling vigor in mungbean (Vigna radiata L.)"**, under revision at *The Plant Phenome Journal*.

## Project Overview

Successful mungbean establishment depends on early seedling vigor (SVG). This project integrates UAV-RGB imagery, spatial modeling (SpATS), multi-model GWAS (BLINK, FarmCPU, SVEN), and genomic prediction to dissect the genetic architecture of SVG in the Iowa Mungbean Diversity (IMD) panel.

## Repository Structure & Workflow

The analysis follows a four-stage pipeline:

1. **Trait Extraction** (`uav_trait_extraction.ipynb`)
    * Python/OpenCV script for ExG-based canopy masking ($ExG \ge 0.1$).
    * Derivation of morphological traits (CHT, CC, CVI) and spectral indices (ExGR, NGRDI).

2. **Spatial Modeling** (`spatial_analysis_vigor.Rmd`)
    * Two-stage spatial analysis using the **SpATS** R package.
    * Accounting for field heterogeneity (up to 77.8% phenotypic variance) to estimate BLUEs.

3. **Genome-Wide Association Studies (GWAS)**
    * `gwas_gapit_pipeline.Rmd`: Implementation of BLINK and FarmCPU models.
    * `sven_gwas.R`: Selection of Variable Ensemble (SVEN) for ultra-high dimensional mapping.

4. **Genomic Prediction** (`genomic_prediction_analysis.R`)
    * 10-fold cross-validation for standard gBLUP.
    * Augmented WGP+SNP models utilizing significant GWAS hits as fixed effects.

## Key Methodology

* **Canopy Masking**: $ExG = 2G - (R + B)$. Pixels $\ge 0.1$ classified as vegetation.
* **Height Estimation**: Calculated as the difference between the 90th percentile DSM (canopy) and 10th percentile DSM (soil).
* **Significance Threshold**: Calibrated using $M_{eff} = 2,513$ independent tests.

## Requirements

* **Python 3.x**: `arcpy`, `OpenCV`, `pandas`, `numpy`
* **R 4.4.2**: `SpATS`, `GAPIT`, `rrBLUP`, `emmeans`, `moments`

## Running the Scripts

1. Clone the repository and open R with the repository root as the working directory.
2. Place the input files listed in [`data/README.md`](data/README.md) in the `data/` folder.
3. Run `spatial_analysis_vigor.Rmd`, then `gwas_gapit_pipeline.Rmd`, `sven_gwas.R` and `genomic_prediction_analysis.R`. Scripts read inputs from `data/` and write most results to `output/`; GAPIT and the genomic prediction script write their result files to the working directory.

The trait extraction notebook runs in an ArcGIS Pro Python environment (`arcpy`) and processes orthomosaics and DSMs plot by plot; the input folder is entered when the notebook starts.

## Data Availability

* **Phenotypic Data**: Final BLUEs and prediction results are provided in the journal's Supplementary Material.
* **Raw Plot Data**: Plot-level trait data will be released with the published article. The `data/` folder is where input files go when running the scripts.
* **Genotypic Data**: Publicly accessible via the [Legume Information System](https://data.legumeinfo.org/Vigna/radiata/genomes/Weilv-9.gnm1.5TZZ/).

## Citation

Boddepalli, V.N., Shen, Y., Dutta, S., & Singh, A. (2026). UAV-based high-throughput phenotyping enables genetic dissection and genomic prediction of early seedling vigor in mungbean (*Vigna radiata* L.). Preprint: https://doi.org/10.22541/essoar.15005308/v1

## Contact

**Venkata Naresh Boddepalli** Ph.D. Candidate, Department of Agronomy  
Iowa State University, Ames, IA, USA  
