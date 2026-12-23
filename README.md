# Caspian Coastal Sediment Metagenomics — Analysis Code

R scripts supporting the manuscript **“Metagenomic insights into compound-specific associations between pesticides, metals and the antibiotic resistome in coastal sediments.”**

## Repository contents

- `R_scripts/CASPIAN_FINAL_INTEGRATED_ANALYSIS.R` — creates the integrated chemistry, microbiome and resistome results workbook from the study input workbook.
- `R_scripts/CASPIAN_FINAL_ANALYSIS.R` — performs the manuscript-level analyses and creates the consolidated manuscript analysis workbook.
- `R_scripts/CASPIAN_FINAL_EXTRACTION_QC.R` — extracts full analysis tables and performs output checks.
- `R_scripts/CASPIAN_TARGETED_ARG_TAXON_ANALYSIS.R` — performs the targeted ARG–taxon analyses using the consolidated workbook.
- `R_scripts/packages.R` — reports installed versions of the principal R packages used in the workflow.

## Input data

The scripts expect an input workbook named `Data.xlsx` in the repository root. **This workbook is not included in this public code package.** The raw sequencing archive at NCBI does not, by itself, replace the processed chemical measurements and complete site-level input matrices required by these scripts. Run the scripts only with an authorized copy of the study input workbook.

The input workbook is expected to contain the study data sheets and site columns `L1`–`L8` described in the scripts. The scripts stop when required sheets or columns are missing.

## Suggested execution order

Run the scripts from the repository root in R/RStudio:

1. `R_scripts/CASPIAN_FINAL_INTEGRATED_ANALYSIS.R`
2. `R_scripts/CASPIAN_FINAL_ANALYSIS.R`
3. `R_scripts/CASPIAN_FINAL_EXTRACTION_QC.R`
4. `R_scripts/CASPIAN_TARGETED_ARG_TAXON_ANALYSIS.R`

The scripts create a `Results/` directory and write their generated workbooks and tables there. The targeted analysis reads the consolidated workbook from `Results/`.

## Software

R and the packages listed in the scripts are required. The scripts check for required packages and install missing packages from CRAN where that behavior is enabled in the original workflow. Run `R_scripts/packages.R` in the R environment used for analysis to report installed package versions; retain the output as an environment record if desired.

## Reproducibility and scope

These files document the analysis workflow. Because `Data.xlsx` is not distributed in this repository, the code alone is not sufficient to regenerate all numerical results. This repository does not contain raw FASTQ files, processed input data, temporary workbooks, or intermediate outputs.

## Contact and citation

Please cite the associated manuscript when using these scripts. Add the final citation and corresponding-author contact details after publication.
