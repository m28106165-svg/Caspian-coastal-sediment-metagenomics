###############################################################################
# CASPIAN COASTAL SEDIMENTS - FINAL MANUSCRIPT EXTRACTION & QC
# Reads the completed analysis workbook; does NOT rerun or alter the analyses.
# Input : Results/CASPIAN_FINAL_MANUSCRIPT_ANALYSIS.xlsx
# Output: Results/FINAL_MANUSCRIPT_PACKAGE/
###############################################################################

options(stringsAsFactors = FALSE, scipen = 999)

# 1) Packages -----------------------------------------------------------------
required <- c("readxl", "openxlsx", "dplyr", "tidyr", "stringr", "purrr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, dependencies = TRUE)
invisible(lapply(required, library, character.only = TRUE))

# 2) Paths --------------------------------------------------------------------
base_dir <- normalizePath(".", winslash = "/", mustWork = TRUE)
results_dir <- file.path(base_dir, "Results")
input_file <- file.path(results_dir, "CASPIAN_FINAL_MANUSCRIPT_ANALYSIS.xlsx")
out_dir <- file.path(results_dir, "FINAL_MANUSCRIPT_PACKAGE")
csv_dir <- file.path(out_dir, "CSV_FULL_TABLES")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Analysis workbook not found: ", input_file,
       "\nCheck the filename and Results folder. No other input file is required.")
}

# 3) Workbook inventory -------------------------------------------------------
sheets <- readxl::excel_sheets(input_file)
cat("Workbook:", input_file, "\nSheets:", length(sheets), "\n")

# Read a sheet whose first row is an explanatory note and second row is header.
read_note_sheet <- function(sh) {
  if (!sh %in% sheets) return(NULL)
  x <- readxl::read_excel(input_file, sheet = sh, skip = 1,
                          .name_repair = "unique", guess_max = 100000)
  as.data.frame(x, check.names = FALSE)
}

# Read sheets in their native layout (useful for PCoA scores and simple tables).
read_native_sheet <- function(sh) {
  if (!sh %in% sheets) return(NULL)
  x <- readxl::read_excel(input_file, sheet = sh,
                          .name_repair = "unique", guess_max = 100000)
  as.data.frame(x, check.names = FALSE)
}

# 4) Exact full tables needed for manuscript ---------------------------------
# Note-style sheets have a descriptive first row, so skip=1 recovers their
# actual column headings and ALL data rows.
note_tables <- c(
  "CHEM_SITE_PROFILE", "METAL_DETECTION_STATUS", "PRIMARY_CORR",
  "ARG_CHEM_ALL", "ARGRAW_CHEM_ALL", "ARG_TAX_ALL", "TAX_CHEM_ALL",
  "ARG_CHEM_SUMMARY", "ARGRAW_CHEM_SUMMARY", "ALPHA_CHEM_CORR",
  "DBRDA_SUMMARY", "DBRDA_TERMS", "PERMANOVA_MARGIN",
  "ARG_GENE_LEVEL", "SPECIES_1842_ALPHA", "SPECIES_1842_RAREFY",
  "QC_METALS", "DOMINANT_TAXA", "INTEGRATED_SITE_OVERVIEW",
  "SRC_PESTICIDES", "SRC_METALS", "SRC_ARG_187", "SPECIES_1842_MATRIX"
)

# Some names may be absent in a workbook version; report rather than fail.
missing_sheets <- setdiff(note_tables, sheets)
if (length(missing_sheets)) {
  message("Sheets not present (skipped): ", paste(missing_sheets, collapse = ", "))
}

T <- list()
for (sh in intersect(note_tables, sheets)) {
  T[[sh]] <- read_note_sheet(sh)
}

# These sheets begin directly with their column header (no explanatory row).
native_table_sheets <- intersect(c(
  "PEST_CLASSIFICATION", "METAL_DETECTION_FLAGS", "ARG_SITE_SUMMARY",
  "ARG_PREVALENCE", "QC_TAXONOMY", "FINAL_METHODS", "FINAL_SUMMARY",
  "FINAL_QC", "FINAL_GUIDE"
), sheets)
for (sh in native_table_sheets) T[[sh]] <- read_native_sheet(sh)

# Include full taxonomic source matrices when present.
source_tax <- intersect(paste0("SRC_", c("KINGDOM", "PHYLUM", "CLASS", "ORDER", "FAMILY", "GENUS")), sheets)
for (sh in source_tax) T[[sh]] <- read_note_sheet(sh)

# Include all major analysis tables even if their exact sheet layout is native.
native_sheets <- intersect(c(
  "PEST_PCA_LOADINGS", "PEST_PCA_VARIANCE", "METAL_PCA_SCORES",
  "METAL_PCA_LOADINGS", "METAL_PCA_VARIANCE", "ARG_PCOA_SCORES",
  "PCOA_PHYLUM_SCORES", "PCOA_CLASS_SCORES", "PCOA_ORDER_SCORES",
  "PCOA_FAMILY_SCORES", "PCOA_GENUS_SCORES", "PCOA_SPECIES_SCORES"
), sheets)
for (sh in native_sheets) T[[sh]] <- read_native_sheet(sh)

# 5) Helper functions ---------------------------------------------------------
find_col <- function(df, patterns) {
  if (is.null(df) || !ncol(df)) return(NA_character_)
  nm <- names(df)
  hit <- which(Reduce(`|`, lapply(patterns, function(p) grepl(p, nm, ignore.case = TRUE))))
  if (!length(hit)) NA_character_ else nm[hit[1]]
}
num_safely <- function(x) suppressWarnings(as.numeric(as.character(x)))

qc <- list()
add_qc <- function(check, result, status = "INFO") {
  qc[[length(qc) + 1L]] <<- data.frame(Check = check, Result = as.character(result),
                                         Status = status, stringsAsFactors = FALSE)
}

# 6) Structural and data checks ----------------------------------------------
add_qc("Input workbook", input_file)
add_qc("Number of worksheets", length(sheets), if (length(sheets) >= 100) "PASS" else "CHECK")
add_qc("Eight site labels", "L1-L8 expected; source sheets retained for verification")

# Pesticide classes: validate counts without silently changing classification.
pc <- T[["PEST_CLASSIFICATION"]]
if (!is.null(pc) && nrow(pc)) {
  comp_col <- find_col(pc, c("compound", "pesticide", "chemical"))
  class_col <- find_col(pc, c("chemical.?class", "class"))
  if (!is.na(comp_col) && !is.na(class_col)) {
    pc2 <- pc %>% dplyr::filter(!is.na(.data[[comp_col]]), !is.na(.data[[class_col]]))
    pc2[[comp_col]] <- trimws(as.character(pc2[[comp_col]]))
    pc2[[class_col]] <- trimws(as.character(pc2[[class_col]]))
    class_counts <- as.data.frame(table(pc2[[class_col]]), stringsAsFactors = FALSE)
    names(class_counts) <- c("Chemical_class", "Number_of_compounds")
    write.csv(pc2, file.path(out_dir, "Pesticide_classification_review.csv"), row.names = FALSE, na = "")
    write.csv(class_counts, file.path(out_dir, "Pesticide_class_counts.csv"), row.names = FALSE)
    add_qc("Pesticide compounds classified", nrow(pc2), if (nrow(pc2) == 27) "PASS" else "CHECK")
    add_qc("Pesticide class counts", paste(paste(class_counts$Chemical_class, class_counts$Number_of_compounds, sep = "="), collapse = "; "))
    tr <- pc2[grepl("trifluralin", pc2[[comp_col]], ignore.case = TRUE), , drop = FALSE]
    add_qc("Trifluralin kept separate", if (nrow(tr) == 1) as.character(tr[[class_col]][1]) else "Not uniquely identified", if (nrow(tr) == 1) "CHECK" else "CHECK")
  } else add_qc("Pesticide classification columns", "Could not identify expected columns", "CHECK")
} else add_qc("Pesticide classification", "Sheet missing or empty", "CHECK")

# Metals: preserve zero-coded values as below-detection; do not impute.
md <- T[["METAL_DETECTION_STATUS"]]
if (!is.null(md) && nrow(md)) {
  elem_col <- find_col(md, c("^element$"))
  pos_col <- find_col(md, c("positive.?sites"))
  below_col <- find_col(md, c("below.?detection.?sites"))
  if (!is.na(elem_col)) add_qc("Metal elements in detection table", length(unique(na.omit(md[[elem_col]]))))
  if (!is.na(pos_col) && !is.na(below_col)) {
    p <- num_safely(md[[pos_col]])
    b <- num_safely(md[[below_col]])
    add_qc("Metals positive at all 8 sites", sum(p == 8, na.rm = TRUE))
    add_qc("Metals below detection at all 8 sites", sum(b == 8, na.rm = TRUE))
  }
  add_qc("Metal zero handling", "Below-detection codes; no LOD/2 substitution or imputation", "PASS")
} else add_qc("Metal detection status", "Sheet missing or empty", "CHECK")

# ARG gene count and source matrix check.
ag <- T[["SRC_ARG_187"]]
if (!is.null(ag) && nrow(ag)) {
  gene_col <- find_col(ag, c("^gene$", "gene.?label"))
  if (!is.na(gene_col)) {
    genes <- ag[[gene_col]][!is.na(ag[[gene_col]]) & nzchar(trimws(as.character(ag[[gene_col]])))]
    add_qc("ARG rows in source matrix", length(genes), if (length(genes) == 187) "PASS" else "CHECK")
    add_qc("ARG labels unique", length(unique(genes)), if (length(unique(genes)) == length(genes)) "PASS" else "CHECK")
  }
} else add_qc("ARG source matrix", "SRC_ARG_187 missing", "CHECK")
add_qc("ARG GROUP usage", "Not used; genes retained independently", "PASS")

# Species source row count.
sp <- T[["SPECIES_1842_MATRIX"]]
if (!is.null(sp) && nrow(sp)) {
  species_col <- find_col(sp, c("species.?record", "^species$", "taxon"))
  if (!is.na(species_col)) {
    nsp <- sum(!is.na(sp[[species_col]]) & nzchar(trimws(as.character(sp[[species_col]]))))
    add_qc("Species source rows", nsp, if (nsp == 1842) "PASS" else "CHECK")
  }
} else add_qc("Species source matrix", "SPECIES_1842_MATRIX missing", "CHECK")

# Primary correlation table: ensure permutation and FDR columns remain present.
pr <- T[["PRIMARY_CORR"]]
if (!is.null(pr) && nrow(pr)) {
  add_qc("Primary correlation rows", nrow(pr))
  add_qc("Primary correlations use permutation P", any(grepl("permutation", names(pr), ignore.case = TRUE)),
         if (any(grepl("permutation", names(pr), ignore.case = TRUE))) "PASS" else "CHECK")
  add_qc("Primary family BH-FDR column", any(grepl("FDR", names(pr), ignore.case = TRUE)),
         if (any(grepl("FDR", names(pr), ignore.case = TRUE))) "PASS" else "CHECK")
}

# Verify that the formal interaction analysis is not falsely represented.
add_qc("Metal x pesticide interaction model", "Not present in completed workbook; do not claim a tested synergy effect", "NOT PERFORMED")
add_qc("Broad correlation P-values", "Asymptotic Spearman P-values in exploratory screens; permutation P only in PRIMARY_CORR", "REPORT")
add_qc("Raw ARG abundance interpretation", "As-provided values; denominator/normalization not established; do not call absolute resistome burden", "REPORT")
add_qc("NMDS", "Do not use; previous diagnostics indicated non-convergence / stress = 0", "EXCLUDE")

# 7) Export every selected table in full --------------------------------------
for (nm in names(T)) {
  df <- T[[nm]]
  if (is.null(df) || !nrow(df) || !ncol(df)) next
  safe <- gsub("[^A-Za-z0-9_-]", "_", nm)
  utils::write.csv(df, file.path(csv_dir, paste0(safe, ".csv")), row.names = FALSE,
                   na = "", fileEncoding = "UTF-8")
}

# 8) Create a compact Excel package with complete tables ---------------------
wb <- openxlsx::createWorkbook()
add_df_sheet <- function(wb, nm, df) {
  if (is.null(df) || !nrow(df) || !ncol(df)) return(invisible(NULL))
  sn <- substr(gsub("[\\[\\]\\*\\?/\\\\:]", "_", nm), 1, 31)
  if (sn %in% openxlsx::sheets(wb)) sn <- substr(paste0(sn, "_2"), 1, 31)
  openxlsx::addWorksheet(wb, sn)
  openxlsx::writeData(wb, sn, df, withFilter = TRUE)
  openxlsx::freezePane(wb, sn, firstRow = TRUE)
  openxlsx::setColWidths(wb, sn, cols = seq_len(ncol(df)), widths = "auto")
}

# QC sheet first.
qc_df <- dplyr::bind_rows(qc)
add_df_sheet(wb, "FINAL_QC_AUDIT", qc_df)

# Include all selected tables; each complete sheet is exported without truncation.
for (nm in names(T)) add_df_sheet(wb, nm, T[[nm]])

# Add explicit manuscript interpretation guardrails.
guardrails <- data.frame(
  Topic = c("Pesticide zeros", "Metal zeros", "ARG genes", "ARG abundance", "Pesticide classes",
            "Community composition", "Ordination", "Correlation screens", "Interaction / synergy",
            "Food-web and health relevance"),
  Manuscript_rule = c(
    "Treat pesticide zeros as true zeros.",
    "Treat zero-coded metal cells as below detection; do not substitute LOD/2.",
    "Report individual resistance-gene labels; do not use ARG GROUP as the analysis unit.",
    "Describe supplied values or within-site relative composition; do not infer absolute resistome burden.",
    "Use the workbook's explicit classification; retain Trifluralin separately if confirmed by the table.",
    "Report cross-domain community patterns descriptively; distinguish relative abundance from absolute biomass.",
    "Use Bray-Curtis PCoA; do not report the failed/non-convergent NMDS.",
    "Distinguish prespecified permutation-based tests from exploratory asymptotic correlation screens.",
    "No formal metal-by-pesticide interaction was tested; do not claim demonstrated synergy.",
    "Discuss surveillance implications only; no food, human, or health outcome was directly measured."
  ), stringsAsFactors = FALSE
)
add_df_sheet(wb, "WRITING_GUARDRAILS", guardrails)

out_xlsx <- file.path(out_dir, "CASPIAN_FINAL_MANUSCRIPT_TABLES.xlsx")
openxlsx::saveWorkbook(wb, out_xlsx, overwrite = TRUE)

# 9) Plain-text run report ----------------------------------------------------
report_file <- file.path(out_dir, "FINAL_EXTRACTION_REPORT.txt")
con <- file(report_file, open = "wt", encoding = "UTF-8")
writeLines(c(
  "CASPIAN FINAL MANUSCRIPT EXTRACTION REPORT",
  paste0("Run date: ", Sys.time()),
  paste0("Input workbook: ", input_file),
  paste0("Worksheets in input: ", length(sheets)),
  paste0("Selected tables extracted: ", length(T)),
  paste0("Full CSV tables folder: ", csv_dir),
  paste0("Final Excel package: ", out_xlsx),
  "",
  "QC RESULTS:",
  capture.output(print(qc_df, row.names = FALSE)),
  "",
  "IMPORTANT:",
  "This script extracts and audits existing results; it does not rerun inferential analyses.",
  "No metal x pesticide interaction/synergy model is present in the input workbook.",
  "Do not interpret raw ARG supplied values as absolute resistome burden unless their denominator is documented.",
  "Use PRIMARY_CORR permutation P-values for the prespecified primary association family.",
  "The large exploratory correlation tables contain asymptotic Spearman P-values."
), con)
close(con)

cat("\nDONE. Final package created at:\n", out_dir,
    "\nExcel: ", out_xlsx,
    "\nReport: ", report_file,
    "\nFull CSV tables: ", csv_dir, "\n")
