# ================================================================
# CASPIAN: Pollutant-specific ARG and pathogen-associated taxa analysis
# Input : CASPIAN_FINAL_MANUSCRIPT_ANALYSIS.xlsx
# Output: CASPIAN_TARGETED_ARG_TAXON_ANALYSIS.xlsx + CSV files
#
# Statistical unit: the 8 independent locations (L1-L8), not taxa/genes.
# Primary abundance matrices:
#   ARG_RELATIVE             (relative ARG composition)
#   SPECIES_1842_RELATIVE    (within-site relative taxon abundance)
# Pollutants:
#   SRC_PESTICIDES           (true zeros retained)
#   SRC_METALS               (zero-coded values are below detection)
#
# No causal inference, no claim of ARG-host linkage, no "synergy" claim.
# Candidate pathogen-associated genera are a screening list and require
# taxonomic/strain-level review before manuscript interpretation.
# ================================================================

options(stringsAsFactors = FALSE, scipen = 999)

# --------------------------- USER SETTINGS ---------------------------
PROJECT_ROOT <- normalizePath(".", winslash = "/", mustWork = TRUE)
INPUT_FILE <- file.path(PROJECT_ROOT, "Results", "CASPIAN_FINAL_MANUSCRIPT_ANALYSIS.xlsx")
OUTPUT_DIR <- file.path(PROJECT_ROOT, "Results", "CASPIAN_TARGETED_RESULTS")

# Monte-Carlo permutation settings. Increase to 9999 for a final rerun
# if runtime is acceptable. The seed makes results reproducible.
B_SCREEN <- 4999
SEED <- 20271130

# Minimum prevalence for taxa included in gene-taxon/pollutant-taxon screens.
# Prevalence means number of locations with abundance > 0.
MIN_TAXON_SITES <- 2

# Curated genera for a broad "pathogen-associated/opportunistic-associated"
# environmental screening. This is NOT a declaration that every member is
# pathogenic. Review species/strain identity before manuscript use.
PATHOGEN_ASSOCIATED_GENERA <- c(
  "Vibrio", "Escherichia", "Shigella", "Salmonella", "Klebsiella",
  "Staphylococcus", "Aeromonas", "Pseudomonas", "Acinetobacter",
  "Enterococcus", "Enterobacter", "Citrobacter", "Serratia", "Proteus",
  "Providencia", "Morganella", "Yersinia", "Listeria", "Campylobacter",
  "Legionella", "Burkholderia", "Brucella", "Francisella", "Clostridium",
  "Streptococcus", "Mycobacterium", "Bacteroides"
)

# --------------------------- PACKAGES -------------------------------
if (!requireNamespace("openxlsx", quietly = TRUE)) {
  install.packages("openxlsx", repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages(library(openxlsx))

if (!file.exists(INPUT_FILE)) {
  stop("Input workbook not found: ", INPUT_FILE,
       "\nPlease correct INPUT_FILE at the top of the script.")
}
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)
# Generate shared permutation index sets once. Reusing the same random
# permutations across tests is valid and avoids millions of repeated RNG calls.
PERM_INDEX_SCREEN <- replicate(B_SCREEN, sample.int(8))

# --------------------------- READ HELPERS ---------------------------
read_matrix_sheet <- function(sheet, label_col, start_row = 3) {
  z <- openxlsx::read.xlsx(INPUT_FILE, sheet = sheet, startRow = start_row,
                           colNames = TRUE, check.names = FALSE)
  if (ncol(z) < 9) stop("Unexpected format in sheet: ", sheet)
  names(z)[1] <- label_col
  z <- z[!is.na(z[[label_col]]) & trimws(as.character(z[[label_col]])) != "", ,
         drop = FALSE]
  sample_cols <- paste0("L", 1:8)
  missing_cols <- setdiff(sample_cols, names(z))
  if (length(missing_cols)) {
    stop("Missing sample columns in ", sheet, ": ",
         paste(missing_cols, collapse = ", "))
  }
  for (s in sample_cols) z[[s]] <- suppressWarnings(as.numeric(z[[s]]))
  z
}

make_numeric_matrix <- function(df, id_col, prefix) {
  ids <- paste0(prefix, sprintf("%04d", seq_len(nrow(df))))
  m <- as.matrix(df[, paste0("L", 1:8), drop = FALSE])
  storage.mode(m) <- "numeric"
  rownames(m) <- ids
  list(matrix = m, ids = ids,
       map = data.frame(ID = ids, Label = as.character(df[[id_col]]),
                        stringsAsFactors = FALSE))
}

# --------------------------- LOAD MATRICES --------------------------
message("Reading source matrices...")
pest_df <- read_matrix_sheet("SRC_PESTICIDES", "Pollutant", 3)
metal_df <- read_matrix_sheet("SRC_METALS", "Pollutant", 3)
arg_rel_df <- read_matrix_sheet("ARG_RELATIVE", "Gene", 3)
arg_raw_df <- read_matrix_sheet("SRC_ARG_187", "Gene", 3)
tax_rel_df <- read_matrix_sheet("SPECIES_1842_RELATIVE", "Taxon_record", 3)
tax_raw_df <- read_matrix_sheet("SPECIES_1842_MATRIX", "Taxon_record", 3)

pest_obj <- make_numeric_matrix(pest_df, "Pollutant", "PEST_")
metal_obj <- make_numeric_matrix(metal_df, "Pollutant", "METAL_")
arg_obj <- make_numeric_matrix(arg_rel_df, "Gene", "ARG_")
arg_raw_obj <- make_numeric_matrix(arg_raw_df, "Gene", "ARGRAW_")
tax_obj <- make_numeric_matrix(tax_rel_df, "Taxon_record", "TAX_")
tax_raw_obj <- make_numeric_matrix(tax_raw_df, "Taxon_record", "TAXRAW_")

# Check gene count and sample order
if (nrow(arg_obj$matrix) != 187) {
  warning("ARG_RELATIVE contains ", nrow(arg_obj$matrix),
          " rows, rather than the expected 187.")
}
sample_names <- paste0("L", 1:8)
stopifnot(identical(colnames(pest_obj$matrix), sample_names) ||
          ncol(pest_obj$matrix) == 8)

# --------------------------- METAL ELIGIBILITY -----------------------
# Only elements quantified at all eight sites are used in primary
# metal correlations. Partially censored and fully censored elements
# are listed in a QC sheet and excluded from quantitative correlation.
metal_status <- openxlsx::read.xlsx(INPUT_FILE,
                                    sheet = "METAL_DETECTION_STATUS",
                                    startRow = 3, colNames = TRUE,
                                    check.names = FALSE)
names(metal_status)[1] <- "Pollutant"
if (!"Quantitative_use" %in% names(metal_status)) {
  stop("Quantitative_use column missing from METAL_DETECTION_STATUS.")
}
eligible_metals <- as.character(
  metal_status$Pollutant[
    grepl("^Eligible", as.character(metal_status$Quantitative_use))
  ]
)
metal_keep <- metal_obj$map$Label %in% eligible_metals
metal_primary <- metal_obj$matrix[metal_keep, , drop = FALSE]
metal_map <- metal_obj$map[metal_keep, , drop = FALSE]

# Sensitivity matrix excluding Mn because of the user-confirmed high L6 value.
metal_no_mn <- metal_primary[
  !grepl("^Mn$", metal_map$Label, ignore.case = TRUE), , drop = FALSE
]
metal_no_mn_map <- metal_map[
  !grepl("^Mn$", metal_map$Label, ignore.case = TRUE), , drop = FALSE
]

# --------------------------- PESTICIDE CLASS -------------------------
pest_class <- openxlsx::read.xlsx(INPUT_FILE, sheet = "PEST_CLASSIFICATION",
                                  startRow = 1, colNames = TRUE,
                                  check.names = FALSE)
names(pest_class)[1:2] <- c("Label", "Chemical_class")
pest_class$Label <- as.character(pest_class$Label)
pest_obj$map <- merge(pest_obj$map, pest_class,
                      by = "Label", all.x = TRUE, sort = FALSE)
# Preserve source order by matching IDs after merge.
pest_obj$map <- pest_obj$map[match(rownames(pest_obj$matrix),
                                   pest_obj$map$ID), , drop = FALSE]
if (any(is.na(pest_obj$map$Chemical_class))) {
  warning("Some pesticides have no classification in PEST_CLASSIFICATION.")
}

# --------------------------- TAXON SCREENING -------------------------
# Extract a genus-like first taxonomic token from the source species label.
# Remove leading placeholders such as {Unknown Species}.
extract_genus <- function(x) {
  x <- as.character(x)
  x <- gsub("^\\s*\\{[^}]*\\}\\s*", "", x)
  x <- trimws(x)
  first <- sub("^([A-Za-z][A-Za-z0-9_-]*).*$", "\\1", x)
  ifelse(grepl("^[A-Za-z][A-Za-z0-9_-]*", x), first, NA_character_)
}
tax_map <- tax_obj$map
tax_map$Genus_screen <- vapply(tax_map$Label, extract_genus, character(1))
tax_map$Genus_screen[tax_map$Genus_screen == ""] <- NA_character_
tax_map$Screening_group <- ifelse(
  tax_map$Genus_screen %in% PATHOGEN_ASSOCIATED_GENERA,
  "Potential pathogen-/opportunist-associated genus (screening only)",
  NA_character_
)

tax_prev <- rowSums(tax_obj$matrix > 0, na.rm = TRUE)
tax_sum <- rowSums(tax_obj$matrix, na.rm = TRUE)
tax_candidate_idx <- which(
  tax_map$Genus_screen %in% PATHOGEN_ASSOCIATED_GENERA &
    tax_prev >= MIN_TAXON_SITES & tax_sum > 0
)
tax_species_candidate <- tax_obj$matrix[tax_candidate_idx, , drop = FALSE]
tax_species_map <- tax_map[tax_candidate_idx, , drop = FALSE]
tax_species_map$Sites_detected <- tax_prev[tax_candidate_idx]
tax_species_map$Total_relative_abundance_across_sites <- tax_sum[tax_candidate_idx]

# Aggregate candidate records to genus level. This combines source records
# with the same extracted genus for screening; original species records remain
# separately available in the species-level output.
genus_names <- sort(unique(tax_species_map$Genus_screen))
tax_genus <- do.call(rbind, lapply(genus_names, function(g) {
  colSums(tax_species_candidate[
    tax_species_map$Genus_screen == g, , drop = FALSE
  ], na.rm = TRUE)
}))
if (is.null(dim(tax_genus))) {
  tax_genus <- matrix(tax_genus, nrow = 1,
                      dimnames = list(genus_names, sample_names))
} else {
  rownames(tax_genus) <- genus_names
}
colnames(tax_genus) <- sample_names
tax_genus_map <- data.frame(ID = rownames(tax_genus),
                            Label = rownames(tax_genus),
                            Genus_screen = rownames(tax_genus),
                            Records_aggregated = vapply(
                              rownames(tax_genus),
                              function(g) sum(tax_species_map$Genus_screen == g),
                              integer(1)),
                            Sites_detected = rowSums(tax_genus > 0),
                            Total_relative_abundance_across_sites =
                              rowSums(tax_genus),
                            stringsAsFactors = FALSE)

# --------------------------- PERMUTATION SPEARMAN -------------------
# Monte-Carlo permutation test with fixed observed rank vectors.
# This preserves ties and is appropriate for the small number of locations.
perm_spearman <- function(x, y, B = B_SCREEN) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 6 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(c(rho = NA_real_, p_perm = NA_real_, n = n))
  }
  rx <- rank(x, ties.method = "average")
  ry <- rank(y, ties.method = "average")
  cx <- rx - mean(rx)
  cy <- ry - mean(ry)
  den <- sqrt(sum(cx^2) * sum(cy^2))
  if (!is.finite(den) || den == 0) {
    return(c(rho = NA_real_, p_perm = NA_real_, n = n))
  }
  obs <- sum(cx * cy) / den
  # Shared permutation indices (same 8-location permutation set for all tests).
  perm_index <- PERM_INDEX_SCREEN
  perm_y <- matrix(ry[perm_index], nrow = n, ncol = B_SCREEN)
  perm_rho <- as.numeric(crossprod(cx, perm_y)) / den
  p <- (1 + sum(abs(perm_rho) >= abs(obs) - 1e-12)) / (B + 1)
  c(rho = obs, p_perm = p, n = n)
}

cor_screen <- function(X, xmap, Y, ymap, x_label, y_label, family,
                       B = B_SCREEN) {
  if (is.null(dim(X)) || is.null(dim(Y)) || ncol(X) != 8 || ncol(Y) != 8) {
    stop("Matrices supplied to cor_screen must have 8 site columns.")
  }
  out <- vector("list", nrow(X) * nrow(Y))
  k <- 0L
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(nrow(Y))) {
      k <- k + 1L
      z <- perm_spearman(as.numeric(X[i, ]), as.numeric(Y[j, ]), B = B)
      out[[k]] <- data.frame(
        Family = family,
        X_ID = rownames(X)[i],
        X = xmap$Label[match(rownames(X)[i], xmap$ID)],
        Y_ID = rownames(Y)[j],
        Y = ymap$Label[match(rownames(Y)[j], ymap$ID)],
        rho = unname(z["rho"]),
        P_permutation = unname(z["p_perm"]),
        N_sites = unname(z["n"]),
        stringsAsFactors = FALSE
      )
    }
  }
  ans <- do.call(rbind, out)
  ans$FDR_BH_within_family <- p.adjust(ans$P_permutation, method = "BH")
  ans$Direction <- ifelse(ans$rho > 0, "Positive",
                          ifelse(ans$rho < 0, "Negative", "Zero/NA"))
  ans <- ans[order(ans$P_permutation, -abs(ans$rho), na.last = TRUE), ]
  rownames(ans) <- NULL
  ans
}

# --------------------------- RUN ANALYSES ----------------------------
message("Running pollutant-gene tests...")
pest_gene <- cor_screen(
  pest_obj$matrix, pest_obj$map, arg_obj$matrix, arg_obj$map,
  "Pesticide", "ARG", "Pesticide_vs_ARG"
)
metal_gene <- cor_screen(
  metal_primary, metal_map, arg_obj$matrix, arg_obj$map,
  "Metal", "ARG", "Fully_detected_metal_vs_ARG"
)
metal_gene_no_mn <- cor_screen(
  metal_no_mn, metal_no_mn_map, arg_obj$matrix, arg_obj$map,
  "Metal", "ARG", "Metal_vs_ARG_sensitivity_excluding_Mn"
)

# Raw ARG values are included only as a sensitivity analysis because the
# original normalization/denominator is not established in the workbook.
message("Running raw ARG sensitivity analyses...")
pest_gene_raw_sensitivity <- cor_screen(
  pest_obj$matrix, pest_obj$map, arg_raw_obj$matrix, arg_raw_obj$map,
  "Pesticide", "ARG_raw_as_supplied", "Pesticide_vs_ARG_raw_sensitivity"
)
metal_gene_raw_sensitivity <- cor_screen(
  metal_primary, metal_map, arg_raw_obj$matrix, arg_raw_obj$map,
  "Metal", "ARG_raw_as_supplied", "Metal_vs_ARG_raw_sensitivity"
)

message("Running pollutant-taxon tests...")
pest_tax_species <- cor_screen(
  pest_obj$matrix, pest_obj$map, tax_species_candidate, tax_species_map,
  "Pesticide", "Potential_taxon_species_record",
  "Pesticide_vs_candidate_species_records"
)
pest_tax_genus <- cor_screen(
  pest_obj$matrix, pest_obj$map, tax_genus, tax_genus_map,
  "Pesticide", "Potential_taxon_genus",
  "Pesticide_vs_candidate_genera"
)
metal_tax_species <- cor_screen(
  metal_primary, metal_map, tax_species_candidate, tax_species_map,
  "Metal", "Potential_taxon_species_record",
  "Fully_detected_metal_vs_candidate_species_records"
)
metal_tax_genus <- cor_screen(
  metal_primary, metal_map, tax_genus, tax_genus_map,
  "Metal", "Potential_taxon_genus",
  "Fully_detected_metal_vs_candidate_genera"
)

# Add pesticide chemical class as an annotation, not as a substitute for
# compound-specific tests.
pest_gene$Chemical_class <- pest_obj$map$Chemical_class[
  match(pest_gene$X_ID, pest_obj$map$ID)
]
pest_gene_raw_sensitivity$Chemical_class <- pest_obj$map$Chemical_class[
  match(pest_gene_raw_sensitivity$X_ID, pest_obj$map$ID)
]
pest_tax_species$Chemical_class <- pest_obj$map$Chemical_class[
  match(pest_tax_species$X_ID, pest_obj$map$ID)
]
pest_tax_genus$Chemical_class <- pest_obj$map$Chemical_class[
  match(pest_tax_genus$X_ID, pest_obj$map$ID)
]

message("Running ARG-taxon tests...")
arg_tax_species <- cor_screen(
  arg_obj$matrix, arg_obj$map, tax_species_candidate, tax_species_map,
  "ARG", "Potential_taxon_species_record",
  "ARG_vs_candidate_species_records"
)
arg_tax_genus <- cor_screen(
  arg_obj$matrix, arg_obj$map, tax_genus, tax_genus_map,
  "ARG", "Potential_taxon_genus",
  "ARG_vs_candidate_genera"
)

# --------------------------- INTEGRATED TRIADS -----------------------
# Join chemical-ARG and ARG-taxon association tables by gene ID.
# These are candidate co-variation chains, NOT mediation or causal pathways.
make_triads <- function(chem_gene, gene_tax, chem_tax, chem_label) {
  cg <- chem_gene[, c("X_ID", "X", "Y_ID", "Y", "rho",
                      "P_permutation", "FDR_BH_within_family")]
  names(cg) <- c("Chemical_ID", "Chemical", "Gene_ID", "Gene",
                 "rho_Chemical_ARG", "P_Chemical_ARG", "FDR_Chemical_ARG")
  gt <- gene_tax[, c("X_ID", "X", "Y_ID", "Y", "rho",
                     "P_permutation", "FDR_BH_within_family")]
  names(gt) <- c("Gene_ID", "Gene", "Taxon_ID", "Taxon",
                 "rho_ARG_Taxon", "P_ARG_Taxon", "FDR_ARG_Taxon")
  ct <- chem_tax[, c("X_ID", "X", "Y_ID", "Y", "rho", "P_permutation")]
  names(ct) <- c("Chemical_ID", "Chemical", "Taxon_ID", "Taxon",
                 "rho_Chemical_Taxon", "P_Chemical_Taxon")
  z <- merge(cg, gt, by = c("Gene_ID", "Gene"), all = FALSE)
  z <- merge(z, ct, by = c("Chemical_ID", "Chemical", "Taxon_ID", "Taxon"),
             all.x = TRUE)
  z$Chain_screen_flag <- ifelse(
    !is.na(z$P_Chemical_ARG) & !is.na(z$P_ARG_Taxon) &
      z$P_Chemical_ARG <= 0.10 & z$P_ARG_Taxon <= 0.10,
    "Exploratory candidate: both links P<=0.10",
    "Not selected by two-link screen"
  )
  z$Interpretation_note <- paste(
    "Cross-sectional co-variation only; does not establish mediation,",
    "causality, ARG carriage by this taxon, or horizontal gene transfer."
  )
  z[order(z$P_Chemical_ARG + z$P_ARG_Taxon, na.last = TRUE), ]
}

triad_pest_genus <- make_triads(pest_gene, arg_tax_genus,
                                pest_tax_genus, "Pesticide")
triad_pest_species <- make_triads(pest_gene, arg_tax_species,
                                  pest_tax_species, "Pesticide")
triad_metal_genus <- make_triads(metal_gene, arg_tax_genus,
                                 metal_tax_genus, "Metal")
triad_metal_species <- make_triads(metal_gene, arg_tax_species,
                                   metal_tax_species, "Metal")

# --------------------------- DESCRIPTIVE TAXA TABLE ------------------
taxa_site_profiles <- data.frame(
  Taxon_ID = tax_species_map$ID,
  Taxon_record = tax_species_map$Label,
  Genus_screen = tax_species_map$Genus_screen,
  Sites_detected = tax_species_map$Sites_detected,
  Total_relative_abundance_across_sites =
    tax_species_map$Total_relative_abundance_across_sites,
  tax_species_candidate,
  check.names = FALSE
)
genus_site_profiles <- data.frame(
  Genus = rownames(tax_genus),
  tax_genus,
  check.names = FALSE
)

# --------------------------- QC / INTERPRETATION ---------------------
qc <- data.frame(
  Item = c(
    "Number of locations",
    "ARG variables in primary relative matrix",
    "Pesticide compounds",
    "Metal elements in source sheet",
    "Fully detected metals used in primary metal tests",
    "Metal elements excluded from quantitative correlations",
    "Species source records",
    "Candidate pathogen-/opportunist-associated species records tested",
    "Candidate genera tested",
    "Permutation screening iterations",
    "Minimum sites for taxon inclusion",
    "ARG abundance basis",
    "Taxon abundance basis",
    "Pesticide zero handling",
    "Metal below-detection handling",
    "Interpretation"
  ),
  Value = c(
    8,
    nrow(arg_obj$matrix),
    nrow(pest_obj$matrix),
    nrow(metal_obj$matrix),
    length(eligible_metals),
    paste(setdiff(metal_obj$map$Label, eligible_metals), collapse = "; "),
    nrow(tax_obj$matrix),
    nrow(tax_species_candidate),
    nrow(tax_genus),
    B_SCREEN,
    MIN_TAXON_SITES,
    "ARG_RELATIVE: within-site relative composition; not absolute resistome burden",
    "SPECIES_1842_RELATIVE: within-site relative taxon abundance",
    "True zeros retained",
    "No LOD/2 imputation; partially/fully censored metals excluded from primary quantitative tests",
    "Associations are spatial co-variation across eight locations; no causal or mediation inference"
  ),
  stringsAsFactors = FALSE
)

# --------------------------- WRITE OUTPUT ----------------------------
message("Writing output workbook...")
out_file <- file.path(OUTPUT_DIR, "CASPIAN_TARGETED_ARG_TAXON_ANALYSIS.xlsx")
wb_out <- createWorkbook()

add_sheet <- function(name, x) {
  addWorksheet(wb_out, name)
  if (is.null(x) || nrow(as.data.frame(x)) == 0) {
    writeData(wb_out, name, data.frame(Note = "No rows met the selection criteria."))
  } else {
    writeData(wb_out, name, x, withFilter = TRUE)
    freezePane(wb_out, name, firstRow = TRUE)
    setColWidths(wb_out, name, cols = seq_len(ncol(x)), widths = "auto")
  }
}

add_sheet("QC_README", qc)
add_sheet("PESTICIDE_GENE", pest_gene)
add_sheet("METAL_GENE", metal_gene)
add_sheet("METAL_GENE_no_Mn", metal_gene_no_mn)
add_sheet("PEST_GENE_RAW_SENS", pest_gene_raw_sensitivity)
add_sheet("METAL_GENE_RAW_SENS", metal_gene_raw_sensitivity)
add_sheet("PESTICIDE_TAX_SPECIES", pest_tax_species)
add_sheet("PESTICIDE_TAX_GENUS", pest_tax_genus)
add_sheet("METAL_TAX_SPECIES", metal_tax_species)
add_sheet("METAL_TAX_GENUS", metal_tax_genus)
add_sheet("ARG_TAX_SPECIES", arg_tax_species)
add_sheet("ARG_TAX_GENUS", arg_tax_genus)
add_sheet("TRIADS_PEST_GENUS", triad_pest_genus)
add_sheet("TRIADS_PEST_SPECIES", triad_pest_species)
add_sheet("TRIADS_METAL_GENUS", triad_metal_genus)
add_sheet("TRIADS_METAL_SPECIES", triad_metal_species)
add_sheet("CANDIDATE_TAXA_PROFILE", taxa_site_profiles)
add_sheet("CANDIDATE_GENUS_PROFILE", genus_site_profiles)
add_sheet("METAL_DETECTION_QC", metal_status)
add_sheet("PATHOGEN_GENUS_LIST", data.frame(
  Genus = PATHOGEN_ASSOCIATED_GENERA,
  Screening_status = "Potential pathogen-/opportunist-associated genus; verify species/strain"
))
saveWorkbook(wb_out, out_file, overwrite = TRUE)

# Also write key tables as CSV for easy sharing of small result summaries.
csv_tables <- list(
  PESTICIDE_GENE = pest_gene,
  METAL_GENE = metal_gene,
  ARG_TAX_GENUS = arg_tax_genus,
  ARG_TAX_SPECIES = arg_tax_species,
  TRIADS_PEST_GENUS = triad_pest_genus,
  TRIADS_PEST_SPECIES = triad_pest_species
)
for (nm in names(csv_tables)) {
  write.csv(csv_tables[[nm]],
            file = file.path(OUTPUT_DIR, paste0(nm, ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

message("ANALYSIS COMPLETE.")
message("Workbook: ", out_file)
message("CSV summaries saved in: ", OUTPUT_DIR)
message("Use P_permutation and FDR_BH_within_family for the exploratory screening results.")
