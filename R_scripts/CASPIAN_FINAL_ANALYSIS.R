# ============================================================================
# CASPIAN COASTAL SEDIMENTS: FINAL INTEGRATED CHEMISTRY-MICROBIOME-RESISTOME
# One-run script. Reads Data.xlsx and the existing 82-sheet integrated workbook
# (if available), appends all final association analyses, and writes ONE final
# Excel workbook: Results/CASPIAN_FINAL_MANUSCRIPT_ANALYSIS.xlsx
#
# IMPORTANT DATA RULES IMPLEMENTED
# 1) Uses Data.xlsx as the sole source dataset; ARG GROUP is never used.
# 2) All 187 ARG rows are retained and analysed independently.
# 3) Pesticide zeros are retained as true zeros.
# 4) Metal zeros are treated as below-detection flags, never as measured zero;
#    no LOD/2 or other imputation is applied. Only elements positive at all
#    eight sites are used in quantitative metal correlations/PCA.
# 5) The confirmed Mn value at L6 is retained unchanged.
# 6) Unknown taxonomy labels are retained; duplicate labels are aggregated
#    within each supplied taxonomic level.
# 7) Broad correlation screens report rho, raw P and BH-FDR. Primary,
#    prespecified site-level hypotheses additionally receive permutation P.
# 8) No causal or formal pesticide-metal synergy claim is made.
# ============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

# ---- 0. Paths ----
BASE_DIR <- normalizePath(".", winslash = "/", mustWork = TRUE)
DATA_FILE <- file.path(BASE_DIR, "Data.xlsx")
RESULT_DIR <- file.path(BASE_DIR, "Results")
if (!dir.exists(RESULT_DIR)) dir.create(RESULT_DIR, recursive = TRUE)

# Existing integrated workbook is preserved and expanded when present.
BASE_WORKBOOK_CANDIDATES <- c(
  file.path(RESULT_DIR, "CASPIAN_FINAL_INTEGRATED_ANALYSIS.xlsx"),
  file.path(BASE_DIR, "CASPIAN_FINAL_INTEGRATED_ANALYSIS.xlsx")
)
BASE_WORKBOOK <- BASE_WORKBOOK_CANDIDATES[file.exists(BASE_WORKBOOK_CANDIDATES)][1]
if (length(BASE_WORKBOOK) == 0 || is.na(BASE_WORKBOOK)) BASE_WORKBOOK <- NA_character_
OUTPUT_FILE <- file.path(RESULT_DIR, "CASPIAN_FINAL_MANUSCRIPT_ANALYSIS.xlsx")

if (!file.exists(DATA_FILE)) {
  stop("Data.xlsx was not found at: ", DATA_FILE,
       "\nPlace the authorized input workbook Data.xlsx in the repository root and run again.")
}

# ---- 1. Packages ----
required_packages <- c("readxl", "openxlsx", "dplyr", "tidyr", "stringr",
                       "ggplot2", "vegan", "tibble")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                               logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}
for (p in required_packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE)
)

set.seed(20261130)
SITES <- paste0("L", 1:8)
B_PERM <- 9999L

# ---- 2. Helpers ----
read_sheet <- function(sheet) {
  x <- as.data.frame(readxl::read_excel(DATA_FILE, sheet = sheet,
                                        .name_repair = "minimal"))
  names(x) <- trimws(names(x))
  x
}

read_tax_matrix <- function(sheet, drop_sum = FALSE, aggregate_duplicates = TRUE) {
  d <- read_sheet(sheet)
  if (!all(SITES %in% names(d))) stop("Missing L1-L8 columns in sheet: ", sheet)
  tax_col <- names(d)[1]
  taxa <- trimws(as.character(d[[tax_col]]))
  keep <- !is.na(taxa) & nzchar(taxa)
  if (drop_sum) keep <- keep & tolower(taxa) != "sum"
  vals <- d[keep, SITES, drop = FALSE]
  vals[] <- lapply(vals, function(z) suppressWarnings(as.numeric(z)))
  m <- as.matrix(vals)
  storage.mode(m) <- "numeric"
  if (aggregate_duplicates) {
    rownames(m) <- taxa[keep]
    # Aggregate duplicate labels without discarding unknown labels.
    m <- rowsum(m, group = rownames(m), reorder = FALSE, na.rm = TRUE)
  } else {
    # Species source rows are all retained. Duplicate text labels are made
    # unique only as row identifiers; their abundance rows are NOT summed.
    rownames(m) <- make.unique(taxa[keep], sep = "__duplicate_row_")
  }
  m[is.na(m)] <- 0
  m
}

read_named_matrix <- function(sheet) {
  d <- read_sheet(sheet)
  if (!all(SITES %in% names(d))) stop("Missing L1-L8 columns in sheet: ", sheet)
  nm <- trimws(as.character(d[[1]]))
  keep <- !is.na(nm) & nzchar(nm)
  vals <- d[keep, SITES, drop = FALSE]
  vals[] <- lapply(vals, function(z) suppressWarnings(as.numeric(z)))
  m <- as.matrix(vals)
  storage.mode(m) <- "numeric"
  rownames(m) <- nm[keep]
  m[is.na(m)] <- 0
  m
}

relative_by_site <- function(m) {
  den <- colSums(m, na.rm = TRUE)
  out <- sweep(m, 2, ifelse(den == 0, NA_real_, den), "/")
  out[!is.finite(out)] <- 0
  out
}

rank_columns <- function(m) {
  m <- as.matrix(m)
  z <- apply(m, 2, function(v) rank(v, ties.method = "average", na.last = "keep"))
  if (is.null(dim(z))) z <- matrix(z, ncol = 1,
                                    dimnames = list(rownames(m), colnames(m)))
  rownames(z) <- rownames(m)
  colnames(z) <- colnames(m)
  z
}

pairwise_spearman <- function(X, Y, family_label) {
  X <- as.matrix(X); Y <- as.matrix(Y)
  if (nrow(X) != nrow(Y)) stop("Pairwise correlation matrices must have same sample rows")
  if (is.null(colnames(X))) colnames(X) <- paste0("X", seq_len(ncol(X)))
  if (is.null(colnames(Y))) colnames(Y) <- paste0("Y", seq_len(ncol(Y)))
  rx <- rank_columns(X); ry <- rank_columns(Y)
  rho <- suppressWarnings(stats::cor(rx, ry, use = "pairwise.complete.obs"))
  nmat <- matrix(nrow(X), nrow = nrow(rho), ncol = ncol(rho), dimnames = dimnames(rho))
  den <- pmax(1 - rho^2, .Machine$double.eps)
  tval <- rho * sqrt((nmat - 2) / den)
  pval <- 2 * stats::pt(-abs(tval), df = nmat - 2)
  pval[!is.finite(rho)] <- NA_real_
  out <- expand.grid(X_variable = rownames(rho), Y_variable = colnames(rho),
                     stringsAsFactors = FALSE)
  out$Spearman_rho <- as.vector(rho)
  out$P_raw_asymptotic <- as.vector(pval)
  out$P_FDR_BH_within_table <- stats::p.adjust(out$P_raw_asymptotic, method = "BH")
  out$N <- nrow(X)
  out$Test_family <- family_label
  out$P_method <- "Spearman; asymptotic t approximation; n=8"
  out <- out[order(out$P_FDR_BH_within_table, out$P_raw_asymptotic,
                   -abs(out$Spearman_rho), na.last = TRUE), ]
  rownames(out) <- NULL
  out
}

perm_spearman <- function(x, y, B = B_PERM) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 5 || length(unique(x)) < 2 || length(unique(y)) < 2) return(NA_real_)
  rx <- rank(x, ties.method = "average")
  ry <- rank(y, ties.method = "average")
  obs <- suppressWarnings(cor(rx, ry))
  if (!is.finite(obs)) return(NA_real_)
  perm <- replicate(B, suppressWarnings(cor(rx, sample(ry, replace = FALSE))))
  (1 + sum(abs(perm) >= abs(obs) - 1e-12, na.rm = TRUE)) / (B + 1)
}

pca_bundle <- function(site_by_variable, prefix, log_transform = FALSE) {
  x <- as.data.frame(site_by_variable)
  if (log_transform) x[] <- lapply(x, function(z) log1p(pmax(z, 0)))
  keep <- vapply(x, function(z) all(is.finite(z)) && stats::sd(z) > 0, logical(1))
  x <- x[, keep, drop = FALSE]
  if (ncol(x) < 2) return(list(scores = NULL, loadings = NULL, variance = NULL,
                               pc1 = rep(NA_real_, nrow(site_by_variable))))
  fit <- stats::prcomp(x, center = TRUE, scale. = TRUE)
  scores <- data.frame(Site = rownames(x), fit$x, check.names = FALSE)
  loadings <- data.frame(Variable = rownames(fit$rotation), fit$rotation,
                         check.names = FALSE)
  eig <- fit$sdev^2
  variance <- data.frame(PC = paste0("PC", seq_along(eig)), Eigenvalue = eig,
                         Variance_explained = eig / sum(eig),
                         Cumulative_variance = cumsum(eig / sum(eig)))
  list(scores = scores, loadings = loadings, variance = variance,
       pc1 = as.numeric(fit$x[, 1]), fit = fit)
}

write_sheet <- function(wb, sheet, x, note = NULL) {
  if (nchar(sheet) > 31) stop("Excel sheet name exceeds 31 characters: ", sheet)
  if (is.null(x) || !is.data.frame(x) || ncol(x) == 0) {
    x <- data.frame(Status = "No estimable result for this analysis with the supplied data.")
  }
  if (sheet %in% names(wb)) openxlsx::removeWorksheet(wb, sheet)
  openxlsx::addWorksheet(wb, sheet)
  if (!is.null(note)) {
    openxlsx::writeData(wb, sheet, data.frame(Information = note), startRow = 1)
    openxlsx::writeData(wb, sheet, x, startRow = 3, withFilter = nrow(x) > 0)
    openxlsx::freezePane(wb, sheet, firstActiveRow = 4)
  } else {
    openxlsx::writeData(wb, sheet, x, withFilter = nrow(x) > 0)
    openxlsx::freezePane(wb, sheet, firstActiveRow = 2)
  }
  if (ncol(x) > 0) {
    openxlsx::setColWidths(wb, sheet, cols = seq_len(min(ncol(x), 12)), widths = "auto")
  }
}

write_pca <- function(wb, prefix, bundle) {
  if (is.null(bundle$scores)) return(invisible(NULL))
  write_sheet(wb, paste0(prefix, "_SCORES"), bundle$scores)
  write_sheet(wb, paste0(prefix, "_LOAD"), bundle$loadings)
  write_sheet(wb, paste0(prefix, "_VAR"), bundle$variance)
}

plot_to_sheet <- function(wb, sheet, plot_obj, filename, width = 9, height = 6) {
  ggplot2::ggsave(filename, plot = plot_obj, width = width, height = height, dpi = 300)
  if (sheet %in% names(wb)) openxlsx::removeWorksheet(wb, sheet)
  openxlsx::addWorksheet(wb, sheet)
  openxlsx::insertImage(wb, sheet, filename, startRow = 2, startCol = 1,
                        width = width, height = height, units = "in")
}

# ---- 3. Read source matrices ----
tax_sheets <- c(KINGDOM = "kingdom", PHYLUM = "PHYLUM", CLASS = "CLASS",
                ORDER = "ORDER", FAMILY = "FAMILY", GENUS = "GENUS",
                SPECIES = "SPECIES ")
tax_raw <- list()
for (nm in names(tax_sheets)) {
  tax_raw[[nm]] <- read_tax_matrix(tax_sheets[[nm]], drop_sum = nm == "KINGDOM",
                                   aggregate_duplicates = nm != "SPECIES")
}

pest_raw <- read_named_matrix("pestecides (ng g) ")
metal_raw <- read_named_matrix("METAL (mg kg)")
arg_raw <- read_named_matrix("ARG")

# ARG GROUP is intentionally not imported or used.
if (nrow(arg_raw) != 187) {
  warning("Expected 187 independent ARG rows; Data.xlsx currently contains ", nrow(arg_raw),
          ". All rows in ARG sheet will be retained.")
}

# Ensure exact site order.
for (nm in names(tax_raw)) tax_raw[[nm]] <- tax_raw[[nm]][, SITES, drop = FALSE]
pest_raw <- pest_raw[, SITES, drop = FALSE]
metal_raw <- metal_raw[, SITES, drop = FALSE]
arg_raw <- arg_raw[, SITES, drop = FALSE]

# ---- 4. Chemical classification and site-level chemical profiles ----
normalize_label <- function(x) tolower(trimws(as.character(x)))
pest_names <- rownames(pest_raw)
pest_key <- normalize_label(pest_names)
organochlorines <- normalize_label(c("alpha-lindane", "lindane", "delta-lindane",
  "heptachlore", "aldrine", "epoxyheptachlor", "D.D.E", "dieldrin", "D.D.D",
  "endrin ketone", "metoxy chlor", "Endrin", "Endosulfan"))
organophosphates <- normalize_label(c("beta-Mevinphos", "Diazinon", "Disolfoton",
  "Methyl Parathion", "Ethyl Paraoxan", "Fenitrothion", "Malathion",
  "Chlorpyrofos", "Bromofos", "Trans-Chlorfenvinphos", "Profenophos",
  "Ethion", "Azinphos methyl"))
pest_class <- ifelse(pest_key %in% organochlorines, "Organochlorine",
              ifelse(pest_key %in% organophosphates, "Organophosphate",
              ifelse(pest_key == "trifluralin", "Other_classified_separately", "Unclassified_check")))
pest_classification <- data.frame(Compound = pest_names, Chemical_class = pest_class,
                                  stringsAsFactors = FALSE)

pest_site <- t(pest_raw)
colnames(pest_site) <- make.unique(colnames(pest_site))
site_profile <- data.frame(Site = SITES, stringsAsFactors = FALSE)
site_profile$Pesticide_total_ng_g <- rowSums(pest_site, na.rm = TRUE)
site_profile$Organochlorine_total_ng_g <- rowSums(pest_site[, pest_class == "Organochlorine", drop = FALSE], na.rm = TRUE)
site_profile$Organophosphate_total_ng_g <- rowSums(pest_site[, pest_class == "Organophosphate", drop = FALSE], na.rm = TRUE)
trifluralin_idx <- which(pest_key == "trifluralin")
site_profile$Trifluralin_ng_g <- if (length(trifluralin_idx)) pest_site[, trifluralin_idx[1]] else NA_real_
site_profile$Pesticide_zero_cells <- rowSums(pest_site == 0, na.rm = TRUE)

# Metal zero-coded values are censored/below detection, not true zero.
metal_status <- data.frame(Element = rownames(metal_raw),
  Positive_sites = rowSums(metal_raw > 0, na.rm = TRUE),
  Below_detection_sites = rowSums(metal_raw == 0, na.rm = TRUE),
  Mean_positive_only = apply(metal_raw, 1, function(z) if (any(z > 0)) mean(z[z > 0]) else NA_real_),
  Minimum_positive = apply(metal_raw, 1, function(z) if (any(z > 0)) min(z[z > 0]) else NA_real_),
  Maximum_positive = apply(metal_raw, 1, function(z) if (any(z > 0)) max(z[z > 0]) else NA_real_),
  stringsAsFactors = FALSE)
metal_status$Quantitative_use <- ifelse(metal_status$Positive_sites == 8,
                                        "Eligible: positive at all 8 sites",
                                        ifelse(metal_status$Positive_sites == 0,
                                               "Excluded: below detection at all sites",
                                               "Excluded from numeric correlation/PCA: partially censored"))
metal_complete_names <- metal_status$Element[metal_status$Positive_sites == 8]
metal_complete <- metal_raw[metal_complete_names, , drop = FALSE]
metal_site <- t(metal_complete)

# ---- 5. PCA of chemical profiles ----
pest_pca <- pca_bundle(pest_site, "Pest", log_transform = TRUE)
metal_pca <- pca_bundle(metal_site, "Metal", log_transform = TRUE)

# Sensitivity metal PCA excludes Mn because L6 is a confirmed extreme value.
metal_no_mn_names <- setdiff(colnames(metal_site), "Mn")
metal_no_mn_pca <- pca_bundle(metal_site[, metal_no_mn_names, drop = FALSE],
                              "MetalNoMn", log_transform = TRUE)

site_profile$Pesticide_PC1 <- pest_pca$pc1
site_profile$Metal_PC1 <- metal_pca$pc1
site_profile$Metal_PC1_no_Mn_sensitivity <- metal_no_mn_pca$pc1

# Integrated chemical fingerprint from two pesticide classes, trifluralin,
# and the metal PC1. This is a descriptive gradient, not a pollution index.
int_vars <- site_profile[, c("Organochlorine_total_ng_g", "Organophosphate_total_ng_g",
                             "Trifluralin_ng_g", "Metal_PC1")]
int_pca <- pca_bundle(int_vars, "IntegratedChem", log_transform = FALSE)
site_profile$Integrated_chemical_PC1 <- int_pca$pc1

# ---- 6. Microbial and ARG site summaries ----
arg_site <- t(arg_raw)
arg_rel_site <- arg_site / pmax(rowSums(arg_site), 1)
site_profile$ARG_sum_as_provided <- rowSums(arg_site, na.rm = TRUE)
site_profile$ARG_genes_detected <- rowSums(arg_site > 0, na.rm = TRUE)
site_profile$ARG_Shannon_within_resistome <- vegan::diversity(arg_rel_site, index = "shannon")
site_profile$ARG_max_single_gene <- apply(arg_site, 1, max, na.rm = TRUE)

# Domain composition (exclude artificial sum row already removed).
kingdom_rel <- relative_by_site(tax_raw$KINGDOM)
kingdom_rel_site <- t(kingdom_rel)
for (dom in rownames(kingdom_rel)) {
  site_profile[[paste0("Domain_", make.names(dom), "_relative")]] <- kingdom_rel_site[, dom]
}

# Phylum-level key taxa.
phylum_rel <- relative_by_site(tax_raw$PHYLUM)
phylum_rel_site <- t(phylum_rel)
for (tx in c("Proteobacteria", "Firmicutes")) {
  hit <- which(tolower(rownames(phylum_rel)) == tolower(tx))
  site_profile[[paste0(tx, "_relative")]] <- if (length(hit)) phylum_rel_site[, hit[1]] else NA_real_
}

# Species alpha diversity from all 1842 source rows; descriptive with unequal library sizes.
species_site <- t(tax_raw$SPECIES)
species_rel <- relative_by_site(tax_raw$SPECIES)
site_profile$Species_observed_richness <- vegan::specnumber(species_site)
site_profile$Species_Shannon_raw <- vegan::diversity(species_site, index = "shannon")
site_profile$Species_Simpson_raw <- vegan::diversity(species_site, index = "simpson")
site_profile$Species_Pielou_raw <- site_profile$Species_Shannon_raw /
  log(pmax(site_profile$Species_observed_richness, 2))

# All-row species ranking and equal-depth rarefaction (400 Monte Carlo draws).
species_rank_rows <- lapply(SITES, function(st) {
  raw_v <- species_site[st, ]
  rel_v <- species_rel[, st]
  oo <- order(raw_v, decreasing = TRUE)
  data.frame(Taxon = names(raw_v)[oo], Site = st, Raw_count = raw_v[oo],
    Relative_abundance = rel_v[oo], Rank = seq_along(oo), stringsAsFactors = FALSE)
})
species_rank_all <- do.call(rbind, species_rank_rows)
common_depth <- min(rowSums(species_site))
rarefaction_species <- do.call(rbind, lapply(SITES, function(st) {
  counts <- matrix(as.numeric(species_site[st, ]), nrow = 1,
                   dimnames = list(st, colnames(species_site)))
  sims <- replicate(400, {
    rr <- vegan::rrarefy(counts, sample = common_depth)
    pp <- as.numeric(rr[1, ]) / common_depth
    h <- vegan::diversity(rr, index = "shannon")
    c(q0 = sum(rr[1, ] > 0), q1 = exp(h), q2 = 1 / sum(pp^2), Shannon = h)
  })
  data.frame(Site = st, Rarefied_reads = common_depth, Iterations = 400,
    q0_mean = mean(sims["q0", ]), q0_SD = sd(sims["q0", ]),
    q1_mean = mean(sims["q1", ]), q1_SD = sd(sims["q1", ]),
    q2_mean = mean(sims["q2", ]), q2_SD = sd(sims["q2", ]),
    Shannon_mean = mean(sims["Shannon", ]), Shannon_SD = sd(sims["Shannon", ]),
    stringsAsFactors = FALSE)
}))

# ---- 7. Primary prespecified correlations with permutation P ----
primary_outcomes <- intersect(c("ARG_sum_as_provided", "ARG_genes_detected",
  "ARG_Shannon_within_resistome", "Archaea_relative", "Bacteria_relative",
  "Eukaryota_relative", "Proteobacteria_relative", "Firmicutes_relative",
  "Species_observed_richness", "Species_Shannon_raw"), names(site_profile))
primary_exposures <- intersect(c("Pesticide_total_ng_g", "Organochlorine_total_ng_g",
  "Organophosphate_total_ng_g", "Trifluralin_ng_g", "Pesticide_PC1", "Metal_PC1",
  "Metal_PC1_no_Mn_sensitivity", "Integrated_chemical_PC1"), names(site_profile))
primary_rows <- list(); k <- 1L
for (yname in primary_outcomes) for (xname in primary_exposures) {
  xx <- site_profile[[xname]]; yy <- site_profile[[yname]]
  if (sum(is.finite(xx) & is.finite(yy)) < 5 || length(unique(xx[is.finite(xx)])) < 2 ||
      length(unique(yy[is.finite(yy)])) < 2) next
  ct <- suppressWarnings(cor.test(xx, yy, method = "spearman", exact = FALSE))
  pp <- perm_spearman(xx, yy, B = B_PERM)
  primary_rows[[k]] <- data.frame(Outcome = yname, Exposure = xname,
    Spearman_rho = unname(ct$estimate), P_raw_asymptotic = ct$p.value,
    P_permutation = pp, N = sum(is.finite(xx) & is.finite(yy)),
    stringsAsFactors = FALSE)
  k <- k + 1L
}
primary_corr <- if (length(primary_rows)) do.call(rbind, primary_rows) else data.frame()
if (nrow(primary_corr)) {
  primary_corr$P_FDR_BH_primary_family <- p.adjust(primary_corr$P_permutation, method = "BH")
  primary_corr$Interpretation_class <- ifelse(primary_corr$P_FDR_BH_primary_family < 0.05,
    "Supported after BH-FDR within prespecified primary family",
    ifelse(abs(primary_corr$Spearman_rho) >= 0.70,
      "Large exploratory association; not FDR-supported",
      "Not supported by current data"))
  primary_corr <- primary_corr[order(primary_corr$P_FDR_BH_primary_family,
                                     -abs(primary_corr$Spearman_rho)), ]
}

# ---- 8. Broad gene-level association screens ----
# Relative ARG composition is primary; raw supplied abundance is included as
# a separate sensitivity table because library-size normalization provenance
# is not established by the source workbook.
pest_samples <- as.data.frame(pest_site, check.names = FALSE)
metal_samples <- as.data.frame(metal_site, check.names = FALSE)
arg_rel_df <- as.data.frame(arg_rel_site, check.names = FALSE)
arg_raw_df <- as.data.frame(arg_site, check.names = FALSE)

arg_chem_pest <- pairwise_spearman(arg_rel_df, pest_samples, "ARG relative composition vs individual pesticides")
arg_chem_metal <- pairwise_spearman(arg_rel_df, metal_samples, "ARG relative composition vs fully detected metals")
argraw_chem_pest <- pairwise_spearman(arg_raw_df, pest_samples, "ARG raw abundance vs individual pesticides; sensitivity")
argraw_chem_metal <- pairwise_spearman(arg_raw_df, metal_samples, "ARG raw abundance vs fully detected metals; sensitivity")

chem_summary_names <- intersect(c("Pesticide_total_ng_g", "Organochlorine_total_ng_g",
  "Organophosphate_total_ng_g", "Trifluralin_ng_g", "Pesticide_PC1", "Metal_PC1",
  "Metal_PC1_no_Mn_sensitivity", "Integrated_chemical_PC1"), names(site_profile))
chem_summary_matrix <- as.data.frame(site_profile[, chem_summary_names, drop = FALSE])
arg_chem_summary <- pairwise_spearman(arg_rel_df, chem_summary_matrix,
  "ARG relative composition vs prespecified chemical summaries/gradients")
argraw_chem_summary <- pairwise_spearman(arg_raw_df, chem_summary_matrix,
  "ARG raw abundance vs prespecified chemical summaries; sensitivity")

# ---- 9. Taxon-chemical correlations across all supplied taxonomic levels ----
tax_chem_results <- list()
for (lev in names(tax_raw)) {
  rel <- relative_by_site(tax_raw[[lev]])
  tax_samples <- as.data.frame(t(rel), check.names = FALSE)
  tax_chem_results[[paste0(lev, "_PEST")]] <- pairwise_spearman(
    tax_samples, pest_samples, paste(lev, "relative abundance vs individual pesticides"))
  tax_chem_results[[paste0(lev, "_METAL")]] <- pairwise_spearman(
    tax_samples, metal_samples, paste(lev, "relative abundance vs fully detected metals"))
  tax_chem_results[[paste0(lev, "_SUMMARY")]] <- pairwise_spearman(
    tax_samples, chem_summary_matrix, paste(lev, "relative abundance vs chemical summaries/gradients"))
}
# In addition to within-table BH-FDR, provide one global BH-FDR across all
# taxon-chemical pairs so readers can see the effect of the broadest family.
tax_chem_all <- do.call(rbind, lapply(names(tax_chem_results), function(nm) {
  z <- tax_chem_results[[nm]]
  bits <- strsplit(nm, "_")[[1]]
  z$Taxonomic_level <- bits[1]
  z$Chemical_set <- bits[length(bits)]
  z
}))
tax_chem_all$P_FDR_global_all_taxa_chemicals <- p.adjust(tax_chem_all$P_raw_asymptotic, method = "BH")

# ---- 10. Gene-taxon association screens (relative abundance matrices) ----
arg_tax_results <- list()
for (lev in names(tax_raw)) {
  rel <- relative_by_site(tax_raw[[lev]])
  tax_samples <- as.data.frame(t(rel), check.names = FALSE)
  arg_tax_results[[lev]] <- pairwise_spearman(
    arg_rel_df, tax_samples, paste("ARG relative composition vs", lev, "relative abundance"))
}
arg_tax_all <- do.call(rbind, lapply(names(arg_tax_results), function(lev) {
  z <- arg_tax_results[[lev]]; z$Taxonomic_level <- lev; z
}))
arg_tax_all$P_FDR_global_all_ARG_taxa <- p.adjust(arg_tax_all$P_raw_asymptotic, method = "BH")

arg_chem_all <- rbind(
  transform(arg_chem_pest, Chemical_set = "Individual_pesticides", ARG_data = "Within-site relative composition"),
  transform(arg_chem_metal, Chemical_set = "Fully detected metals", ARG_data = "Within-site relative composition")
)
arg_chem_all$P_FDR_global_ARG_chemical <- p.adjust(arg_chem_all$P_raw_asymptotic, method = "BH")
argraw_chem_all <- rbind(
  transform(argraw_chem_pest, Chemical_set = "Individual_pesticides", ARG_data = "Raw supplied abundance"),
  transform(argraw_chem_metal, Chemical_set = "Fully detected metals", ARG_data = "Raw supplied abundance")
)
argraw_chem_all$P_FDR_global_ARGraw_chemical <- p.adjust(argraw_chem_all$P_raw_asymptotic, method = "BH")

# ---- 11. Alpha diversity correlations ----
alpha_cols <- intersect(c("Species_observed_richness", "Species_Shannon_raw",
                          "Species_Simpson_raw", "Species_Pielou_raw"), names(site_profile))
chem_summary_cols <- intersect(c("Pesticide_total_ng_g", "Organochlorine_total_ng_g",
  "Organophosphate_total_ng_g", "Trifluralin_ng_g", "Pesticide_PC1", "Metal_PC1",
  "Integrated_chemical_PC1"), names(site_profile))
alpha_corr <- pairwise_spearman(site_profile[, alpha_cols, drop = FALSE],
                                site_profile[, chem_summary_cols, drop = FALSE],
                                "Species alpha diversity vs chemical summaries")

# ---- 12. PCoA and dbRDA/PERMANOVA for each taxonomic level ----
pcoa_results <- list(); dbrda_summary <- list(); dbrda_term_results <- list()
dbrda_scores <- list(); permanova_results <- list()
model_levels <- c("PHYLUM", "CLASS", "GENUS", "SPECIES")
model_meta <- site_profile
for (lev in model_levels) {
  raw_m <- tax_raw[[lev]]
  rel_m <- relative_by_site(raw_m)
  comm <- t(rel_m)  # sites x taxa
  comm <- comm[, colSums(comm) > 0, drop = FALSE]
  if (ncol(comm) < 2) next
  dist_bc <- vegan::vegdist(comm, method = "bray")
  pc <- stats::cmdscale(dist_bc, k = 2, eig = TRUE, add = TRUE)
  pcoa_df <- data.frame(Site = rownames(pc$points), Axis1 = pc$points[, 1],
                        Axis2 = pc$points[, 2], Taxonomic_level = lev)
  pcoa_results[[lev]] <- pcoa_df

  # Two-predictor model: pesticide profile PC1 + metal profile PC1.
  keep_meta <- is.finite(model_meta$Pesticide_PC1) & is.finite(model_meta$Metal_PC1)
  if (sum(keep_meta) == 8) {
    mod <- tryCatch(vegan::capscale(comm ~ Pesticide_PC1 + Metal_PC1,
      data = model_meta, distance = "bray", add = "lingoes"), error = function(e) NULL)
    if (!is.null(mod)) {
      glob <- tryCatch(as.data.frame(anova(mod, permutations = B_PERM)), error = function(e) NULL)
      marg <- tryCatch(as.data.frame(anova(mod, by = "margin", permutations = B_PERM)), error = function(e) NULL)
      rsq <- tryCatch(vegan::RsquareAdj(mod), error = function(e) NULL)
      dbrda_summary[[lev]] <- data.frame(Taxonomic_level = lev,
        R2 = if (!is.null(rsq)) rsq$r.squared else NA_real_,
        Adjusted_R2 = if (!is.null(rsq)) rsq$adj.r.squared else NA_real_,
        Global_P = if (!is.null(glob) && "Pr(>F)" %in% names(glob)) glob$`Pr(>F)`[1] else NA_real_,
        Model = "Bray-Curtis dbRDA: Pesticide_PC1 + Metal_PC1", stringsAsFactors = FALSE)
      if (!is.null(marg)) {
        marg$Term <- rownames(marg)
        marg$Taxonomic_level <- lev
        dbrda_term_results[[lev]] <- marg
      }
      sc <- tryCatch(as.data.frame(vegan::scores(mod, display = "sites")), error = function(e) NULL)
      if (!is.null(sc)) {
        sc$Site <- rownames(sc); sc$Taxonomic_level <- lev
        dbrda_scores[[lev]] <- sc
      }
    }
    ad <- tryCatch(vegan::adonis2(dist_bc ~ Pesticide_PC1 + Metal_PC1,
      data = model_meta, permutations = B_PERM, by = "margin"), error = function(e) NULL)
    if (!is.null(ad)) {
      ad_df <- as.data.frame(ad); ad_df$Term <- rownames(ad_df)
      ad_df$Taxonomic_level <- lev
      permanova_results[[lev]] <- ad_df
    }
  }
}

pcoa_all <- if (length(pcoa_results)) do.call(rbind, pcoa_results) else data.frame()
dbrda_all <- if (length(dbrda_summary)) do.call(rbind, dbrda_summary) else data.frame()
dbrda_terms_all <- if (length(dbrda_term_results)) do.call(rbind, dbrda_term_results) else data.frame()
dbrda_score_all <- if (length(dbrda_scores)) do.call(rbind, dbrda_scores) else data.frame()
permanova_all <- if (length(permanova_results)) do.call(rbind, permanova_results) else data.frame()

# ---- 13. QC and interpretation guide ----
qc <- data.frame(
  Check = c("Input workbook", "Number of sites", "Taxonomic levels", "Species source rows",
    "Species rows retained in analysis", "ARG rows retained", "ARG GROUP used",
    "Pesticide compounds", "Pesticide zeros", "Metal elements", "Fully detected metals used",
    "Partially censored metals excluded from numeric correlations", "All-zero metals excluded",
    "Confirmed Mn L6 value retained", "Existing 82-sheet workbook found"),
  Result = c(DATA_FILE, "8 (L1-L8)", paste(names(tax_raw), collapse = ", "),
    as.character(nrow(read_sheet("SPECIES "))), as.character(nrow(tax_raw$SPECIES)),
    as.character(nrow(arg_raw)), "No", as.character(nrow(pest_raw)),
    as.character(sum(pest_raw == 0)), as.character(nrow(metal_raw)),
    paste(metal_complete_names, collapse = ", "),
    paste(metal_status$Element[metal_status$Positive_sites > 0 & metal_status$Positive_sites < 8], collapse = ", "),
    paste(metal_status$Element[metal_status$Positive_sites == 0], collapse = ", "),
    as.character(metal_raw["Mn", "L6"]), ifelse(!is.na(BASE_WORKBOOK), BASE_WORKBOOK, "No; new workbook will be created")),
  stringsAsFactors = FALSE)

analysis_guide <- data.frame(
  Section = c("Input and scope", "Pesticides", "Metals", "ARGs", "Taxonomy",
    "Legacy species sheets", "Correlation P values", "FDR", "Primary hypotheses", "dbRDA/PERMANOVA",
    "Interpretation", "Interaction/synergy", "Important caveat"),
  Description = c(
    "Data.xlsx is the sole source. Sites L1-L8 are treated as eight independent site-level observations.",
    "All 27 pesticide measurements are retained; recorded zeros are true zeros. Organochlorine and organophosphate totals are classified explicitly; trifluralin is analysed separately.",
    "Metal zeros are below-detection codes. No substitution or imputation is performed. Only metals positive at all eight sites enter numeric correlations/PCA; partially censored and all-zero elements remain in detection summaries.",
    "All rows in ARG sheet are analysed independently. ARG GROUP is not used. Both within-site relative ARG composition and raw supplied abundance sensitivity screens are exported.",
    "All seven supplied taxonomic levels are included. Duplicate labels are summed at Kingdom through Genus; all 1842 Species source rows are retained separately (duplicate text labels receive unique row suffixes only). Unknown labels are retained.",
    "If the earlier 82-sheet workbook is present, its legacy species sheets are preserved for traceability; use SPECIES_1842_* and the Species rows in PCOA_ALL_LEVELS for the final 1842-row analyses.",
    "Broad pairwise Spearman screens use the asymptotic t approximation because exhaustive permutation for every pair would be computationally excessive. P values and rho are retained.",
    "BH-FDR is applied separately within each clearly labelled result table/family. Non-significant rows are not removed.",
    "The prespecified site-level association set includes permutation P values (9999 random permutations) and BH-FDR across the primary family.",
    "Bray-Curtis dbRDA and PERMANOVA use the pesticide PC1 and metal PC1 as two parsimonious chemical gradients. These are complementary descriptions, not independent causal proofs.",
    "Large effect sizes without FDR support are labelled exploratory, not statistically confirmed. Report effect size, raw P and adjusted P together.",
    "No formal interaction or synergy term is fitted because eight sites do not support a stable high-dimensional interaction model. Joint chemical gradients are assessed instead.",
    "ARG raw counts are reported as supplied; no per-read normalization is invented because the workbook does not establish a common normalization denominator for the ARG counts."),
  stringsAsFactors = FALSE)

# ---- 14. Workbook setup: preserve prior 82 sheets where available ----
if (!is.na(BASE_WORKBOOK) && file.exists(BASE_WORKBOOK)) {
  wb <- openxlsx::loadWorkbook(BASE_WORKBOOK)
} else {
  wb <- openxlsx::createWorkbook()
}

# Source matrices are copied into the final workbook so the output is self-contained.
for (lev in names(tax_raw)) {
  df <- data.frame(Taxon = rownames(tax_raw[[lev]]), tax_raw[[lev]], check.names = FALSE)
  write_sheet(wb, paste0("SRC_", lev), df, "Source matrix from Data.xlsx; duplicate labels aggregated only within this taxonomic level.")
}
write_sheet(wb, "SRC_PESTICIDES", data.frame(Compound = rownames(pest_raw), pest_raw, check.names = FALSE),
            "Source pesticide values from Data.xlsx. Zero values are retained as true zeros.")
write_sheet(wb, "SRC_METALS", data.frame(Element = rownames(metal_raw), metal_raw, check.names = FALSE),
            "Source metal values from Data.xlsx. Zero-coded values are treated as below detection.")
write_sheet(wb, "SRC_ARG_187", data.frame(Gene = rownames(arg_raw), arg_raw, check.names = FALSE),
            "All rows from ARG sheet, analysed independently. ARG GROUP is not used.")

# Explicit 1842-row species outputs supersede the legacy aggregated species
# matrices retained from the earlier integrated workbook.
write_sheet(wb, "SPECIES_1842_MATRIX", data.frame(Species_record = rownames(tax_raw$SPECIES),
  tax_raw$SPECIES, check.names = FALSE),
  "All 1842 source rows retained separately; duplicate text labels are distinguished by row suffix only.")
write_sheet(wb, "SPECIES_1842_RELATIVE", data.frame(Species_record = rownames(species_rel),
  species_rel, check.names = FALSE),
  "Within-site relative abundances calculated from all 1842 source rows.")
write_sheet(wb, "SPECIES_1842_RANK", species_rank_all,
  "Complete site-specific ranking based on all 1842 source rows.")
write_sheet(wb, "SPECIES_1842_ALPHA", data.frame(Site = SITES,
  Observed_species_records = site_profile$Species_observed_richness,
  Shannon_raw = site_profile$Species_Shannon_raw,
  Simpson_1_D_raw = site_profile$Species_Simpson_raw,
  Pielou_raw = site_profile$Species_Pielou_raw),
  "Raw-depth alpha diversity calculated from all 1842 species source rows.")
write_sheet(wb, "SPECIES_1842_RAREFY", rarefaction_species,
  "400 Monte Carlo rarefactions without replacement at common depth equal to minimum site read count; equal-depth, not coverage-based.")

# Main tables
write_sheet(wb, "FINAL_GUIDE", analysis_guide)
write_sheet(wb, "FINAL_QC", qc)
write_sheet(wb, "CHEM_SITE_PROFILE", site_profile,
            "Site-level chemical, ARG and microbiome summaries. Integrated PC1 is a descriptive gradient, not a pollution index.")
write_sheet(wb, "PEST_CLASSIFICATION", pest_classification)
write_sheet(wb, "METAL_DETECTION_STATUS", metal_status,
            "Zero-coded metal values are below detection. No LOD/2 imputation.")
write_sheet(wb, "PRIMARY_CORR", primary_corr,
            "Prespecified site-level Spearman associations. Permutation P based on 9999 random permutations; BH-FDR across this primary family.")
write_sheet(wb, "ARG_CHEM_ALL", arg_chem_all,
            "Combined relative-ARG screen across individual pesticides and fully detected metals; includes within-table and global BH-FDR.")
write_sheet(wb, "ARGRAW_CHEM_ALL", argraw_chem_all,
            "Combined raw-ARG sensitivity screen; includes within-table and global BH-FDR.")
write_sheet(wb, "ARG_TAX_ALL", arg_tax_all,
            "All ARG-by-taxon pairs across all seven taxonomic levels; includes within-level and global BH-FDR.")
write_sheet(wb, "TAX_CHEM_ALL", tax_chem_all,
            "All taxon-by-chemical pairs across all seven taxonomic levels; includes within-table and global BH-FDR.")
write_sheet(wb, "ARG_CHEM_SUMMARY", arg_chem_summary,
            "All 187 individual ARGs vs pesticide class totals and chemical gradients; relative ARG composition.")
write_sheet(wb, "ARGRAW_CHEM_SUMMARY", argraw_chem_summary,
            "Sensitivity screen: all individual ARG raw abundances vs pesticide class totals and chemical gradients.")
write_sheet(wb, "ALPHA_CHEM_CORR", alpha_corr,
            "Exploratory Spearman associations between raw species alpha diversity and chemical summaries. Unequal read depths apply.")
write_sheet(wb, "PCOA_ALL_LEVELS", pcoa_all,
            "Bray-Curtis PCoA from within-site relative abundance; Species uses all 1842 source rows; ordination is descriptive.")
write_sheet(wb, "SPECIES_1842_PCOA", pcoa_all[pcoa_all$Taxonomic_level == "SPECIES", , drop = FALSE],
            "Species-level Bray-Curtis PCoA calculated from all 1842 source rows.")
write_sheet(wb, "DBRDA_SUMMARY", dbrda_all,
            "Bray-Curtis dbRDA with Pesticide_PC1 + Metal_PC1; permutation tests; exploratory site-level model.")
write_sheet(wb, "DBRDA_TERMS", dbrda_terms_all,
            "Marginal permutation tests for pesticide and metal gradients in each dbRDA model.")
write_sheet(wb, "DBRDA_SCORES", dbrda_score_all)
write_sheet(wb, "PERMANOVA_MARGIN", permanova_all,
            "Marginal PERMANOVA terms for the same parsimonious chemical gradients; interpret alongside dbRDA.")

# PCA outputs
write_pca(wb, "PCA_PEST", pest_pca)
write_pca(wb, "PCA_METAL", metal_pca)
write_pca(wb, "PCA_METAL_NOMN", metal_no_mn_pca)
write_pca(wb, "PCA_INTEGRATED", int_pca)

# The complete screens are stored once in filterable master sheets below;
# each row carries its taxonomic level/chemical set plus within-family and
# global BH-FDR, avoiding unnecessary duplicate copies of hundreds of
# thousands of rows in the same workbook.

# ---- 15. Figures embedded in the final workbook ----
fig_dir <- file.path(RESULT_DIR, "_caspian_final_figures")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

if (!is.null(pest_pca$scores) && ncol(pest_pca$scores) >= 3) {
  p <- ggplot2::ggplot(pest_pca$scores, ggplot2::aes(x = PC1, y = PC2, label = Site)) +
    ggplot2::geom_point(size = 3) + ggplot2::geom_text(nudge_y = 0.15) +
    ggplot2::labs(title = "Pesticide profile PCA", x = "PC1", y = "PC2") +
    ggplot2::theme_bw()
  plot_to_sheet(wb, "FIG_PEST_PCA_FINAL", p, file.path(fig_dir, "pest_pca.png"))
}
if (!is.null(metal_pca$scores) && ncol(metal_pca$scores) >= 3) {
  p <- ggplot2::ggplot(metal_pca$scores, ggplot2::aes(x = PC1, y = PC2, label = Site)) +
    ggplot2::geom_point(size = 3) + ggplot2::geom_text(nudge_y = 0.15) +
    ggplot2::labs(title = "Fully detected metal profile PCA (log-transformed)", x = "PC1", y = "PC2") +
    ggplot2::theme_bw()
  plot_to_sheet(wb, "FIG_METAL_PCA_FINAL", p, file.path(fig_dir, "metal_pca.png"))
}
if (nrow(pcoa_all) > 0 && all(c("Axis1", "Axis2") %in% names(pcoa_all))) {
  p <- ggplot2::ggplot(pcoa_all[pcoa_all$Taxonomic_level == "PHYLUM", ],
    ggplot2::aes(x = Axis1, y = Axis2, label = Site)) +
    ggplot2::geom_point(size = 3) + ggplot2::geom_text(nudge_y = 0.02) +
    ggplot2::labs(title = "Phylum-level Bray-Curtis PCoA", x = "PCoA1", y = "PCoA2") +
    ggplot2::theme_bw()
  plot_to_sheet(wb, "FIG_PCOA_PHYLUM_FINAL", p, file.path(fig_dir, "pcoa_phylum.png"))
}
if (nrow(primary_corr) > 0) {
  plot_df <- primary_corr
  plot_df$Outcome <- factor(plot_df$Outcome, levels = rev(unique(plot_df$Outcome)))
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = Exposure, y = Outcome, fill = Spearman_rho)) +
    ggplot2::geom_tile() + ggplot2::geom_text(ggplot2::aes(label = ifelse(
      P_FDR_BH_primary_family < 0.05, "*", "")), size = 5) +
    ggplot2::labs(title = "Primary site-level associations", x = NULL, y = NULL,
                  subtitle = "Asterisk: BH-FDR < 0.05 in prespecified primary family") +
    ggplot2::theme_bw() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  plot_to_sheet(wb, "FIG_PRIMARY_CORR", p, file.path(fig_dir, "primary_corr.png"), width = 11, height = 7)
}

# ---- 16. Save one final workbook ----
openxlsx::saveWorkbook(wb, OUTPUT_FILE, overwrite = TRUE)

cat("\n============================================================\n")
cat("FINAL ANALYSIS COMPLETED\n")
cat("Input:  ", DATA_FILE, "\n", sep = "")
cat("Output: ", OUTPUT_FILE, "\n", sep = "")
cat("Sheets: ", length(openxlsx::getSheetNames(OUTPUT_FILE)), "\n", sep = "")
cat("ARG rows analysed independently: ", nrow(arg_raw), "\n", sep = "")
cat("Fully detected metals used quantitatively: ", paste(metal_complete_names, collapse = ", "), "\n", sep = "")
cat("Partially censored metals excluded from numeric correlation/PCA: ",
    paste(metal_status$Element[metal_status$Positive_sites > 0 & metal_status$Positive_sites < 8], collapse = ", "), "\n", sep = "")
cat("All-zero metals excluded: ", paste(metal_status$Element[metal_status$Positive_sites == 0], collapse = ", "), "\n", sep = "")
cat("============================================================\n")

# End of one-run final analysis script

library(readxl)
library(openxlsx)

file <- file.path(BASE_DIR, "Results", "CASPIAN_FINAL_MANUSCRIPT_ANALYSIS.xlsx")

out <- file.path(BASE_DIR, "Results", "WORKBOOK_SUMMARY.txt")

sheets <- excel_sheets(file)

sink(out, split = FALSE)

cat("WORKBOOK:", basename(file), "\n")
cat("NUMBER OF SHEETS:", length(sheets), "\n\n")

cat("===== SHEET INVENTORY =====\n")

for (s in sheets) {
  x <- read_excel(file, sheet = s, n_max = 5)
  dims <- dim(read_excel(file, sheet = s))
  
  cat("\nSHEET:", s, "\n")
  cat("ROWS:", dims[1], " COLUMNS:", dims[2], "\n")
  cat("HEADERS:", paste(names(x), collapse = " | "), "\n")
  cat("FIRST ROWS:\n")
  print(as.data.frame(x))
}

sink()

cat("Summary saved to:", out)

