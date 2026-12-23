
# ============================================================
# FINAL CASPIAN COASTAL SEDIMENT ANALYSIS
# Input : Data.xlsx
# Output: One integrated Excel workbook with tables and figures
# Sites : L1-L8
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261130)

# -------------------- 1. PATHS -------------------------------

project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
input_file <- file.path(project_root, "Data.xlsx")

output_dir <- file.path(project_root, "Results")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

output_file <- file.path(
  output_dir,
  "CASPIAN_FINAL_INTEGRATED_ANALYSIS.xlsx"
)

if (!file.exists(input_file)) {
  stop("Data.xlsx was not found. Check input_file path.")
}

# -------------------- 2. PACKAGES -----------------------------

packages <- c(
  "readxl", "openxlsx", "dplyr", "tidyr",
  "stringr", "ggplot2", "vegan", "tibble"
)

for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, dependencies = TRUE)
  }
}

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(vegan)
  library(tibble)
})

sites <- paste0("L", 1:8)

# -------------------- 3. FIND INPUT SHEETS --------------------

available_sheets <- excel_sheets(input_file)

normalize_name <- function(x) {
  tolower(gsub("[^a-zA-Z0-9]", "", x))
}

find_sheet <- function(candidates, required = TRUE) {
  
  available_norm <- normalize_name(available_sheets)
  candidate_norm <- normalize_name(candidates)
  
  idx <- match(candidate_norm, available_norm)
  idx <- idx[!is.na(idx)]
  
  if (length(idx) == 0) {
    if (required) {
      stop(
        paste(
          "Required sheet not found:",
          paste(candidates, collapse = " / "),
          "\nAvailable sheets:",
          paste(available_sheets, collapse = ", ")
        )
      )
    }
    return(NULL)
  }
  
  available_sheets[idx[1]]
}

sheet_map <- list(
  KINGDOM = find_sheet("kingdom"),
  PHYLUM  = find_sheet("PHYLUM"),
  CLASS   = find_sheet("CLASS"),
  ORDER   = find_sheet("ORDER"),
  FAMILY  = find_sheet("FAMILY"),
  GENUS   = find_sheet("GENUS"),
  SPECIES = find_sheet("SPECIES"),
  PESTICIDES = find_sheet(
    c("pestecides (ng g)", "pesticides (ng g)", "pesticides"),
    required = TRUE
  ),
  METALS = find_sheet("METAL (mg kg)"),
  ARG = find_sheet("ARG")
)

# -------------------- 4. READ AND VALIDATE MATRICES -----------

read_matrix <- function(sheet_name, remove_kingdom_sum = FALSE) {
  
  x <- read_excel(
    input_file,
    sheet = sheet_name,
    .name_repair = "minimal"
  )
  
  x <- as.data.frame(x)
  
  if (ncol(x) < 9) {
    stop(paste("Insufficient columns in sheet:", sheet_name))
  }
  
  names_clean <- trimws(as.character(names(x)))
  names(x) <- names_clean
  
  site_idx <- match(sites, toupper(names(x)))
  
  if (any(is.na(site_idx))) {
    stop(
      paste(
        "Could not identify all L1-L8 columns in:",
        sheet_name
      )
    )
  }
  
  labels <- trimws(as.character(x[[1]]))
  
  keep <- !is.na(labels) & labels != ""
  
  x <- x[keep, , drop = FALSE]
  labels <- labels[keep]
  
  if (remove_kingdom_sum) {
    keep2 <- tolower(labels) != "sum"
    x <- x[keep2, , drop = FALSE]
    labels <- labels[keep2]
  }
  
  values <- as.data.frame(
    lapply(site_idx, function(j) {
      original <- x[[j]]
      converted <- suppressWarnings(
        as.numeric(as.character(original))
      )
      
      bad <- !is.na(original) &
        trimws(as.character(original)) != "" &
        is.na(converted)
      
      if (any(bad)) {
        stop(
          paste(
            "Non-numeric values found in sheet:",
            sheet_name,
            "column:", names(x)[j]
          )
        )
      }
      
      converted[is.na(converted)] <- 0
      converted
    })
  )
  
  names(values) <- sites
  
  mat <- as.matrix(values)
  rownames(mat) <- labels
  
  # Aggregate duplicate labels; no taxon is discarded.
  mat <- rowsum(
    mat,
    group = rownames(mat),
    reorder = FALSE
  )
  
  if (any(mat < 0)) {
    stop(paste("Negative values found in:", sheet_name))
  }
  
  mat
}

taxonomy_levels <- c(
  "KINGDOM", "PHYLUM", "CLASS",
  "ORDER", "FAMILY", "GENUS", "SPECIES"
)

taxonomy <- list()

for (lev in taxonomy_levels) {
  taxonomy[[lev]] <- read_matrix(
    sheet_map[[lev]],
    remove_kingdom_sum = lev == "KINGDOM"
  )
}

pesticides <- read_matrix(sheet_map$PESTICIDES)
metals <- read_matrix(sheet_map$METALS)
arg <- read_matrix(sheet_map$ARG)

# -------------------- 5. WORKBOOK FUNCTIONS -------------------

wb <- createWorkbook()
used_names <- character()

safe_sheet_name <- function(x) {
  
  x <- gsub("[\\\\/:?*\\[\\]]", "_", x)
  x <- substr(x, 1, 31)
  
  base <- x
  counter <- 1
  
  while (tolower(x) %in% tolower(used_names)) {
    suffix <- paste0("_", counter)
    x <- paste0(
      substr(base, 1, 31 - nchar(suffix)),
      suffix
    )
    counter <- counter + 1
  }
  
  used_names <<- c(used_names, x)
  x
}

new_sheet <- function(name) {
  
  nm <- safe_sheet_name(name)
  
  addWorksheet(
    wb,
    nm,
    gridLines = FALSE
  )
  
  nm
}

write_table <- function(name, data, note = NULL) {
  
  sh <- new_sheet(name)
  
  start_row <- 1
  
  if (!is.null(note)) {
    writeData(wb, sh, note, startRow = 1)
    start_row <- 3
  }
  
  data <- as.data.frame(data)
  
  writeData(
    wb,
    sh,
    data,
    startRow = start_row,
    withFilter = nrow(data) > 0
  )
  
  freezePane(
    wb,
    sh,
    firstActiveRow = start_row + 1
  )
  
  if (ncol(data) > 0) {
    setColWidths(
      wb,
      sh,
      cols = seq_len(ncol(data)),
      widths = "auto"
    )
  }
  
  if (!is.null(note)) {
    addStyle(
      wb, sh,
      style = createStyle(
        textDecoration = "italic",
        fontColour = "#7F6000",
        wrapText = TRUE
      ),
      rows = 1,
      cols = 1
    )
  }
  
  sh
}

write_plot <- function(name, plot, width = 9, height = 6) {
  
  sh <- new_sheet(name)
  
  tmp <- tempfile(fileext = ".png")
  
  ggsave(
    tmp,
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
  
  insertImage(
    wb,
    sh,
    tmp,
    startRow = 2,
    startCol = 1,
    width = width,
    height = height
  )
  
  invisible(sh)
}

matrix_table <- function(mat, label_name = "Label") {
  
  out <- as.data.frame(mat)
  out <- rownames_to_column(out, label_name)
  out
}

# -------------------- 6. TAXONOMY ANALYSIS --------------------

alpha_results <- list()
site_results <- list()
depth_results <- list()
rarefaction_results <- list()

all_depths <- numeric()

for (lev in taxonomy_levels) {
  
  mat <- taxonomy[[lev]]
  
  total_reads <- colSums(mat)
  all_depths <- c(all_depths, total_reads)
  
  relative <- sweep(
    mat,
    2,
    total_reads,
    "/"
  )
  
  relative[!is.finite(relative)] <- 0
  
  # Complete raw matrix
  write_table(
    paste0("RAW_", lev),
    matrix_table(mat, "Taxon")
  )
  
  # Complete relative abundance matrix
  write_table(
    paste0("RELATIVE_", lev),
    matrix_table(relative, "Taxon")
  )
  
  # Complete ranking for every site
  ranking <- bind_rows(lapply(sites, function(s) {
    
    data.frame(
      Taxon = rownames(mat),
      Site = s,
      Raw_count = mat[, s],
      Relative_abundance = relative[, s]
    ) %>%
      arrange(desc(Raw_count)) %>%
      mutate(
        Rank = row_number()
      )
    
  }))
  
  write_table(
    paste0("RANK_", lev),
    ranking
  )
  
  # Alpha diversity
  for (s in sites) {
    
    x <- mat[, s]
    x <- x[x > 0]
    
    N <- sum(x)
    S <- length(x)
    
    if (N > 0) {
      
      H <- diversity(x, index = "shannon")
      simpson <- diversity(x, index = "simpson")
      evenness <- ifelse(S > 1, H / log(S), NA_real_)
      
    } else {
      
      H <- NA_real_
      simpson <- NA_real_
      evenness <- NA_real_
      
    }
    
    alpha_results[[length(alpha_results) + 1]] <-
      data.frame(
        Level = lev,
        Site = s,
        Observed_taxa = S,
        Shannon = H,
        Simpson_1_D = simpson,
        Pielou_evenness = evenness,
        Total_reads = N
      )
    
    site_results[[length(site_results) + 1]] <-
      data.frame(
        Level = lev,
        Site = s,
        Total_reads = N,
        Detected_taxa = S
      )
  }
  
  # PCoA
  rel_sites <- t(relative)
  
  bray <- vegdist(
    rel_sites,
    method = "bray"
  )
  
  ord <- cmdscale(
    bray,
    k = 2,
    eig = TRUE,
    add = TRUE
  )
  
  eig <- ord$eig
  positive_eig <- eig[eig > 1e-10]
  
  axis_percent <- if (length(positive_eig) > 0) {
    positive_eig / sum(positive_eig) * 100
  } else {
    rep(NA_real_, length(positive_eig))
  }
  
  scores <- data.frame(
    Site = rownames(ord$points),
    PCoA1 = ord$points[, 1],
    PCoA2 = ord$points[, 2]
  )
  
  write_table(
    paste0("PCOA_", lev, "_SCORES"),
    scores,
    "Bray-Curtis PCoA on within-site relative abundance. Descriptive ordination; n=8."
  )
  
  eig_table <- data.frame(
    Axis = seq_along(eig),
    Eigenvalue = eig,
    Positive_eigenvalue = eig > 1e-10
  )
  
  write_table(
    paste0("PCOA_", lev, "_EIGEN"),
    eig_table
  )
  
  p_pcoa <- ggplot(
    scores,
    aes(PCoA1, PCoA2, label = Site)
  ) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_point(size = 3) +
    geom_text(nudge_y = 0.015, size = 3.5) +
    theme_bw() +
    labs(
      title = paste(lev, "community PCoA"),
      subtitle = "Bray-Curtis distance",
      x = "PCoA1",
      y = "PCoA2"
    )
  
  write_plot(
    paste0("FIG_PCOA_", lev),
    p_pcoa
  )
  
  # Heatmap: top 25 by mean relative abundance
  top_taxa <- names(
    sort(
      rowMeans(relative),
      decreasing = TRUE
    )
  )[seq_len(min(25, nrow(relative)))]
  
  heat_data <- as.data.frame(
    relative[top_taxa, , drop = FALSE]
  ) %>%
    rownames_to_column("Taxon") %>%
    pivot_longer(
      -Taxon,
      names_to = "Site",
      values_to = "Relative_abundance"
    )
  
  p_heat <- ggplot(
    heat_data,
    aes(Site, Taxon, fill = Relative_abundance)
  ) +
    geom_tile() +
    scale_fill_viridis_c() +
    theme_bw() +
    theme(
      axis.text.y = element_text(size = 7)
    ) +
    labs(
      title = paste(lev, "relative abundance"),
      subtitle = "Top 25 taxa; complete tables retained separately",
      x = "Location",
      y = lev
    )
  
  write_plot(
    paste0("FIG_HEAT_", lev),
    p_heat,
    height = 8
  )
}

alpha_df <- bind_rows(alpha_results)
site_df <- bind_rows(site_results)

write_table(
  "ALPHA_RAW",
  alpha_df,
  "Raw-depth diversity metrics are descriptive and affected by sequencing depth."
)

write_table(
  "TAXONOMY_SITE_SUMMARY",
  site_df
)

# -------------------- 7. READ DEPTH QC -----------------------

depth_df <- data.frame(
  Site = sites
)

for (lev in taxonomy_levels) {
  depth_df[[lev]] <- colSums(taxonomy[[lev]])
}

depth_df$All_levels_equal <- apply(
  depth_df[, taxonomy_levels, drop = FALSE],
  1,
  function(x) length(unique(x)) == 1
)

write_table(
  "QC_READ_DEPTH",
  depth_df
)

minimum_depth <- min(
  sapply(taxonomy, function(x) min(colSums(x)))
)

# Equal-depth rarefaction
# 400 Monte Carlo iterations per site and taxonomic level.

rarefaction_results <- list()

for (lev in taxonomy_levels) {
  
  mat <- t(taxonomy[[lev]])
  
  mat <- round(mat)
  mat <- as.matrix(mat)
  
  rare <- rrarefy(
    mat,
    sample = minimum_depth
  )
  
  # Expected richness and diversity from repeated subsampling
  repeated <- vector("list", 400)
  
  for (r in seq_len(400)) {
    
    sampled <- rrarefy(
      mat,
      sample = minimum_depth
    )
    
    one <- lapply(seq_len(nrow(sampled)), function(i) {
      
      x <- sampled[i, ]
      x <- x[x > 0]
      
      H <- diversity(x, index = "shannon")
      q0 <- length(x)
      q1 <- exp(H)
      q2 <- 1 / sum((x / sum(x))^2)
      
      data.frame(
        Site = rownames(sampled)[i],
        q0 = q0,
        q1 = q1,
        q2 = q2,
        Shannon = H
      )
    })
    
    repeated[[r]] <- bind_rows(one)
  }
  
  long <- bind_rows(repeated, .id = "Iteration")
  
  summary_rare <- long %>%
    group_by(Site) %>%
    summarise(
      Rarefied_reads = minimum_depth,
      Iterations = 400,
      q0_mean = mean(q0),
      q0_SD = sd(q0),
      q1_mean = mean(q1),
      q1_SD = sd(q1),
      q2_mean = mean(q2),
      q2_SD = sd(q2),
      Shannon_mean = mean(Shannon),
      Shannon_SD = sd(Shannon),
      .groups = "drop"
    ) %>%
    mutate(Level = lev, .before = 1)
  
  rarefaction_results[[lev]] <- summary_rare
}

rare_df <- bind_rows(rarefaction_results)

write_table(
  "ALPHA_RAREFACTION",
  rare_df,
  paste(
    "Monte Carlo rarefaction without replacement;",
    "400 iterations; common depth =", minimum_depth,
    "reads. This is equal-depth rarefaction, not coverage-based extrapolation."
  )
)

# -------------------- 8. PESTICIDE ANALYSIS ------------------

pest_total <- rowSums(pesticides)

pest_rank <- data.frame(
  Compound = rownames(pesticides),
  Total_ng_g = pest_total,
  Mean_ng_g = rowMeans(pesticides),
  Detected_sites = rowSums(pesticides > 0)
) %>%
  arrange(desc(Total_ng_g))

write_table(
  "PESTICIDE_RANKING",
  pest_rank,
  "True zero values retained as zero."
)

pest_sites <- data.frame(
  Site = sites,
  Total_ng_g = colSums(pesticides),
  Zero_values = colSums(pesticides == 0)
)

write_table(
  "PESTICIDE_SITE_TOTALS",
  pest_sites
)

# Pesticide heatmap
pest_long <- matrix_table(pesticides, "Compound") %>%
  pivot_longer(
    -Compound,
    names_to = "Site",
    values_to = "Value"
  )

p_pest_heat <- ggplot(
  pest_long,
  aes(Site, Compound, fill = log1p(Value))
) +
  geom_tile() +
  scale_fill_viridis_c() +
  theme_bw() +
  theme(axis.text.y = element_text(size = 7)) +
  labs(
    title = "Pesticide concentrations",
    subtitle = "log1p display; original true zeros retained",
    fill = "log1p"
  )

write_plot(
  "FIG_PESTICIDE_HEATMAP",
  p_pest_heat,
  height = 9
)

# PCA function
run_pca <- function(mat, transform = c("log1p", "log10")) {
  
  transform <- match.arg(transform)
  
  X <- t(mat)
  
  if (transform == "log1p") {
    X <- log1p(X)
  } else {
    X <- log10(X)
  }
  
  variable_sd <- apply(X, 2, sd, na.rm = TRUE)
  
  keep <- is.finite(variable_sd) & variable_sd > 0
  
  X <- X[, keep, drop = FALSE]
  
  if (ncol(X) < 2) {
    return(NULL)
  }
  
  X <- scale(X)
  
  fit <- prcomp(
    X,
    center = FALSE,
    scale. = FALSE
  )
  
  scores <- as.data.frame(fit$x)
  scores$Site <- rownames(scores)
  
  loadings <- as.data.frame(fit$rotation)
  loadings$Variable <- rownames(loadings)
  
  variance <- fit$sdev^2
  variance_percent <- variance / sum(variance) * 100
  
  variance_df <- data.frame(
    PC = paste0("PC", seq_along(variance_percent)),
    Explained_variance_percent = variance_percent,
    Cumulative_percent = cumsum(variance_percent)
  )
  
  list(
    fit = fit,
    scores = scores,
    loadings = loadings,
    variance = variance_df,
    retained_variables = colnames(X)
  )
}

pest_pca <- run_pca(
  pesticides,
  transform = "log1p"
)

if (!is.null(pest_pca)) {
  
  write_table("PEST_PCA_SCORES", pest_pca$scores)
  write_table("PEST_PCA_LOADINGS", pest_pca$loadings)
  write_table("PEST_PCA_VARIANCE", pest_pca$variance)
  
  p <- ggplot(
    pest_pca$scores,
    aes(PC1, PC2, label = Site)
  ) +
    geom_point(size = 3) +
    geom_text(nudge_y = 0.1) +
    theme_bw() +
    labs(
      title = "Pesticide PCA",
      subtitle = "log1p transformation and autoscaling"
    )
  
  write_plot("FIG_PEST_PCA", p)
}

# -------------------- 9. METAL ANALYSIS ----------------------

# User-defined rule:
# All zero-coded metal observations are flagged as below detection.
# No numerical substitution is performed.

metal_flags <- expand.grid(
  Element = rownames(metals),
  Site = sites,
  stringsAsFactors = FALSE
)

metal_flags$Recorded_value <- as.vector(metals)

metal_flags$Status <- ifelse(
  metal_flags$Recorded_value == 0,
  "Below detection (zero-coded; no imputation)",
  "Positive numerical result"
)

write_table(
  "METAL_DETECTION_FLAGS",
  metal_flags
)

metal_summary <- bind_rows(lapply(rownames(metals), function(el) {
  
  x <- metals[el, ]
  
  positive <- x[x > 0]
  
  data.frame(
    Element = el,
    Positive_sites = sum(x > 0),
    Below_detection_sites = sum(x == 0),
    Mean_positive_only = ifelse(
      length(positive) > 0,
      mean(positive),
      NA_real_
    ),
    Minimum_positive = ifelse(
      length(positive) > 0,
      min(positive),
      NA_real_
    ),
    Maximum_positive = ifelse(
      length(positive) > 0,
      max(positive),
      NA_real_
    )
  )
}))

write_table(
  "METAL_SUMMARY",
  metal_summary,
  "Zero-coded values are treated as below detection, not as measured zero. No LOD/2 substitution."
)

# Metal PCA: only elements with positive values at all eight sites.
# This prevents censored zero-coded values from being treated as zero.

complete_metals <- rownames(metals)[
  apply(metals > 0, 1, all)
]

if (length(complete_metals) >= 2) {
  
  metal_pca <- run_pca(
    metals[complete_metals, , drop = FALSE],
    transform = "log10"
  )
  
  if (!is.null(metal_pca)) {
    
    write_table(
      "METAL_PCA_SCORES",
      metal_pca$scores
    )
    
    write_table(
      "METAL_PCA_LOADINGS",
      metal_pca$loadings
    )
    
    write_table(
      "METAL_PCA_VARIANCE",
      metal_pca$variance
    )
    
    p <- ggplot(
      metal_pca$scores,
      aes(PC1, PC2, label = Site)
    ) +
      geom_point(size = 3) +
      geom_text(nudge_y = 0.1) +
      theme_bw() +
      labs(
        title = "Metal PCA",
        subtitle = paste(
          "Positive values at all sites:",
          paste(complete_metals, collapse = ", ")
        )
      )
    
    write_plot("FIG_METAL_PCA", p)
  }
  
} else {
  
  write_table(
    "METAL_PCA_STATUS",
    data.frame(
      Status = "PCA not performed: fewer than two fully detected elements."
    )
  )
}

# Metal heatmap: zero-coded values shown as blank.
metal_long <- matrix_table(metals, "Element") %>%
  pivot_longer(
    -Element,
    names_to = "Site",
    values_to = "Value"
  ) %>%
  mutate(
    Log10_value = ifelse(
      Value > 0,
      log10(Value),
      NA_real_
    )
  )

p_metal_heat <- ggplot(
  metal_long,
  aes(Site, Element, fill = Log10_value)
) +
  geom_tile() +
  scale_fill_viridis_c(na.value = "grey85") +
  theme_bw() +
  labs(
    title = "Metal concentrations",
    subtitle = "Zero-coded below-detection cells shown in grey",
    fill = "log10"
  )

write_plot(
  "FIG_METAL_HEATMAP",
  p_metal_heat,
  height = 7
)

# -------------------- 10. ARG GENE-LEVEL ANALYSIS ------------

arg_total <- rowSums(arg)

arg_summary <- data.frame(
  Gene = rownames(arg),
  Total_as_provided = arg_total,
  Mean_as_provided = rowMeans(arg),
  Maximum_as_provided = apply(arg, 1, max),
  Sites_detected = rowSums(arg > 0)
) %>%
  arrange(desc(Total_as_provided))

write_table(
  "ARG_GENE_LEVEL",
  arg_summary,
  "Each gene label is retained separately. Units and annotation provenance are as supplied."
)

arg_sites <- data.frame(
  Site = sites,
  Genes_detected = colSums(arg > 0),
  Sum_as_provided = colSums(arg),
  Zero_gene_cells = colSums(arg == 0)
)

write_table(
  "ARG_SITE_SUMMARY",
  arg_sites
)

arg_relative <- sweep(
  arg,
  2,
  colSums(arg),
  "/"
)

arg_relative[!is.finite(arg_relative)] <- 0

write_table(
  "ARG_RELATIVE",
  matrix_table(arg_relative, "Gene"),
  "Within-site relative composition; not absolute resistome burden."
)

arg_prevalence <- as.data.frame(
  table(rowSums(arg > 0))
)

names(arg_prevalence) <- c(
  "Number_of_sites_detected",
  "Number_of_gene_labels"
)

write_table(
  "ARG_PREVALENCE",
  arg_prevalence
)

# ARG heatmap
top_arg <- names(
  sort(rowMeans(arg_relative), decreasing = TRUE)
)[seq_len(min(30, nrow(arg_relative)))]

arg_heat_data <- as.data.frame(
  arg_relative[top_arg, , drop = FALSE]
) %>%
  rownames_to_column("Gene") %>%
  pivot_longer(
    -Gene,
    names_to = "Site",
    values_to = "Relative_abundance"
  )

p_arg_heat <- ggplot(
  arg_heat_data,
  aes(Site, Gene, fill = Relative_abundance)
) +
  geom_tile() +
  scale_fill_viridis_c() +
  theme_bw() +
  theme(axis.text.y = element_text(size = 7)) +
  labs(
    title = "ARG-associated gene composition",
    subtitle = "Top 30 labels; all 187 labels retained in tables"
  )

write_plot(
  "FIG_ARG_HEATMAP",
  p_arg_heat,
  height = 9
)

# ARG PCoA
arg_bray <- vegdist(
  t(arg_relative),
  method = "bray"
)

arg_ord <- cmdscale(
  arg_bray,
  k = 2,
  eig = TRUE,
  add = TRUE
)

arg_scores <- data.frame(
  Site = rownames(arg_ord$points),
  PCoA1 = arg_ord$points[, 1],
  PCoA2 = arg_ord$points[, 2]
)

write_table(
  "ARG_PCOA_SCORES",
  arg_scores
)

p_arg_pcoa <- ggplot(
  arg_scores,
  aes(PCoA1, PCoA2, label = Site)
) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.015) +
  theme_bw() +
  labs(
    title = "ARG-associated gene composition PCoA",
    subtitle = "Bray-Curtis distance"
  )

write_plot("FIG_ARG_PCOA", p_arg_pcoa)

# -------------------- 11. INTEGRATED SITE PROFILE ------------

kingdom_rel <- sweep(
  taxonomy$KINGDOM,
  2,
  colSums(taxonomy$KINGDOM),
  "/"
)

species_richness <- colSums(
  taxonomy$SPECIES > 0
)

species_rare <- rare_df %>%
  filter(Level == "SPECIES") %>%
  select(Site, q0_mean, q1_mean, q2_mean)

integrated <- data.frame(
  Site = sites,
  Pesticide_total_ng_g = colSums(pesticides),
  Metal_positive_cells = colSums(metals > 0),
  Metal_below_detection_cells = colSums(metals == 0),
  ARG_genes_detected = colSums(arg > 0),
  ARG_sum_as_provided = colSums(arg),
  Archaea_relative = kingdom_rel["Archaea", ],
  Bacteria_relative = kingdom_rel["Bacteria", ],
  Eukaryota_relative = kingdom_rel["Eukaryota", ],
  Species_observed_richness = species_richness[sites]
) %>%
  left_join(species_rare, by = "Site")

write_table(
  "INTEGRATED_SITE_OVERVIEW",
  integrated,
  "Descriptive synthesis only. No causal interpretation or broad correlation screening."
)

# Z-score display for selected variables
selected <- c(
  "Pesticide_total_ng_g",
  "ARG_genes_detected",
  "ARG_sum_as_provided",
  "q0_mean",
  "Archaea_relative",
  "Eukaryota_relative"
)

Z <- scale(
  integrated[, selected, drop = FALSE]
)

Z <- as.data.frame(Z)
Z$Site <- integrated$Site

write_table(
  "INTEGRATED_ZSCORES",
  Z,
  "Standardized descriptive display only; not an inferential model."
)

z_long <- Z %>%
  pivot_longer(
    cols = all_of(selected),
    names_to = "Variable",
    values_to = "Z_score"
  )

p_integrated <- ggplot(
  z_long,
  aes(Site, Variable, fill = Z_score)
) +
  geom_tile() +
  scale_fill_gradient2() +
  theme_bw() +
  labs(
    title = "Integrated descriptive site profile",
    subtitle = "Z-scores; no causal or inferential interpretation"
  )

write_plot(
  "FIG_INTEGRATED_PROFILE",
  p_integrated,
  height = 6
)

# -------------------- 12. DOMINANT TAXA -----------------------

dominant <- bind_rows(lapply(
  c("PHYLUM", "GENUS", "SPECIES"),
  function(lev) {
    
    mat <- taxonomy[[lev]]
    
    bind_rows(lapply(sites, function(s) {
      
      x <- sort(mat[, s], decreasing = TRUE)
      x <- head(x, 3)
      
      data.frame(
        Level = lev,
        Site = s,
        Rank = seq_along(x),
        Taxon = names(x),
        Raw_count = as.numeric(x),
        Relative_abundance = as.numeric(x) / sum(mat[, s])
      )
    }))
  }
))

write_table(
  "DOMINANT_TAXA",
  dominant,
  "Top three taxa per site for compact reporting; complete rankings remain available."
)

# -------------------- 13. FINAL QC ----------------------------

qc_rows <- list()

for (lev in taxonomy_levels) {
  
  mat <- taxonomy[[lev]]
  
  qc_rows[[length(qc_rows) + 1]] <- data.frame(
    Data_type = lev,
    Number_of_labels = nrow(mat),
    Minimum_site_reads = min(colSums(mat)),
    Maximum_site_reads = max(colSums(mat)),
    Total_reads_all_sites = sum(mat)
  )
}

qc_tax <- bind_rows(qc_rows)

write_table(
  "QC_TAXONOMY",
  qc_tax
)

metal_zero_only <- rownames(metals)[
  apply(metals == 0, 1, all)
]

metal_zero_cells <- sum(metals == 0)

qc_metals <- data.frame(
  Item = c(
    "Number_of_metal_elements",
    "Number_of_zero_coded_cells",
    "Number_of_elements_zero_at_all_sites",
    "Elements_zero_at_all_sites"
  ),
  Result = c(
    nrow(metals),
    metal_zero_cells,
    length(metal_zero_only),
    paste(metal_zero_only, collapse = "; ")
  )
)

write_table(
  "QC_METALS",
  qc_metals,
  "Zero-coded metal values are treated as below detection without numerical substitution. The workbook reports the actual number found in Data.xlsx."
)

# -------------------- 14. FINAL METHODS AND SUMMARY -----------

final_methods <- data.frame(
  Analysis = c(
    "Taxonomic relative abundance",
    "Alpha diversity",
    "Equal-depth rarefaction",
    "Community ordination",
    "Pesticide analysis",
    "Metal analysis",
    "ARG analysis",
    "Integrated synthesis"
  ),
  Method = c(
    "Within-site relative abundance at all seven taxonomic levels",
    "Observed richness, Shannon, Simpson and Pielou evenness",
    paste("400 Monte Carlo rarefaction iterations at", minimum_depth, "reads"),
    "Bray-Curtis PCoA",
    "Compound ranking, site totals, log1p PCA and heatmap",
    "Below-detection flags, detected-only summaries and conservative PCA",
    "Gene-by-gene summaries, relative composition and PCoA",
    "Descriptive site-level synthesis and z-score visualization"
  ),
  Limitation = c(
    "All labels retained; Kingdom sum excluded",
    "Raw diversity is affected by sequencing depth",
    "Equal-depth rarefaction is not coverage-based extrapolation",
    "Descriptive only; eight independent sites",
    "Exploratory because n=8 and 27 compounds",
    "No LOD/2 or other substitution",
    "Units and annotation provenance as supplied",
    "No causal or broad inferential claims"
  )
)

write_table(
  "FINAL_METHODS",
  final_methods
)

final_summary <- data.frame(
  Section = c(
    "Sampling design",
    "Taxonomy",
    "Unknown labels",
    "Pesticide zeros",
    "Metal zeros",
    "ARG",
    "Inference",
    "Data requirement"
  ),
  Decision = c(
    "Eight locations L1-L8; one sample per location; n=8",
    "All seven taxonomic levels included",
    "Unknown and Uncultured labels retained",
    "True zeros retained",
    "Zero-coded values flagged as below detection; no imputation",
    "Gene-by-gene analysis",
    "Descriptive and exploratory; no unsupported causal claims",
    "Data.xlsx is the complete input; no additional data file required"
  )
)

write_table(
  "FINAL_SUMMARY",
  final_summary
)

# -------------------- 15. SAVE FINAL WORKBOOK ----------------

saveWorkbook(
  wb,
  output_file,
  overwrite = TRUE
)

# Reopen and verify
test_wb <- loadWorkbook(output_file)

cat("\n========================================\n")
cat("FINAL ANALYSIS COMPLETED\n")
cat("========================================\n")
cat("Input file:\n", input_file, "\n\n")
cat("Output file:\n", output_file, "\n\n")
cat("Number of worksheets:", length(names(test_wb)), "\n")
cat("Taxonomic levels:", length(taxonomy_levels), "\n")
cat("Minimum read depth:", minimum_depth, "\n")
cat("Metal zero-coded cells:", metal_zero_cells, "\n")
cat(
  "Elements zero at all sites:",
  paste(metal_zero_only, collapse = ", "),
  "\n"
)
cat("========================================\n")
cat("The integrated Excel workbook was saved successfully.\n")
cat("========================================\n")
