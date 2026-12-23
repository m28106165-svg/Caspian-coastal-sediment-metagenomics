packages_used <- c(
  "readxl", "openxlsx", "dplyr", "tidyr",
  "stringr", "purrr", "tibble", "ggplot2",
  "vegan", "patchwork", "scales"
)

package_versions <- data.frame(
  Package = packages_used,
  Version = sapply(packages_used, function(x) {
    if (requireNamespace(x, quietly = TRUE)) {
      as.character(packageVersion(x))
    } else {
      NA_character_
    }
  })
)

print(package_versions)