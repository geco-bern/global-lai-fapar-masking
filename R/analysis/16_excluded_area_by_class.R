# ==============================================================================
# 16_excluded_area_by_class.R — Fine-grid exclusion and class-level LAI trends
# ==============================================================================

suppressPackageStartupMessages({
  library(terra)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(here)
})

source(here("R", "helpers", "io.R"))
source(here("R", "helpers", "kg_classification.R"))
source(here("R", "helpers", "landcover_classification.R"))
terraOptions(progress = 0, memfrac = 0.15)

class_file <- here(
  "analysis", "tmp", paste0("lc025_dominant_class_grouped19_", lc_fraction_schema),
  "lc025_dominant_mean_1992-2022.tif"
)
if (!file.exists(class_file)) {
  stop("Run R/analysis/12_0_landcover_dominant_class.R first: ", class_file)
}
area <- load_summary_area()
retained <- load_retained_area("CCI", "alpha_0.1")
landcover <- rast(class_file)
compareGeom(area, retained, stopOnError = TRUE)
compareGeom(area, landcover, stopOnError = TRUE)
weights <- as.vector(values(area))
retained_weights <- as.vector(values(retained))
valid_land <- which(is.finite(weights) & weights > 0)
stopifnot(all(retained_weights <= weights + 1e-4, na.rm = TRUE))

kg <- kg_grid_dominant(
  area, valid_land, here("analysis", "results", "tmp", "kg_grid")
)
classes <- list(
  `Climate zone` = kg$code2,
  `Land-cover group` = as.character(as.vector(values(landcover)))
)
table_dir <- here("analysis", "results", "tables", "masks")
figure_dir <- here("analysis", "results", "figures", "summaries")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

results <- list()
for (is_relative in c(FALSE, TRUE)) {
  unmasked <- as.vector(read_trend(
    trend_path_factory("LAI", "yearmean", "unmasked", is_relative = is_relative),
    template = area
  ))
  masked <- as.vector(read_trend(
    trend_path_factory("LAI", "yearmean", "CCI", "alpha_0.1", is_relative),
    template = area
  ))
  for (domain in names(classes)) {
    data <- tibble(
      class = classes[[domain]][valid_land],
      area = weights[valid_land],
      retained = retained_weights[valid_land],
      unmasked = unmasked[valid_land],
      masked = masked[valid_land]
    ) |>
      filter(!is.na(class))
    if (domain == "Land-cover group") {
      data <- filter(data, class %in% as.character(lc_plot_ids))
    } else {
      data <- filter(data, class != "EF")
    }

    # Physical exclusion includes partially masked coarse cells. Trend coverage
    # counts the fixed areas of coarse cells with a valid trend estimate.
    results[[length(results) + 1L]] <- data |>
      group_by(class) |>
      summarise(
        land_area_km2 = sum(area),
        excluded_area_km2 = sum(area - retained),
        excluded_land_pct = 100 * excluded_area_km2 / land_area_km2,
        trend_area_unmasked_km2 = sum(area[is.finite(unmasked)]),
        trend_area_masked_km2 = sum(area[is.finite(masked)]),
        unmasked_trend = weighted.mean(unmasked[is.finite(unmasked)], area[is.finite(unmasked)]),
        masked_trend = weighted.mean(masked[is.finite(masked)], area[is.finite(masked)]),
        .groups = "drop"
      ) |>
      mutate(
        domain = domain,
        trend_kind = if (is_relative) "relative" else "absolute",
        units = if (is_relative) "% yr-1" else "m2 m-2 yr-1",
        panel = if (is_relative) "Relative (% yr-1)" else "Absolute (10^-3 m2 m-2 yr-1)",
        trend_difference = masked_trend - unmasked_trend,
        trend_coverage_pct = 100 * trend_area_masked_km2 / trend_area_unmasked_km2,
        plotted_difference = trend_difference * if (is_relative) 1 else 1000
      )
  }
}

results <- bind_rows(results)
write_csv(results, file.path(table_dir, "excluded_area_and_LAI_trends_by_class.csv"))
figure <- ggplot(results, aes(excluded_land_pct, plotted_difference, label = class)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 2) +
  geom_text_repel(size = 3, seed = 26, max.overlaps = Inf, min.segment.length = 0) +
  facet_wrap(vars(panel, domain), scales = "free_y", ncol = 2) +
  labs(
    x = "Analyzed land area excluded at 0.05° (%)",
    y = "Masked minus unmasked annual-mean LAI trend",
    caption = "CCI alpha = 0.10. Land-cover labels use CCI group codes."
  ) +
  theme_bw(base_size = 10)
for (extension in c("png", "pdf")) {
  ggsave(
    file.path(figure_dir, paste0("excluded_area_and_LAI_trends_by_class.", extension)),
    figure, width = 11, height = 7.5, dpi = 320
  )
}
