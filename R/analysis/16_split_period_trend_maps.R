# ==============================================================================
# 16_split_period_trend_maps.R — Annual-mean LAI trends before and after 2000
# ==============================================================================

suppressPackageStartupMessages({
  library(terra)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(scico)
  library(ncdf4)
  library(trend)
  library(here)
})

source(here("R", "helpers", "io.R"))
terraOptions(progress = 1, memfrac = 0.15)

significance_alpha <- 0.05

mk_p_fun <- function(y) {
  y <- y[is.finite(y)]
  if (length(y) < 3L) return(NA_real_)
  p <- trend::mk.test(y)$p.value
  if (is.finite(p)) p else NA_real_
}

periods <- list(`1982-1999` = 1982:1999, `2000-2015` = 2000:2015)
sources <- c("unmasked", "CCI")
labels <- c("Unmasked", "CCI alpha=0.10")
area <- load_summary_area()
weights <- as.vector(values(area))
raster_dir <- here("analysis", "results", "rasters", "split_period")
figure_dir <- here("analysis", "results", "figures", "maps")
table_dir <- here("analysis", "results", "tables", "trends")
for (path in c(raster_dir, figure_dir, table_dir)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

trends <- list()
pvalues <- list()
results <- list()
for (i in seq_along(sources)) {
  annual_file <- analysis_raster_path("LAI", "yearmean", sources[i], "alpha_0.1")
  annual <- rast(annual_file)
  compareGeom(annual[[1]], area, stopOnError = TRUE)
  nc <- nc_open(annual_file)
  time_scale <- switch(
    ncatt_get(nc, "time", "units")$value,
    "month as %Y%m.%f" = 100,
    "day as %Y%m%d.%f" = 10000,
    stop("Unexpected annual time units: ", annual_file)
  )
  years <- as.integer(ncvar_get(nc, "time") %/% time_scale)
  nc_close(nc)
  stopifnot(identical(years, 1982:2024), nlyr(annual) == length(years))

  for (period in names(periods)) {
    selected_years <- periods[[period]]
    centred_years <- selected_years - mean(selected_years)
    denominator <- sum(centred_years^2)
    path <- file.path(raster_dir, paste0("LAI_yearmean_", sources[i], "_", period, ".tif"))

    # OLS slope for cells with valid annual means in every selected year.
    slope <- app(
      annual[[match(selected_years, years)]],
      fun = function(x) {
        if (is.null(dim(x))) return(sum(x * centred_years) / denominator)
        as.vector(x %*% centred_years) / denominator
      },
      filename = path,
      overwrite = TRUE,
      wopt = wopt_f32()
    )
    p_value <- app(
      annual[[match(selected_years, years)]],
      fun = mk_p_fun,
      filename = file.path(
        raster_dir, paste0("LAI_yearmean_", sources[i], "_", period, "_mk_pval.tif")
      ),
      overwrite = TRUE,
      wopt = wopt_f32()
    )
    pvalues[[length(pvalues) + 1L]] <- p_value
    x <- as.vector(values(slope))
    valid <- is.finite(x) & is.finite(weights) & weights > 0
    results[[length(results) + 1L]] <- tibble(
      scenario = labels[i],
      period = period,
      trend_m2m2yr = weighted.mean(x[valid], weights[valid]),
      area_km2 = sum(weights[valid]),
      n_pixels = sum(valid)
    )
    trends[[length(trends) + 1L]] <- slope * 1000
  }
}

results <- bind_rows(results) |>
  group_by(period) |>
  mutate(reduction_pct = 100 * (1 - trend_m2m2yr / trend_m2m2yr[scenario == "Unmasked"])) |>
  ungroup()
write_csv(results, file.path(table_dir, "split_period_annual_mean_LAI_trends.csv"))

map_data <- bind_rows(lapply(seq_along(trends), function(i) {
  data <- as.data.frame(c(trends[[i]], pvalues[[i]]), xy = TRUE, na.rm = FALSE)
  names(data) <- c("lon", "lat", "trend", "p_value")
  data |>
    filter(is.finite(trend)) |>
    mutate(scenario = results$scenario[i], period = results$period[i])
})) |>
  mutate(
    scenario = factor(scenario, levels = labels),
    period = factor(period, levels = names(periods))
  )
limit <- as.numeric(quantile(abs(map_data$trend), 0.99, na.rm = TRUE))
borders <- ggplot2::map_data("world")
figure <- ggplot(map_data, aes(lon, lat)) +
  geom_raster(aes(fill = trend)) +
  geom_raster(
    data = filter(map_data, p_value > significance_alpha),
    fill = "grey70", alpha = 0.45
  ) +
  geom_path(
    data = borders, aes(long, lat, group = group),
    inherit.aes = FALSE, linewidth = 0.10, colour = "grey65"
  ) +
  facet_grid(scenario ~ period) +
  coord_quickmap(xlim = c(-180, 180), ylim = c(-60, 85), expand = FALSE) +
  scale_fill_scico(
    palette = "bam", direction = 1, midpoint = 0,
    limits = c(-limit, limit), oob = scales::squish, na.value = "grey98",
    name = expression("LAI trend (" ~ "×" ~ 10^-3 ~ m^2 ~ m^-2 ~ yr^-1 * ")")
  ) +
  labs(x = "Longitude (°)", y = "Latitude (°)") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), legend.position = "bottom")
for (extension in c("png", "pdf")) {
  ggsave(
    file.path(figure_dir, paste0("LAI_yearmean_split_period_CCI_alpha_0.1.", extension)),
    figure, width = 10.2, height = 7.2, dpi = 320
  )
}
