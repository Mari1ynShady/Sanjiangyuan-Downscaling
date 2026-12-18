# ---------------------------------------------------------------------------
# Path configuration. No absolute paths are stored in this script: every input
# and output path is resolved through config.R at the repository root.
#   SJY_ROOT       repository root
#   SJY_DATA_ROOT  shipped data       (default: <root>/data)
#   SJY_RAW_ROOT   raw source data    (default: <root>/data-raw)
#   SJY_OUT_ROOT   generated products (default: <root>/outputs)
# ---------------------------------------------------------------------------
local({
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  .d <- if (length(.f)) dirname(normalizePath(.f, mustWork = FALSE)) else getwd()
  while (!file.exists(file.path(.d, "config.R")) && dirname(.d) != .d) .d <- dirname(.d)
  if (!file.exists(file.path(.d, "config.R"))) stop("config.R not found: run the script from inside the repository.")
  if (!exists("SJY_ROOT", inherits = FALSE)) assign("SJY_ROOT", .d, envir = globalenv())
  source(file.path(.d, "config.R"))
})
# ---------------------------------------------------------------------------
# Rebuild manuscript Figs. 11-13 from the completed pixel-lag analysis
# using Times New Roman to match Figs. 1-10.
# In RStudio open this file and click Source. The script only reads the
# completed GeoTIFF and boundary files; it does not refit the statistics.

plot_ndvi_lag_hac <- function(
    project_dir = SJY_ROOT,
    run_id = "20261121_230008_4224",
    output_dir = getOption("ndvi_hac_figure_dir", NULL),
    write_alignment = isTRUE(getOption("ndvi_hac_write_alignment"))) {
  packages <- c("terra", "ggplot2", "ragg", "svglite")
  if (write_alignment) packages <- c(packages, "jsonlite")
  have <- vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
  if (any(!have)) stop("Missing R package(s): ", paste(packages[!have], collapse = ", "))
  if (!capabilities("cairo")) stop("This R session does not support Cairo PDF export.")
  suppressPackageStartupMessages(library(ggplot2))
  
  run_dir <- file.path(OUT_ROOT, "NDVI_Lag_HAC_Holm_BY", run_id)
  fit_file <- file.path(run_dir, "NDVI_Lag_HAC_Peaks.tif")
  boundary_name <- "The Boundary_Drainage_Basin of Sanjiangyuan"
  boundary_dir <- file.path(DATA_ROOT, "boundary")
  basin_file <- file.path(boundary_dir, "Drainage_Basin.shp")
  outline_file <- file.path(boundary_dir, "Coundy_Sanjiangyuan.shp")
  inputs <- c(fit_file, basin_file, outline_file)
  if (!all(file.exists(inputs))) {
    stop("Missing completed result or boundary: ", paste(inputs[!file.exists(inputs)], collapse = "; "))
  }
  # 1. Output to a new subfolder to avoid overwrite error
  if (is.null(output_dir)) output_dir <- file.path(run_dir, "Figures11_13_TNR")
  names_out <- c("Fig11_Peak_Partial_Correlation_HAC12",
                 "Fig12_Peak_Lag_Months_HAC12",
                 "Fig13_Association_Classes_HAC12")
  paths_out <- unlist(lapply(names_out, function(x) {
    file.path(output_dir, paste0(x, c(".png", ".pdf", ".svg")))
  }), use.names = FALSE)
  if (any(file.exists(paths_out))) stop("Figure files already exist. Use a new output directory: ", output_dir)
  
  raster <- terra::rast(fit_file)
  tested_band <- "Tested_1_or_Unavailable_0"
  class_band <- "Association_Class_BY12"
  water_vars <- c("GWSA", "TWSA")
  water_titles <- c("(a) Generalized GWSA", "(b) Reconstructed TWSA")
  stats <- c("Partial_r", "Lag_months", "q_BY12")
  required <- c(tested_band, class_band,
                unlist(lapply(water_vars, function(w) paste0(w, "_", stats))))
  if (!all(required %in% names(raster))) stop("The GeoTIFF lacks the expected HAC12/BY layers.")
  if (!terra::is.lonlat(raster) || max(abs(terra::res(raster) - 0.1)) > 1e-7) {
    stop("The result raster must be on the 0.1-degree geographic grid.")
  }
  all_values <- terra::as.data.frame(raster[[required]], xy = TRUE, na.rm = FALSE)
  tested <- which(all_values[[tested_band]] == 1L)
  if (!length(tested)) stop("No jointly tested pixels are available.")
  selected <- all_values[tested, , drop = FALSE]
  if (any(!is.finite(as.matrix(selected[, required])))) stop("A tested pixel has an incomplete statistic.")
  alpha <- 0.05
  expected_class <- (selected$TWSA_q_BY12 <= alpha) + 2L * (selected$GWSA_q_BY12 <= alpha)
  if (!all(selected[[class_band]] == expected_class)) {
    stop("HAC12 association classes disagree with the recorded q values.")
  }
  
  long <- do.call(rbind, lapply(seq_along(water_vars), function(i) {
    w <- water_vars[i]
    data.frame(x = selected$x, y = selected$y,
               water = water_titles[i],
               r = selected[[paste0(w, "_Partial_r")]],
               lag = selected[[paste0(w, "_Lag_months")]],
               q = selected[[paste0(w, "_q_BY12")]])
  }))
  stopifnot(all(abs(long$r) <= 1), all(long$lag %in% 0:12),
            all(long$q >= 0 & long$q <= 1))
  long$water <- factor(long$water, levels = water_titles)
  long$detected <- long$q <= alpha
  long$lag_to_draw <- ifelse(long$detected, long$lag, NA_real_)
  class_labels <- c("Neither detected", "TWSA only", "Generalized GWSA only", "Both indicators")
  classes <- data.frame(x = selected$x, y = selected$y,
                        association = factor(expected_class, levels = 0:3, labels = class_labels))
  
  line_data <- function(path, dissolve = FALSE) {
    boundary <- terra::project(terra::vect(path), terra::crs(raster))
    if (dissolve) boundary <- terra::aggregate(boundary)
    g <- as.data.frame(terra::geom(terra::as.lines(boundary)))
    g$segment <- interaction(g$geom, g$part)
    g
  }
  basin <- line_data(basin_file)
  outline <- line_data(outline_file, dissolve = TRUE)
  map_box <- terra::ext(raster)
  xlim <- c(map_box$xmin, map_box$xmax) + c(-0.08, 0.08)
  ylim <- c(map_box$ymin, map_box$ymax) + c(-0.08, 0.08)
  degree <- "\u00b0"
  q_label <- "q <= 0.05"
  # 2. Switch to Times New Roman and bump font sizes by +0.5 pt for serif legibility
  font <- "Times New Roman"
  neutral <- "#E4E6E8"
  style <- theme_bw(base_family = font, base_size = 9.5) +
    theme(
      axis.title = element_text(size = 9.3, face = "bold"),
      axis.text = element_text(size = 8.5, colour = "#282828"),
      axis.ticks = element_line(linewidth = 0.25),
      axis.ticks.length = grid::unit(1.1, "mm"),
      legend.position = "bottom",
      legend.title = element_text(size = 9.2, face = "bold"),
      legend.text = element_text(size = 8.8),
      legend.key.size = grid::unit(4.1, "mm"),
      legend.margin = margin(1, 0, 0, 0),
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "#454545", linewidth = 0.34),
      panel.spacing.y = grid::unit(3, "mm"),
      strip.background = element_blank(),
      strip.text = element_text(size = 10, face = "bold", hjust = 0,
                                margin = margin(3, 0, 3, 0)),
      plot.caption = element_text(size = 8.5, colour = "#383838", hjust = 0,
                                  margin = margin(2, 0, 0, 0)),
      plot.margin = margin(5, 6, 5, 6)
    )
  with_map <- function(g) {
    g +
      scale_x_continuous(breaks = seq(90, 102, 2), labels = function(x) paste0(x, degree, "E")) +
      scale_y_continuous(breaks = 32:37, labels = function(y) paste0(y, degree, "N")) +
      coord_fixed(ratio = 1 / cos(mean(ylim) * pi / 180), xlim = xlim, ylim = ylim, expand = FALSE) +
      labs(x = "Longitude", y = "Latitude") +
      style
  }
  edge_layers <- list(
    geom_path(data = basin, aes(x = x, y = y, group = segment), inherit.aes = FALSE,
              colour = "#5B5B5B", linewidth = 0.22, lineend = "round"),
    geom_path(data = outline, aes(x = x, y = y, group = segment), inherit.aes = FALSE,
              colour = "#292929", linewidth = 0.34, lineend = "round")
  )
  bar <- guide_colourbar(title.position = "top", barwidth = grid::unit(70, "mm"),
                         barheight = grid::unit(2.5, "mm"))
  
  # 3. Clarify Fig. 11 caption: pooled BY across both indicators
  r_lim <- max(0.1, ceiling(max(abs(long$r)) * 10) / 10)
  fig11 <- with_map(ggplot(long, aes(x, y))) +
    geom_raster(aes(fill = r)) +
    geom_point(data = long[long$detected, ], colour = "#151515", size = 0.44) +
    edge_layers +
    facet_wrap(vars(water), ncol = 1) +
    scale_fill_gradient2(low = "#B2182B", mid = "#F7F7F7", high = "#2166AC",
                         midpoint = 0, limits = c(-r_lim, r_lim), name = "Peak partial r",
                         guide = bar) +
    labs(caption = paste0("Dots indicate ", q_label, " (HAC12, Holm across lags, pooled BY across both indicators)."))
  
  fig12 <- with_map(ggplot(long, aes(x, y))) +
    geom_raster(aes(fill = lag_to_draw)) +
    edge_layers +
    facet_wrap(vars(water), ncol = 1) +
    scale_fill_viridis_c(option = "D", begin = 0.20, end = 0.92, direction = -1,
                         limits = c(0, 12), breaks = seq(0, 12, 3), na.value = neutral,
                         name = "Peak lag (months)", guide = bar) +
    labs(caption = paste0("Grey: tested without detection at ", q_label, ". Peak lags are descriptive."))
  
  palette <- setNames(c(neutral, "#C86D1D", "#2779A8", "#724795"), class_labels)
  fig13 <- with_map(ggplot(classes, aes(x, y))) +
    geom_raster(aes(fill = association)) +
    edge_layers +
    scale_fill_manual(values = palette, drop = FALSE, name = "Detected association",
                      guide = guide_legend(nrow = 2, byrow = TRUE, title.position = "top")) +
    labs(caption = paste0("Classification uses ", q_label, " for each storage indicator."))
  
  width_mm <- 183
  height_mm <- c(193, 193, 110)
  figure_list <- list(fig11, fig12, fig13)
  measure_map_panels <- function(plot, width_mm, height_mm) {
    probe <- tempfile(fileext = ".pdf")
    grDevices::cairo_pdf(probe, width = width_mm / 25.4, height = height_mm / 25.4, family = font)
    on.exit({grDevices::dev.off(); unlink(probe)}, add = TRUE)
    g <- ggplotGrob(plot)
    grid::grid.newpage()
    grid::grid.draw(g)
    grid::grid.force()
    rects <- g$layout[grepl("^panel-[0-9]+-[0-9]+$", g$layout$name), ]
    rects <- rects[order(rects$t, rects$l), ]
    if (nrow(rects) != 2L) stop("Expected two rendered map panels.")
    viewports <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
    panels <- lapply(seq_len(nrow(rects)), function(i) {
      match_name <- grep(paste0("^", rects$name[i], "\\."), viewports, value = TRUE)
      if (length(match_name) != 1L) stop("Cannot identify the rendered map panel.")
      grid::seekViewport(match_name)
      lo <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"), valueOnly = TRUE)
      hi <- grid::deviceLoc(grid::unit(1, "npc"), grid::unit(1, "npc"), valueOnly = TRUE)
      grid::upViewport(0)
      list(id = letters[[i]], bbox_pt = 72 * c(lo$x, lo$y, hi$x, hi$y),
           grid_id = "map-panels", row_start = i - 1L, row_stop = i, col_start = 0L, col_stop = 1L)
    })
    a <- panels[[1]]$bbox_pt
    b <- panels[[2]]$bbox_pt
    sizes <- c(abs(a[c(1, 3)] - b[c(1, 3)]), abs((a[4] - a[2]) - (b[4] - b[2])))
    if (any(sizes > 1.5)) stop("Rendered map panels exceed the 1.5 pt alignment tolerance.")
    list(schema_version = 1L, backend = "r-ggplot2",
         figure = list(width_pt = width_mm * 72 / 25.4, height_pt = height_mm * 72 / 25.4),
         panels = panels)
  }
  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) {
    stop("Could not create output directory: ", output_dir)
  }
  for (i in seq_along(figure_list)) {
    plot <- figure_list[[i]]
    stem <- file.path(output_dir, names_out[i])
    w <- width_mm
    h <- height_mm[i]
    if (i <= 2L) {
      layout <- measure_map_panels(plot, w, h)
      if (write_alignment) {
        jsonlite::write_json(layout, paste0(stem, ".alignment-layout.json"),
                             auto_unbox = TRUE, pretty = TRUE, digits = NA)
      }
    }
    ggsave(paste0(stem, ".png"), plot, width = w, height = h, units = "mm",
           dpi = 600, device = ragg::agg_png, bg = "white")
    # 4. Use standard PostScript serif "Times" for native R PDF export
    pdf_plot <- plot + theme(text = element_text(family = "Times"))
    ggsave(paste0(stem, ".pdf"), pdf_plot, width = w, height = h, units = "mm",
           device = grDevices::pdf, family = "Times", useDingbats = FALSE, bg = "white")
    save_svg <- function(path, svg_plot, w_mm, h_mm) {
      svglite::svglite(path, width = w_mm / 25.4, height = h_mm / 25.4, bg = "white")
      on.exit(grDevices::dev.off(), add = TRUE)
      print(svg_plot)
    }
    save_svg(paste0(stem, ".svg"), plot, w, h)
  }
  counts <- as.integer(table(factor(expected_class, levels = 0:3)))
  message("Tested cells: ", sum(counts), "; neither / TWSA only / generalized GWSA only / both: ",
          paste(counts, collapse = " / "), ".")
  message("Saved Figs. 11-13 as 600 dpi PNG, PDF, and editable SVG in:\n", output_dir)
  invisible(paths_out)
}

plot_ndvi_lag_hac()