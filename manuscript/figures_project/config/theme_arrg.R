# Shared ggplot2 theme, semantic colors, and triple-format exporter for arrg-suite
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(svglite)
  library(jsonlite)
})

ARRG_ROOT <- "/Users/cg/cannabaceae/ARRG/manuscript/figures_project"
ARRG_PALETTE_JSON <- jsonlite::fromJSON(file.path(ARRG_ROOT, "config", "palette.json"))
ARRG_COLS <- ARRG_PALETTE_JSON$colors

theme_arrg <- function(base_size = 8.5, base_family = "Helvetica") {
  theme_minimal(base_size = base_size, base_family = base_family) %+replace%
    theme(
      text = element_text(family = base_family, colour = ARRG_COLS$ink),
      plot.title = element_text(size = 9.5, face = "bold", colour = ARRG_COLS$ink,
                                hjust = 0, margin = margin(b = 3)),
      plot.subtitle = element_text(size = 7.8, colour = ARRG_COLS$ink_muted,
                                   hjust = 0, margin = margin(b = 5)),
      plot.caption = element_text(size = 7.0, colour = ARRG_COLS$ink_muted, hjust = 1),
      axis.title = element_text(size = 8.2, face = "bold", colour = ARRG_COLS$ink),
      axis.text = element_text(size = 7.3, colour = ARRG_COLS$ink_muted),
      axis.line = element_line(colour = "#BDC3C7", linewidth = 0.4),
      axis.ticks = element_line(colour = "#BDC3C7", linewidth = 0.35),
      panel.grid.major = element_line(colour = ARRG_COLS$grid, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background = element_rect(fill = "white", colour = NA),
      legend.title = element_text(size = 7.8, face = "bold", colour = ARRG_COLS$ink),
      legend.text = element_text(size = 7.3, colour = ARRG_COLS$ink),
      legend.key.size = unit(0.35, "cm"),
      legend.background = element_rect(fill = "white", colour = NA),
      strip.text = element_text(size = 8.0, face = "bold", colour = ARRG_COLS$ink),
      strip.background = element_rect(fill = "#F4F6F7", colour = "#D5DBDB", linewidth = 0.35),
      plot.margin = margin(5, 6, 5, 6)
    )
}

theme_arrg_void <- function(base_size = 8.5, base_family = "Helvetica") {
  theme_void(base_size = base_size, base_family = base_family) %+replace%
    theme(
      text = element_text(family = base_family, colour = ARRG_COLS$ink),
      plot.title = element_text(size = 9.5, face = "bold", colour = ARRG_COLS$ink,
                                hjust = 0, margin = margin(b = 3)),
      plot.subtitle = element_text(size = 7.8, colour = ARRG_COLS$ink_muted,
                                   hjust = 0, margin = margin(b = 5)),
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(4, 5, 4, 5)
    )
}

make_chevron_df <- function(xmin, xmax, ymid, height = 0.48, strand = 1, tip_frac = 0.14) {
  w <- xmax - xmin
  tip <- min(w * 0.32, max(12, w * tip_frac))
  hh <- height / 2
  if (strand >= 0) {
    data.frame(
      x = c(xmin, xmax - tip, xmax, xmax - tip, xmin),
      y = c(ymid - hh, ymid - hh, ymid, ymid + hh, ymid + hh)
    )
  } else {
    data.frame(
      x = c(xmin + tip, xmax, xmax, xmin + tip, xmin),
      y = c(ymid - hh, ymid - hh, ymid + hh, ymid + hh, ymid)
    )
  }
}

save_arrg_figure <- function(plot_obj, out_dir, stem, width_in = 7.09, height_in = 5.5,
                             caption_text = "", dpi = 300) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  svg_path <- file.path(out_dir, paste0(stem, ".svg"))
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  txt_path <- file.path(out_dir, paste0(stem, ".txt"))

  svglite::svglite(filename = svg_path, width = width_in, height = height_in,
                   bg = "white", standalone = TRUE)
  print(plot_obj)
  dev.off()

  rsvg_bin <- "/opt/homebrew/bin/rsvg-convert"
  if (!file.exists(rsvg_bin)) rsvg_bin <- Sys.which("rsvg-convert")
  if (nzchar(rsvg_bin) && file.exists(rsvg_bin)) {
    status_pdf <- system2(rsvg_bin, c("-f", "pdf", "-o", shQuote(pdf_path), shQuote(svg_path)))
    status_png <- system2(rsvg_bin, c("-f", "png", "-d", as.character(dpi), "-p", as.character(dpi),
                                      "-o", shQuote(png_path), shQuote(svg_path)))
    if (status_pdf != 0 || status_png != 0) {
      stop("rsvg-convert failed for ", svg_path)
    }
  } else {
    grDevices::cairo_pdf(filename = pdf_path, width = width_in, height = height_in)
    print(plot_obj)
    dev.off()
    grDevices::png(filename = png_path, width = width_in, height = height_in,
                   units = "in", res = dpi, type = "quartz")
    print(plot_obj)
    dev.off()
  }

  if (nzchar(caption_text)) {
    writeLines(caption_text, con = txt_path, useBytes = TRUE)
  }
  message("Exported figure suite to ", out_dir, "/", stem, ".{svg,pdf,png,txt}")
}
