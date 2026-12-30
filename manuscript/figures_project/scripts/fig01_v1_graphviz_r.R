#!/usr/bin/env Rscript
# Figure 1 v1 - Panel A: Conceptual Contrast (Conventional Linear ARG vs. Two-Layer ARRG)
# Outputs intermediate/fig01/panel_a.svg

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggforce)
  library(jsonlite)
})

source("/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config/theme_arrg.R")

meta <- jsonlite::fromJSON(file.path(ARRG_ROOT, "data/fig01_concept/fig01_meta.json"))
segs <- meta$toy_segments

out_svg <- file.path(ARRG_ROOT, "intermediate/fig01/panel_a.svg")
dir.create(dirname(out_svg), recursive = TRUE, showWarnings = FALSE)

make_chev <- function(x0, x1, ymid, h = 4.4, strand = 1, tip = 2.1) {
  hh <- h / 2
  tip <- min(tip, (x1 - x0) * 0.35)
  if (strand >= 0) {
    data.frame(
      x = c(x0, x1 - tip, x1, x1 - tip, x0),
      y = c(ymid - hh, ymid - hh, ymid, ymid + hh, ymid + hh)
    )
  } else {
    data.frame(
      x = c(x0 + tip, x1, x1, x0 + tip, x0),
      y = c(ymid - hh, ymid - hh, ymid + hh, ymid + hh, ymid)
    )
  }
}

p <- ggplot() +
  coord_fixed(xlim = c(0, 200), ylim = c(0, 100), expand = FALSE, clip = "off") +
  theme_arrg_void(base_size = 8.5) +
  theme(plot.margin = margin(1, 1, 1, 1))

# ---------------- Background boxes for Left & Right subpanels ----------------
p <- p +
  annotate("rect", xmin = 1.5, xmax = 94.5, ymin = 2, ymax = 97.5,
           fill = "#FBFCFC", colour = "#D5DBDB", linewidth = 0.5) +
  annotate("rect", xmin = 103.5, xmax = 198.5, ymin = 2, ymax = 97.5,
           fill = "#F8FBFD", colour = "#AED6F1", linewidth = 0.6) +
  annotate("text", x = 48, y = 93.8, label = "Conventional Linear-Reference ARG",
           fontface = "bold", size = 3.1, colour = ARRG_COLS$ink) +
  annotate("text", x = 48, y = 89.4, label = "Single collinear reference forces missing data & broken trees",
           size = 2.3, colour = ARRG_COLS$ink_muted) +
  annotate("text", x = 151, y = 93.8, label = "Two-Layer ARRG (Sequence Ancestry + Architecture)",
           fontface = "bold", size = 3.1, colour = ARRG_COLS$standard) +
  annotate("text", x = 151, y = 89.4, label = "Coupled layers joined by stable homologous segment UIDs",
           size = 2.3, colour = ARRG_COLS$ink_muted)

# Center transition arrow
p <- p +
  annotate("segment", x = 95.8, xend = 102.2, y = 51, yend = 51,
           arrow = arrow(length = unit(0.14, "cm"), type = "closed"),
           colour = ARRG_COLS$standard, linewidth = 0.9)

# ==============================================================================
# LEFT: Conventional Linear-Reference ARG (x in [5, 92])
# ==============================================================================
# Linear reference axis bar at y = 26.0, label cleanly above at y = 34.5
p <- p +
  annotate("segment", x = 5.5, xend = 77.5, y = 26.2, yend = 26.2, colour = ARRG_COLS$ink, linewidth = 0.6) +
  annotate("text", x = 41.5, y = 34.8, label = "Linear Reference Coordinate Axis",
           size = 2.25, fontface = "bold", colour = ARRG_COLS$ink) +
  # Unplaced insertion zone
  annotate("rect", xmin = 79.0, xmax = 92.8, ymin = 25.5, ymax = 32.5,
           fill = ARRG_COLS$dirty_damage_fill, colour = ARRG_COLS$dirty_damage,
           linetype = "dashed", linewidth = 0.45) +
  annotate("text", x = 85.9, y = 29.0, label = "SEG_ins\n(unplaced)",
           size = 1.85, colour = ARRG_COLS$dirty_damage, fontface = "bold", lineheight = 0.9)

# Reference segment blocks on linear axis (y in [27.0, 32.2])
lin_segs <- data.frame(
  id = c("SEG_1", "SEG_2", "SEG_3"),
  x0 = c(5.5, 29.8, 54.1),
  x1 = c(28.8, 53.1, 77.5),
  fill = c(ARRG_COLS$standard_fill, ARRG_COLS$inverted_fill, ARRG_COLS$inverted_fill),
  col = c(ARRG_COLS$standard, ARRG_COLS$inverted, ARRG_COLS$inverted)
)
for (i in seq_len(nrow(lin_segs))) {
  p <- p +
    annotate("rect", xmin = lin_segs$x0[i], xmax = lin_segs$x1[i], ymin = 27.0, ymax = 32.2,
             fill = lin_segs$fill[i], colour = lin_segs$col[i], linewidth = 0.5) +
    annotate("text", x = (lin_segs$x0[i] + lin_segs$x1[i]) / 2, y = 29.6,
             label = lin_segs$id[i], size = 2.25, fontface = "bold", colour = lin_segs$col[i])
}

# Conflicted inverted read/haplotype alignment below linear axis (crossing X in clean gap y in [16.5, 25.5])
p <- p +
  annotate("rect", xmin = 29.8, xmax = 77.5, ymin = 5.5, ymax = 16.0,
           fill = "#FDF2F2", colour = ARRG_COLS$dirty_damage, linewidth = 0.45, linetype = "dotted") +
  annotate("text", x = 53.6, y = 12.6, label = "Inverted karyotype (SEG_3- <-> SEG_2-)",
           size = 2.1, fontface = "bold", colour = ARRG_COLS$dirty_damage) +
  annotate("text", x = 53.6, y = 8.4, label = "Collinearity broken -> clipped / discordant split",
           size = 1.95, colour = ARRG_COLS$ink_muted) +
  annotate("segment", x = 41.5, xend = 65.8, y = 25.5, yend = 16.3,
           colour = ARRG_COLS$dirty_damage, linewidth = 0.65, linetype = "dashed") +
  annotate("segment", x = 65.8, xend = 41.5, y = 25.5, yend = 16.3,
           colour = ARRG_COLS$dirty_damage, linewidth = 0.65, linetype = "dashed")

# Distorted / broken trees above linear axis (y in [43, 83])
p <- p +
  annotate("segment", x = c(9, 14, 11.5, 20, 25, 22.5, 11.5, 22.5, 17),
           xend = c(11.5, 11.5, 17, 22.5, 22.5, 17, 11.5, 22.5, 17),
           y = c(43, 43, 56, 43, 43, 56, 56, 56, 70),
           yend = c(56, 56, 70, 56, 56, 70, 56, 56, 77),
           colour = ARRG_COLS$standard, linewidth = 0.55) +
  annotate("point", x = c(9, 14, 20, 25), y = rep(43, 4),
           colour = ARRG_COLS$standard, size = 1.4) +
  annotate("text", x = 17, y = 81.5, label = "Local tree\n(colinear)", size = 2.0,
           colour = ARRG_COLS$standard, lineheight = 0.9)

# Distorted tree over SEG_2 + SEG_3
p <- p +
  annotate("segment", x = c(34, 42, 51, 61, 71, 38, 66, 52),
           xend = c(38, 38, 52, 66, 66, 52, 52, 52),
           y = c(43, 43, 43, 43, 43, 55, 58, 72),
           yend = c(55, 55, 72, 58, 58, 72, 72, 77),
           colour = ARRG_COLS$dirty_damage, linewidth = 0.55, linetype = "dashed") +
  annotate("point", x = c(34, 42, 51, 61, 71), y = rep(43, 5),
           colour = ARRG_COLS$dirty_damage, shape = 4, size = 1.8, stroke = 0.8) +
  annotate("text", x = 53.5, y = 81.8, label = "Artifactual breakpoints &\ncoordinate collision",
           size = 2.0, colour = ARRG_COLS$dirty_damage, fontface = "bold", lineheight = 0.9)

# Missing-data branch over SEG_ins
p <- p +
  annotate("segment", x = c(83, 89, 86), xend = c(86, 86, 86),
           y = c(43, 43, 58), yend = c(58, 58, 72),
           colour = ARRG_COLS$cached_neutral, linewidth = 0.55, linetype = "dotted") +
  annotate("text", x = 86, y = 43, label = "?", size = 3.2, fontface = "bold", colour = ARRG_COLS$dirty_damage) +
  annotate("text", x = 86, y = 78.5, label = "Missing\ndata", size = 1.95,
           colour = ARRG_COLS$ink_muted, lineheight = 0.9)

p <- p +
  annotate("segment", x = c(17, 41.5, 65.8, 86), xend = c(17, 41.5, 65.8, 86),
           y = rep(36.8, 4), yend = rep(41.5, 4),
           colour = ARRG_COLS$cached_light, linewidth = 0.35, linetype = "dotted")


# ==============================================================================
# RIGHT: Two-Layer ARRG (x in [106, 196])
# Layer 1 (trees): y in [57.5, 85.5]
# Middle Homology Axis + stable_uid: y in [41.5, 55.5]
# Layer 2 (architecture): y in [4.5, 37.5]
# ==============================================================================
p <- p +
  annotate("rect", xmin = 105.5, xmax = 196.5, ymin = 57.0, ymax = 85.8,
           fill = "#FFFFFF", colour = "#D6EAF8", linewidth = 0.45) +
  annotate("text", x = 107.0, y = 83.6, label = "Layer 1: Sequence Ancestry (tskit local trees)",
           hjust = 0, size = 2.3, fontface = "bold", colour = ARRG_COLS$standard) +
  annotate("rect", xmin = 105.5, xmax = 196.5, ymin = 4.2, ymax = 36.2,
           fill = "#FFFFFF", colour = "#E5E8E8", linewidth = 0.45) +
  annotate("text", x = 107.0, y = 34.0, label = "Layer 2: Genome Architecture (oriented segments & adjacencies)",
           hjust = 0, size = 2.25, fontface = "bold", colour = ARRG_COLS$ink)

map_x <- function(v) 108 + v * 0.86

seg_df <- data.frame(
  id = segs$id,
  uid = segs$uid,
  x0 = map_x(segs$left) + 0.6,
  x1 = map_x(segs$right) - 0.6,
  fill = c(ARRG_COLS$standard_fill, ARRG_COLS$inverted_fill, ARRG_COLS$inverted_fill, ARRG_COLS$insertion_fill),
  col = c(ARRG_COLS$standard, ARRG_COLS$inverted, ARRG_COLS$inverted, ARRG_COLS$insertion)
)

# Homology axis bar at y = 48.0, label cleanly at y = 41.2 (with white pill behind it or anchors routed cleanly)
p <- p +
  annotate("segment", x = 107.5, xend = 194.5, y = 48.0, yend = 48.0,
           colour = ARRG_COLS$ink, linewidth = 0.55)

for (i in seq_len(nrow(seg_df))) {
  xm <- (seg_df$x0[i] + seg_df$x1[i]) / 2
  p <- p +
    # Vertical dashed anchors from Layer 1 -> Axis -> Layer 2 (stopping before Layer 2 title text, or using alpha/pill)
    annotate("segment", x = xm, xend = xm, y = 50.5, yend = 57.2,
             colour = seg_df$col[i], linetype = "dashed", linewidth = 0.42) +
    annotate("segment", x = xm, xend = xm, y = 45.5, yend = 36.2,
             colour = seg_df$col[i], linetype = "dashed", linewidth = 0.42) +
    annotate("rect", xmin = seg_df$x0[i], xmax = seg_df$x1[i], ymin = 45.6, ymax = 50.4,
             fill = seg_df$fill[i], colour = seg_df$col[i], linewidth = 0.55) +
    annotate("text", x = xm, y = 48.0, label = seg_df$id[i],
             size = 2.1, fontface = "bold", colour = seg_df$col[i]) +
    annotate("label", x = xm, y = 53.0, label = seg_df$uid[i],
             size = 1.65, colour = seg_df$col[i], fontface = "italic",
             fill = "#F8FBFD", linewidth = 0, label.padding = unit(0.08, "lines"))
}

# Put Homology Axis banner in a clean pill box centered on y = 40.6 so it covers dashed lines cleanly
p <- p +
  annotate("label", x = 151, y = 40.8,
           label = "Split-Only Homology Axis (stable_uid anchors)",
           size = 2.05, fontface = "bold", colour = ARRG_COLS$ink_muted,
           fill = "#F8FBFD", linewidth = 0, label.padding = unit(0.14, "lines"))

# --- Layer 1: Three local trees (y in [58.5, 80.5]) ---
# Tree A: SEG_1
p <- p +
  annotate("segment",
           x = c(110.5, 115.5, 113.0, 121.0, 126.0, 123.5, 113.0, 123.5, 118.25),
           xend = c(113.0, 113.0, 118.25, 123.5, 123.5, 118.25, 113.0, 123.5, 118.25),
           y = c(59.0, 59.0, 65.5, 59.0, 59.0, 65.5, 65.5, 65.5, 73.5),
           yend = c(65.5, 65.5, 73.5, 65.5, 65.5, 73.5, 65.5, 65.5, 77.0),
           colour = ARRG_COLS$standard, linewidth = 0.55) +
  annotate("point", x = c(110.5, 121.0), y = c(59.0, 59.0), colour = ARRG_COLS$standard, size = 1.35) +
  annotate("point", x = c(115.5, 126.0), y = c(59.0, 59.0), colour = ARRG_COLS$inverted, size = 1.35) +
  annotate("text", x = 118.25, y = 79.3, label = "T1 (colinear)", size = 1.85, colour = ARRG_COLS$standard)

# Tree B: SEG_2 + SEG_3
p <- p +
  annotate("segment",
           x = c(136, 143, 139.5, 139.5),
           xend = c(139.5, 139.5, 152, 139.5),
           y = c(59.0, 59.0, 66.0, 66.0),
           yend = c(66.0, 66.0, 75.5, 66.0),
           colour = ARRG_COLS$standard, linewidth = 0.6) +
  annotate("segment",
           x = c(160, 167, 163.5),
           xend = c(163.5, 163.5, 152),
           y = c(59.0, 59.0, 66.0),
           yend = c(66.0, 66.0, 75.5),
           colour = ARRG_COLS$inverted, linewidth = 0.65) +
  annotate("segment", x = 152, xend = 152, y = 75.5, yend = 78.0,
           colour = ARRG_COLS$ink, linewidth = 0.6) +
  annotate("point", x = c(136, 143), y = c(59.0, 59.0), colour = ARRG_COLS$standard, size = 1.35) +
  annotate("point", x = c(160, 167), y = c(59.0, 59.0), colour = ARRG_COLS$inverted, size = 1.35) +
  annotate("point", x = 157.8, y = 70.7, shape = 8, size = 2.5, stroke = 0.9, colour = ARRG_COLS$dirty_damage) +
  annotate("text", x = 161.0, y = 78.6, label = "Inv. event on branch", size = 1.9,
           fontface = "bold", colour = ARRG_COLS$dirty_damage)

# Tree C: SEG_ins
p <- p +
  annotate("segment",
           x = c(180.5, 189.0, 184.75),
           xend = c(184.75, 184.75, 184.75),
           y = c(59.0, 59.0, 68.5),
           yend = c(68.5, 68.5, 74.5),
           colour = ARRG_COLS$insertion, linewidth = 0.6) +
  annotate("point", x = c(180.5, 189.0), y = c(59.0, 59.0), colour = ARRG_COLS$insertion, size = 1.45) +
  annotate("point", x = c(177.2, 192.5), y = c(59.0, 59.0), colour = ARRG_COLS$cached_light, shape = 1, size = 1.25) +
  annotate("text", x = 185.0, y = 77.5, label = "T_ins (Z=1)", size = 1.9,
           fontface = "bold", colour = ARRG_COLS$insertion)

# --- Layer 2: Genome Architecture ---
p <- p +
  annotate("text", x = 107.0, y = 26.2, label = "Std:", hjust = 0, size = 2.1,
           fontface = "bold", colour = ARRG_COLS$standard)

std_chevs <- list(
  list(x0 = 116, x1 = 136, lbl = "SEG_1+", strand = 1, fill = ARRG_COLS$standard_fill, col = ARRG_COLS$standard),
  list(x0 = 138, x1 = 158, lbl = "SEG_2+", strand = 1, fill = ARRG_COLS$standard_fill, col = ARRG_COLS$standard),
  list(x0 = 160, x1 = 180, lbl = "SEG_3+", strand = 1, fill = ARRG_COLS$standard_fill, col = ARRG_COLS$standard)
)
for (ch in std_chevs) {
  df_c <- make_chev(ch$x0, ch$x1, ymid = 26.2, h = 4.4, strand = ch$strand, tip = 2.0)
  p <- p +
    geom_polygon(data = df_c, aes(x = x, y = y), fill = ch$fill, colour = ch$col, linewidth = 0.55) +
    annotate("text", x = (ch$x0 + ch$x1) / 2, y = 26.2, label = ch$lbl,
             size = 1.95, fontface = "bold", colour = ch$col)
}
p <- p +
  annotate("segment", x = 136, xend = 138, y = 26.2, yend = 26.2, colour = ARRG_COLS$ink, linewidth = 0.6) +
  annotate("segment", x = 158, xend = 160, y = 26.2, yend = 26.2, colour = ARRG_COLS$ink, linewidth = 0.6)

# Track 2 (y = 11.5): Inverted + Insertion Karyotype
p <- p +
  annotate("text", x = 107.0, y = 11.5, label = "Inv+Ins:", hjust = 0, size = 2.1,
           fontface = "bold", colour = ARRG_COLS$inverted)

inv_chevs <- list(
  list(x0 = 116, x1 = 134, lbl = "SEG_1+", strand = 1, fill = ARRG_COLS$standard_fill, col = ARRG_COLS$standard),
  list(x0 = 136, x1 = 155, lbl = "SEG_3-", strand = -1, fill = ARRG_COLS$inverted_fill, col = ARRG_COLS$inverted),
  list(x0 = 157, x1 = 176, lbl = "SEG_2-", strand = -1, fill = ARRG_COLS$inverted_fill, col = ARRG_COLS$inverted),
  list(x0 = 178, x1 = 195, lbl = "SEG_ins+", strand = 1, fill = ARRG_COLS$insertion_fill, col = ARRG_COLS$insertion)
)
for (ch in inv_chevs) {
  df_c <- make_chev(ch$x0, ch$x1, ymid = 11.5, h = 4.4, strand = ch$strand, tip = 2.0)
  p <- p +
    geom_polygon(data = df_c, aes(x = x, y = y), fill = ch$fill, colour = ch$col, linewidth = 0.55) +
    annotate("text", x = (ch$x0 + ch$x1) / 2, y = 11.5, label = ch$lbl,
             size = 1.9, fontface = "bold", colour = ch$col)
}

p <- p +
  geom_curve(aes(x = 134, y = 13.7, xend = 155, yend = 13.7),
             curvature = -0.35, colour = ARRG_COLS$inverted, linewidth = 0.55) +
  annotate("text", x = 144.5, y = 18.8, label = "tail-tail adj.", size = 1.85,
           colour = ARRG_COLS$inverted, fontface = "italic") +
  annotate("segment", x = 155, xend = 157, y = 11.5, yend = 11.5, colour = ARRG_COLS$ink, linewidth = 0.55) +
  annotate("segment", x = 176, xend = 178, y = 11.5, yend = 11.5, colour = ARRG_COLS$insertion, linewidth = 0.65) +
  annotate("text", x = 165, y = 6.5, label = "Breakpoint-resolved head/tail adjacencies",
           size = 1.85, colour = ARRG_COLS$ink_muted)

svglite::svglite(filename = out_svg, width = 174 / 25.4, height = 87 / 25.4,
                 bg = "white", standalone = TRUE)
print(p)
dev.off()
message("Wrote Panel A SVG: ", out_svg)
