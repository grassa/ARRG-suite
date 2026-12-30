#!/usr/bin/env Rscript
# Figure 6: Arrangement-Class Lumpable CTMC, Anti-Circularity Reliability Gate,
# and Read-Backed Dual-Decomposition Phasing (Sec. 2.6 & App. A-B)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggforce)
  library(ggrepel)
  library(patchwork)
})

source("/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config/theme_arrg.R")

data_dir <- file.path(ARRG_ROOT, "data", "fig06_arrgls")
out_dir  <- file.path(ARRG_ROOT, "iterations", "fig06_arrgls", "v1_r_arrgls")

# ------------------------------------------------------------------------------
# Load CSV inputs
# ------------------------------------------------------------------------------
q_tilde   <- read.csv(file.path(data_dir, "Q_tilde_24x24.csv"))
macro_df  <- read.csv(file.path(data_dir, "macro_matrices_3x3.csv"))
rib_df    <- read.csv(file.path(data_dir, "copying_ribbon.csv"))
gate_crv  <- read.csv(file.path(data_dir, "reliability_gate_curve.csv"))
gate_pts  <- read.csv(file.path(data_dir, "reliability_gate_points.csv"))
dd_trace  <- read.csv(file.path(data_dir, "dual_decomp_trace.csv"))

# ------------------------------------------------------------------------------
# Helper color maps (strictly faithful to palette.json)
# ------------------------------------------------------------------------------
map_qtilde_color <- function(vals) {
  out <- character(length(vals))
  neg <- vals < 0
  if (any(neg)) {
    t_neg <- pmin(1, pmax(0, (-vals[neg] - 0.08) / 0.11))
    ramp_neg <- colorRamp(c("#6C7A89", "#1C2833"))
    rgb_m <- ramp_neg(t_neg)
    out[neg] <- rgb(rgb_m[, 1], rgb_m[, 2], rgb_m[, 3], maxColorValue = 255)
  }
  if (any(!neg)) {
    t_pos <- pmin(1, pmax(0, vals[!neg] / 0.015))
    ramp_pos <- colorRamp(c("#FBFCFC", "#AED6F1", "#2E86C1", "#1B4F72"))
    rgb_m <- ramp_pos(t_pos)
    out[!neg] <- rgb(rgb_m[, 1], rgb_m[, 2], rgb_m[, 3], maxColorValue = 255)
  }
  out
}

map_macro_color <- function(vals, max_pos = 0.14) {
  out <- character(length(vals))
  neg <- vals < 0
  if (any(neg)) {
    t_neg <- pmin(1, pmax(0, (-vals[neg]) / 0.065))
    ramp_neg <- colorRamp(c("#D5D8DC", "#34495E"))
    rgb_m <- ramp_neg(t_neg)
    out[neg] <- rgb(rgb_m[, 1], rgb_m[, 2], rgb_m[, 3], maxColorValue = 255)
  }
  if (any(!neg)) {
    t_pos <- pmin(1, pmax(0, vals[!neg] / max_pos))
    ramp_pos <- colorRamp(c("#F8F9F9", "#A9DFBF", "#1B9E77"))
    rgb_m <- ramp_pos(t_pos)
    out[!neg] <- rgb(rgb_m[, 1], rgb_m[, 2], rgb_m[, 3], maxColorValue = 255)
  }
  out
}

# ------------------------------------------------------------------------------
# Panel A1: 24x24 Q_tilde collapsing via U, V^T into 3x3 Q_K and M_K
# ------------------------------------------------------------------------------
q_tilde$x <- q_tilde$col
q_tilde$y <- 25 - q_tilde$row
q_tilde$fill_hex <- map_qtilde_color(q_tilde$val)

cls_levels <- c("Std", "Inv", "Ins+")
cls_cols   <- c(Std = ARRG_COLS$standard, Inv = ARRG_COLS$inverted, "Ins+" = ARRG_COLS$insertion)

macro_df$from_idx <- match(macro_df$from_class, cls_levels)
macro_df$to_idx   <- match(macro_df$to_class, cls_levels)

# Wider macro cells (tile_sz = 4.2) so 6-char negative numbers fit with clean padding
tile_sz  <- 4.2
x0_macro <- 36.2
y_qk_top <- 25.0
y_mk_top <- 10.0

qk_df <- transform(
  macro_df,
  cx = x0_macro + (to_idx - 0.5) * tile_sz,
  cy = y_qk_top - (from_idx - 0.5) * tile_sz,
  fill_hex = map_macro_color(Q_K, max_pos = 0.06),
  txt_col = ifelse(Q_K < -0.03, "white", ARRG_COLS$ink),
  lbl = sprintf("%.3f", Q_K)
)

mk_df <- transform(
  macro_df,
  cx = x0_macro + (to_idx - 0.5) * tile_sz,
  cy = y_mk_top - (from_idx - 0.5) * tile_sz,
  fill_hex = map_macro_color(M_K, max_pos = 0.14),
  txt_col = ifelse(M_K > 0.085, "white", ARRG_COLS$ink),
  lbl = sprintf("%.3f", M_K)
)

# Class sidebar strips for 24x24 Q_tilde
cls_bars_x <- data.frame(
  xmin = c(0.5, 10.5, 18.5), xmax = c(10.5, 18.5, 24.5),
  ymin = 24.8, ymax = 26.0,
  cls  = c("Std", "Inv", "Ins+"),
  col  = c(ARRG_COLS$standard, ARRG_COLS$inverted, ARRG_COLS$insertion),
  lbl  = c("Std (10)", "Inv (8)", "Ins+ (6)")
)
cls_bars_y <- data.frame(
  xmin = -0.7, xmax = 0.3,
  ymin = c(14.5, 6.5, 0.5), ymax = c(24.5, 14.5, 6.5),
  col  = c(ARRG_COLS$standard, ARRG_COLS$inverted, ARRG_COLS$insertion)
)

macro_col_lbl <- data.frame(
  x = x0_macro + (1:3 - 0.5) * tile_sz,
  lbl = cls_levels,
  col = unname(cls_cols[cls_levels])
)
macro_row_lbl_q <- data.frame(
  y = y_qk_top - (1:3 - 0.5) * tile_sz,
  lbl = cls_levels,
  col = unname(cls_cols[cls_levels])
)
macro_row_lbl_m <- data.frame(
  y = y_mk_top - (1:3 - 0.5) * tile_sz,
  lbl = cls_levels,
  col = unname(cls_cols[cls_levels])
)

key_x <- seq(1.5, 13.5, length.out = 30)
key_vals <- seq(0, 0.015, length.out = 30)
key_df <- data.frame(
  xmin = key_x - (12 / 58), xmax = key_x + (12 / 58),
  ymin = -2.2, ymax = -1.2,
  fill_hex = map_qtilde_color(key_vals)
)

p_a1 <- ggplot() +
  # 24x24 Q_tilde tiles
  geom_tile(data = q_tilde, aes(x = x, y = y, fill = fill_hex),
            colour = "#EAEDED", linewidth = 0.12) +
  scale_fill_identity() +
  geom_rect(aes(xmin = 0.5, xmax = 24.5, ymin = 0.5, ymax = 24.5),
            fill = NA, colour = ARRG_COLS$ink, linewidth = 0.45) +
  geom_segment(aes(x = c(10.5, 18.5), xend = c(10.5, 18.5), y = 0.5, yend = 24.5),
               linetype = "dashed", colour = ARRG_COLS$ink, linewidth = 0.4) +
  geom_segment(aes(x = 0.5, xend = 24.5, y = c(14.5, 6.5), yend = c(14.5, 6.5)),
               linetype = "dashed", colour = ARRG_COLS$ink, linewidth = 0.4) +
  # Class strips
  geom_rect(data = cls_bars_x, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = col),
            colour = "white", linewidth = 0.3) +
  geom_text(data = cls_bars_x, aes(x = 0.5 * (xmin + xmax), y = 25.4, label = lbl),
            colour = "white", size = 1.95, fontface = "bold") +
  geom_rect(data = cls_bars_y, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = col),
            colour = "white", linewidth = 0.3) +
  # Title cleanly above class strip
  annotate("text", x = 12.5, y = 27.9,
           label = "Block Generator Q\u0303_t = -D + U\u03A9V\u1D40  (N = 24)",
           size = 2.45, fontface = "bold", colour = ARRG_COLS$ink) +
  # Color key below 24x24
  geom_rect(data = key_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill_hex)) +
  geom_rect(aes(xmin = 1.3, xmax = 13.7, ymin = -2.2, ymax = -1.2),
            fill = NA, colour = ARRG_COLS$ink_muted, linewidth = 0.25) +
  annotate("text", x = 1.3, y = -3.3, label = "0", size = 1.9, colour = ARRG_COLS$ink_muted) +
  annotate("text", x = 7.5, y = -3.3, label = "off-diag rate", size = 1.9, colour = ARRG_COLS$ink_muted) +
  annotate("text", x = 13.7, y = -3.3, label = "0.015", size = 1.9, colour = ARRG_COLS$ink_muted) +
  geom_rect(aes(xmin = 16.5, xmax = 17.9, ymin = -2.2, ymax = -1.2),
            fill = "#2C3E50", colour = ARRG_COLS$ink_muted, linewidth = 0.25) +
  annotate("text", x = 18.4, y = -1.7, label = "diag (-d_k)", hjust = 0,
           size = 1.9, colour = ARRG_COLS$ink_muted) +
  # Aggregation arrows & U, V^T badge cleanly in gap [25.0, 32.0]
  geom_segment(aes(x = 25.0, xend = 31.6, y = 16.5, yend = 19.3),
               arrow = arrow(length = unit(0.13, "cm"), type = "closed"),
               colour = ARRG_COLS$ink, linewidth = 0.5) +
  geom_segment(aes(x = 25.0, xend = 31.6, y = 9.0, yend = 4.6),
               arrow = arrow(length = unit(0.13, "cm"), type = "closed"),
               colour = ARRG_COLS$ink, linewidth = 0.5) +
  annotate("label", x = 28.4, y = 13.2, label = "U, V\u1D40\nN=24 \u2192 K=3",
           size = 1.85, fontface = "bold", colour = ARRG_COLS$ink,
           fill = "#F8F9F9", linewidth = 0.25, label.padding = unit(0.14, "lines")) +
  # Q_K (3x3)
  geom_tile(data = qk_df, aes(x = cx, y = cy, fill = fill_hex),
            width = tile_sz, height = tile_sz, colour = "white", linewidth = 0.45) +
  geom_text(data = qk_df, aes(x = cx, y = cy, label = lbl, colour = txt_col),
            size = 1.72, fontface = "bold") +
  scale_colour_identity() +
  geom_rect(aes(xmin = x0_macro, xmax = x0_macro + 3 * tile_sz,
                ymin = y_qk_top - 3 * tile_sz, ymax = y_qk_top),
            fill = NA, colour = ARRG_COLS$ink, linewidth = 0.45) +
  annotate("text", x = x0_macro + 1.5 * tile_sz, y = 27.6,
           label = "Q_K (3\u00D73 macro-gen.)", size = 2.25, fontface = "bold", colour = ARRG_COLS$ink) +
  geom_text(data = macro_col_lbl, aes(x = x, y = y_qk_top + 0.9, label = lbl, colour = col),
            size = 1.9, fontface = "bold") +
  geom_text(data = macro_row_lbl_q, aes(x = x0_macro - 0.5, y = y, label = lbl, colour = col),
            hjust = 1, size = 1.9, fontface = "bold") +
  # M_K (3x3)
  geom_tile(data = mk_df, aes(x = cx, y = cy, fill = fill_hex),
            width = tile_sz, height = tile_sz, colour = "white", linewidth = 0.45) +
  geom_text(data = mk_df, aes(x = cx, y = cy, label = lbl, colour = txt_col),
            size = 1.72, fontface = "bold") +
  geom_rect(aes(xmin = x0_macro, xmax = x0_macro + 3 * tile_sz,
                ymin = y_mk_top - 3 * tile_sz, ymax = y_mk_top),
            fill = NA, colour = ARRG_COLS$ink, linewidth = 0.45) +
  annotate("text", x = x0_macro + 1.5 * tile_sz, y = y_mk_top + 1.05,
           label = "M_K (jump kernel \u2265 0)", size = 2.25, fontface = "bold", colour = ARRG_COLS$ink) +
  geom_text(data = macro_row_lbl_m, aes(x = x0_macro - 0.5, y = y, label = lbl, colour = col),
            hjust = 1, size = 1.9, fontface = "bold") +
  coord_fixed(xlim = c(-1.1, x0_macro + 3 * tile_sz + 0.5), ylim = c(-4.0, 29.0), clip = "off") +
  theme_arrg_void() +
  theme(plot.margin = margin(2, 2, 2, 0))

# ------------------------------------------------------------------------------
# Panel A2: Lumpable Copying Posterior Ribbon across SEG_1..SEG_4
# ------------------------------------------------------------------------------
rib_df$arrangement_class <- factor(
  rib_df$arrangement_class,
  levels = c("SEG_ins+", "Standard", "Inverted")
)

seg_top <- data.frame(
  xmin = c(0, 150, 320, 480),
  xmax = c(150, 320, 480, 620),
  lbl  = c("SEG_1", "SEG_2 (Inv)", "SEG_3 (Inv)", "SEG_4"),
  fill = c(ARRG_COLS$standard_fill, ARRG_COLS$inverted_fill, ARRG_COLS$inverted_fill, ARRG_COLS$standard_fill),
  col  = c(ARRG_COLS$standard, ARRG_COLS$inverted, ARRG_COLS$inverted, ARRG_COLS$standard)
)

p_a2 <- ggplot(rib_df, aes(x = pos_kb, y = posterior_prob, fill = arrangement_class)) +
  geom_area(alpha = 0.88, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = c(150, 480), linetype = "dashed", colour = ARRG_COLS$ink, linewidth = 0.45) +
  geom_vline(xintercept = 320, linetype = "dotted", colour = ARRG_COLS$ink_muted, linewidth = 0.35) +
  geom_rect(data = seg_top, inherit.aes = FALSE,
            aes(xmin = xmin, xmax = xmax, ymin = 1.03, ymax = 1.13, fill = fill, colour = col),
            linewidth = 0.35, show.legend = FALSE) +
  geom_text(data = seg_top, inherit.aes = FALSE,
            aes(x = 0.5 * (xmin + xmax), y = 1.08, label = lbl, colour = col),
            size = 1.95, fontface = "bold", show.legend = FALSE) +
  scale_fill_manual(
    values = c(
      "Standard"  = ARRG_COLS$standard,
      "Inverted"  = ARRG_COLS$inverted,
      "SEG_ins+"  = ARRG_COLS$insertion,
      setNames(seg_top$fill, seg_top$fill)
    ),
    breaks = c("Inverted", "Standard", "SEG_ins+"),
    name = "Copying Class"
  ) +
  scale_colour_identity() +
  annotate("label", x = 315, y = 0.46,
           label = "Suppressed \u0394M_t(G_k, G_k')\nKaryotype = long-range tag",
           size = 2.05, fontface = "bold", colour = ARRG_COLS$ink,
           fill = alpha("white", 0.90), linewidth = 0.25, label.padding = unit(0.18, "lines")) +
  scale_x_continuous(breaks = c(0, 150, 320, 480, 620), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 620), ylim = c(0, 1.16), clip = "off") +
  labs(
    title = "Lumpable Copying Posterior (Alg. 4)",
    x = "Homology Axis Position (kb)",
    y = "Class Posterior"
  ) +
  theme_arrg(base_size = 8) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = -4, b = 0),
    legend.key.height = unit(0.28, "cm"),
    legend.key.width  = unit(0.32, "cm"),
    plot.title = element_text(size = 8.4, margin = margin(b = 2)),
    plot.margin = margin(2, 5, 2, 4)
  )

# ------------------------------------------------------------------------------
# Panel B1: Anti-Circularity Mask Schematic (Eq. 2.7)
# ------------------------------------------------------------------------------
hap_lbls <- c("h_1", "h_2", "h_i (target)", "h_4", "h_5")
site_lbls <- c("m-2", "m-1", "m*", "m+1", "m+2")
mask_grid <- expand.grid(row = 1:5, col = 1:5)
mask_grid$y <- 6 - mask_grid$row
mask_grid$x <- mask_grid$col
mask_grid$role <- with(mask_grid, ifelse(
  row == 3 & col == 3, "both_masked",
  ifelse(row == 3, "loo_masked",
    ifelse(col == 3, "emit_masked", "active"))
))
mask_grid$fill <- c(
  active      = ARRG_COLS$standard_fill,
  loo_masked  = ARRG_COLS$dirty_damage_fill,
  emit_masked = ARRG_COLS$amber_warn_fill,
  both_masked = ARRG_COLS$cached_fill
)[mask_grid$role]
mask_grid$border <- c(
  active      = ARRG_COLS$standard,
  loo_masked  = ARRG_COLS$dirty_damage,
  emit_masked = ARRG_COLS$amber_warn,
  both_masked = ARRG_COLS$ink
)[mask_grid$role]
mask_grid$sym <- c(
  active = "\u2713", loo_masked = "\u2717", emit_masked = "\u2205", both_masked = "\u2717"
)[mask_grid$role]

p_b1 <- ggplot(mask_grid) +
  geom_tile(aes(x = x, y = y, fill = fill, colour = border),
            width = 0.86, height = 0.82, linewidth = 0.45) +
  geom_text(aes(x = x, y = y, label = sym, colour = border),
            size = 2.5, fontface = "bold") +
  scale_fill_identity() +
  scale_colour_identity() +
  annotate("text", x = 0.42, y = 5:1, label = hap_lbls, hjust = 1,
           size = 2.05, fontface = c("plain", "plain", "bold", "plain", "plain"),
           colour = c(ARRG_COLS$ink, ARRG_COLS$ink, ARRG_COLS$dirty_damage, ARRG_COLS$ink, ARRG_COLS$ink)) +
  annotate("text", x = 1:5, y = 5.68, label = site_lbls,
           size = 2.05, fontface = c("plain", "plain", "bold", "plain", "plain"),
           colour = c(ARRG_COLS$ink, ARRG_COLS$ink, ARRG_COLS$amber_warn, ARRG_COLS$ink, ARRG_COLS$ink)) +
  annotate("label", x = 3.0, y = -0.15,
           label = "Eq. 2.7: P(D_{i,m*} | H_{-i}, D_{i,\\m*})  \u2014  Zero self-counting",
           size = 2.0, fontface = "bold", colour = ARRG_COLS$ink,
           fill = "#F8F9F9", linewidth = 0.25, label.padding = unit(0.18, "lines")) +
  annotate("text", x = 5.62, y = 3.0, label = "LOO mask\nH_{-i}", hjust = 0,
           size = 2.0, fontface = "bold", colour = ARRG_COLS$dirty_damage) +
  annotate("text", x = 5.62, y = 4.6, label = "Panel ref.\ncells", hjust = 0,
           size = 1.95, colour = ARRG_COLS$standard) +
  annotate("text", x = 5.62, y = 1.4, label = "Emission mask\nD_{i,\\m*}", hjust = 0,
           size = 2.0, fontface = "bold", colour = ARRG_COLS$amber_warn) +
  coord_cartesian(xlim = c(-1.0, 7.6), ylim = c(-0.7, 6.1), clip = "off") +
  labs(title = "Anti-Circularity Mask (Eq. 2.7)") +
  theme_arrg_void() +
  theme(
    plot.title = element_text(size = 8.4, face = "bold", margin = margin(b = 2)),
    plot.margin = margin(2, 2, 2, 2)
  )

# ------------------------------------------------------------------------------
# Panel B2: Smooth Reliability Gate Curve (Eq. 2.8)
# ------------------------------------------------------------------------------
gate_pts$pt_col <- c(
  ARRG_COLS$standard,
  ARRG_COLS$insertion,
  ARRG_COLS$inverted,
  ARRG_COLS$dirty_damage
)
gate_pts$short_lbl <- c(
  "In-panel low-cov WGS\n(\u03B1 = 0.95)",
  "Historic herbarium\n(\u03B1 = 0.78)",
  "Admixed target\n(\u03B1 = 0.40)",
  "Unsampled / contam.\noutlier (\u03B1 = 0.02 \u2192 \u03C0_flat)"
)

p_b2 <- ggplot() +
  annotate("rect", xmin = -4.5, xmax = 0.6, ymin = 0, ymax = 1.04,
           fill = ARRG_COLS$cached_fill, alpha = 0.55) +
  geom_vline(xintercept = 0.6, linetype = "dashed", colour = ARRG_COLS$ink_muted, linewidth = 0.45) +
  geom_line(data = gate_crv, aes(x = delta_gate, y = alpha),
            colour = ARRG_COLS$standard, linewidth = 0.95) +
  geom_point(data = gate_pts, aes(x = delta_gate, y = alpha, colour = pt_col),
             size = 2.5) +
  geom_label_repel(
    data = gate_pts,
    aes(x = delta_gate, y = alpha, label = short_lbl, colour = pt_col),
    size = 2.0, fontface = "bold", fill = alpha("white", 0.94),
    label.padding = unit(0.14, "lines"), label.size = 0.25,
    box.padding = unit(0.25, "lines"), point.padding = unit(0.22, "lines"),
    min.segment.length = 0, segment.size = 0.35, seed = 42,
    nudge_x = c(0.45, -2.35, 1.85, 1.35),
    nudge_y = c(-0.22, 0.02, -0.05, 0.17)
  ) +
  scale_colour_identity() +
  annotate("text", x = 0.46, y = 0.96, label = "\u03C4_gate = 0.6",
           hjust = 1, size = 2.05, fontface = "bold", colour = ARRG_COLS$ink_muted) +
  annotate("text", x = -4.3, y = 0.88,
           label = "Fallback zone\n(\u03B1_i \u2192 0: \u03C0_flat)",
           hjust = 0, size = 2.0, colour = ARRG_COLS$ink_muted, fontface = "italic") +
  scale_x_continuous(breaks = seq(-4, 5, by = 2), expand = c(0.02, 0)) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), expand = c(0.02, 0)) +
  coord_cartesian(xlim = c(-4.5, 5.5), ylim = c(0, 1.06)) +
  labs(
    title = "Smooth Reliability Gate (Eq. 2.8)",
    x = "Standardized Predictive Fit \u0394_gate(i)",
    y = "Shrinkage Weight \u03B1_i"
  ) +
  theme_arrg(base_size = 8) +
  theme(
    plot.title = element_text(size = 8.4, margin = margin(b = 2)),
    plot.margin = margin(2, 5, 2, 4)
  )

# ------------------------------------------------------------------------------
# Panel C1: Read-Backed Dual Decomposition Schematic (App. B)
# ------------------------------------------------------------------------------
viterbi_nodes <- data.frame(x = c(1.6, 3.0, 4.4, 5.8), y = 4.65,
                            lbl = c("z_1", "z_2", "z_3", "z_4"))
phase_nodes   <- data.frame(x = c(1.6, 3.0, 4.4, 5.8), y = 1.35,
                            lbl = c("p_1", "p_2", "p_3", "p_4"))

p_c1 <- ggplot() +
  annotate("rect", xmin = 0.6, xmax = 6.8, ymin = 3.85, ymax = 5.65,
           fill = ARRG_COLS$standard_fill, colour = ARRG_COLS$standard, linewidth = 0.55) +
  annotate("text", x = 3.7, y = 5.36,
           label = "Subproblem 1: Exact Diploid Viterbi Chain",
           size = 2.25, fontface = "bold", colour = ARRG_COLS$standard) +
  geom_segment(aes(x = c(1.6, 3.0, 4.4), xend = c(3.0, 4.4, 5.8), y = 4.65, yend = 4.65),
               colour = ARRG_COLS$standard, linewidth = 0.7) +
  annotate("text", x = c(2.3, 3.7, 5.1), y = 4.22,
           label = c("\u03C8_12", "\u03C8_23", "\u03C8_34"),
           size = 2.0, colour = ARRG_COLS$ink) +
  geom_point(data = viterbi_nodes, aes(x = x, y = y),
             size = 5.0, shape = 21, fill = "white", colour = ARRG_COLS$standard, stroke = 0.8) +
  geom_text(data = viterbi_nodes, aes(x = x, y = y, label = lbl),
            size = 2.0, fontface = "bold", colour = ARRG_COLS$ink) +
  annotate("rect", xmin = 0.6, xmax = 6.8, ymin = 0.45, ymax = 2.25,
           fill = ARRG_COLS$insertion_fill, colour = ARRG_COLS$insertion, linewidth = 0.55) +
  annotate("text", x = 3.7, y = 0.72,
           label = "Subproblem 2: Long-Read + Hi-C Phase Graph",
           size = 2.25, fontface = "bold", colour = ARRG_COLS$insertion) +
  geom_segment(aes(x = c(1.6, 3.0, 4.4), xend = c(3.0, 4.4, 5.8), y = 1.35, yend = 1.35),
               colour = ARRG_COLS$insertion, linewidth = 0.65) +
  geom_curve(aes(x = 1.6, y = 1.55, xend = 4.4, yend = 1.55), curvature = -0.25,
             colour = ARRG_COLS$insertion, linewidth = 0.55, linetype = "solid") +
  geom_curve(aes(x = 3.0, y = 1.55, xend = 5.8, yend = 1.55), curvature = -0.25,
             colour = ARRG_COLS$accent_purple, linewidth = 0.55, linetype = "dashed") +
  geom_point(data = phase_nodes, aes(x = x, y = y),
             size = 5.0, shape = 21, fill = "white", colour = ARRG_COLS$insertion, stroke = 0.8) +
  geom_text(data = phase_nodes, aes(x = x, y = y, label = lbl),
            size = 2.0, fontface = "bold", colour = ARRG_COLS$ink) +
  geom_segment(aes(x = viterbi_nodes$x, xend = phase_nodes$x, y = 3.80, yend = 2.30),
               arrow = arrow(ends = "both", length = unit(0.11, "cm"), type = "closed"),
               colour = ARRG_COLS$inverted, linewidth = 0.55, linetype = "dashed") +
  annotate("label", x = 3.7, y = 3.05,
           label = "Lagrange multipliers \u03BB_t^(r+1) \u2190 \u03BB_t^(r) + \u03B7_r (z_t \u2212 p_t)",
           size = 2.0, fontface = "bold", colour = ARRG_COLS$inverted,
           fill = ARRG_COLS$inverted_fill, linewidth = 0.25, label.padding = unit(0.18, "lines")) +
  coord_cartesian(xlim = c(0.4, 7.0), ylim = c(0.3, 5.85), clip = "off") +
  labs(title = "Read-Backed Dual Decomposition (App. B)") +
  theme_arrg_void() +
  theme(
    plot.title = element_text(size = 8.4, face = "bold", margin = margin(b = 2)),
    plot.margin = margin(2, 2, 2, 2)
  )

# ------------------------------------------------------------------------------
# Panel C2: Dual Decomposition Exact Convergence Trace
# ------------------------------------------------------------------------------
dd_long <- rbind(
  data.frame(iter = dd_trace$iter, val = dd_trace$L_dual_best,   series = "Dual upper bound L(\u03BB^(r))"),
  data.frame(iter = dd_trace$iter, val = dd_trace$P_primal_best, series = "Primal lower bound P^(r)")
)
dd_long$series <- factor(dd_long$series,
                         levels = c("Dual upper bound L(\u03BB^(r))", "Primal lower bound P^(r)"))

cert_pt <- dd_trace[dd_trace$iter == 15, ]

p_c2 <- ggplot() +
  geom_ribbon(data = dd_trace,
              aes(x = iter, ymin = P_primal_best, ymax = L_dual_best),
              fill = ARRG_COLS$inverted_fill, alpha = 0.65) +
  geom_line(data = dd_trace, aes(x = iter, y = L_dual_curr),
            colour = ARRG_COLS$standard, linewidth = 0.4, linetype = "dotted", alpha = 0.7) +
  geom_line(data = dd_long, aes(x = iter, y = val, colour = series), linewidth = 0.9) +
  geom_point(data = dd_long, aes(x = iter, y = val, colour = series), size = 1.4) +
  geom_segment(aes(x = 15, xend = 15, y = -163, yend = -142.8),
               linetype = "dashed", colour = ARRG_COLS$insertion, linewidth = 0.45) +
  geom_point(data = cert_pt, aes(x = iter, y = L_dual_best),
             shape = 23, size = 3.2, fill = ARRG_COLS$insertion, colour = ARRG_COLS$ink, stroke = 0.7) +
  annotate("label", x = 14.5, y = -134.8,
           label = "Exact certificate\ngap = 0 (iter 15,\nobj = \u2212142.80)",
           hjust = 0.5, size = 2.0, fontface = "bold", colour = ARRG_COLS$insertion,
           fill = alpha("white", 0.92), linewidth = 0.25, label.padding = unit(0.16, "lines")) +
  annotate("text", x = 4.2, y = -144.8,
           label = "Duality gap", size = 2.05, fontface = "italic", colour = ARRG_COLS$inverted) +
  scale_colour_manual(
    values = c(
      "Dual upper bound L(\u03BB^(r))" = ARRG_COLS$standard,
      "Primal lower bound P^(r)"       = ARRG_COLS$inverted
    ),
    name = NULL
  ) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 18), expand = c(0.02, 0)) +
  scale_y_continuous(breaks = seq(-160, -130, by = 10)) +
  coord_cartesian(xlim = c(1, 18.4), ylim = c(-163, -127)) +
  labs(
    title = "Dual-Primal Convergence Certificate",
    x = "Subgradient Iteration r",
    y = "Log-Posterior Objective"
  ) +
  theme_arrg(base_size = 8) +
  theme(
    legend.position = c(0.50, 0.22),
    legend.background = element_rect(fill = alpha("white", 0.90), colour = "#D5DBDB", linewidth = 0.25),
    legend.key.height = unit(0.26, "cm"),
    legend.margin = margin(2, 4, 2, 4),
    plot.title = element_text(size = 8.4, margin = margin(b = 2)),
    plot.margin = margin(2, 5, 2, 4)
  )

# ------------------------------------------------------------------------------
# Assemble 3-row composite figure with patchwork
# ------------------------------------------------------------------------------
row_a <- (p_a1 | p_a2) + plot_layout(widths = c(1.38, 1.0))
row_b <- (p_b1 | p_b2) + plot_layout(widths = c(0.92, 1.15))
row_c <- (p_c1 | p_c2) + plot_layout(widths = c(0.92, 1.15))

fig6 <- (row_a / row_b / row_c) +
  plot_layout(heights = c(1.32, 1.0, 0.98)) +
  plot_annotation(
    tag_levels = list(c("A", "", "B", "", "C", "")),
    title = "Figure 6: Arrangement-Class Lumpable CTMC, Reliability Gate & Dual-Decomposition Phasing",
    subtitle = "Methodological schematic & exact numerical verification (Sec. 2.6, Eq. 2.7\u20132.8 & App. A\u2013B)",
    theme = theme(
      plot.title = element_text(family = "Helvetica", size = 9.5, face = "bold",
                                colour = ARRG_COLS$ink, margin = margin(b = 2)),
      plot.subtitle = element_text(family = "Helvetica", size = 7.6,
                                   colour = ARRG_COLS$ink_muted, margin = margin(b = 4)),
      plot.tag = element_text(family = "Helvetica", size = 11.0, face = "bold",
                              colour = ARRG_COLS$ink)
    )
  )

caption_txt <- paste(
  "Figure 6 (Methodological Schematic and Exact Numerical Verification; Section 2.6, Equations 2.7-2.8, and Appendices A-B).",
  "Structure-aware haplotype copying, anti-circularity safeguards, and certified diploid phasing in the",
  "Ancestral Recombination and Rearrangement Graph (ARRG) Li-Stephens haplotype-copying module (arrg-ls).",
  "Panel A: Arrangement-class lumpable continuous-time Markov chain (CTMC) transition kernel (left) and copying posterior (right).",
  "Because structural compatibility across a homology-axis interval depends on reference haplotype pairs (G_k, G_{k'})",
  "solely through K = 3 local arrangement classes—Standard (Std, n = 10), Inverted (Inv, n = 8), and insertion-carrying",
  "(SEG_ins+, n = 6)—the N = 24 block-structured generator Q_tilde_t = -D + U Omega V^T is exactly lumpable.",
  "Its matrix exponential decomposes into diagonal within-state retention e^{-d_a} plus a K x K macro-generator Q_K",
  "and nonnegative jump kernel M_K >= 0, collapsing per-interval forward-backward complexity from dense O(N^3) to O(K^3 + KN).",
  "On short intervals where class exit rates are small (d_a << 1), both P_K(a, a) and e^{-d_a} approach 1,",
  "so direct subtraction exp(Q_K) - exp(-D_K) (with diagonal exit-rate matrix D_K) suffers catastrophic floating-point cancellation;",
  "pairing uniformization with nonnegative semigroup scaling-and-squaring computes M_K strictly via additions and multiplications",
  "of nonnegative terms. Driving Algorithm 4 across homologous segments SEG_1 through SEG_4 over 0-620 kilobases (kb)",
  "suppresses cross-class switching Delta M_t(G_k, G_{k'}) inside the [150, 480] kb inversion span,",
  "turning karyotype into a long-range haplotype tag (right).",
  "Panel B: Anti-circularity safeguards preventing confirmation bias. Conditioning target haplotype h_i at marker m*",
  "on a leave-one-individual-out (LOO) panel H_{-i} and emission-exclusive data D_{i,\\m*} excluding m* (Equation 2.7, left)",
  "guarantees zero marker self-counting. A smooth sigmoid reliability gate alpha_i in [0, 1] (Equation 2.8, right)",
  "maps standardized cross-fitted predictive fit Delta_gate(i) around threshold tau_gate = 0.6 to mix the copying prior",
  "with an uninformative flat prior (pi_flat): in-panel low-coverage whole-genome sequencing (WGS; alpha = 0.95) and",
  "historic herbarium (alpha = 0.78) samples retain panel support, whereas admixed (alpha = 0.40) and unsampled or",
  "contaminated outliers (alpha = 0.02) fall back smoothly toward pi_flat.",
  "Panel C: Read-backed diploid phasing via Lagrangian dual decomposition (Appendix B). Lagrange multipliers lambda_t^(r)",
  "couple Subproblem 1—an exact diploid Viterbi chain on the hidden Markov model (HMM) with adjacent allele-masked",
  "cis/trans factors psi_{t,t+1}—and Subproblem 2, a panel-independent long-read plus high-throughput chromosome",
  "conformation capture (Hi-C) phase graph (left). Polyak subgradient updates tighten the dual upper bound L(lambda^(r))",
  "and primal lower bound P^(r) until they meet at gap = 0 (iteration 15, objective = -142.80),",
  "certifying exact global maximum a posteriori (MAP) phasing (right)."
)

save_arrg_figure(
  plot_obj = fig6,
  out_dir  = out_dir,
  stem     = "fig06_arrgls",
  width_in = 7.09,
  height_in = 7.45,
  caption_text = caption_txt,
  dpi = 300
)
