#!/usr/bin/env Rscript
# Figure 2 v2: Unified Pure R (ggplot2 + ggforce + patchwork)
# Renders both Panel A (cDBG Tier Routing & MPHF Fast Path) and
# Panel B (Lazy k-Escalation + Two-Stage CELF Selection) in unified R geometry.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggforce)
  library(patchwork)
  library(jsonlite)
})

source("/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config/theme_arrg.R")

data_dir <- file.path(ARRG_ROOT, "data/fig02_graphmark")
cand <- read.csv(file.path(data_dir, "candidates.csv"), stringsAsFactors = FALSE)
cand$pass_stage1 <- tolower(as.character(cand$pass_stage1)) == "true"
cand$selected_stage2 <- tolower(as.character(cand$selected_stage2)) == "true"
trace <- read.csv(file.path(data_dir, "celf_trace.csv"), stringsAsFactors = FALSE)
summ <- jsonlite::fromJSON(file.path(data_dir, "selection_summary.json"))

cand$status <- ifelse(cand$selected_stage2, "Selected (M=8)",
               ifelse(cand$pass_stage1, "Pass Stage 1", "Pruned"))
cand$status <- factor(cand$status, levels = c("Pruned", "Pass Stage 1", "Selected (M=8)"))

# Helper to draw a cDBG unitig box with haplotype color stripes in ggplot2
add_unitig <- function(p, x0, x1, y0, y1, title_txt, sub_txt, stripes, border_col, bg_col = "white") {
  p <- p +
    annotate("rect", xmin = x0, xmax = x1, ymin = y0, ymax = y1,
             fill = bg_col, colour = border_col, linewidth = 0.55) +
    annotate("text", x = (x0 + x1) / 2, y = y1 - (y1 - y0) * 0.27,
             label = title_txt, size = 2.0, fontface = "bold", colour = ARRG_COLS$ink) +
    annotate("text", x = (x0 + x1) / 2, y = y1 - (y1 - y0) * 0.48,
             label = sub_txt, size = 1.65, colour = ARRG_COLS$ink_muted)
  n_st <- length(stripes)
  pad <- 0.8
  sw <- (x1 - x0 - 2 * pad - (n_st - 1) * 0.5) / n_st
  sy0 <- y0 + 0.9
  sy1 <- y0 + (y1 - y0) * 0.36
  for (i in seq_len(n_st)) {
    sx0 <- x0 + pad + (i - 1) * (sw + 0.5)
    sx1 <- sx0 + sw
    p <- p +
      annotate("rect", xmin = sx0, xmax = sx1, ymin = sy0, ymax = sy1,
               fill = stripes[[i]]$col, colour = NA) +
      annotate("text", x = (sx0 + sx1) / 2, y = (sy0 + sy1) / 2,
               label = stripes[[i]]$lbl, size = 1.6, fontface = "bold", colour = "white")
  }
  p
}

# ==============================================================================
# PANEL A: Tier-Aware Color Assignment & Frozen-Dictionary Fast Path
# Canvas: x in [0, 200], y in [0, 82]
# ==============================================================================
pA <- ggplot() +
  coord_fixed(xlim = c(0, 200), ylim = c(0, 82), expand = FALSE, clip = "off") +
  theme_arrg_void(base_size = 8.0) +
  theme(plot.margin = margin(2, 2, 2, 2))

# Outer cluster containers
pA <- pA +
  # Left: Assay Tier Inputs (x in [1, 46], y in [3, 79])
  annotate("rect", xmin = 1, xmax = 46, ymin = 3, ymax = 79,
           fill = "#F8F9F9", colour = "#BDC3C7", linewidth = 0.5) +
  annotate("text", x = 3, y = 75.5, hjust = 0, label = "Assay Tier Inputs",
           size = 2.4, fontface = "bold", colour = ARRG_COLS$ink) +
  # Top-right: Compacted cDBG (x in [53, 198], y in [28, 79])
  annotate("rect", xmin = 53, xmax = 198, ymin = 28, ymax = 79,
           fill = "#F4F8FB", colour = "#AED6F1", linewidth = 0.55) +
  annotate("text", x = 55.5, y = 75.5, hjust = 0,
           label = "Compacted Colored de Bruijn Graph (cDBG Unitigs)",
           size = 2.4, fontface = "bold", colour = ARRG_COLS$standard) +
  # Bottom-center: Frozen-Dictionary Fast Path (x in [53, 145], y in [3, 24])
  annotate("rect", xmin = 53, xmax = 145, ymin = 3, ymax = 24,
           fill = "#FDF6F6", colour = "#E6B0AA", linewidth = 0.55) +
  annotate("text", x = 143, y = 21.2, hjust = 1,
           label = "Frozen-Dictionary Fast Path (Tier 3)",
           size = 2.25, fontface = "bold", colour = ARRG_COLS$dirty_damage)

# Tier input boxes (x in [3.5, 43.5])
tiers <- list(
  list(y0 = 56, y1 = 70, fill = ARRG_COLS$standard_fill, col = ARRG_COLS$standard,
       t1 = "Tier 1: Phased Assembly", t2 = "Emits H1 / H2 colors directly"),
  list(y0 = 33, y1 = 47, fill = ARRG_COLS$accent_purple_fill, col = ARRG_COLS$accent_purple,
       t1 = "Tier 2: Modern WGS", t2 = "Enters collapsed diploid (T2*)"),
  list(y0 = 6, y1 = 20, fill = ARRG_COLS$dirty_damage_fill, col = ARRG_COLS$dirty_damage,
       t1 = "Tier 3: Historic / Herbarium", t2 = "Bypasses cDBG build entirely")
)
for (tr in tiers) {
  pA <- pA +
    annotate("rect", xmin = 3.5, xmax = 43.5, ymin = tr$y0, ymax = tr$y1,
             fill = tr$fill, colour = tr$col, linewidth = 0.55) +
    annotate("text", x = 23.5, y = tr$y1 - 4.3, label = tr$t1,
             size = 2.05, fontface = "bold", colour = ARRG_COLS$ink) +
    annotate("text", x = 23.5, y = tr$y0 + 4.3, label = tr$t2,
             size = 1.75, colour = ARRG_COLS$ink_muted)
}

# Unitig nodes inside cDBG
pA <- add_unitig(pA, 57, 87, 48, 67, "u1 (flank)", "412 bp",
                 list(list(col = ARRG_COLS$standard, lbl = "H1"),
                      list(col = ARRG_COLS$standard_mid, lbl = "H2"),
                      list(col = ARRG_COLS$accent_purple, lbl = "T2")),
                 ARRG_COLS$standard)

pA <- add_unitig(pA, 98, 127, 54, 71, "u2a (Std)", "268 bp",
                 list(list(col = ARRG_COLS$standard, lbl = "H1"),
                      list(col = ARRG_COLS$standard_mid, lbl = "H2")),
                 ARRG_COLS$standard)

pA <- add_unitig(pA, 98, 127, 30, 47, "u2b (Inv/Dip)", "274 bp",
                 list(list(col = ARRG_COLS$inverted, lbl = "Inv"),
                      list(col = ARRG_COLS$accent_purple, lbl = "T2*")),
                 ARRG_COLS$inverted)

pA <- add_unitig(pA, 134, 168, 56, 74, "C<->T bubble", "damage-confounded",
                 list(list(col = ARRG_COLS$dirty_damage, lbl = "E_l"),
                      list(col = ARRG_COLS$amber_warn, lbl = "C/T")),
                 ARRG_COLS$dirty_damage, bg_col = ARRG_COLS$dirty_damage_fill)

pA <- add_unitig(pA, 173, 196, 42, 60, "u3 (sink)", "389 bp",
                 list(list(col = ARRG_COLS$standard, lbl = "H1"),
                      list(col = ARRG_COLS$standard_mid, lbl = "H2"),
                      list(col = ARRG_COLS$insertion, lbl = "ins")),
                 ARRG_COLS$insertion)

# Explicit damage-policy pill cleanly placed below C<->T bubble in open space
pA <- pA +
  annotate("label", x = 152, y = 33.8,
           label = "Damage policy: E_l modeled,\nnever spectrum-corrected",
           size = 1.65, fontface = "bold", colour = ARRG_COLS$dirty_damage,
           fill = ARRG_COLS$dirty_damage_fill, linewidth = 0.3,
           label.padding = unit(0.16, "lines"), lineheight = 0.95)

# cDBG unitig edges
pA <- pA +
  annotate("segment", x = 87, xend = 98, y = 59.5, yend = 62.5,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$standard, linewidth = 0.65) +
  annotate("segment", x = 87, xend = 98, y = 54.5, yend = 40,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$inverted, linewidth = 0.6) +
  annotate("segment", x = 127, xend = 134, y = 64.5, yend = 64.5,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$dirty_damage, linetype = "dashed", linewidth = 0.55) +
  annotate("text", x = 130.5, y = 67.0, label = "C>T", size = 1.75,
           colour = ARRG_COLS$dirty_damage, fontface = "bold") +
  annotate("segment", x = 168, xend = 173, y = 63, yend = 55,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$dirty_damage, linetype = "dashed", linewidth = 0.55) +
  annotate("segment", x = 127, xend = 173, y = 55.5, yend = 51.5,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$standard, linewidth = 0.65) +
  annotate("segment", x = 127, xend = 173, y = 39.5, yend = 47.5,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$inverted, linewidth = 0.6)

# Tier 1 / Tier 2 / Tier 3 routing arrows
pA <- pA +
  annotate("segment", x = 43.5, xend = 57, y = 63, yend = 59,
           arrow = arrow(length = unit(0.11, "cm"), type = "closed"),
           colour = ARRG_COLS$standard, linewidth = 0.7) +
  annotate("text", x = 50, y = 64.5, label = "H1, H2", size = 1.75,
           fontface = "bold", colour = ARRG_COLS$standard) +
  annotate("segment", x = 43.5, xend = 98, y = 40, yend = 40,
           arrow = arrow(length = unit(0.11, "cm"), type = "closed"),
           colour = ARRG_COLS$accent_purple, linewidth = 0.65) +
  annotate("text", x = 62, y = 42.3, label = "collapsed T2*", size = 1.75,
           fontface = "bold", colour = ARRG_COLS$accent_purple) +
  annotate("segment", x = 43.5, xend = 57, y = 12.5, yend = 12.5,
           arrow = arrow(length = unit(0.11, "cm"), type = "closed"),
           colour = ARRG_COLS$dirty_damage, linetype = "dashed", linewidth = 0.7) +
  annotate("text", x = 49.5, y = 15.6, label = "bypass\nstream", size = 1.65,
           fontface = "bold", colour = ARRG_COLS$dirty_damage, lineheight = 0.9)

# Static MPHF Dictionary & Damage-Aware GL boxes
pA <- pA +
  annotate("rect", xmin = 57, xmax = 97, ymin = 6, ymax = 18.5,
           fill = ARRG_COLS$amber_warn_fill, colour = ARRG_COLS$amber_warn, linewidth = 0.65) +
  annotate("text", x = 77, y = 14.3, label = "Static MPHF Dictionary",
           size = 2.0, fontface = "bold", colour = ARRG_COLS$ink) +
  annotate("text", x = 77, y = 9.3, label = "Frozen k-mer index  (O(1) lookup)",
           size = 1.65, colour = ARRG_COLS$ink_muted) +
  annotate("rect", xmin = 107, xmax = 142, ymin = 6, ymax = 18.5,
           fill = "white", colour = ARRG_COLS$ink, linewidth = 0.55) +
  annotate("text", x = 124.5, y = 14.3, label = "Damage-Aware GL",
           size = 2.0, fontface = "bold", colour = ARRG_COLS$ink) +
  annotate("text", x = 124.5, y = 9.3, label = "E_l modeled, never corrected",
           size = 1.65, colour = ARRG_COLS$ink_muted) +
  annotate("segment", x = 97, xend = 107, y = 12.2, yend = 12.2,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$dirty_damage, linewidth = 0.65) +
  annotate("text", x = 102, y = 15.2, label = "match", size = 1.65, colour = ARRG_COLS$dirty_damage)

# Freeze sigs dotted arrow from cDBG -> MPHF cleanly at x=82
pA <- pA +
  annotate("segment", x = 82, xend = 82, y = 48, yend = 18.5,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$amber_warn, linetype = "dotted", linewidth = 0.6) +
  annotate("label", x = 82, y = 31.5, label = "freeze sigs", size = 1.65,
           colour = ARRG_COLS$amber_warn, fill = "#F4F8FB", linewidth = 0,
           label.padding = unit(0.08, "lines"))

# arrg-ls phasing box & dashed phase-split feedback arrow routed cleanly below Damage-Confounded badge
pA <- pA +
  annotate("rect", xmin = 152, xmax = 196, ymin = 6, ymax = 20,
           fill = ARRG_COLS$accent_purple_fill, colour = ARRG_COLS$accent_purple,
           linetype = "dashed", linewidth = 0.6) +
  annotate("text", x = 174, y = 15.2, label = "arrg-ls phasing",
           size = 2.05, fontface = "bold", colour = ARRG_COLS$accent_purple) +
  annotate("text", x = 174, y = 9.8, label = "Splits diploid T2* -> H1 / H2",
           size = 1.7, colour = ARRG_COLS$ink) +
  annotate("segment", x = 127, xend = 160, y = 32, yend = 20,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed"),
           colour = ARRG_COLS$accent_purple, linetype = "dotted", linewidth = 0.55) +
  annotate("segment", x = 152, xend = 127, y = 18, yend = 36,
           arrow = arrow(length = unit(0.11, "cm"), type = "closed"),
           colour = ARRG_COLS$accent_purple, linetype = "dashed", linewidth = 0.65) +
  annotate("label", x = 135, y = 26.2, label = "phase-split feedback",
           size = 1.7, fontface = "bold", colour = ARRG_COLS$accent_purple,
           fill = "white", linewidth = 0, label.padding = unit(0.08, "lines"))


# ==============================================================================
# PANEL B (Left): Lazy k-Escalation (k1=31 -> k2=61) in pure ggplot2
# Canvas: x in [0, 100], y in [0, 140]
# ==============================================================================
pB_left <- ggplot() +
  coord_fixed(xlim = c(0, 100), ylim = c(0, 145), expand = FALSE, clip = "off") +
  theme_arrg_void(base_size = 8.0) +
  theme(plot.margin = margin(2, 3, 2, 2))

# Top box: k1 = 31 Tangled Repeat Bubble (y in [82, 142])
pB_left <- pB_left +
  annotate("rect", xmin = 3, xmax = 97, ymin = 82, ymax = 142,
           fill = "#FDF6F6", colour = "#E6B0AA", linewidth = 0.55) +
  annotate("text", x = 50, y = 137.5, label = "k1 = 31: Tangled Repeat Bubble",
           size = 2.2, fontface = "bold", colour = ARRG_COLS$dirty_damage) +
  # In node
  annotate("rect", xmin = 35, xmax = 65, ymin = 124, ymax = 133,
           fill = ARRG_COLS$standard_fill, colour = ARRG_COLS$standard, linewidth = 0.55) +
  annotate("text", x = 50, y = 128.5, label = "In", size = 2.0, fontface = "bold", colour = ARRG_COLS$ink) +
  # Repeat R node
  annotate("rect", xmin = 22, xmax = 78, ymin = 103, ymax = 117,
           fill = ARRG_COLS$dirty_damage_fill, colour = ARRG_COLS$dirty_damage, linewidth = 0.6) +
  annotate("text", x = 50, y = 112.2, label = "Repeat R", size = 2.05, fontface = "bold", colour = ARRG_COLS$dirty_damage) +
  annotate("text", x = 50, y = 106.5, label = "38 bp > k1 (ambig.)", size = 1.75, colour = ARRG_COLS$ink) +
  # Out A & Out B
  annotate("rect", xmin = 10, xmax = 43, ymin = 86, ymax = 95,
           fill = ARRG_COLS$standard_fill, colour = ARRG_COLS$standard, linewidth = 0.55) +
  annotate("text", x = 26.5, y = 90.5, label = "Out A", size = 1.95, fontface = "bold", colour = ARRG_COLS$standard) +
  annotate("rect", xmin = 57, xmax = 90, ymin = 86, ymax = 95,
           fill = ARRG_COLS$inverted_fill, colour = ARRG_COLS$inverted, linewidth = 0.55) +
  annotate("text", x = 73.5, y = 90.5, label = "Out B", size = 1.95, fontface = "bold", colour = ARRG_COLS$inverted) +
  # Arrows
  annotate("segment", x = c(44, 56), xend = c(44, 56), y = c(124, 124), yend = c(117, 117),
           arrow = arrow(length = unit(0.09, "cm"), type = "closed"),
           colour = c(ARRG_COLS$standard, ARRG_COLS$inverted),
           linetype = c("solid", "dashed"), linewidth = 0.55) +
  annotate("segment", x = c(38, 62), xend = c(28, 72), y = c(103, 103), yend = c(95, 95),
           arrow = arrow(length = unit(0.09, "cm"), type = "closed"),
           colour = ARRG_COLS$dirty_damage, linetype = "dashed", linewidth = 0.55) +
  # Self-loop on Repeat R
  geom_curve(aes(x = 78, y = 113, xend = 78, yend = 107), curvature = -1.3,
             colour = ARRG_COLS$dirty_damage, linewidth = 0.55,
             arrow = arrow(length = unit(0.08, "cm"), type = "closed"))

# Middle escalation gate (y in [61, 77])
pB_left <- pB_left +
  annotate("segment", x = 50, xend = 50, y = 82, yend = 77,
           arrow = arrow(length = unit(0.09, "cm"), type = "closed"),
           colour = ARRG_COLS$amber_warn, linewidth = 0.7) +
  annotate("rect", xmin = 14, xmax = 86, ymin = 62, ymax = 76,
           fill = ARRG_COLS$amber_warn_fill, colour = ARRG_COLS$amber_warn, linewidth = 0.65) +
  annotate("text", x = 50, y = 71.2, label = "Lazy k-escalation",
           size = 2.05, fontface = "bold", colour = ARRG_COLS$ink) +
  annotate("text", x = 50, y = 65.5, label = "k1 = 31  ->  k2 = 61",
           size = 1.9, colour = ARRG_COLS$amber_warn, fontface = "bold")

# Bottom box: k2 = 61 Resolved Anchored Paths (y in [3, 55])
pB_left <- pB_left +
  annotate("rect", xmin = 3, xmax = 97, ymin = 3, ymax = 55,
           fill = "#F2FBF8", colour = "#A3E4D7", linewidth = 0.55) +
  annotate("text", x = 50, y = 49.5, label = "k2 = 61: Resolved\nAnchored Paths",
           size = 2.05, fontface = "bold", colour = ARRG_COLS$insertion, lineheight = 0.95) +
  annotate("segment", x = c(25, 75), xend = c(25, 75), y = c(62, 62), yend = c(42, 42),
           arrow = arrow(length = unit(0.09, "cm"), type = "closed"),
           colour = ARRG_COLS$amber_warn, linewidth = 0.65) +
  # Left resolved path
  annotate("rect", xmin = 7, xmax = 47, ymin = 31, ymax = 41,
           fill = ARRG_COLS$standard_fill, colour = ARRG_COLS$standard, linewidth = 0.55) +
  annotate("text", x = 27, y = 36, label = "Flank + R + A", size = 1.85, fontface = "bold", colour = ARRG_COLS$standard) +
  annotate("rect", xmin = 10, xmax = 44, ymin = 7, ymax = 17,
           fill = ARRG_COLS$insertion_fill, colour = ARRG_COLS$insertion, linewidth = 0.55) +
  annotate("text", x = 27, y = 12, label = "Std anchor", size = 1.85, fontface = "bold", colour = ARRG_COLS$insertion) +
  annotate("segment", x = 27, xend = 27, y = 31, yend = 17,
           arrow = arrow(length = unit(0.09, "cm"), type = "closed"),
           colour = ARRG_COLS$standard, linewidth = 0.7) +
  # Right resolved path
  annotate("rect", xmin = 53, xmax = 93, ymin = 31, ymax = 41,
           fill = ARRG_COLS$inverted_fill, colour = ARRG_COLS$inverted, linewidth = 0.55) +
  annotate("text", x = 73, y = 36, label = "Flank + R + B", size = 1.85, fontface = "bold", colour = ARRG_COLS$inverted) +
  annotate("rect", xmin = 56, xmax = 90, ymin = 7, ymax = 17,
           fill = ARRG_COLS$insertion_fill, colour = ARRG_COLS$insertion, linewidth = 0.55) +
  annotate("text", x = 73, y = 12, label = "Inv anchor", size = 1.85, fontface = "bold", colour = ARRG_COLS$insertion) +
  annotate("segment", x = 73, xend = 73, y = 31, yend = 17,
           arrow = arrow(length = unit(0.09, "cm"), type = "closed"),
           colour = ARRG_COLS$inverted, linewidth = 0.7)


# ==============================================================================
# PANEL B (Right): Two-Stage CELF Selection + Block Track
# ==============================================================================
p_s1 <- ggplot(cand, aes(x = uniqueness, y = detectability)) +
  annotate("rect", xmin = 0.55, xmax = 1.03, ymin = 0.52, ymax = 1.03,
           fill = ARRG_COLS$standard_fill, alpha = 0.32) +
  geom_vline(xintercept = 0.55, linetype = "dashed", colour = ARRG_COLS$standard, linewidth = 0.45) +
  geom_hline(yintercept = 0.52, linetype = "dashed", colour = ARRG_COLS$standard, linewidth = 0.45) +
  geom_point(aes(colour = status, shape = status, size = status), alpha = 0.88) +
  scale_colour_manual(values = c(
    "Pruned" = ARRG_COLS$cached_light,
    "Pass Stage 1" = ARRG_COLS$standard_mid,
    "Selected (M=8)" = ARRG_COLS$inverted
  )) +
  scale_shape_manual(values = c("Pruned" = 16, "Pass Stage 1" = 16, "Selected (M=8)" = 18)) +
  scale_size_manual(values = c("Pruned" = 1.0, "Pass Stage 1" = 1.35, "Selected (M=8)" = 2.3)) +
  annotate("label", x = 1.00, y = 0.14, hjust = 1, vjust = 0,
           label = sprintf("Pass: %d / %d\n(\u03c4_disc \u2265 0.48)", summ$N_stage1, summ$N_total),
           size = 1.95, fontface = "bold", colour = ARRG_COLS$standard,
           fill = "white", linewidth = 0.25, label.padding = unit(0.14, "lines"), lineheight = 0.95) +
  annotate("text", x = 0.53, y = 0.14, hjust = 1, label = "\u03c4_uniq=0.55",
           size = 1.85, colour = ARRG_COLS$standard) +
  annotate("text", x = 0.12, y = 0.49, hjust = 0, vjust = 1, label = "\u03c4_det=0.52",
           size = 1.85, colour = ARRG_COLS$standard) +
  coord_cartesian(xlim = c(0.08, 1.03), ylim = c(0.10, 1.03), expand = FALSE) +
  labs(title = "Stage 1: Linear Pruning", x = "Uniqueness", y = "Detectability") +
  theme_arrg(base_size = 7.5) +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 7.8, face = "bold", margin = margin(b = 2)),
    axis.title = element_text(size = 7.0),
    axis.text = element_text(size = 6.2),
    plot.margin = margin(2, 4, 2, 3)
  )

gain_scale <- 5.0
p_s2 <- ggplot(trace, aes(x = step)) +
  geom_hline(yintercept = summ$qip_exact_F, linetype = "dotted",
             colour = ARRG_COLS$accent_purple, linewidth = 0.6) +
  geom_col(aes(y = marginal_gain * gain_scale), fill = ARRG_COLS$insertion_fill,
           colour = ARRG_COLS$insertion, width = 0.48, alpha = 0.85) +
  geom_line(aes(y = cumulative_F), colour = ARRG_COLS$standard, linewidth = 0.85) +
  geom_point(aes(y = cumulative_F), colour = ARRG_COLS$standard, size = 1.7) +
  annotate("text", x = 8.35, y = summ$qip_exact_F + 0.45, hjust = 1,
           label = sprintf("QIP bound = %.2f (CELF = %.2f)", summ$qip_exact_F, summ$celf_final_F),
           size = 1.85, fontface = "bold", colour = ARRG_COLS$accent_purple) +
  annotate("label", x = 5.35, y = 1.55,
           label = sprintf("Evals: CELF %d vs. Naive %d\n(%.1f\u00d7 speedup, \u03b3_red=%.2f)",
                           summ$celf_total_evals, summ$naive_total_evals,
                           summ$naive_total_evals / summ$celf_total_evals, summ$gamma_red),
           size = 1.8, fill = "white", colour = ARRG_COLS$ink, linewidth = 0.25,
           label.padding = unit(0.14, "lines"), lineheight = 0.95) +
  scale_x_continuous(breaks = 1:8) +
  scale_y_continuous(
    name = "Cumulative F(S)",
    limits = c(0, 7.25),
    sec.axis = sec_axis(~ . / gain_scale, name = "Marginal \u0394F(k|S)")
  ) +
  labs(title = "Stage 2: CELF Lazy-Greedy", x = "Selection Step (m)") +
  theme_arrg(base_size = 7.5) +
  theme(
    plot.title = element_text(size = 7.8, face = "bold", margin = margin(b = 2)),
    axis.title = element_text(size = 7.0),
    axis.title.y.right = element_text(colour = ARRG_COLS$insertion, size = 6.8),
    axis.text.y.right = element_text(colour = ARRG_COLS$insertion, size = 6.1),
    axis.text = element_text(size = 6.2),
    plot.margin = margin(2, 4, 2, 4)
  )

blocks <- data.frame(
  u = paste0("Block U", 1:4),
  xmin = c(0, 300, 600, 900),
  xmax = c(300, 600, 900, 1200),
  fill = rep(c("#F4F6F7", "#EBF5FB"), 2)
)
sel_df <- cand[cand$selected_stage2, ]
pass_df <- cand[cand$pass_stage1 & !cand$selected_stage2, ]

p_track <- ggplot() +
  geom_rect(data = blocks, aes(xmin = xmin, xmax = xmax, ymin = 0.24, ymax = 0.94),
            fill = blocks$fill, colour = "#BDC3C7", linewidth = 0.35) +
  geom_text(data = blocks, aes(x = (xmin + xmax) / 2, y = 0.86, label = u),
            size = 1.95, fontface = "bold", colour = ARRG_COLS$ink_muted) +
  geom_segment(data = pass_df, aes(x = pos_bp, xend = pos_bp, y = 0.27, yend = 0.44),
               colour = ARRG_COLS$standard_mid, alpha = 0.55, linewidth = 0.35) +
  geom_segment(data = sel_df, aes(x = pos_bp, xend = pos_bp, y = 0.26, yend = 0.60),
               colour = ARRG_COLS$inverted, linewidth = 0.85) +
  geom_point(data = sel_df, aes(x = pos_bp, y = 0.60),
             colour = ARRG_COLS$inverted, size = 1.8, shape = 18) +
  geom_text(data = sel_df, aes(x = pos_bp, y = 0.66, label = paste0("#", selected_order)),
            size = 1.8, fontface = "bold", colour = ARRG_COLS$inverted, vjust = 0) +
  annotate("segment", x = 340, xend = 560, y = 0.13, yend = 0.13,
           colour = ARRG_COLS$dirty_damage, linewidth = 0.8) +
  annotate("segment", x = c(340, 560), xend = c(340, 560), y = 0.09, yend = 0.17,
           colour = ARRG_COLS$dirty_damage, linewidth = 0.7) +
  annotate("text", x = 450, y = 0.02, vjust = 0,
           label = "Tier 3 frag. ~220 bp (< 300 bp block width)",
           size = 1.85, fontface = "bold", colour = ARRG_COLS$dirty_damage) +
  scale_x_continuous(breaks = c(0, 300, 600, 900, 1200), expand = c(0.01, 0.01)) +
  coord_cartesian(xlim = c(0, 1200), ylim = c(0, 0.98)) +
  labs(title = "Decorrelated Genomic Blocks (U = 4, M = 8 selected markers)", x = "Genomic Position (bp)") +
  theme_arrg(base_size = 7.5) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title = element_text(size = 7.8, face = "bold", margin = margin(b = 2)),
    axis.title.x = element_text(size = 7.0),
    axis.text.x = element_text(size = 6.2),
    plot.margin = margin(2, 4, 2, 4)
  )

pB_right <- (p_s1 | p_s2) / p_track + plot_layout(heights = c(1.32, 0.98))

# Assemble complete unified figure: Panel A (top), Panel B (bottom: left + right)
pA_titled <- pA + labs(title = "A  Tier-Aware cDBG Color Assignment & Frozen-Dictionary Fast Path") +
  theme(plot.title = element_text(size = 9.0, face = "bold", colour = ARRG_COLS$ink, margin = margin(b = 2)))

pBL_titled <- pB_left + labs(title = "B  Lazy k-Escalation") +
  theme(plot.title = element_text(size = 9.0, face = "bold", colour = ARRG_COLS$ink, margin = margin(b = 2)))

pB_combined <- (pBL_titled | wrap_elements(full = pB_right)) + plot_layout(widths = c(0.32, 0.68))

full_fig <- (pA_titled / pB_combined) +
  plot_layout(heights = c(0.45, 0.55)) +
  plot_annotation(
    title = "Figure 2: Multi-k cDBG Color Assignment & Two-Stage Signature Selection (v2 Unified R)",
    subtitle = "Methodological Schematic & Algorithmic Trace — graphmark tier routing, damage handling, and CELF selection",
    theme = theme_void() + theme(
      plot.title = element_text(family = "Helvetica", size = 10.5, face = "bold", colour = ARRG_COLS$ink, margin = margin(b = 2)),
      plot.subtitle = element_text(family = "Helvetica", size = 7.8, colour = ARRG_COLS$ink_muted, margin = margin(b = 4)),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(5, 5, 4, 5)
    )
  )

out_dir <- file.path(ARRG_ROOT, "iterations/fig02_graphmark/v2_r_unified")
caption <- paste0(
  "Figure 2 (v2 Unified R rendering). Methodological schematic and algorithmic trace for the graphmark k-mer ",
  "signature selection pipeline rendered in unified R sans-serif geometry. (A) Tier-aware color assignment on a ",
  "compacted colored de Bruijn graph (cDBG) of oriented unitigs (u1, u2a, u2b, and u3). Tier 1 phased assemblies ",
  "emit haplotype-specific colors—haplotype 1 (H1) and haplotype 2 (H2)—directly, whereas Tier 2 modern ",
  "whole-genome sequencing (WGS) enters as a collapsed diploid color (T2*) to avoid premature phasing errors and ",
  "is subsequently split into H1/H2 via phase-split feedback from the Ancestral Recombination and Rearrangement ",
  "Graph (ARRG) Li-Stephens phasing module (arrg-ls). To prevent ancient or historic deoxyribonucleic acid (DNA) ",
  "cytosine-to-thymine (C<->T) post-mortem deamination from corrupting reference graph topology or erasing true ",
  "variation, Tier 3 historic/herbarium reads bypass cDBG construction entirely and stream against a frozen ",
  "static minimal perfect hash function (MPHF) dictionary with O(1) lookup into immutable damage-aware genotype ",
  "likelihoods (GLs), while C<->T bubbles carry an explicit damage policy flagging per-read damage parameter E_l ",
  "as modeled rather than spectrum-corrected. (B) Left: local lazy k-escalation resolves a tangled repeat R ",
  "(38 base pairs [bp] > k1 = 31) by selectively expanding flanking context to k2 = 61, recovering unambiguous ",
  "standard (Std) and inverted (Inv) anchored paths. Right: synthetic algorithmic trace over N = 120 candidates ",
  "across a 1.2 kilobase (kb) locus (1,200 bp). Stage 1 linear threshold pruning (uniqueness threshold ",
  "tau_uniq = 0.55, detectability threshold tau_det = 0.52, and discrimination threshold tau_disc >= 0.48) ",
  "reduces the candidate pool to N = 55 markers. Stage 2 Cost-Effective Lazy Forward (CELF) lazy-greedy ",
  "submodular optimization (redundancy penalty gamma_red = 0.55) exploits diminishing marginal gains Delta F(k|S) ",
  "to achieve cumulative objective F(S) = 5.9711—within 1.2% of the exact quadratic integer programming (QIP) ",
  "upper bound of 6.0428—using 133 CELF evaluations versus 412 naive greedy evaluations (3.1x speedup). The ",
  "M = 8 selected markers distribute evenly across U = 4 decorrelated 300 bp genomic blocks wider than typical ",
  "Tier 3 fragment lengths (~220 bp), ensuring statistically independent fragment-level genotyping evidence."
)

save_arrg_figure(full_fig, out_dir = out_dir, stem = "fig02_graphmark",
                 width_in = 7.09, height_in = 6.75, caption_text = caption, dpi = 300)
