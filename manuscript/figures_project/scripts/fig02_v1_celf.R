#!/usr/bin/env Rscript
# Figure 2 v1 - Panel B (Right): Two-Stage CELF Signature Selection & Block Track
# Reads data/fig02_graphmark/{candidates.csv, celf_trace.csv, selection_summary.json}
# Outputs intermediate/fig02/panel_b_celf.svg

suppressPackageStartupMessages({
  library(ggplot2)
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

# 1) Stage 1 Linear Threshold Pruning (tau_uniq = 0.55, tau_det = 0.52, tau_disc = 0.48)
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
  scale_size_manual(values = c("Pruned" = 1.0, "Pass Stage 1" = 1.4, "Selected (M=8)" = 2.4)) +
  annotate("label", x = 1.00, y = 0.14, hjust = 1, vjust = 0,
           label = sprintf("Pass: %d / %d\n(\u03c4_disc \u2265 0.48)", summ$N_stage1, summ$N_total),
           size = 2.05, fontface = "bold", colour = ARRG_COLS$standard,
           fill = "white", linewidth = 0.25, label.padding = unit(0.16, "lines"), lineheight = 0.95) +
  annotate("text", x = 0.53, y = 0.14, hjust = 1, label = "\u03c4_uniq = 0.55",
           size = 1.95, colour = ARRG_COLS$standard) +
  annotate("text", x = 0.12, y = 0.49, hjust = 0, vjust = 1, label = "\u03c4_det = 0.52",
           size = 1.95, colour = ARRG_COLS$standard) +
  coord_cartesian(xlim = c(0.08, 1.03), ylim = c(0.10, 1.03), expand = FALSE) +
  labs(
    title = "Stage 1: Linear Pruning",
    x = "Uniqueness",
    y = "Detectability"
  ) +
  theme_arrg(base_size = 7.5) +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 8.0, face = "bold", margin = margin(b = 2)),
    axis.title = element_text(size = 7.2),
    axis.text = element_text(size = 6.4),
    plot.margin = margin(3, 4, 3, 3)
  )

# 2) Stage 2 CELF Lazy-Greedy Gain & Cumulative Objective vs. QIP + Evals
gain_scale <- 5.0
p_s2 <- ggplot(trace, aes(x = step)) +
  geom_hline(yintercept = summ$qip_exact_F, linetype = "dotted",
             colour = ARRG_COLS$accent_purple, linewidth = 0.6) +
  geom_col(aes(y = marginal_gain * gain_scale), fill = ARRG_COLS$insertion_fill,
           colour = ARRG_COLS$insertion, width = 0.48, alpha = 0.85) +
  geom_line(aes(y = cumulative_F), colour = ARRG_COLS$standard, linewidth = 0.85) +
  geom_point(aes(y = cumulative_F), colour = ARRG_COLS$standard, size = 1.75) +
  annotate("text", x = 8.35, y = summ$qip_exact_F + 0.45, hjust = 1,
           label = sprintf("QIP bound = %.2f  (CELF = %.2f)", summ$qip_exact_F, summ$celf_final_F),
           size = 1.95, fontface = "bold", colour = ARRG_COLS$accent_purple) +
  annotate("label", x = 5.35, y = 1.55,
           label = sprintf("Evals: CELF %d vs. Naive %d\n(%.1f\u00d7 speedup, \u03b3_red=%.2f)",
                           summ$celf_total_evals, summ$naive_total_evals,
                           summ$naive_total_evals / summ$celf_total_evals, summ$gamma_red),
           size = 1.9, fill = "white", colour = ARRG_COLS$ink, linewidth = 0.25,
           label.padding = unit(0.16, "lines"), lineheight = 0.95) +
  scale_x_continuous(breaks = 1:8) +
  scale_y_continuous(
    name = "Cumulative F(S)",
    limits = c(0, 7.25),
    sec.axis = sec_axis(~ . / gain_scale, name = "Marginal \u0394F(k|S)")
  ) +
  labs(
    title = "Stage 2: CELF Lazy-Greedy",
    x = "Selection Step (m)"
  ) +
  theme_arrg(base_size = 7.5) +
  theme(
    plot.title = element_text(size = 7.8, face = "bold", margin = margin(b = 2)),
    axis.title = element_text(size = 7.2),
    axis.title.y.right = element_text(colour = ARRG_COLS$insertion, size = 7.0),
    axis.text.y.right = element_text(colour = ARRG_COLS$insertion, size = 6.3),
    axis.text = element_text(size = 6.4),
    plot.margin = margin(3, 4, 3, 4)
  )

# 3) Genomic Track: U=4 decorrelated blocks across [0, 1200] bp (> Tier 3 fragment ~220 bp)
blocks <- data.frame(
  u = paste0("Block ", paste0("U", 1:4)),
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
            size = 2.05, fontface = "bold", colour = ARRG_COLS$ink_muted) +
  # Passing Stage-1 candidate ticks
  geom_segment(data = pass_df, aes(x = pos_bp, xend = pos_bp, y = 0.27, yend = 0.44),
               colour = ARRG_COLS$standard_mid, alpha = 0.55, linewidth = 0.35) +
  # Selected M=8 signatures
  geom_segment(data = sel_df, aes(x = pos_bp, xend = pos_bp, y = 0.26, yend = 0.60),
               colour = ARRG_COLS$inverted, linewidth = 0.85) +
  geom_point(data = sel_df, aes(x = pos_bp, y = 0.60),
             colour = ARRG_COLS$inverted, size = 1.9, shape = 18) +
  geom_text(data = sel_df, aes(x = pos_bp, y = 0.66, label = paste0("#", selected_order)),
            size = 1.85, fontface = "bold", colour = ARRG_COLS$inverted, vjust = 0) +
  # Tier 3 fragment length reference bar cleanly below block rectangles
  annotate("segment", x = 340, xend = 560, y = 0.13, yend = 0.13,
           colour = ARRG_COLS$dirty_damage, linewidth = 0.8) +
  annotate("segment", x = c(340, 560), xend = c(340, 560), y = 0.09, yend = 0.17,
           colour = ARRG_COLS$dirty_damage, linewidth = 0.7) +
  annotate("text", x = 450, y = 0.02, vjust = 0,
           label = "Tier 3 frag. ~220 bp (< 300 bp block width)",
           size = 1.95, fontface = "bold", colour = ARRG_COLS$dirty_damage) +
  scale_x_continuous(breaks = c(0, 300, 600, 900, 1200), expand = c(0.01, 0.01)) +
  coord_cartesian(xlim = c(0, 1200), ylim = c(0, 0.98)) +
  labs(
    title = "Decorrelated Genomic Blocks (U = 4, M = 8 selected markers)",
    x = "Genomic Position (bp)"
  ) +
  theme_arrg(base_size = 7.5) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title = element_text(size = 8.0, face = "bold", margin = margin(b = 2)),
    axis.title.x = element_text(size = 7.2),
    axis.text.x = element_text(size = 6.4),
    plot.margin = margin(2, 4, 3, 4)
  )

combined <- (p_s1 | p_s2) / p_track + plot_layout(heights = c(1.32, 0.98))

out_svg <- file.path(ARRG_ROOT, "intermediate/fig02/panel_b_celf.svg")
dir.create(dirname(out_svg), recursive = TRUE, showWarnings = FALSE)
svglite::svglite(filename = out_svg, width = 115 / 25.4, height = 88 / 25.4,
                 bg = "white", standalone = TRUE)
print(combined)
dev.off()
message("Wrote Panel B CELF SVG: ", out_svg)
