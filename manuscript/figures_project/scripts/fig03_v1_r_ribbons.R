#!/usr/bin/env Rscript
# Figure 3 (v1, R/ggplot2+patchwork): Graph-Native Path Segmentation & Split-Only Axis
# Methodological schematic anchored to data/fig03_cbc_axis/*.csv

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(grid)
})

source("/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config/theme_arrg.R")

data_dir <- file.path(ARRG_ROOT, "data", "fig03_cbc_axis")
out_dir  <- file.path(ARRG_ROOT, "iterations", "fig03_cbc_axis", "v1_r_ribbons")

dp_df    <- read.csv(file.path(data_dir, "dp_objective.csv"), stringsAsFactors = FALSE)
xwalk_df <- read.csv(file.path(data_dir, "crosswalk_paf.csv"), stringsAsFactors = FALSE)
epoch_df <- read.csv(file.path(data_dir, "epoch_axis.csv"), stringsAsFactors = FALSE)

smooth_seg <- function(x0, y0, x1, y1, n = 36) {
  t <- seq(0, 1, length.out = n)
  s <- 3 * t^2 - 2 * t^3
  data.frame(x = x0 + (x1 - x0) * t, y = y0 + (y1 - y0) * s)
}

build_path <- function(knots_x, knots_y, hap_id) {
  parts <- vector("list", length(knots_x) - 1)
  for (i in seq_len(length(knots_x) - 1)) {
    parts[[i]] <- smooth_seg(knots_x[i], knots_y[i], knots_x[i + 1], knots_y[i + 1], n = 28)
  }
  df <- do.call(rbind, parts)
  df$hap <- hap_id
  df
}

# 5 colored haplotype paths traversing 0..620 kb:
# SEG_1 [0,150]: strictly invariant run
# SEG_2 [150,320]: structurally invariant with 2 small SNP bubbles
# SEG_3 [320,480]: nested indel bubble
# SEG_4 [480,620]: repeat/breakpoint tangle
p_H1 <- build_path(
  c(0, 150, 190, 205, 220, 260, 275, 290, 320, 350, 400, 450, 480, 505, 535, 565, 595, 620),
  c(4.6, 4.6, 4.6, 4.95, 4.6, 4.6, 4.6, 4.6, 4.6, 4.6, 5.02, 4.6, 4.6, 4.6, 3.8, 4.6, 4.6, 4.6),
  "H1 (Std)"
)
p_H2 <- build_path(
  c(0, 150, 190, 205, 220, 260, 275, 290, 320, 355, 385, 415, 445, 480, 505, 535, 565, 595, 620),
  c(3.8, 3.8, 3.8, 3.8, 3.8, 3.8, 4.18, 3.8, 3.8, 3.8, 4.35, 4.35, 3.8, 3.8, 3.8, 4.6, 3.0, 3.8, 3.8),
  "H2 (Std)"
)
p_H3 <- build_path(
  c(0, 150, 190, 205, 220, 260, 275, 290, 320, 360, 400, 440, 480, 505, 540, 575, 595, 620),
  c(3.0, 3.0, 3.0, 2.65, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 2.2, 3.8, 3.0, 3.0),
  "H3 (Inv)"
)
p_H4 <- build_path(
  c(0, 150, 190, 205, 220, 260, 275, 290, 320, 355, 395, 435, 480, 505, 540, 570, 595, 620),
  c(2.2, 2.2, 2.2, 2.2, 2.2, 2.2, 1.85, 2.2, 2.2, 2.2, 1.60, 2.2, 2.2, 2.2, 3.0, 1.4, 2.2, 2.2),
  "H4 (Inv)"
)
p_H5 <- build_path(
  c(0, 150, 320, 355, 385, 415, 445, 480, 505, 535, 565, 595, 620),
  c(1.4, 1.4, 1.4, 1.4, 1.08, 1.08, 1.4, 1.4, 1.4, 1.4, 2.2, 1.4, 1.4),
  "H5 (Div)"
)

paths_df <- bind_rows(p_H1, p_H2, p_H3, p_H4, p_H5)
hap_cols <- c(
  "H1 (Std)" = ARRG_COLS$standard,
  "H2 (Std)" = ARRG_COLS$standard_mid,
  "H3 (Inv)" = ARRG_COLS$inverted,
  "H4 (Inv)" = ARRG_COLS$inverted_mid,
  "H5 (Div)" = ARRG_COLS$accent_purple
)

blocks_a <- data.frame(
  seg = c("SEG_1", "SEG_2", "SEG_3", "SEG_4"),
  xmin = c(0, 150, 320, 480),
  xmax = c(150, 320, 480, 620),
  fill = c("#EBF5FB", "#FEF5E7", "#FEF5E7", "#F4ECF7"),
  desc = c(
    "SEG_1\nStrictly invariant",
    "SEG_2\n2 small SNP bubbles",
    "SEG_3\nNested indel bubble",
    "SEG_4\nRepeat / BP tangle"
  ),
  sub_note = c(
    "0 collinear breaks",
    "SNPs tolerated inside block",
    "Nested loop retained",
    "High branching penalty"
  ),
  note_col = c(ARRG_COLS$standard, ARRG_COLS$inverted, ARRG_COLS$inverted, ARRG_COLS$accent_purple)
)

p_a1 <- ggplot() +
  geom_rect(data = blocks_a, aes(xmin = xmin, xmax = xmax, ymin = 0.5, ymax = 5.95, fill = seg),
            alpha = 0.55, inherit.aes = FALSE) +
  scale_fill_manual(values = setNames(blocks_a$fill, blocks_a$seg), guide = "none") +
  geom_vline(xintercept = c(150, 320, 480), linetype = "dashed", colour = ARRG_COLS$dirty_damage, linewidth = 0.48) +
  annotate("curve", x = 528, y = 3.8, xend = 572, yend = 3.8, curvature = -0.55,
           colour = ARRG_COLS$accent_purple, linewidth = 0.75, linetype = "dotted") +
  annotate("curve", x = 520, y = 2.2, xend = 580, yend = 2.2, curvature = 0.55,
           colour = ARRG_COLS$inverted_mid, linewidth = 0.75, linetype = "dotted") +
  geom_path(data = paths_df, aes(x = x, y = y, colour = hap, group = hap),
            linewidth = 1.15, lineend = "round", alpha = 0.92) +
  scale_colour_manual(values = hap_cols, name = "Haplotype paths") +
  geom_point(data = data.frame(x = c(190, 220, 260, 290, 355, 445, 505, 595),
                               y = c(4.6, 4.6, 3.8, 3.8, 3.8, 3.8, 3.0, 3.0)),
             aes(x = x, y = y), size = 1.4, colour = ARRG_COLS$ink, fill = "white", shape = 21) +
  geom_label(data = blocks_a,
             aes(x = (xmin + xmax) / 2, y = 5.52, label = desc),
             size = 2.2, fontface = "bold", colour = ARRG_COLS$ink,
             fill = "white", linewidth = 0.25, label.padding = unit(0.14, "lines"), lineheight = 0.92) +
  geom_text(data = blocks_a,
            aes(x = (xmin + xmax) / 2, y = 0.74, label = sub_note, colour = I(note_col)),
            size = 2.15, fontface = "italic") +
  scale_x_continuous(limits = c(0, 620), breaks = c(0, 150, 320, 480, 620), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.45, 6.02), expand = c(0, 0)) +
  labs(
    title = "A   From Colored Graph Tangle to Colinear Blocks (cbc DP Segmentation)",
    subtitle = "Five colored haplotype paths across invariant, SNP/indel-bubble, and repeat-tangle topologies",
    x = NULL, y = "Haplotype\npaths"
  ) +
  theme_arrg(base_size = 8.2) +
  theme(
    plot.title.position = "plot",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.y = element_blank(),
    panel.grid.major = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.margin = margin(t = -1, b = -2),
    legend.key.width = unit(0.42, "cm"),
    plot.margin = margin(4, 6, 1, 6)
  ) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1.6)))

# Panel A2: DP objective trace Q(beta) - gamma_seg
dp_df <- dp_df %>%
  mutate(
    pos_fill = pmax(net_objective, 0),
    neg_fill = pmin(net_objective, 0)
  )

cuts_df <- data.frame(
  x_kb = c(150, 320, 480),
  y = c(-0.03, -0.06, -0.13),
  lab = c("cut (150)", "cut (320)", "cut (480)")
)

p_a2 <- ggplot(dp_df, aes(x = x_kb)) +
  geom_rect(data = blocks_a, aes(xmin = xmin, xmax = xmax, ymin = -0.30, ymax = 0.65, fill = seg),
            alpha = 0.35, inherit.aes = FALSE) +
  scale_fill_manual(values = setNames(blocks_a$fill, blocks_a$seg), guide = "none") +
  geom_ribbon(aes(ymin = 0, ymax = pos_fill), fill = ARRG_COLS$standard_fill, alpha = 0.85) +
  geom_ribbon(aes(ymin = neg_fill, ymax = 0), fill = ARRG_COLS$dirty_damage_fill, alpha = 0.95) +
  geom_hline(yintercept = 0, colour = ARRG_COLS$ink, linewidth = 0.45) +
  geom_vline(xintercept = c(150, 320, 480), linetype = "dashed", colour = ARRG_COLS$dirty_damage, linewidth = 0.48) +
  geom_line(aes(y = net_objective), colour = ARRG_COLS$standard, linewidth = 0.85) +
  geom_point(data = cuts_df, aes(x = x_kb, y = y), colour = ARRG_COLS$dirty_damage,
             fill = "white", shape = 23, size = 2.3, stroke = 0.9) +
  geom_label(data = cuts_df, aes(x = x_kb, y = y - 0.045, label = lab),
             size = 2.1, fontface = "bold", colour = ARRG_COLS$dirty_damage, vjust = 1,
             fill = "white", linewidth = 0, label.padding = unit(0.08, "lines")) +
  annotate("text", x = 10, y = 0.585, label = expression(italic(Q)(beta) - gamma[seg] > 0 ~ "(extend block)"),
           hjust = 0, size = 2.2, colour = ARRG_COLS$standard, fontface = "bold") +
  annotate("text", x = 612, y = -0.045, label = expression(gamma[seg] == 0.42 ~ "(split threshold = 0)"),
           hjust = 1, vjust = 1, size = 2.1, colour = ARRG_COLS$ink_muted) +
  annotate("text", x = 235, y = 0.28, label = "Minor bubble dip\n(> 0, kept)", size = 2.0,
           colour = ARRG_COLS$ink_muted, lineheight = 0.92) +
  scale_x_continuous(limits = c(0, 620), breaks = c(0, 150, 320, 480, 620),
                     labels = function(x) paste0(x, " kb"), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(-0.30, 0.65), breaks = c(-0.2, 0.0, 0.2, 0.4, 0.6)) +
  labs(x = "Homology axis coordinate (kb)", y = expression(Q(beta) - gamma[seg])) +
  theme_arrg(base_size = 8.2) +
  theme(plot.margin = margin(1, 6, 3, 6))

# Panel A3: Standard 12-column + tag PAF Crosswalk Table Inset + Note Box
xwalk_cols_x <- c(0.014, 0.228, 0.264, 0.486, 0.678, 0.715)
xwalk_hjust  <- c(0,     0.5,   0,     0,     0.5,   0)
col_headers  <- c(
  "qname [qstart..qend)",
  "strand",
  "tname:tstart-tend",
  "nmatch/alen (id)",
  "MAPQ",
  "PAF tags (tp / SA)"
)

tbl_rows <- xwalk_df %>%
  mutate(
    row_id   = rev(seq_len(n())),
    q_span   = sprintf("%s [%d..%d)", qname, qstart, qend),
    t_span   = sprintf("%s:%d-%d", tname, tstart, tend),
    id_val   = sub("^id:f:", "", id_tag),
    match_id = sprintf("%d/%d (%s)", nmatch, alen, id_val),
    mapq_txt = as.character(mapq),
    is_alt   = (strand == "-") | (tp_tag == "tp:A:S"),
    is_inv   = (strand == "-"),
    is_split = (sa_tag != "-"),
    row_fill = ifelse(is_alt, ARRG_COLS$inverted_fill, ifelse(row_id %% 2 == 0, "#F8F9F9", "white")),
    tp_y     = ifelse(is_split, row_id + 0.19, row_id),
    sa_y     = row_id - 0.19
  )

split_rows <- tbl_rows %>% filter(is_split)

p_a3_table <- ggplot() +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = 6.48, ymax = 7.32),
            fill = ARRG_COLS$standard, colour = NA) +
  geom_rect(data = tbl_rows,
            aes(xmin = 0, xmax = 1, ymin = row_id - 0.47, ymax = row_id + 0.47, fill = I(row_fill)),
            colour = "#D5DBDB", linewidth = 0.25) +
  geom_rect(data = split_rows,
            aes(xmin = 0, xmax = 0.008, ymin = row_id - 0.47, ymax = row_id + 0.47),
            fill = ARRG_COLS$dirty_damage, colour = NA) +
  annotate("text", x = xwalk_cols_x, y = 6.90, label = col_headers,
           hjust = xwalk_hjust, size = 1.92, fontface = "bold", colour = "white") +
  geom_text(data = tbl_rows,
            aes(x = xwalk_cols_x[1], y = row_id, label = q_span,
                colour = I(ifelse(is_split, ARRG_COLS$dirty_damage, ARRG_COLS$ink))),
            hjust = 0, size = 1.72, family = "mono", fontface = "bold") +
  geom_text(data = tbl_rows,
            aes(x = xwalk_cols_x[2], y = row_id, label = strand,
                colour = I(ifelse(is_inv, ARRG_COLS$inverted, ARRG_COLS$standard)),
                fontface = ifelse(is_inv, "bold", "plain")),
            hjust = 0.5, size = 2.05, family = "mono") +
  geom_text(data = tbl_rows,
            aes(x = xwalk_cols_x[3], y = row_id, label = t_span,
                colour = I(ifelse(is_split, ARRG_COLS$dirty_damage, ARRG_COLS$ink)),
                fontface = ifelse(is_split, "bold", "plain")),
            hjust = 0, size = 1.72, family = "mono") +
  geom_text(data = tbl_rows,
            aes(x = xwalk_cols_x[4], y = row_id, label = match_id),
            hjust = 0, size = 1.78, colour = ARRG_COLS$ink_muted) +
  geom_text(data = tbl_rows,
            aes(x = xwalk_cols_x[5], y = row_id, label = mapq_txt,
                colour = I(ifelse(is_split, ARRG_COLS$dirty_damage, ARRG_COLS$ink)),
                fontface = ifelse(is_split, "bold", "plain")),
            hjust = 0.5, size = 1.82) +
  geom_text(data = tbl_rows,
            aes(x = xwalk_cols_x[6], y = tp_y, label = tp_tag,
                colour = I(ifelse(tp_tag == "tp:A:S", ARRG_COLS$inverted, ARRG_COLS$standard)),
                fontface = ifelse(tp_tag == "tp:A:S", "bold", "plain")),
            hjust = 0, size = 1.68, family = "mono") +
  geom_text(data = split_rows,
            aes(x = xwalk_cols_x[6], y = sa_y, label = sa_tag),
            hjust = 0, size = 1.56, family = "mono", fontface = "bold",
            colour = ARRG_COLS$dirty_damage) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.45, 7.38), expand = c(0, 0)) +
  labs(title = "Inset: Standard PAF Assembly Crosswalk (crosswalk_paf.csv / crosswalk.paf)") +
  theme_arrg_void(base_size = 8.0) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(size = 7.8, face = "bold", colour = ARRG_COLS$ink, margin = margin(b = 2)),
    plot.margin = margin(2, 4, 2, 6)
  )

p_a3_note <- ggplot() +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = 0, ymax = 1),
            fill = "#F8F9F9", colour = "#BDC3C7", linewidth = 0.4) +
  annotate("text", x = 0.05, y = 0.94, hjust = 0, vjust = 1, size = 2.10, fontface = "bold",
           colour = ARRG_COLS$ink, label = "PAF crosswalk & stable_uid") +
  annotate("text", x = 0.05, y = 0.80, hjust = 0, vjust = 1, size = 1.78, lineheight = 1.07,
           colour = ARRG_COLS$ink_muted,
           label = paste(
             "• 12-col PAF + tags (tp:A:P|S, id:f, SA:Z)",
             "  encodes primary vs. alt hits & identity",
             "  (nmatch/alen) natively.",
             "• Query span (qstart..qend / qlen) & MAPQ",
             "  track coverage and mapping uniqueness.",
             "• SA:Z flags split chimeric alignments",
             "  (SEG_3 across asm_B#chr1 & ctg9).",
             "• Decouples assembly lifts via stable_uid",
             "  from arbitrary graph-builder node IDs.",
             sep = "\n"
           )) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_arrg_void(base_size = 8.0) +
  theme(plot.margin = margin(6, 6, 2, 2))

p_a3 <- wrap_elements(full = (p_a3_table + p_a3_note + plot_layout(widths = c(2.26, 1.0))))

# Panel B: Split-Only Coordinate Stability Across Epochs E_{n-1} -> E_n
stage_levels <- c(
  "E_n Step 2: Merge + Append",
  "E_n Step 1: Split-Only",
  "E_n-1 (Parent Epoch)"
)
stage_labels <- c(
  "E_n Step 2: Merge + Append" = expression(atop(italic(E)[italic(n)] ~ "Step 2:", "Merge + Append")),
  "E_n Step 1: Split-Only"     = expression(atop(italic(E)[italic(n)] ~ "Step 1:", "Split-Only")),
  "E_n-1 (Parent Epoch)"       = expression(atop(italic(E)[italic(n)-1], "(Parent Epoch)"))
)

epoch_df <- epoch_df %>%
  mutate(
    stage_f = factor(epoch_stage, levels = stage_levels),
    y_mid = as.numeric(stage_f),
    ymin = y_mid - 0.25,
    ymax = y_mid + 0.25,
    fill_col = case_when(
      role == "colinear"  ~ ARRG_COLS$standard_fill,
      role == "inverted"  ~ ARRG_COLS$inverted_fill,
      role == "insertion" ~ ARRG_COLS$insertion_fill,
      TRUE                ~ ARRG_COLS$cached_fill
    ),
    stroke_col = case_when(
      role == "colinear"  ~ ARRG_COLS$standard,
      role == "inverted"  ~ ARRG_COLS$inverted,
      role == "insertion" ~ ARRG_COLS$insertion,
      TRUE                ~ ARRG_COLS$cached_neutral
    ),
    interval_txt = paste0("[", left_kb, ", ", right_kb, ")"),
    lbl_size = ifelse(seg_label == "SEG_ins", 2.0, 2.35),
    int_size = ifelse(seg_label == "SEG_ins", 1.55, 1.85)
  )

guide_x <- c(0, 150, 320, 405, 480, 620, 670)

p_b <- ggplot(epoch_df) +
  geom_vline(xintercept = guide_x, linetype = "dashed", colour = "#AEB6BF", linewidth = 0.38) +
  annotate("segment", x = 405, xend = 405, y = 0.65, yend = 2.36,
           linetype = "dotted", colour = ARRG_COLS$dirty_damage, linewidth = 0.65) +
  geom_rect(aes(xmin = left_kb, xmax = right_kb, ymin = ymin, ymax = ymax,
                fill = I(fill_col), colour = I(stroke_col)),
            linewidth = 0.6) +
  geom_text(aes(x = (left_kb + right_kb) / 2, y = y_mid + 0.06, label = seg_label,
                colour = I(stroke_col), size = I(lbl_size)),
            fontface = "bold") +
  geom_text(aes(x = (left_kb + right_kb) / 2, y = y_mid - 0.11, label = interval_txt,
                size = I(int_size)),
            colour = ARRG_COLS$ink_muted) +
  # Logical merge bracket (group_id: group_12)
  annotate("segment", x = 2, xend = 318, y = 1.37, yend = 1.37, colour = ARRG_COLS$standard, linewidth = 0.65) +
  annotate("segment", x = 2, xend = 2, y = 1.28, yend = 1.37, colour = ARRG_COLS$standard, linewidth = 0.65) +
  annotate("segment", x = 318, xend = 318, y = 1.28, yend = 1.37, colour = ARRG_COLS$standard, linewidth = 0.65) +
  annotate("label", x = 160, y = 1.46, label = "Logical merge: group_id = group_12 (coords unchanged)",
           size = 2.05, fontface = "bold", colour = ARRG_COLS$standard,
           fill = "white", linewidth = 0.2, label.padding = unit(0.12, "lines")) +
  annotate("label", x = 405, y = 2.45, label = "In-place split: SEG_3 -> SEG_3a | SEG_3b",
           size = 2.05, fontface = "bold", colour = ARRG_COLS$dirty_damage,
           fill = "white", linewidth = 0.2, label.padding = unit(0.12, "lines")) +
  annotate("label", x = 645, y = 1.46, label = "Slow-lane\nappend",
           size = 1.95, fontface = "bold", colour = ARRG_COLS$insertion,
           fill = "white", linewidth = 0.2, label.padding = unit(0.11, "lines"), lineheight = 0.9) +
  annotate("text", x = 335, y = 3.45,
           label = "Zero shift in [tskit_left, tskit_right) for all flanking edges across epochs",
           size = 2.15, fontface = "italic", colour = ARRG_COLS$ink_muted, hjust = 0.5) +
  scale_x_continuous(limits = c(0, 682), breaks = guide_x,
                     labels = function(x) paste0(x, " kb"), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.55, 3.62), breaks = 1:3,
                     labels = stage_labels[stage_levels], expand = c(0, 0)) +
  labs(
    title = "B   Split-Only Coordinate Stability Across Epochs (epoch)",
    subtitle = "Vertical dashed guides prove exact coordinate invariance across split, logical merge, and append",
    x = "Cumulative split-only tskit homology axis (kb)", y = NULL
  ) +
  theme_arrg(base_size = 8.2) +
  theme(
    plot.title.position = "plot",
    panel.grid.major = element_blank(),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 7.1, face = "bold", colour = ARRG_COLS$ink, hjust = 1, lineheight = 0.92),
    plot.margin = margin(4, 6, 4, 6)
  )

fig3 <- (p_a1 / p_a2 / p_a3 / p_b) +
  plot_layout(heights = c(1.36, 0.88, 1.18, 1.36))

caption_txt <- paste(
  "Figure 3 (Methodological schematic): Graph-native colinear block catalog (cbc) segmentation, Pairwise mApping Format (PAF) crosswalk, and split-only homology axis stability (epoch).",
  "(A) Top: Five colored haplotype paths—standard (Std: H1, H2), inverted (Inv: H3, H4), and diverged (Div: H5)—traverse a 620 kilobase (kb) pangenome variation graph.",
  "Biologically, point mutations and small structural variants create localized sequence bubbles, whereas repeat junctions and rearrangement breakpoints (BP) force haplotypes to diverge across alternative paths.",
  "Middle: The cbc dynamic programming (DP) solver evaluates the net segmentation objective Q(beta) - gamma_seg (with splitting penalty gamma_seg = 0.42) along the homology axis.",
  "Positive objective plateaus maintain block extension across the strictly invariant run (SEG_1, 0–150 kb), two minor single-nucleotide polymorphism (SNP) bubbles (SEG_2, 150–320 kb), and a nested insertion/deletion (indel) loop (SEG_3, 320–480 kb), because shallow local dips remain above zero.",
  "Only severe branching penalties at 150, 320, and 480 kb drive Q(beta) - gamma_seg below the zero split threshold, placing clean block cuts that isolate the complex repeat/BP tangle (SEG_4, 480–620 kb).",
  "Bottom inset: Many-to-many assembly crosswalk (crosswalk_paf.csv, mirroring standard 12-column plus tag crosswalk.paf) mapping each segmented block under a content-derived stable unique identifier (stable_uid).",
  "Standard PAF fields—query name and aligned span (qname [qstart..qend) relative to query length qlen), orientation (strand), target assembly coordinates (tname:tstart-tend), sequence match ratio and identity tag (nmatch/alen and id:f), mapping quality (MAPQ), alignment-role tag (tp:A:P primary vs. tp:A:S secondary), and supplementary alignment tag (SA:Z)—natively capture alternate inverted hits onto asm_B#chr1 (orange, strand = '-' and tp:A:S) and split chimeric alignments of SEG_3 spanning asm_B#chr1 and asm_B#ctg9 (crimson, SA:Z), decoupling Ancestral Recombination and Rearrangement Graph (ARRG) coordinates from arbitrary graph-builder node IDs.",
  "(B) Split-only coordinate stability across genomic epochs (E_{n-1} to E_n) managed by the epoch ledger.",
  "In E_n Step 1, discovering an internal breakpoint subdivides SEG_3 in place into SEG_3a [320, 405) and SEG_3b [405, 480) kb.",
  "In E_n Step 2, adjacent blocks SEG_1 and SEG_2 are logically grouped under group_id = group_12 without modifying underlying intervals, while novel sequence SEG_ins [620, 670) kb is appended at the right tail via the slow-lane update path.",
  "Vertical dashed guides verify zero shift in tree sequence toolkit (tskit) [tskit_left, tskit_right) coordinates for all flanking blocks across epochs.",
  sep = "\n"
)

save_arrg_figure(fig3, out_dir, "fig03_cbc_axis", width_in = 7.09, height_in = 8.20,
                 caption_text = caption_txt, dpi = 300)
