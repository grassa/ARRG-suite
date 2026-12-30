#!/usr/bin/env Rscript
# Figure 4 (v1, R/ggplot2+patchwork): Coupled Sequence Genealogies & Genome Architecture
# Illustrative single-realization sim-bench 7-segment chromosome (data/shared_simbench_7seg/)

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(grid)
})

source("/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config/theme_arrg.R")

data_dir <- file.path(ARRG_ROOT, "data", "shared_simbench_7seg")
out_dir  <- file.path(ARRG_ROOT, "iterations", "fig04_flagship_arrg", "v1_r_flagship")

seg_df   <- read.csv(file.path(data_dir, "segments.csv"), stringsAsFactors = FALSE)
rmap_df  <- read.csv(file.path(data_dir, "rate_map.csv"), stringsAsFactors = FALSE)
nodes_df <- read.csv(file.path(data_dir, "local_trees_nodes.csv"), stringsAsFactors = FALSE)
edges_df <- read.csv(file.path(data_dir, "local_trees_edges.csv"), stringsAsFactors = FALSE)
rearr_df <- read.csv(file.path(data_dir, "rearrangements.csv"), stringsAsFactors = FALSE)
epost_df <- read.csv(file.path(data_dir, "event_posteriors.csv"), stringsAsFactors = FALSE)

seg_df <- seg_df %>%
  mutate(left_kb = tskit_left / 1000.0, right_kb = tskit_right / 1000.0)

bp_x   <- c(0, 150, 320, 480, 620, 760, 890, 1000, 1050)
x_lims <- c(-8, 1068)

# ---------------------------------------------------------------------------
# Track 1: Genome Architecture (4 representative karyotypes on 0..1,050 kb)
# ---------------------------------------------------------------------------
karyo_levels <- c(
  "Translocated (H8-H9)",
  "Insertion (+SEG_ins)",
  "Inverted (H4-H7)",
  "Standard (H0-H3)"
)
karyo_y <- setNames(1:4, karyo_levels)

build_track_chevrons <- function(karyo_name, inv_23 = FALSE, has_ins = FALSE, trx_67 = FALSE) {
  ym <- karyo_y[[karyo_name]]
  rows <- list()
  for (i in seq_len(nrow(seg_df))) {
    s <- seg_df[i, ]
    sid <- s$segment_id
    if (sid == "SEG_ins" && !has_ins) {
      ch <- make_chevron_df(s$left_kb + 2, s$right_kb - 2, ym, height = 0.42, strand = 1)
      ch$seg_id <- sid
      ch$karyo <- karyo_name
      ch$fill <- "#F4F6F7"
      ch$col <- ARRG_COLS$cached_light
      ch$lty <- "dashed"
      ch$lbl <- "Z=0"
      ch$lbl_col <- ARRG_COLS$cached_neutral
      rows[[length(rows) + 1]] <- ch
      next
    }
    strand <- if (inv_23 && sid %in% c("SEG_2", "SEG_3")) -1 else 1
    fill_c <- ARRG_COLS$standard_fill
    col_c  <- ARRG_COLS$standard
    if (inv_23 && sid %in% c("SEG_2", "SEG_3")) {
      fill_c <- ARRG_COLS$inverted_fill
      col_c  <- ARRG_COLS$inverted
    } else if (sid == "SEG_ins" && has_ins) {
      fill_c <- ARRG_COLS$insertion_fill
      col_c  <- ARRG_COLS$insertion
    } else if (trx_67 && sid %in% c("SEG_6", "SEG_7")) {
      fill_c <- ARRG_COLS$accent_purple_fill
      col_c  <- ARRG_COLS$accent_purple
    }
    ch <- make_chevron_df(s$left_kb + 2, s$right_kb - 2, ym, height = 0.44, strand = strand)
    ch$seg_id <- sid
    ch$karyo <- karyo_name
    ch$fill <- fill_c
    ch$col <- col_c
    ch$lty <- "solid"
    ch$lbl <- if (sid == "SEG_ins") "ins" else sub("SEG_", "S", sid)
    if (inv_23 && sid %in% c("SEG_2", "SEG_3")) ch$lbl <- paste0(ch$lbl, "(-)")
    if (trx_67 && sid %in% c("SEG_6", "SEG_7")) ch$lbl <- paste0(ch$lbl, "*")
    ch$lbl_col <- col_c
    rows[[length(rows) + 1]] <- ch
  }
  do.call(rbind, rows)
}

chev_df <- bind_rows(
  build_track_chevrons("Standard (H0-H3)",     inv_23 = FALSE, has_ins = FALSE, trx_67 = FALSE),
  build_track_chevrons("Inverted (H4-H7)",     inv_23 = TRUE,  has_ins = FALSE, trx_67 = FALSE),
  build_track_chevrons("Insertion (+SEG_ins)", inv_23 = FALSE, has_ins = TRUE,  trx_67 = FALSE),
  build_track_chevrons("Translocated (H8-H9)", inv_23 = FALSE, has_ins = FALSE, trx_67 = TRUE)
)
chev_df$poly_id <- paste(chev_df$karyo, chev_df$seg_id, sep = "__")

chev_lbls <- chev_df %>%
  group_by(poly_id, karyo, seg_id, lbl, lbl_col) %>%
  summarise(xm = mean(range(x)), ym = mean(range(y)), .groups = "drop")

p_t1 <- ggplot() +
  geom_vline(xintercept = bp_x, linetype = "dotted", colour = "#D5DBDB", linewidth = 0.35) +
  geom_polygon(data = chev_df,
               aes(x = x, y = y, group = poly_id, fill = I(fill), colour = I(col), linetype = I(lty)),
               linewidth = 0.50) +
  geom_text(data = chev_lbls, aes(x = xm, y = ym, label = lbl, colour = I(lbl_col)),
            size = 2.1, fontface = "bold") +
  # Inverted breakpoint adjacency arcs
  annotate("curve", x = 148, y = 3.23, xend = 478, yend = 3.23, curvature = -0.20,
           colour = ARRG_COLS$inverted, linewidth = 0.65) +
  annotate("curve", x = 152, y = 2.77, xend = 482, yend = 2.77, curvature = 0.20,
           colour = ARRG_COLS$inverted, linewidth = 0.65) +
  annotate("label", x = 315, y = 3.48, label = "t-t & h-h inv adjacencies",
           size = 1.85, fontface = "bold", colour = ARRG_COLS$inverted,
           fill = "white", linewidth = 0, label.padding = unit(0.05, "lines")) +
  # Insertion adjacency arcs (kept cleanly above/below Insertion track without touching Translocated label)
  annotate("curve", x = 620, y = 2.23, xend = 1002, yend = 2.23, curvature = -0.17,
           colour = ARRG_COLS$insertion, linewidth = 0.65) +
  annotate("curve", x = 1048, y = 1.77, xend = 622, yend = 1.77, curvature = -0.09,
           colour = ARRG_COLS$insertion, linewidth = 0.60, linetype = "longdash") +
  annotate("label", x = 815, y = 2.47, label = "SEG_4:t -> ins:h & ins:t -> SEG_5:h",
           size = 1.82, fontface = "bold", colour = ARRG_COLS$insertion,
           fill = "white", linewidth = 0, label.padding = unit(0.05, "lines")) +
  # Translocation breakpoint arc at 760 kb, label tucked cleanly below S6*/S7*
  annotate("curve", x = 752, y = 1.23, xend = 768, yend = 1.23, curvature = -0.55,
           colour = ARRG_COLS$accent_purple, linewidth = 0.78) +
  annotate("text", x = 755, y = 1.38, label = "chr1<->chr2_trx (0.91)",
           size = 1.8, fontface = "bold", colour = ARRG_COLS$accent_purple, hjust = 1) +
  annotate("text", x = 880, y = 0.60, label = "* translocated to chr2_trx",
           size = 1.8, fontface = "italic", colour = ARRG_COLS$accent_purple) +
  # Top segment span labels
  annotate("text", x = (seg_df$left_kb + seg_df$right_kb) / 2, y = 4.46,
           label = seg_df$segment_id, size = 2.05, fontface = "bold", colour = ARRG_COLS$ink) +
  scale_x_continuous(limits = x_lims, breaks = bp_x, expand = c(0.005, 0)) +
  scale_y_continuous(limits = c(0.48, 4.65), breaks = 1:4, labels = karyo_levels, expand = c(0, 0)) +
  labs(
    title = "Track 1   Genome Architecture Across Representative Karyotypes",
    subtitle = "Directional chevrons on 0-1,050 kb split-only homology axis with explicit head/tail breakpoint adjacencies",
    x = NULL, y = NULL
  ) +
  theme_arrg(base_size = 8.0) +
  theme(
    plot.title.position = "plot",
    panel.grid.major = element_blank(),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 7.0, face = "bold", colour = ARRG_COLS$ink, hjust = 1),
    plot.margin = margin(3, 6, 1, 6)
  )

# ---------------------------------------------------------------------------
# Track 2: Structure-Conditioned Recombination Rate (rmap)
# ---------------------------------------------------------------------------
rmap_main <- rmap_df %>% filter(x_kb <= 1000)
rmap_ins  <- rmap_df %>% filter(x_kb >= 1000)

p_t2 <- ggplot() +
  geom_vline(xintercept = bp_x, linetype = "dotted", colour = "#D5DBDB", linewidth = 0.35) +
  annotate("rect", xmin = 150, xmax = 480, ymin = 0, ymax = 2.38, fill = ARRG_COLS$inverted_fill, alpha = 0.28) +
  annotate("rect", xmin = 1000, xmax = 1050, ymin = 0, ymax = 2.38, fill = ARRG_COLS$insertion_fill, alpha = 0.38) +
  geom_ribbon(data = rmap_main, aes(x = x_kb, ymin = r_eff_cM_Mb, ymax = r0_cM_Mb),
              fill = ARRG_COLS$inverted_fill, alpha = 0.45) +
  geom_line(data = rmap_df, aes(x = x_kb, y = r0_cM_Mb, colour = "Homokaryotypic r0(x)"),
            linewidth = 0.72, linetype = "dashed") +
  geom_line(data = rmap_main, aes(x = x_kb, y = r_eff_cM_Mb, colour = "Heterokaryotypic r0(x) * kappa(x)"),
            linewidth = 0.92) +
  geom_line(data = rmap_ins, aes(x = x_kb, y = r_eff_cM_Mb),
            colour = ARRG_COLS$insertion, linewidth = 1.2) +
  scale_colour_manual(
    values = c("Homokaryotypic r0(x)" = ARRG_COLS$cached_neutral,
               "Heterokaryotypic r0(x) * kappa(x)" = ARRG_COLS$inverted),
    name = NULL
  ) +
  annotate("text", x = 144, y = 0.22, label = "BP suppression\n(kappa_min = 0.04)",
           hjust = 1, size = 1.85, colour = ARRG_COLS$dirty_damage, fontface = "bold", lineheight = 0.92) +
  annotate("text", x = 315, y = 1.07, label = "Interior recovery\n(l_in = 55 kb)",
           hjust = 0.5, size = 1.85, colour = ARRG_COLS$inverted, fontface = "bold", lineheight = 0.92) +
  annotate("text", x = 515, y = 0.48, label = "Exterior decay\n(l_out = 38 kb)",
           hjust = 0, size = 1.85, colour = ARRG_COLS$inverted, lineheight = 0.92) +
  annotate("text", x = 760, y = 0.22, label = "Trx BP dip",
           hjust = 0.5, size = 1.85, colour = ARRG_COLS$accent_purple, fontface = "bold") +
  annotate("text", x = 990, y = 0.34, label = "kappa=0\n(hemizyg.)",
           hjust = 1, size = 1.82, colour = ARRG_COLS$insertion, fontface = "bold", lineheight = 0.90) +
  annotate("segment", x = 992, xend = 1020, y = 0.26, yend = 0.04,
           colour = ARRG_COLS$insertion, linewidth = 0.5,
           arrow = arrow(length = unit(0.10, "cm"), type = "closed")) +
  scale_x_continuous(limits = x_lims, breaks = bp_x,
                     labels = function(x) paste0(x, ""), expand = c(0.005, 0)) +
  scale_y_continuous(limits = c(0, 2.38), breaks = c(0, 0.5, 1.0, 1.5, 2.0), expand = c(0, 0)) +
  labs(
    title = "Track 2   Structure-Conditioned Recombination Rate (rmap)",
    x = "Homology axis coordinate (kb)", y = "Rate (cM/Mb)"
  ) +
  theme_arrg(base_size = 8.0) +
  theme(
    plot.title.position = "plot",
    legend.position = c(0.24, 0.90),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.88), colour = NA),
    legend.margin = margin(1, 3, 1, 3),
    legend.text = element_text(size = 7.0),
    plot.margin = margin(2, 6, 2, 6)
  )

# ---------------------------------------------------------------------------
# Track 3: Shaded Anchor Cones + 4 Local Genealogies on unified 0..1,050 kb
# ---------------------------------------------------------------------------
tree_boxes <- data.frame(
  tree_id    = c("SEG_1", "SEG_2_3", "SEG_6_7", "SEG_ins"),
  title      = c("SEG_1 (Colinear)", "SEG_2-SEG_3 (Inversion)", "SEG_6-SEG_7 (Transloc.)", "SEG_ins (Insertion)"),
  anc_left   = c(0,   150, 760, 1000),
  anc_right  = c(150, 480, 1000, 1050),
  box_left   = c(10,  274, 538, 802),
  box_right  = c(244, 508, 772, 1036),
  cone_fill  = c(ARRG_COLS$standard_fill, ARRG_COLS$inverted_fill,
                 ARRG_COLS$accent_purple_fill, ARRG_COLS$insertion_fill),
  border_col = c(ARRG_COLS$standard, ARRG_COLS$inverted,
                 ARRG_COLS$accent_purple, ARRG_COLS$insertion)
)

tree_top_y <- 995
cone_top_y <- 1235

cone_polys <- do.call(rbind, lapply(seq_len(nrow(tree_boxes)), function(i) {
  b <- tree_boxes[i, ]
  data.frame(
    tree_id = b$tree_id,
    x = c(b$anc_left, b$anc_right, b$box_right, b$box_left),
    y = c(cone_top_y, cone_top_y, tree_top_y, tree_top_y),
    fill = b$cone_fill,
    col = b$border_col
  )
}))

map_tree_x <- function(x_raw, tid) {
  b <- tree_boxes[tree_boxes$tree_id == tid, ]
  pad <- 20
  (b$box_left + pad) + (x_raw / 9.0) * ((b$box_right - pad) - (b$box_left + pad))
}

nodes_mapped <- nodes_df %>%
  rowwise() %>%
  mutate(
    px = map_tree_x(x, tree_id),
    py = time_gen,
    node_col = case_when(
      tree_id == "SEG_ins" & z_active == 0 ~ ARRG_COLS$cached_light,
      tree_id == "SEG_ins" & z_active == 1 ~ ARRG_COLS$insertion,
      karyotype == "Standard"     ~ ARRG_COLS$standard,
      karyotype == "Inverted"     ~ ARRG_COLS$inverted,
      karyotype == "Translocated" ~ ARRG_COLS$accent_purple,
      TRUE                        ~ ARRG_COLS$ink
    )
  ) %>%
  ungroup()

edges_mapped <- edges_df %>%
  rowwise() %>%
  mutate(
    px_c = map_tree_x(x_child, tree_id),
    px_p = map_tree_x(x_parent, tree_id),
    edge_col = case_when(
      tree_id == "SEG_2_3" & child %in% c(4, 5, 6, 7, 19, 22, 24) ~ ARRG_COLS$inverted,
      tree_id == "SEG_6_7" & child %in% c(8, 9, 37) ~ ARRG_COLS$accent_purple,
      tree_id == "SEG_ins" ~ ARRG_COLS$insertion,
      TRUE ~ ARRG_COLS$standard
    )
  ) %>%
  ungroup()

v_segs <- edges_mapped %>% transmute(x = px_c, xend = px_c, y = t_child, yend = t_parent, col = edge_col)
h_segs <- edges_mapped %>% transmute(x = px_c, xend = px_p, y = t_parent, yend = t_parent, col = edge_col)

x_inv_star <- map_tree_x(8.125, "SEG_2_3")
x_trx_star <- map_tree_x(0.5, "SEG_6_7")
x_ins_star <- map_tree_x(2.125, "SEG_ins")

stars_df <- data.frame(
  x = c(x_inv_star, x_trx_star, x_ins_star),
  y = c(420, 610, 270),
  col = c(ARRG_COLS$inverted, ARRG_COLS$accent_purple, ARRG_COLS$insertion),
  lbl = c("t_inv=420", "t_trx=610", "t_ins=260"),
  lx = c(x_inv_star - 10, x_trx_star + 10, x_ins_star + 10),
  ly = c(445, 615, 290),
  hjust = c(1, 0, 0)
)

tip_nodes <- nodes_mapped %>%
  filter(is_sample == "True") %>%
  mutate(
    lbl_y = ifelse(is_herbarium == "True", py - 42, -45),
    lbl_x = ifelse(is_herbarium == "True" & x >= 7.5, px - 5, px),
    lbl_txt = ifelse(is_herbarium == "True", "H7*", label),
    lbl_alpha = ifelse(tree_id == "SEG_ins" & z_active == 0, 0.55, 1.0),
    pt_shape = ifelse(is_herbarium == "True", 23, 21)
  )

b2 <- tree_boxes[tree_boxes$tree_id == "SEG_2_3", ]

p_t3 <- ggplot() +
  geom_polygon(data = cone_polys,
               aes(x = x, y = y, group = tree_id, fill = I(fill), colour = I(col)),
               alpha = 0.42, linewidth = 0.32) +
  geom_rect(data = tree_boxes,
            aes(xmin = box_left, xmax = box_right, ymin = -95, ymax = tree_top_y, colour = I(border_col)),
            fill = "#FDFEFE", linewidth = 0.45) +
  geom_label(data = tree_boxes,
             aes(x = (box_left + box_right) / 2, y = tree_top_y - 48, label = title, colour = I(border_col)),
             fill = "white", size = 2.0, fontface = "bold", linewidth = 0.25, label.padding = unit(0.10, "lines")) +
  geom_segment(data = expand.grid(i = 1:4, yg = c(0, 200, 400, 600, 800)),
               aes(x = tree_boxes$box_left[i], xend = tree_boxes$box_right[i], y = yg, yend = yg),
               colour = "#EAEDED", linewidth = 0.3) +
  # Herbarium minimum-age bound line at t=180 in SEG_2_3, labeled in open space above H9
  annotate("segment", x = b2$box_left + 4, xend = b2$box_right - 4, y = 180, yend = 180,
           linetype = "dashed", colour = ARRG_COLS$dirty_damage, linewidth = 0.45) +
  annotate("segment", x = map_tree_x(5.7, "SEG_2_3"), xend = map_tree_x(5.7, "SEG_2_3"), y = 250, yend = 185,
           colour = ARRG_COLS$dirty_damage, linewidth = 0.35) +
  annotate("label", x = map_tree_x(5.7, "SEG_2_3"), y = 268, label = "a_u=180",
           size = 1.65, fontface = "bold", colour = ARRG_COLS$dirty_damage,
           fill = "white", linewidth = 0, label.padding = unit(0.04, "lines")) +
  # Insertion subtending stem above root N48
  annotate("segment", x = x_ins_star, xend = x_ins_star, y = 240, yend = 315,
           colour = ARRG_COLS$insertion, linewidth = 0.65, linetype = "dashed") +
  geom_segment(data = v_segs, aes(x = x, xend = xend, y = y, yend = yend, colour = I(col)), linewidth = 0.65) +
  geom_segment(data = h_segs, aes(x = x, xend = xend, y = y, yend = yend, colour = I(col)), linewidth = 0.65) +
  geom_point(data = stars_df, aes(x = x, y = y, fill = I(col)),
             shape = 24, size = 2.4, colour = "white", stroke = 0.4) +
  geom_text(data = stars_df, aes(x = lx, y = ly, label = lbl, colour = I(col), hjust = hjust),
            size = 1.85, fontface = "bold") +
  geom_point(data = tip_nodes,
             aes(x = px, y = py, fill = I(node_col), shape = I(pt_shape), alpha = I(lbl_alpha)),
             size = 2.0, colour = "white", stroke = 0.35) +
  geom_text(data = tip_nodes,
            aes(x = lbl_x, y = lbl_y, label = lbl_txt, colour = I(node_col), alpha = I(lbl_alpha)),
            size = 1.75, fontface = "bold") +
  annotate("text", x = map_tree_x(6.7, "SEG_ins"), y = 75, label = "Absent tips (Z=0)",
           size = 1.8, fontface = "italic", colour = ARRG_COLS$cached_neutral) +
  scale_x_continuous(limits = x_lims, breaks = bp_x, expand = c(0.005, 0)) +
  scale_y_continuous(limits = c(-105, cone_top_y), breaks = c(0, 200, 400, 600, 800), expand = c(0, 0)) +
  labs(
    title = "Track 3   Local Genealogies Linked by Shaded Homology Cones (tskit / ARRG)",
    x = NULL, y = "Time (gen)"
  ) +
  theme_arrg(base_size = 8.0) +
  theme(
    plot.title.position = "plot",
    panel.grid.major = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    plot.margin = margin(0, 6, 2, 6)
  )

# ---------------------------------------------------------------------------
# Track 4: Breakpoint Posterior Support & Event-Time Credible Bound Strip
# ---------------------------------------------------------------------------
rearr_df <- rearr_df %>%
  mutate(
    ev_lbl = case_when(
      event_id == "EV_INV_23" ~ "BC_1: Inv SEG_2-3",
      event_id == "EV_INS_45" ~ "BC_2: Ins SEG_ins",
      event_id == "EV_TRX_67" ~ "BC_3: Trx SEG_6-7"
    ),
    ev_col = case_when(
      event_type == "inversion"     ~ ARRG_COLS$inverted,
      event_type == "insertion"     ~ ARRG_COLS$insertion,
      event_type == "translocation" ~ ARRG_COLS$accent_purple
    ),
    ci_txt = sprintf("%.2f  (t=%d [%d,%d])", post_support, round(t_map_gen), round(t_ci_low), round(t_ci_high))
  )
rearr_df$ev_lbl <- factor(rearr_df$ev_lbl, levels = rev(rearr_df$ev_lbl))

p_t4_left <- ggplot(rearr_df, aes(y = ev_lbl)) +
  geom_col(aes(x = post_support, fill = I(ev_col)), width = 0.56, alpha = 0.85) +
  geom_text(aes(x = 0.03, label = ci_txt), hjust = 0, size = 2.0, fontface = "bold", colour = "white") +
  scale_x_continuous(limits = c(0, 1.05), breaks = c(0, 0.5, 1.0), expand = c(0, 0)) +
  labs(
    title = "Track 4A   Breakpoint Posterior Support",
    x = "Posterior adjacency support", y = NULL
  ) +
  theme_arrg(base_size = 8.0) +
  theme(
    plot.title.position = "plot",
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 7.0, face = "bold", colour = ARRG_COLS$ink),
    plot.margin = margin(2, 6, 4, 6)
  )

p_t4_right <- ggplot(epost_df, aes(x = time_gen)) +
  geom_ribbon(aes(ymin = 0, ymax = density_modern_only, fill = "Modern only"), alpha = 0.55) +
  geom_line(aes(y = density_modern_only, colour = "Modern only"), linewidth = 0.65, linetype = "dashed") +
  geom_ribbon(aes(ymin = 0, ymax = density_with_herbarium, fill = "Modern + Herbarium H7"), alpha = 0.55) +
  geom_line(aes(y = density_with_herbarium, colour = "Modern + Herbarium H7"), linewidth = 0.85) +
  geom_vline(xintercept = 180, linetype = "dashed", colour = ARRG_COLS$dirty_damage, linewidth = 0.55) +
  geom_vline(xintercept = 420, linetype = "dotted", colour = ARRG_COLS$inverted, linewidth = 0.55) +
  annotate("text", x = 190, y = 0.0063, label = "H7 bound\nt >= 180",
           hjust = 0, vjust = 1, size = 1.85, fontface = "bold", colour = ARRG_COLS$dirty_damage, lineheight = 0.9) +
  annotate("text", x = 420, y = 0.00635, label = "t_MAP = 420",
           hjust = 0.5, vjust = 0, size = 1.85, fontface = "bold", colour = ARRG_COLS$inverted) +
  scale_fill_manual(values = c("Modern only" = ARRG_COLS$cached_fill,
                               "Modern + Herbarium H7" = ARRG_COLS$inverted_fill), name = NULL) +
  scale_colour_manual(values = c("Modern only" = ARRG_COLS$cached_neutral,
                                 "Modern + Herbarium H7" = ARRG_COLS$inverted), name = NULL) +
  scale_x_continuous(limits = c(50, 950), breaks = c(100, 180, 420, 600, 800), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, 0.0072), expand = c(0, 0)) +
  labs(
    title = "Track 4B   Inversion Age Posterior Narrowing",
    x = "Inversion origin time (generations)", y = "Density"
  ) +
  theme_arrg(base_size = 8.0) +
  theme(
    plot.title.position = "plot",
    legend.position = c(0.80, 0.86),
    legend.background = element_rect(fill = alpha("white", 0.88), colour = NA),
    legend.margin = margin(1, 3, 1, 3),
    legend.text = element_text(size = 6.7),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(2, 6, 4, 6)
  )

p_t4 <- wrap_elements(full = (p_t4_left + p_t4_right + plot_layout(widths = c(1.0, 1.3))))

fig4 <- (p_t1 / p_t2 / p_t3 / p_t4) +
  plot_layout(heights = c(1.18, 0.92, 1.85, 0.88))

caption_txt <- paste(
  "Figure 4 (Illustrative single-realization simulation benchmark [sim-bench] example): Coupled sequence genealogies and genome architecture across a 1,050 kilobase (kb) locus in the Ancestral Recombination and Rearrangement Graph (ARRG) framework.",
  "Track 1: Four representative karyotypes—Standard (haplotypes H0–H3), Inverted across SEG_2–SEG_3 (H4–H7), Insertion (+SEG_ins), and Translocated across SEG_6–SEG_7 (H8–H9 onto chr2_trx)—are drawn as directional chevrons on the unified 0–1,050 kb split-only homology axis.",
  "Explicit breakpoint (BP) adjacency arcs link tail-to-tail (t-t) and head-to-head (h-h) inversion junctions at 150 and 480 kb, insertion boundaries (SEG_4:t -> ins:h and ins:t -> SEG_5:h), and the reciprocal translocation junction (chr1<->chr2_trx, posterior support 0.91) at 760 kb, while haplotypes lacking SEG_ins carry binary presence indicator Z = 0.",
  "Track 2: Structure-conditioned recombination rate computed by the rmap module, comparing the homokaryotypic baseline r_0(x) (grey dashed, centimorgans per megabase [cM/Mb]) against the heterokaryotypic effective rate r_0(x) * kappa(x) (orange/teal).",
  "Impaired meiotic synapsis near structural breakpoints sharply suppresses crossing-over (kappa_min = 0.04 at 150 and 480 kb, with a translocation [Trx] BP dip at 760 kb), recovering exponentially inside the inversion (interior length scale l_in = 55 kb via rare double crossovers or gene conversion) and decaying externally across flanking colinear sequence (exterior length scale l_out = 38 kb), whereas hemizygous SEG_ins [1,000, 1,050) kb experiences zero heterokaryotypic recombination (kappa = 0).",
  "Track 3: Four zoomed local genealogies in tree sequence toolkit (tskit) coordinates anchored by shaded homology cones to SEG_1, SEG_2–SEG_3, SEG_6–SEG_7, and SEG_ins.",
  "Recombination suppression traps SEG_2–SEG_3 into non-recombining standard and inverted clades descending from an inversion origin at t_inv = 420 generations (gen), with dated herbarium specimen H7* (sampling age a_u = 180 gen) enforcing a hard lower bound on inversion age and most recent common ancestor (MRCA) coalescence.",
  "SEG_6–SEG_7 isolates the translocated clade {H8, H9} (origin t_trx = 610 gen), and SEG_ins models an irreversible Dollo single-origin presence/absence variation (PAV) insertion (t_ins = 260 gen) over a variable leaf set where active carriers (Z = 1, teal) coalesce while non-carriers (Z = 0, grey) are ghosted.",
  "Track 4: Left (4A), posterior adjacency support across breakpoint clusters (BC_1–BC_3 from rearrangements.csv) with maximum a posteriori (MAP) origin ages and 95% credible intervals (CI): BC_1 inversion (0.96, t_MAP = 420 gen [290, 560]), BC_2 insertion (0.94, t_MAP = 260 gen [195, 340]), and BC_3 translocation (0.91, t_MAP = 610 gen [430, 790]).",
  "Right (4B), inversion-age posterior density showing how dated herbarium specimen H7* (a_u = 180 gen) truncates incompatible recent ages (t < 180 gen) and narrows the credible interval around t_MAP = 420 gen.",
  sep = "\n"
)

save_arrg_figure(fig4, out_dir, "fig04_flagship_arrg", width_in = 7.09, height_in = 8.9,
                 caption_text = caption_txt, dpi = 300)
