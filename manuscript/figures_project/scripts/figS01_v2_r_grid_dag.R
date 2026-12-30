#!/usr/bin/env Rscript
# Supplementary Figure S1 (v2) — Pure R (ggplot2 + ggforce)
# Standalone (block x pipeline-stage) Content-Addressed Dependency DAG & Table 3 Parallelism Tiers
#
# Outputs:
#   iterations/figS01_epoch_dag/v2_r_grid_dag/figS01_epoch_dag.{svg,pdf,png,txt}

suppressPackageStartupMessages({
  library(ggforce)
})

source("/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config/theme_arrg.R")

data_dir <- file.path(ARRG_ROOT, "data", "fig05_epoch_dag")
out_dir  <- file.path(ARRG_ROOT, "iterations", "figS01_epoch_dag", "v2_r_grid_dag")

nodes_raw <- read.csv(file.path(data_dir, "dag_nodes.csv"), stringsAsFactors = FALSE)
edges_raw <- read.csv(file.path(data_dir, "dag_edges.csv"), stringsAsFactors = FALSE)

dirty_root_ids   <- c("res_2", "cdbg_2", "blk_2", "mkr_2")
dirty_recomp_ids <- c("gl_2", "gp_2", "bp_c1")

# Grid coordinates: x in {1..5} for beta1..beta5; y by pipeline stage
coord_map <- list(
  res_2     = c(x = 1.0, y = 8.05, w = 0.88, h = 0.66),
  cdbg_2    = c(x = 2.0, y = 8.05, w = 0.88, h = 0.66),
  blk_1     = c(x = 1.0, y = 6.72, w = 0.88, h = 0.64),
  blk_2     = c(x = 2.0, y = 6.72, w = 0.88, h = 0.64),
  blk_3     = c(x = 3.0, y = 6.72, w = 0.88, h = 0.64),
  blk_4     = c(x = 4.0, y = 6.72, w = 0.88, h = 0.64),
  blk_5     = c(x = 5.0, y = 6.72, w = 0.88, h = 0.64),
  mkr_1     = c(x = 1.0, y = 5.72, w = 0.88, h = 0.64),
  mkr_2     = c(x = 2.0, y = 5.72, w = 0.88, h = 0.64),
  mkr_3     = c(x = 3.0, y = 5.72, w = 0.88, h = 0.64),
  mkr_4     = c(x = 4.0, y = 5.72, w = 0.88, h = 0.64),
  mkr_5     = c(x = 5.0, y = 5.72, w = 0.88, h = 0.64),
  gl_1      = c(x = 1.0, y = 4.72, w = 0.88, h = 0.64),
  gl_2      = c(x = 2.0, y = 4.72, w = 0.88, h = 0.64),
  gl_3      = c(x = 3.0, y = 4.72, w = 0.88, h = 0.64),
  gl_4      = c(x = 4.0, y = 4.72, w = 0.88, h = 0.64),
  gl_5      = c(x = 5.0, y = 4.72, w = 0.88, h = 0.64),
  gp_1      = c(x = 1.0, y = 3.72, w = 0.88, h = 0.64),
  gp_2      = c(x = 2.0, y = 3.72, w = 0.88, h = 0.64),
  gp_3      = c(x = 3.0, y = 3.72, w = 0.88, h = 0.64),
  gp_4      = c(x = 4.0, y = 3.72, w = 0.88, h = 0.64),
  gp_5      = c(x = 5.0, y = 3.72, w = 0.88, h = 0.64),
  bp_c1     = c(x = 1.5, y = 2.25, w = 1.52, h = 0.72),
  bp_c2     = c(x = 4.5, y = 2.25, w = 1.52, h = 0.72),
  glob_rmap = c(x = 3.0, y = 0.76, w = 2.18, h = 0.72)
)

nodes_df <- nodes_raw
nodes_df$x <- vapply(nodes_df$node_id, function(id) coord_map[[id]][["x"]], numeric(1))
nodes_df$y <- vapply(nodes_df$node_id, function(id) coord_map[[id]][["y"]], numeric(1))
nodes_df$w <- vapply(nodes_df$node_id, function(id) coord_map[[id]][["w"]], numeric(1))
nodes_df$h <- vapply(nodes_df$node_id, function(id) coord_map[[id]][["h"]], numeric(1))

nodes_df$role <- ifelse(
  nodes_df$node_id %in% dirty_root_ids, "dirty",
  ifelse(nodes_df$node_id %in% dirty_recomp_ids, "recomp", "cached")
)

nodes_df$fill_col <- ifelse(
  nodes_df$role == "dirty", ARRG_COLS$dirty_damage_fill,
  ifelse(nodes_df$role == "recomp", ARRG_COLS$amber_warn_fill, ARRG_COLS$cached_fill)
)
nodes_df$border_col <- ifelse(
  nodes_df$role == "dirty", ARRG_COLS$dirty_damage,
  ifelse(nodes_df$role == "recomp", ARRG_COLS$amber_warn, ARRG_COLS$cached_neutral)
)
nodes_df$badge_bg <- ifelse(
  nodes_df$role == "dirty", ARRG_COLS$dirty_damage,
  ifelse(nodes_df$role == "recomp", ARRG_COLS$amber_warn, "#D5DBDB")
)
nodes_df$badge_fg <- ifelse(nodes_df$role == "cached", "#2C3E50", "white")
nodes_df$title_col <- ifelse(
  nodes_df$role == "dirty", "#7B241C",
  ifelse(nodes_df$role == "recomp", "#7E5109", ARRG_COLS$ink)
)
nodes_df$border_lw <- ifelse(nodes_df$role == "cached", 0.45, 0.75)

format_title <- function(nid) {
  if (nid == "res_2")  return("Residual Assembly")
  if (nid == "cdbg_2") return("cDBG Component")
  if (grepl("^blk_", nid)) return(paste0("Block \u03b2", sub("^blk_", "", nid)))
  if (grepl("^mkr_", nid)) {
    i <- sub("^mkr_", "", nid)
    return(paste0("Marker m", i, if (i == "2") "*" else ""))
  }
  if (grepl("^gl_", nid))  return(paste0("GL(\u03b2", sub("^gl_", "", nid), ")"))
  if (grepl("^gp_", nid))  return(paste0("GP / T(\u03b2", sub("^gp_", "", nid), ")"))
  if (nid == "bp_c1")  return("Breakpoint Cluster c1  (\u00b13 l_out)")
  if (nid == "bp_c2")  return("Breakpoint Cluster c2  (\u00b13 l_out)")
  if (nid == "glob_rmap") return("Global rmap & Nuisance (drift < tol -> skip)")
  nid
}
nodes_df$title_lbl <- vapply(nodes_df$node_id, format_title, character(1))

nodes_df$badge_lbl <- ifelse(
  nodes_df$role == "dirty",
  paste0("DIRTY \u00b7 ", nodes_df$sha256_curr),
  ifelse(
    nodes_df$role == "recomp",
    paste0("RECOMP \u00b7 ", nodes_df$sha256_curr),
    paste0("CACHED \u00b7 ", nodes_df$sha256_curr)
  )
)
nodes_df$prev_lbl <- ifelse(
  nodes_df$role == "cached", "",
  paste0("prev: ", nodes_df$sha256_prev)
)

make_rounded_poly <- function(df, id_col = "node_id") {
  do.call(rbind, lapply(seq_len(nrow(df)), function(i) {
    r <- df[i, ]
    hw <- r$w / 2
    hh <- r$h / 2
    data.frame(
      poly_id = r[[id_col]],
      x = c(r$x - hw, r$x + hw, r$x + hw, r$x - hw),
      y = c(r$y - hh, r$y - hh, r$y + hh, r$y + hh),
      fill_col = r$fill_col,
      border_col = r$border_col,
      border_lw = r$border_lw,
      stringsAsFactors = FALSE
    )
  }))
}
node_polys <- make_rounded_poly(nodes_df)

badge_df <- nodes_df
badge_df$bw <- badge_df$w - 0.08
badge_df$bh <- 0.17
badge_df$by <- ifelse(badge_df$role == "cached", badge_df$y - 0.12, badge_df$y - 0.05)

# Tier swimlane boxes (equal 0.40 inter-tier spacing between T2/T3 and T3/T4)
tiers_df <- data.frame(
  tier = c("T1", "T2", "T3", "T4"),
  xmin = -1.18,
  xmax = 5.52,
  ymin = c(7.50, 3.22, 1.70, 0.22),
  ymax = c(8.56, 7.18, 2.82, 1.30),
  fill = c("#FCFDFD", "#F8FBFE", "#FEF9F3", "#F8F9F9"),
  border = c("#5D6D7E", ARRG_COLS$standard, ARRG_COLS$inverted, ARRG_COLS$cached_neutral),
  title = c(
    "Tier 1: Streaming\nPer-Library",
    "Tier 2: Embarrassingly\nParallel Per-Block",
    "Tier 3: Neighborhood-\nCoupled",
    "Tier 4: Sparse\nGlobal"
  ),
  sub = c(
    "O(N_reads,l) time;\nstatic frozen dict",
    "Sharded across P workers;\ninvalidates B_dirty only\n(PBWT indices cached)",
    "Incident blocks around\nC_dirty (\u00b13 l_out window)",
    "Cohort hyperparameters;\nskip if drift < tol"
  ),
  y_title = c(8.22, 6.88, 2.44, 0.96),
  y_sub   = c(7.80, 6.38, 1.98, 0.50),
  stringsAsFactors = FALSE
)

stage_lbls <- data.frame(
  x = -1.08,
  y = c(5.72, 4.72, 3.72),
  lbl = c(
    "Marker Selection\n(graph-mark)",
    "Genotype Likelihoods\n(GL evaluation)",
    "Genotype Posteriors\n& Local Tree T(\u03b2)"
  ),
  stringsAsFactors = FALSE
)

col_headers <- data.frame(
  x = 1:5,
  y = 8.75,
  lbl = c("Col. \u03b21", "Col. \u03b22 (edit)", "Col. \u03b23", "Col. \u03b24", "Col. \u03b25"),
  is_dirty = c(FALSE, TRUE, FALSE, FALSE, FALSE),
  stringsAsFactors = FALSE
)

node_lookup <- setNames(seq_len(nrow(nodes_df)), nodes_df$node_id)

straight_edges <- list()
bezier_edges   <- list()

for (i in seq_len(nrow(edges_raw))) {
  s_id <- edges_raw$src[i]
  d_id <- edges_raw$dst[i]
  s <- nodes_df[node_lookup[[s_id]], ]
  d <- nodes_df[node_lookup[[d_id]], ]

  if (s_id %in% dirty_root_ids && d_id %in% dirty_root_ids) {
    ecol <- ARRG_COLS$dirty_damage; elw <- 0.85; elty <- "solid"
  } else if ((s_id %in% c(dirty_root_ids, dirty_recomp_ids)) && d_id %in% dirty_recomp_ids) {
    ecol <- ARRG_COLS$amber_warn; elw <- 0.82; elty <- "solid"
  } else if (s_id == "gp_1" && d_id == "bp_c1") {
    ecol <- ARRG_COLS$cached_neutral; elw <- 0.55; elty <- "dashed"
  } else if (s_id == "bp_c1" && d_id == "glob_rmap") {
    ecol <- ARRG_COLS$amber_warn; elw <- 0.65; elty <- "dashed"
  } else {
    ecol <- ARRG_COLS$cached_light; elw <- 0.50; elty <- "solid"
  }

  if (s_id == "res_2" && d_id == "cdbg_2") {
    straight_edges[[length(straight_edges) + 1]] <- data.frame(
      x = s$x + s$w / 2 + 0.01, xend = d$x - d$w / 2 - 0.02,
      y = s$y, yend = d$y,
      col = ecol, lw = elw, lty = elty, stringsAsFactors = FALSE
    )
  } else if (abs(s$x - d$x) < 1e-6) {
    straight_edges[[length(straight_edges) + 1]] <- data.frame(
      x = s$x, xend = d$x,
      y = s$y - s$h / 2 - 0.01, yend = d$y + d$h / 2 + 0.025,
      col = ecol, lw = elw, lty = elty, stringsAsFactors = FALSE
    )
  } else {
    y0 <- s$y - s$h / 2 - 0.01
    y1 <- d$y + d$h / 2 + 0.025
    ym <- (y0 + y1) / 2
    x0 <- s$x
    x1 <- d$x
    if (d_id %in% c("bp_c1", "bp_c2")) {
      x1 <- d$x + ifelse(s$x < d$x, -0.25, 0.25)
    } else if (d_id == "glob_rmap") {
      x1 <- d$x + ifelse(s$x < d$x, -0.32, 0.32)
    }
    bezier_edges[[length(bezier_edges) + 1]] <- data.frame(
      eid = paste0(s_id, "_", d_id),
      x = c(x0, x0, x1, x1),
      y = c(y0, ym, ym, y1),
      col = ecol, lw = elw, lty = elty, stringsAsFactors = FALSE
    )
  }
}

straight_df <- do.call(rbind, straight_edges)
bezier_df   <- do.call(rbind, bezier_edges)

leg_y <- 9.16
leg_items <- data.frame(
  x = c(0.75, 2.55, 4.45),
  w = c(1.48, 1.72, 1.65),
  h = 0.34,
  fill = c(ARRG_COLS$dirty_damage_fill, ARRG_COLS$amber_warn_fill, ARRG_COLS$cached_fill),
  border = c(ARRG_COLS$dirty_damage, ARRG_COLS$amber_warn, ARRG_COLS$cached_neutral),
  tcol = c("#7B241C", "#7E5109", ARRG_COLS$ink),
  lbl = c(
    "Invalidated (Dirty)  [new sha256]",
    "Recomputed Downstream  [updated]",
    "Cache Hit  [sha256_curr = prev]"
  ),
  stringsAsFactors = FALSE
)

p_dag <- ggplot() +
  geom_rect(data = tiers_df,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                fill = fill, colour = border),
            linetype = "dashed", linewidth = 0.50) +
  scale_fill_identity() +
  scale_colour_identity() +
  annotate("rect", xmin = 1.50, xmax = 2.50, ymin = 3.28, ymax = 7.16,
           fill = ARRG_COLS$dirty_damage_fill, alpha = 0.18,
           colour = ARRG_COLS$dirty_damage, linetype = "dotted", linewidth = 0.30) +
  annotate("segment", x = c(1, 3, 4, 5), xend = c(1, 3, 4, 5),
           y = 3.35, yend = 7.10, colour = "#D5DBDB", linewidth = 0.25, linetype = "dotted") +
  geom_text(data = col_headers,
            aes(x = x, y = y, label = lbl,
                colour = ifelse(is_dirty, ARRG_COLS$dirty_damage, ARRG_COLS$ink_muted)),
            size = 2.20, fontface = "bold") +
  geom_text(data = tiers_df,
            aes(x = -1.08, y = y_title, label = title, colour = border),
            hjust = 0, vjust = 0.5, size = 2.28, fontface = "bold", lineheight = 0.92) +
  geom_text(data = tiers_df,
            aes(x = -1.08, y = y_sub, label = sub),
            colour = ARRG_COLS$ink_muted,
            hjust = 0, vjust = 0.5, size = 1.84, lineheight = 0.92) +
  geom_text(data = stage_lbls,
            aes(x = x, y = y, label = lbl),
            colour = ARRG_COLS$ink_muted,
            hjust = 0, vjust = 0.5, size = 1.84, fontface = "italic", lineheight = 0.92) +
  annotate("segment", x = 0.42, xend = 0.42, y = 0.27, yend = 8.52,
           colour = "#D5DBDB", linewidth = 0.35) +
  geom_segment(data = straight_df,
               aes(x = x, xend = xend, y = y, yend = yend,
                   colour = col, linewidth = lw, linetype = lty),
               arrow = arrow(length = unit(0.05, "in"), type = "closed")) +
  ggforce::geom_bezier(data = bezier_df,
                       aes(x = x, y = y, group = eid,
                           colour = col, linewidth = lw, linetype = lty),
                       arrow = arrow(length = unit(0.05, "in"), type = "closed")) +
  scale_linewidth_identity() +
  scale_linetype_identity() +
  annotate("label", x = 1.06, y = 3.02, label = "cached read",
           size = 1.82, colour = ARRG_COLS$ink_muted, fill = "white",
           linewidth = 0, label.padding = unit(0.08, "lines")) +
  annotate("label", x = 2.09, y = 1.50, label = "drift < tol (skip)",
           size = 1.82, fontface = "bold", colour = "#7E5109", fill = "white",
           linewidth = 0.18, label.padding = unit(0.08, "lines")) +
  ggforce::geom_shape(data = node_polys,
                      aes(x = x, y = y, group = poly_id,
                          fill = fill_col, colour = border_col, linewidth = border_lw),
                      radius = unit(2.8, "pt")) +
  geom_rect(data = badge_df,
            aes(xmin = x - bw / 2, xmax = x + bw / 2,
                ymin = by - bh / 2, ymax = by + bh / 2,
                fill = badge_bg),
            colour = NA) +
  geom_text(data = nodes_df,
            aes(x = x, y = ifelse(role == "cached", y + 0.11, y + 0.15),
                label = title_lbl, colour = title_col),
            size = 2.18, fontface = "bold") +
  geom_text(data = badge_df,
            aes(x = x, y = by, label = badge_lbl, colour = badge_fg),
            family = "Menlo", size = 1.48, fontface = "bold") +
  geom_text(data = nodes_df[nodes_df$role != "cached", ],
            aes(x = x, y = y - 0.22, label = prev_lbl),
            family = "Menlo", size = 1.42, colour = ARRG_COLS$ink_muted) +
  annotate("text", x = -1.12, y = leg_y, label = "SHA-256 Cache State:",
           hjust = 0, vjust = 0.5, size = 2.18, fontface = "bold", colour = ARRG_COLS$ink) +
  geom_rect(data = leg_items,
            aes(xmin = x - w / 2, xmax = x + w / 2,
                ymin = leg_y - h / 2, ymax = leg_y + h / 2,
                fill = fill, colour = border),
            linewidth = 0.45) +
  geom_text(data = leg_items,
            aes(x = x, y = leg_y, label = lbl, colour = tcol),
            size = 1.92, fontface = "bold") +
  coord_cartesian(xlim = c(-1.22, 5.56), ylim = c(0.14, 9.42), expand = FALSE) +
  labs(
    title = "Supplementary Figure S1: Content-Addressed Dependency DAG (G_dep) & Table 3 Parallelism Tiers",
    subtitle = "Architectural schematic \u2014 Pure-R (block x pipeline-stage) geometric grid layout (v2)"
  ) +
  theme_arrg_void(base_size = 8.0) +
  theme(
    plot.title = element_text(family = "Helvetica", size = 9.8, face = "bold",
                              colour = ARRG_COLS$ink, hjust = 0, margin = margin(b = 2)),
    plot.subtitle = element_text(family = "Helvetica", size = 7.7,
                                 colour = ARRG_COLS$ink_muted, hjust = 0, margin = margin(b = 4)),
    plot.title.position = "plot",
    plot.margin = margin(5, 5, 4, 5)
  )

caption_text <- paste0(
  "Supplementary Figure S1 (v2 — Pure-R Grid DAG). Content-addressed dependency directed acyclic graph (DAG) G_dep ",
  "and Table 3 parallelism tiers rendered in a strict (block x pipeline-stage) geometric grid layout (architectural schematic). ",
  "Following slow-lane promotion in the Figure 5 leave-one-individual-out (LOO) admission gate (triggered either by ",
  "excess novelty mass nu > tau_nu or by a structural junction contradiction), incremental propagation executes across ",
  "four Table 3 parallelism tiers spanning five colinear blocks (beta1..beta5) and two breakpoint clusters (c1, c2). ",
  "Each node tracks a 12-character truncated Secure Hash Algorithm 256-bit (SHA-256) digest of its upstream inputs and ",
  "parameters (sha256_curr vs. sha256_prev). In Tier 1 (Streaming Per-Library; O(N_reads,l) time with a static frozen ",
  "dictionary), a marker edit initiated in block beta2 invalidates only Residual Assembly (4bc66f6a4247 -> cf1483ac690c) ",
  "and its compacted colored de Bruijn graph (cDBG) component (00dc604aa564 -> fc4bdea7af2d; crimson DIRTY badges). ",
  "In Tier 2 (Embarrassingly Parallel Per-Block across P workers), invalidation is isolated to the dirty block set ",
  "B_dirty = {beta2}: Block beta2 (4626910c0399 -> 8b7542bcbe44) and Marker m2* (66783488bfd3 -> 1ff232f3c607) are ",
  "invalidated, driving downstream recomputation (amber RECOMP badges) of genotype likelihood GL(beta2) ",
  "(ee254f5bbb76 -> 22a2aa8b9b07) and genotype posterior with local tree GP / T(beta2) (d4e460db1ce2 -> 8d7ba9e2972b). ",
  "All unaffected blocks (beta1, beta3..beta5) and their positional Burrows-Wheeler transform (PBWT) indices, markers, ",
  "GLs, and GP/T artifacts yield exact SHA-256 cache hits (sha256_curr = sha256_prev; slate CACHED badges). In Tier 3 ",
  "(Neighborhood-Coupled), recomputation reaches only incident breakpoint cluster c1 within its +/- 3 l_out flanking ",
  "window (09a2b2224c9f -> c68f15acd367), reading GP / T(beta1) via a cached edge while leaving cluster c2 ",
  "(443db2f4f643) untouched. In Tier 4 (Sparse Global), global recombination rate map (rmap) and nuisance ",
  "hyperparameters (e5a2ed8eea56) skip updating because sufficient-statistic drift from c1 remains below tolerance (tol)."
)

save_arrg_figure(
  plot_obj = p_dag,
  out_dir = out_dir,
  stem = "figS01_epoch_dag",
  width_in = 7.09,
  height_in = 5.75,
  caption_text = caption_text,
  dpi = 300
)
