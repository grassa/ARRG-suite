#!/usr/bin/env Rscript
# Figure 7: Recombination Map Identifiability Across Data Modalities (Table 2)
# and Expected Information Gain per Unit Cost (Eq. 4.2)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

source("/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config/theme_arrg.R")

data_dir <- file.path(ARRG_ROOT, "data", "fig07_rmap_eig")
out_dir  <- file.path(ARRG_ROOT, "iterations", "fig07_rmap_eig", "v1_r_rmap_eig")

# ------------------------------------------------------------------------------
# Load CSV inputs
# ------------------------------------------------------------------------------
f2_df   <- read.csv(file.path(data_dir, "modality_f2_map.csv"))
rmap_df <- read.csv(file.path(data_dir, "rmap_modalities.csv"))
eig_df  <- read.csv(file.path(data_dir, "eig_assays.csv"))

# ------------------------------------------------------------------------------
# Panel A: 5 x-aligned genomic tracks over 0..760 kb (SEG_1..SEG_5)
# ------------------------------------------------------------------------------
seg_bar <- data.frame(
  xmin = c(0, 150, 320, 480, 620),
  xmax = c(150, 320, 480, 620, 760),
  lbl  = c("SEG_1", "SEG_2 (Inv)", "SEG_3 (Inv)", "SEG_4", "SEG_5"),
  fill = c(ARRG_COLS$standard_fill, ARRG_COLS$inverted_fill, ARRG_COLS$inverted_fill,
           ARRG_COLS$standard_fill, ARRG_COLS$standard_fill),
  col  = c(ARRG_COLS$standard, ARRG_COLS$inverted, ARRG_COLS$inverted,
           ARRG_COLS$standard, ARRG_COLS$standard)
)

add_inv_bg <- function(p) {
  p +
    annotate("rect", xmin = 150, xmax = 480, ymin = -Inf, ymax = Inf,
             fill = ARRG_COLS$inverted_fill, alpha = 0.36) +
    geom_vline(xintercept = c(150, 480), linetype = "dashed",
               colour = ARRG_COLS$inverted, linewidth = 0.4) +
    geom_vline(xintercept = c(320, 620), linetype = "dotted",
               colour = ARRG_COLS$ink_muted, linewidth = 0.3)
}

base_track_theme <- theme_arrg(base_size = 7.8) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title   = element_text(size = 7.9, face = "bold", margin = margin(b = 1)),
    plot.margin  = margin(1.5, 6, 1.5, 4)
  )

# Top segment header strip
p_seg <- ggplot(seg_bar) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill = fill, colour = col),
            linewidth = 0.38) +
  geom_text(aes(x = 0.5 * (xmin + xmax), y = 0.5, label = lbl, colour = col),
            size = 2.05, fontface = "bold") +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_x_continuous(breaks = c(0, 150, 320, 480, 620, 760), expand = c(0.01, 0)) +
  coord_cartesian(xlim = c(0, 760), ylim = c(0, 1)) +
  theme_arrg_void() +
  theme(plot.margin = margin(0, 6, 1, 4))

# Track 1: External Genetic Map (F2/RIL) with right Morgan scale
p_t1 <- add_inv_bg(ggplot(f2_df)) +
  geom_rect(aes(xmin = left_kb, xmax = right_kb, ymin = 0, ymax = rate_cM_Mb),
            fill = ARRG_COLS$standard_fill, colour = ARRG_COLS$standard,
            linewidth = 0.35, alpha = 0.85) +
  geom_line(data = rmap_df, aes(x = x_kb, y = r0_true),
            colour = ARRG_COLS$standard, linetype = "dashed", linewidth = 0.45, alpha = 0.8) +
  annotate("label", x = 748, y = 2.22, hjust = 1, vjust = 1,
           label = "r_0 anchored (coarse Morgan scale)",
           size = 1.95, fontface = "bold", colour = ARRG_COLS$standard,
           fill = alpha("white", 0.9), linewidth = 0.2, label.padding = unit(0.12, "lines")) +
  scale_x_continuous(breaks = c(0, 150, 320, 480, 620, 760), expand = c(0.01, 0)) +
  scale_y_continuous(
    breaks = c(0, 1, 2),
    sec.axis = sec_axis(~ . * 0.076, name = "Bin cM", breaks = c(0, 0.08, 0.16))
  ) +
  coord_cartesian(xlim = c(0, 760), ylim = c(0, 2.35)) +
  labs(title = "1. External Genetic Map (F2 / RIL)", y = "cM / Mb") +
  base_track_theme +
  theme(axis.title.y.right = element_text(size = 7.2, colour = ARRG_COLS$standard),
        axis.text.y.right  = element_text(size = 6.8, colour = ARRG_COLS$standard))

# Track 2: Admixture Ancestry Switches (scale confounded by 2 m(1-m) t_adm)
p_t2 <- add_inv_bg(ggplot(rmap_df, aes(x = x_kb, y = adm_switch_rate))) +
  geom_line(colour = ARRG_COLS$accent_purple, linewidth = 0.72) +
  annotate("segment", x = 735, xend = 735, y = 1.2, yend = 9.2,
           arrow = arrow(ends = "both", length = unit(0.11, "cm"), type = "closed"),
           colour = ARRG_COLS$accent_purple, linewidth = 0.5) +
  annotate("label", x = 315, y = 8.9,
           label = "Sharp \u03BA dip visible; scale confounded by 2 m_adm(1 \u2212 m_adm) t_adm",
           size = 1.95, fontface = "bold", colour = ARRG_COLS$accent_purple,
           fill = alpha("white", 0.90), linewidth = 0.2, label.padding = unit(0.14, "lines")) +
  scale_x_continuous(breaks = c(0, 150, 320, 480, 620, 760), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = c(0, 5, 10)) +
  coord_cartesian(xlim = c(0, 760), ylim = c(0, 11.2)) +
  labs(title = "2. Admixture Ancestry Switches", y = "Switch dens.") +
  base_track_theme

# Track 3: ARG Class-Stratified Exposure (hom vs het)
t3_df <- rbind(
  data.frame(x_kb = rmap_df$x_kb, val = rmap_df$arg_hom_4Ne_r, cls = "r\u0302(x | hom)"),
  data.frame(x_kb = rmap_df$x_kb, val = rmap_df$arg_het_4Ne_r, cls = "r\u0302(x | het)")
)
t3_df$cls <- factor(t3_df$cls, levels = c("r\u0302(x | hom)", "r\u0302(x | het)"))

p_t3 <- add_inv_bg(ggplot(t3_df, aes(x = x_kb, y = val, colour = cls))) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(
    values = c("r\u0302(x | hom)" = ARRG_COLS$standard, "r\u0302(x | het)" = ARRG_COLS$inverted),
    name = NULL
  ) +
  annotate("label", x = 315, y = 6.25,
           label = "Ratio isolates \u03BA(x); height \u221D 4N_e",
           size = 1.95, fontface = "bold", colour = ARRG_COLS$ink,
           fill = alpha("white", 0.90), linewidth = 0.2, label.padding = unit(0.13, "lines")) +
  scale_x_continuous(breaks = c(0, 150, 320, 480, 620, 760), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = c(0, 3, 6)) +
  coord_cartesian(xlim = c(0, 760), ylim = c(0, 7.2)) +
  labs(title = "3. ARG Class-Stratified Exposure", y = "4N_e r(x)") +
  base_track_theme +
  theme(
    legend.position = c(0.89, 0.80),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.88), colour = "#D5DBDB", linewidth = 0.2),
    legend.key.height = unit(0.22, "cm"),
    legend.key.width  = unit(0.28, "cm"),
    legend.text = element_text(size = 6.8),
    legend.margin = margin(1, 3, 1, 3)
  )

# Track 4: Genomic Covariate Prior
p_t4 <- add_inv_bg(ggplot(rmap_df, aes(x = x_kb))) +
  geom_ribbon(aes(ymin = mu_prior - sigma_prior, ymax = mu_prior + sigma_prior),
              fill = ARRG_COLS$cached_light, alpha = 0.35) +
  geom_line(aes(y = mu_prior), colour = ARRG_COLS$cached_neutral, linewidth = 0.75) +
  annotate("label", x = 315, y = 1.92,
           label = "Smooth covariate prior \u03BC_prior(s) \u00B1 \u03C3_s (no \u03BA structure)",
           size = 1.95, colour = ARRG_COLS$ink_muted,
           fill = alpha("white", 0.88), linewidth = 0.2, label.padding = unit(0.12, "lines")) +
  scale_x_continuous(breaks = c(0, 150, 320, 480, 620, 760), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = c(0.8, 1.4, 2.0)) +
  coord_cartesian(xlim = c(0, 760), ylim = c(0.65, 2.15)) +
  labs(title = "4. Genomic Covariate Prior", y = "cM / Mb") +
  base_track_theme

# Track 5: Fused Hierarchical Posterior (rmap) + Ground Truth
t5_post <- rbind(
  data.frame(x_kb = rmap_df$x_kb, est = rmap_df$r0_post, lo = rmap_df$r0_lo95, hi = rmap_df$r0_hi95,
             truth = rmap_df$r0_true, series = "r_0(x) (hom.)"),
  data.frame(x_kb = rmap_df$x_kb, est = rmap_df$rhet_post, lo = rmap_df$rhet_lo95, hi = rmap_df$rhet_hi95,
             truth = rmap_df$r_het_true, series = "r_0(x)\u03BA(x) (het.)")
)
t5_post$series <- factor(t5_post$series, levels = c("r_0(x) (hom.)", "r_0(x)\u03BA(x) (het.)"))

p_t5 <- add_inv_bg(ggplot(t5_post, aes(x = x_kb, colour = series, fill = series))) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.28, colour = NA) +
  geom_line(aes(y = est), linewidth = 0.72) +
  geom_line(aes(y = truth), linetype = "dashed", colour = ARRG_COLS$ink, linewidth = 0.42) +
  scale_colour_manual(
    values = c("r_0(x) (hom.)" = ARRG_COLS$standard, "r_0(x)\u03BA(x) (het.)" = ARRG_COLS$inverted),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("r_0(x) (hom.)" = ARRG_COLS$standard_fill, "r_0(x)\u03BA(x) (het.)" = ARRG_COLS$inverted_fill),
    name = NULL
  ) +
  annotate("text", x = 748, y = 0.22, hjust = 1,
           label = "95% CI ribbon; dashed = true rate",
           size = 1.9, fontface = "italic", colour = ARRG_COLS$ink_muted) +
  scale_x_continuous(breaks = c(0, 150, 320, 480, 620, 760), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = c(0, 1, 2)) +
  coord_cartesian(xlim = c(0, 760), ylim = c(0, 2.25)) +
  labs(
    title = "5. Fused Hierarchical Posterior (rmap)",
    x = "Homology Axis Position (kb)",
    y = "cM / Mb"
  ) +
  theme_arrg(base_size = 7.8) +
  theme(
    legend.position = c(0.18, 0.22),
    legend.background = element_rect(fill = alpha("white", 0.9), colour = "#D5DBDB", linewidth = 0.2),
    legend.key.height = unit(0.22, "cm"),
    legend.key.width  = unit(0.28, "cm"),
    legend.text = element_text(size = 6.8),
    legend.margin = margin(1, 3, 1, 3),
    plot.title = element_text(size = 7.9, face = "bold", margin = margin(b = 1)),
    plot.margin = margin(1.5, 6, 3, 4)
  )

# ------------------------------------------------------------------------------
# Panel B: Expected Information Gain per Unit Cost (Eq. 4.2)
# ------------------------------------------------------------------------------
# Iso-utility contours: U(i,a) = EIG / c_a = const -> EIG = U * c_a
# On a log10(x) vs linear(y) plot, y = U * x are curved exponential-like lines.
u_levels <- c(0.0354545, 0.025, 0.010, 0.005, 0.0015)
x_grid <- 10^seq(log10(9), log10(950), length.out = 400)
iso_df <- do.call(rbind, lapply(u_levels, function(u) {
  d <- data.frame(
    cost_usd = x_grid,
    eig_nats = u * x_grid,
    u_val = u,
    is_best_ray = abs(u - 0.0354545) < 1e-5
  )
  d[d$eig_nats <= 1.56, ]
}))

# Labels positioned cleanly without colliding with curves or neighboring labels
iso_lbls <- data.frame(
  u_val = u_levels,
  x = c(37.5, 62.5, 152.0, 302.0, 755.0),
  y = c(1.47, 1.50, 1.50, 1.50, 1.22),
  hjust = c(1.0, 0.0, 0.0, 0.0, 0.5),
  lbl = c("U = 0.0355 (best)", "0.025", "0.010", "0.005", "0.0015 nats/$"),
  col = c(ARRG_COLS$insertion, ARRG_COLS$ink_muted, ARRG_COLS$ink_muted,
          ARRG_COLS$ink_muted, ARRG_COLS$ink_muted),
  face = c("bold", "plain", "plain", "plain", "plain")
)

eig_df$best_flag <- eig_df$is_best == "True" | eig_df$is_best == TRUE
eig_df$pt_col <- ifelse(eig_df$best_flag, ARRG_COLS$insertion,
                 ifelse(eig_df$eig_nats > 1.0, ARRG_COLS$inverted,
                 ifelse(eig_df$cost_usd > 400 | eig_df$eig_nats < 0.2, ARRG_COLS$dirty_damage, ARRG_COLS$standard)))
eig_df$disp_lbl <- paste0(
  gsub("\n", " ", eig_df$label),
  sprintf("\n(U = %.4f: %s)", eig_df$utility_eig_per_usd, eig_df$rationale)
)

p_b <- ggplot() +
  geom_line(data = subset(iso_df, !is_best_ray),
            aes(x = cost_usd, y = eig_nats, group = u_val),
            colour = ARRG_COLS$cached_light, linetype = "dashed", linewidth = 0.45) +
  geom_line(data = subset(iso_df, is_best_ray),
            aes(x = cost_usd, y = eig_nats, group = u_val),
            colour = ARRG_COLS$insertion, linetype = "solid", linewidth = 0.9) +
  geom_text(data = iso_lbls,
            aes(x = x, y = y, label = lbl, colour = col, fontface = face, hjust = hjust),
            size = 2.0, vjust = 0) +
  geom_point(data = subset(eig_df, !best_flag),
             aes(x = cost_usd, y = eig_nats, colour = pt_col),
             size = 2.6) +
  geom_point(data = subset(eig_df, best_flag),
             aes(x = cost_usd, y = eig_nats),
             shape = 23, size = 3.8, fill = ARRG_COLS$insertion,
             colour = ARRG_COLS$ink, stroke = 0.8) +
  geom_label_repel(
    data = eig_df,
    aes(x = cost_usd, y = eig_nats, label = disp_lbl, colour = pt_col),
    size = 1.95, fontface = "bold", fill = alpha("white", 0.93),
    label.padding = unit(0.14, "lines"), label.size = 0.25,
    box.padding = unit(0.30, "lines"), point.padding = unit(0.25, "lines"),
    min.segment.length = 0, segment.size = 0.35, seed = 17,
    nudge_x = c(-0.08, 0.12, 0.15, 0.12, -0.20, -0.05),
    nudge_y = c(0.18, -0.16, -0.14, -0.18, -0.18, 0.18)
  ) +
  scale_colour_identity() +
  scale_x_log10(
    breaks = c(10, 20, 50, 100, 200, 500),
    labels = paste0("$", c(10, 20, 50, 100, 200, 500)),
    expand = c(0.01, 0)
  ) +
  scale_y_continuous(breaks = seq(0, 1.5, by = 0.3), expand = c(0.02, 0)) +
  coord_cartesian(xlim = c(9, 950), ylim = c(0, 1.62), clip = "off") +
  labs(
    title = "Expected Information Gain per Unit Cost (Eq. 4.2)",
    subtitle = "Curved iso-utility contours U(i, a) = EIG / c_a (straight in linear space, exponential on log-cost x-axis)",
    x = "Assay Cost c_a (USD, log10 scale)",
    y = "Expected Information Gain EIG(i, a) (nats)"
  ) +
  theme_arrg(base_size = 8) +
  theme(
    plot.title = element_text(size = 8.8, margin = margin(b = 1)),
    plot.subtitle = element_text(size = 7.1, margin = margin(b = 4)),
    plot.margin = margin(4, 6, 3, 4)
  )

# ------------------------------------------------------------------------------
# Combine Panel A (5 stacked tracks) and Panel B
# ------------------------------------------------------------------------------
fig7 <- (p_seg / p_t1 / p_t2 / p_t3 / p_t4 / p_t5 / p_b) +
  plot_layout(ncol = 1, heights = c(0.28, 0.92, 0.92, 0.92, 0.80, 1.12, 3.20)) +
  plot_annotation(
    tag_levels = list(c("A", "", "", "", "", "", "B")),
    title = "Figure 7: Recombination Map Identifiability & EIG-per-Cost Experimental Design",
    subtitle = "Illustrative multi-modality simulation over sim-bench SEG_1\u2013SEG_5 & decision-theoretic assay ranking (Table 2, Eq. 4.2)",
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
  "Figure 7 (Illustrative Multi-Modality Simulation and Decision Theory; Section 2.7, Table 2, and Section 4.3).",
  "Recombination-map structural identifiability in the recombination-rate estimation module (rmap) and cost-normalized",
  "experimental design. Under the factorization r(x, G_i, G_j) = r_0(x) kappa(x; G_i, G_j) eta, the product r_0 kappa eta",
  "is invariant to reciprocal rescaling of the baseline homokaryotypic rate r_0(x), structural suppression modifier",
  "kappa(x; G_i, G_j), and global biological scaling eta, creating a structural identifiability problem unless distinct",
  "data modalities anchor separate factors. Panel A aligns five tracks over 0-760 kilobases (kb) across homologous",
  "segments SEG_1 through SEG_5 (with the SEG_2-SEG_3 inversion [150, 480] kb shaded in orange):",
  "(1) an external second-generation filial intercross (F2) or recombinant inbred line (RIL) genetic map in coarse",
  "76 kb bins directly anchors the absolute Morgan scale of r_0 in centimorgans per megabase (cM/Mb; right axis:",
  "bin centimorgans), though coarse resolution and cross-specific eta can confound fine structure;",
  "(2) admixture ancestry switch densities reveal fine-scale r_0(x) profile and the sharp inversion suppression dip",
  "kappa(x), while absolute magnitude remains strictly confounded by 2 m_adm (1 - m_adm) t_adm;",
  "(3) ancestral recombination graph (ARG) and linkage disequilibrium (LD) class-stratified exposure contrasts",
  "homokaryotypic (hom) r_hat(x | hom) against heterokaryotypic (het) r_hat(x | het), where their ratio isolates",
  "kappa(x) while absolute levels scale proportionally to four times the effective population size (4 N_e);",
  "(4) a smooth genomic covariate prior mu_prior(s) +/- sigma_s regularizes marker-sparse segments without resolving",
  "kappa(x) independently; and (5) joint hierarchical inference in rmap fuses all sources into calibrated posteriors",
  "with 95% credible interval (CI) ribbons recovering both ground-truth r_0(x) and r_0(x) kappa(x).",
  "Panel B evaluates sequencing prioritization under Equation 4.2 by plotting Expected Information Gain EIG(i, a)",
  "(expected posterior entropy reduction in nats) against assay cost c_a in United States dollars (USD) on a log10",
  "horizontal axis across skim whole-genome sequencing (WGS), targeted presence/absence variation (PAV) junction capture,",
  "long reads, high-throughput chromosome conformation capture (Hi-C) proximity ligation, deep WGS, and deep assembly.",
  "Because iso-utility contours U(i, a) = EIG(i, a) / c_a = constant satisfy EIG = U * c_a, they trace exponentially",
  "rising curves on log-cost versus linear-EIG axes. Ranking by U(i, a) prioritizes cost-effective informative assays",
  "over maximal raw entropy reduction: Herbarium Inverted (Inv.) + 3x Skim WGS ($22 USD, EIG = 0.78 nats) attains",
  "the highest contour (U = 0.0355 nats/USD), outperforming higher-raw-EIG Long Reads (1.32 nats at $145 USD,",
  "U = 0.0091 nats/USD) and Deep Assembly (0.92 nats at $620 USD, U = 0.0015 nats/USD) in information gained per dollar."
)

save_arrg_figure(
  plot_obj = fig7,
  out_dir  = out_dir,
  stem     = "fig07_rmap_eig",
  width_in = 7.09,
  height_in = 8.45,
  caption_text = caption_txt,
  dpi = 300
)
