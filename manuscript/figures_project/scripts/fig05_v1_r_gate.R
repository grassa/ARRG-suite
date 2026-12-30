#!/usr/bin/env Rscript
# Figure 5 (v1) — Standalone Main-Text Figure: Dependency-Driven Epoch Admission Gate
# Fast-Lane vs. Slow-Lane Routing under LOO Depth/Damage-Matched Null Novelty Mass
#
# Outputs:
#   iterations/fig05_epoch_dag/v1_r_gate/fig05_epoch_dag.{svg,pdf,png,txt}

source("/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config/theme_arrg.R")

data_path <- file.path(ARRG_ROOT, "data", "fig05_epoch_dag", "novelty_loo.csv")
out_dir   <- file.path(ARRG_ROOT, "iterations", "fig05_epoch_dag", "v1_r_gate")

df <- read.csv(data_path, stringsAsFactors = FALSE)

null_df <- df[grepl("^LOO Null", df$cohort), , drop = FALSE]
lib_df  <- df[!grepl("^LOO Null", df$cohort), , drop = FALSE]

tau_nu <- 0.095

# Bounded KDE on [0, 0.16] via boundary reflection at 0
vals <- null_df$nu
reflected <- c(-vals, vals)
dens <- density(reflected, from = 0, to = 0.16, n = 512, bw = 0.009)
dens_df <- data.frame(x = dens$x, y = dens$y * 2.0)

y_at_tau <- approx(dens_df$x, dens_df$y, xout = tau_nu)$y
dens_fast <- rbind(dens_df[dens_df$x < tau_nu, ], data.frame(x = tau_nu, y = y_at_tau))
dens_slow <- rbind(data.frame(x = tau_nu, y = y_at_tau), dens_df[dens_df$x > tau_nu, ])

# Generous vertical headroom above KDE peak (~15.4) so top labels never crowd borders
max_dens <- max(dens_df$y)
ymax <- max_dens * 1.44

fast_libs   <- lib_df[grepl("^Fast-Lane", lib_df$cohort), ]
outlier_lib <- lib_df[grepl("Novel Outlier", lib_df$cohort), ]
junc_lib    <- lib_df[grepl("Junction Contradiction", lib_df$cohort), ]

fast_libs$lbl   <- c("Lib A\n0.032", "Lib B\n0.048", "Lib C\n0.068")
fast_libs$x_lbl <- c(0.028, 0.047, 0.071)
fast_libs$y_pt  <- 1.05
fast_libs$y_lbl <- 3.65

p_gate <- ggplot() +
  # Regime background shading
  annotate("rect", xmin = 0, xmax = tau_nu, ymin = 0, ymax = ymax,
           fill = ARRG_COLS$standard_fill, alpha = 0.24) +
  annotate("rect", xmin = tau_nu, xmax = 0.16, ymin = 0, ymax = ymax,
           fill = ARRG_COLS$dirty_damage_fill, alpha = 0.28) +
  # Density fills: fast-lane bulk vs slow-lane tail
  geom_ribbon(data = dens_fast, aes(x = x, ymin = 0, ymax = y),
              fill = ARRG_COLS$standard_fill, alpha = 0.78) +
  geom_ribbon(data = dens_slow, aes(x = x, ymin = 0, ymax = y),
              fill = ARRG_COLS$dirty_damage_fill, alpha = 0.90) +
  geom_line(data = dens_fast, aes(x = x, y = y),
            colour = ARRG_COLS$standard, linewidth = 0.85) +
  geom_line(data = dens_slow, aes(x = x, y = y),
            colour = ARRG_COLS$dirty_damage, linewidth = 0.95) +
  # Rug of LOO null draws
  geom_rug(data = null_df, aes(x = nu), sides = "b",
           colour = ARRG_COLS$cached_neutral, alpha = 0.28, length = unit(0.024, "npc")) +
  # Threshold tau_nu = 0.095 (stopped cleanly below top zone-header band)
  annotate("segment", x = tau_nu, xend = tau_nu, y = 0, yend = ymax * 0.86,
           linetype = "dashed", colour = ARRG_COLS$dirty_damage, linewidth = 0.75) +
  annotate("label", x = tau_nu, y = ymax * 0.915,
           label = "Gate ~ tau[nu] == 0.095 ~ '(3.5% tail)'",
           parse = TRUE,
           hjust = 0.5, vjust = 0.5, size = 2.40, fontface = "bold",
           colour = ARRG_COLS$dirty_damage, fill = "white",
           linewidth = 0.28, label.padding = unit(0.18, "lines")) +
  # Zone headers with ample headroom below top border
  annotate("text", x = 0.0035, y = ymax * 0.92,
           label = "FAST LANE: Frozen-dictionary streaming",
           hjust = 0, vjust = 0.5, size = 2.65, fontface = "bold",
           colour = ARRG_COLS$standard) +
  annotate("text", x = 0.1575, y = ymax * 0.92,
           label = "SLOW LANE: Catalog + DAG update",
           hjust = 1, vjust = 0.5, size = 2.55, fontface = "bold",
           colour = ARRG_COLS$dirty_damage) +
  # Null distribution label
  annotate("text", x = 0.0235, y = max_dens * 0.72,
           label = "LOO Null (n = 600)\ndepth/damage-matched",
           hjust = 0.5, size = 2.25, lineheight = 0.95,
           colour = ARRG_COLS$ink_muted, fontface = "italic") +
  # Explanatory callout/legend summarizing the two slow-lane promotion triggers
  annotate("rect", xmin = 0.0985, xmax = 0.1575, ymin = ymax * 0.53, ymax = ymax * 0.81,
           fill = "white", alpha = 0.94, colour = "#D5DBDB", linewidth = 0.35) +
  annotate("text", x = 0.101, y = ymax * 0.755,
           label = "Slow-Lane Promotion Triggers (OR):",
           hjust = 0, vjust = 0.5, size = 2.15, fontface = "bold",
           colour = ARRG_COLS$ink) +
  annotate("point", x = 0.1025, y = ymax * 0.665,
           shape = 24, size = 2.5, stroke = 0.55,
           fill = ARRG_COLS$dirty_damage, colour = "white") +
  annotate("text", x = 0.1055, y = ymax * 0.665,
           label = "nu > tau[nu] ~ '(0.095 novelty tail)'",
           parse = TRUE, hjust = 0, vjust = 0.5, size = 2.02,
           colour = ARRG_COLS$dirty_damage) +
  annotate("point", x = 0.1025, y = ymax * 0.585,
           shape = 23, size = 2.5, stroke = 0.55,
           fill = ARRG_COLS$inverted, colour = "white") +
  annotate("text", x = 0.1055, y = ymax * 0.585,
           label = "Junction contradiction (any \u03bd)",
           hjust = 0, vjust = 0.5, size = 2.02,
           colour = ARRG_COLS$inverted) +
  # Fast-Lane Libraries A, B, C
  geom_segment(data = fast_libs,
               aes(x = nu, xend = nu, y = 0, yend = y_pt),
               colour = ARRG_COLS$standard, linewidth = 0.55) +
  geom_segment(data = fast_libs,
               aes(x = nu, xend = x_lbl, y = y_pt + 0.3, yend = y_lbl - 0.78),
               colour = ARRG_COLS$standard, linewidth = 0.35, alpha = 0.75) +
  geom_point(data = fast_libs,
             aes(x = nu, y = y_pt),
             shape = 21, size = 2.75, stroke = 0.7,
             fill = ARRG_COLS$standard, colour = "white") +
  geom_label(data = fast_libs,
             aes(x = x_lbl, y = y_lbl, label = lbl),
             size = 2.15, lineheight = 0.90, colour = ARRG_COLS$standard,
             fill = "white", alpha = 0.94, linewidth = 0.22,
             label.padding = unit(0.14, "lines")) +
  # Slow-Lane Junction Contradiction (low nu = 0.054, routed via adjacency conflict)
  geom_segment(data = junc_lib,
               aes(x = nu, xend = nu, y = 0, yend = 10.6),
               colour = ARRG_COLS$inverted, linetype = "dotted", linewidth = 0.72) +
  geom_point(data = junc_lib,
             aes(x = nu, y = 1.05),
             shape = 23, size = 3.25, stroke = 0.7,
             fill = ARRG_COLS$inverted, colour = "white") +
  annotate("curve", x = 0.068, y = 11.4, xend = 0.0552, yend = 1.90,
           curvature = 0.20,
           arrow = arrow(length = unit(0.055, "in"), type = "closed"),
           colour = ARRG_COLS$inverted, linewidth = 0.65) +
  annotate("label", x = 0.092, y = 12.6,
           label = "atop(bold('Slow-Lane: Junction Contradiction (' * nu == 0.054 * ')'), 'Low ' * nu * ', but contradicts stored cDBG adjacencies')",
           parse = TRUE,
           hjust = 1, vjust = 0.5, size = 2.15, lineheight = 0.95,
           colour = ARRG_COLS$inverted, fill = ARRG_COLS$inverted_fill,
           linewidth = 0.3, label.padding = unit(0.20, "lines")) +
  # Slow-Lane Novel Outlier (nu = 0.138 > tau_nu)
  geom_segment(data = outlier_lib,
               aes(x = nu, xend = nu, y = 0, yend = 1.15),
               colour = ARRG_COLS$dirty_damage, linewidth = 0.72) +
  geom_point(data = outlier_lib,
             aes(x = nu, y = 1.15),
             shape = 24, size = 3.25, stroke = 0.7,
             fill = ARRG_COLS$dirty_damage, colour = "white") +
  annotate("curve", x = 0.128, y = 6.2, xend = 0.1375, yend = 2.05,
           curvature = -0.18,
           arrow = arrow(length = unit(0.055, "in"), type = "closed"),
           colour = ARRG_COLS$dirty_damage, linewidth = 0.65) +
  annotate("label", x = 0.128, y = 7.55,
           label = "atop(bold('Slow-Lane Novel Outlier (' * nu == 0.138 * ')'), 'Exceeds ' * tau[nu] * '; triggers ' * beta[2] ~ 'marker edit in ' * G[dep])",
           parse = TRUE,
           hjust = 0.5, vjust = 0.5, size = 2.15, lineheight = 0.95,
           colour = ARRG_COLS$dirty_damage, fill = ARRG_COLS$dirty_damage_fill,
           linewidth = 0.3, label.padding = unit(0.20, "lines")) +
  scale_x_continuous(
    limits = c(0, 0.16),
    breaks = seq(0, 0.15, by = 0.03),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  scale_y_continuous(
    limits = c(0, ymax),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    title = "Figure 5: Dependency-Driven Epoch Admission Gate (Fast-Lane vs. Slow-Lane Routing)",
    subtitle = "Architectural schematic & simulated leave-one-individual-out (LOO) depth/damage-matched null novelty gate",
    x = expression(bold("Novelty mass") ~ nu ~ bold("(high-support non-catalog") ~ italic(k) * bold("-mer fraction)")),
    y = "LOO null density"
  ) +
  theme_arrg(base_size = 8.2) +
  theme(
    plot.title = element_text(size = 10.0, face = "bold", colour = ARRG_COLS$ink,
                              hjust = 0, margin = margin(b = 2)),
    plot.subtitle = element_text(size = 7.8, colour = ARRG_COLS$ink_muted,
                                 hjust = 0, margin = margin(b = 6)),
    plot.title.position = "plot",
    plot.margin = margin(6, 7, 5, 5),
    panel.grid.minor = element_blank()
  )

caption_text <- paste0(
  "Figure 5. Dependency-driven epoch admission gate: fast-lane streaming versus slow-lane routing ",
  "(architectural schematic and simulated leave-one-individual-out [LOO] novelty gate). ",
  "Each incoming sequencing library is evaluated by measuring its novelty mass nu—the fraction of ",
  "high-support, non-catalog k-mers absent from the frozen reference dictionary—against a boundary-reflected ",
  "kernel density estimate (KDE) of the LOO depth- and damage-matched null distribution (n = 600 simulated draws; ",
  "blue-shaded bulk and bottom rug). The upper-tail threshold tau_nu = 0.095 (3.5% tail cutoff; vertical dashed line) ",
  "separates routine streaming libraries from candidate novel variants. Two independent promotion rules route a library ",
  "into the slow lane (summarized in the inset callout): (1) excess novelty mass (nu > tau_nu) or (2) junction contradiction ",
  "at any nu value. Libraries remaining at or below tau_nu without structural conflicts—exemplified by Fast-Lane Libraries ",
  "A (nu = 0.032), B (nu = 0.048), and C (nu = 0.068)—stay in frozen-dictionary streaming mode at O(N_reads,l) per-library ",
  "cost without invalidating downstream graph or genealogical artifacts. By contrast, the Slow-Lane Novel Outlier library ",
  "(nu = 0.138 > tau_nu; crimson triangle) crosses the novelty threshold and initiates a targeted marker edit (m2*) in ",
  "colinear block beta2, whereas the Slow-Lane Junction Contradiction library (nu = 0.054 <= tau_nu; orange diamond) is ",
  "promoted despite low global novelty mass because its split-read or paired-end junction evidence conflicts with stored ",
  "adjacencies in the compacted colored de Bruijn graph (cDBG). Whenever either slow-lane trigger fires, incremental ",
  "propagation is executed across the content-addressed dependency directed acyclic graph (DAG) G_dep detailed in ",
  "Supplementary Figure S1, where Secure Hash Algorithm 256-bit (SHA-256) digest checks restrict recomputation to ",
  "the invalidated causal lineage—block beta2, marker m2*, genotype likelihood GL(beta2), genotype posterior GP and ",
  "local tree T(beta2), and incident breakpoint cluster c1—while leaving unaffected blocks and global recombination ",
  "rate map (rmap) hyperparameters cached when sufficient-statistic drift remains below tolerance (tol)."
)

save_arrg_figure(
  plot_obj = p_gate,
  out_dir = out_dir,
  stem = "fig05_epoch_dag",
  width_in = 7.09,
  height_in = 3.45,
  caption_text = caption_text,
  dpi = 300
)
