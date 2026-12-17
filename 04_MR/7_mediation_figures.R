#!/usr/bin/env Rscript
# ================================================================
# 7_mediation_figures.R
# Publication figures for the two-step MR mediation results.
#   Panel a: forest plot of proportion mediated (95% CI) for paths with a
#            significant total effect, grouped by mediator hub, ordered by PM.
#   Panel b: per-outcome stacked indirect contributions vs total effect,
#            for the multi-mediator cardiometabolic outcomes (shows the
#            mediator hubs and the >100% overshoot that motivates MVMR).
# Reads mediation_mr/mediation_MDD_pilot_14traits.csv + _by_outcome.csv.
# ================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(stringr)
})
fig_dir <- "mediation_mr/figures"; dir.create(fig_dir, showWarnings = FALSE)

# Okabe-Ito colourblind-safe categorical palette, assigned to mediator hubs
hub_pal <- c(
  "Sleep apnea"               = "#0072B2",  # blue
  "GERD"                      = "#009E73",  # green
  "Anxiety disorder"          = "#CC79A7",  # purple
  "BMI/Obesity"               = "#E69F00",  # orange
  "Tobacco use disorder"      = "#D55E00",  # vermillion
  "Type 2 diabetes"           = "#56B4E9",  # sky
  "Essential hypertension"    = "#F0E442",  # yellow
  "Hyperlipidemia"            = "#999999",  # grey
  "Headache"                  = "#661100",
  "Alcohol-related disorders" = "#332288"
)

theme_pub <- function() theme_classic(base_size = 9) %+replace% theme(
  text = element_text(colour = "black"),
  axis.text = element_text(size = 8.5, colour = "black"),
  axis.title = element_text(size = 10),
  axis.line = element_line(linewidth = 0.35),
  axis.ticks = element_line(linewidth = 0.35),
  legend.title = element_text(size = 9, face = "bold"),
  legend.text = element_text(size = 8.5),
  plot.tag = element_text(size = 15, face = "bold"),
  plot.title = element_text(size = 10, face = "bold", hjust = 0)
)

# ── Panel a: forest of proportion mediated (significant totals only) ──
p <- fread("mediation_mr/mediation_MDD_pilot_14traits.csv")
pa <- p[total_sig == "sig" & prop_med > 0]                 # interpretable PM
pa[, path := sprintf("%s → %s", mediator, outcome)]    # M -> O
pa <- pa[order(prop_med)]
pa[, path := factor(path, levels = path)]
pa[, pm_pct := prop_med * 100][, lo := pm_lo * 100][, hi := pm_hi * 100]

fa <- ggplot(pa, aes(y = path, x = pm_pct, colour = mediator)) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.7) +
  geom_point(size = 2.4) +
  # value label to the RIGHT of each CI (fixed column) -> no vertical collision
  geom_text(aes(x = hi + 1.5, label = sprintf("%.0f%%", pm_pct)),
            hjust = 0, size = 2.7, colour = "grey25", show.legend = FALSE) +
  scale_colour_manual(values = hub_pal, name = "Mediator") +
  scale_x_continuous("Proportion of MDD effect mediated (%)",
                     limits = c(0, 95), breaks = seq(0, 80, 20),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(y = NULL, tag = "a",
       title = "MDD → mediator → comorbidity (significant total effect)") +
  theme_pub() + theme(legend.position = "right",
                      panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3))

# ── Panel b: per-outcome mediator contributions vs total ─────────────
p2 <- fread("mediation_mr/mediation_MDD_pilot_14traits.csv")
multi_out <- c("Type 2 diabetes", "Essential hypertension", "Hyperlipidemia")
pb <- p2[outcome %in% multi_out & prop_med > 0,
         .(outcome, mediator, share = prop_med * 100)]
tot <- unique(p2[outcome %in% multi_out, .(outcome, total)])
pb[, outcome := factor(outcome, levels = multi_out)]

fb <- ggplot(pb, aes(x = share, y = outcome, fill = mediator)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.4) +
  geom_vline(xintercept = 100, linetype = 2, colour = "grey40", linewidth = 0.4) +
  annotate("text", x = 100, y = 3.75, label = "100% = total effect",
           size = 2.6, colour = "grey40", hjust = 1) +
  scale_fill_manual(values = hub_pal, name = "Mediator") +
  scale_x_continuous("Summed single-mediator share of MDD effect (%)",
                     limits = c(0, 112), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(ylim = c(0.5, 3.9), clip = "off") +
  labs(y = NULL, tag = "b",
       title = "Correlated mediators overshoot 100% → MVMR needed") +
  theme_pub() + theme(legend.position = "right",
                      plot.margin = margin(14, 6, 6, 6))

final <- fa / fb + plot_layout(heights = c(1.35, 1))
ggsave(file.path(fig_dir, "Fig_mediation_MDD.pdf"), final, width = 9, height = 8,
       device = cairo_pdf)
ggsave(file.path(fig_dir, "Fig_mediation_MDD.png"), final, width = 9, height = 8, dpi = 300)
message("Saved ", fig_dir, "/Fig_mediation_MDD.pdf/.png")
message("Panel a paths: ", nrow(pa), " | Panel b outcomes: ", length(multi_out))
