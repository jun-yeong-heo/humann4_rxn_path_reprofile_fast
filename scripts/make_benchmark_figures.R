#!/usr/bin/env Rscript
#
# Benchmark figures for humann4_rxn_path_reprofile_fast.
#
# Usage, from the repository root:
#   Rscript scripts/make_benchmark_figures.R [runtime.csv] [qc.csv] [out_dir]
#
# Defaults: data/derosa_499_runtime.csv  data/derosa_499_notax_qc.csv  figures
#   runtime.csv : order, sample, seconds, genes, rxns, entries
#   qc.csv      : sample, n_pathways, unmapped, unintegrated, pwy_sum, integrated_frac,
#                 was_zero_in_demo
#
# Output: fig1_bug_recovery_and_speedup.png, fig2_scalability_and_exactness.png
#
# Everything about the 499-sample batch is computed from the two CSV files. Results of the
# separate one-off benchmarks are typed in under "Measured constants".
# Needs ggplot2 (>= 3.4), patchwork and scales.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# ---- Input ------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
runtime_csv <- if (length(args) >= 1) args[1] else "data/derosa_499_runtime.csv"
qc_csv      <- if (length(args) >= 2) args[2] else "data/derosa_499_notax_qc.csv"
out_dir     <- if (length(args) >= 3) args[3] else "figures"

read_table <- function(path, columns) {
  if (!file.exists(path)) stop("input not found: ", path, call. = FALSE)
  d <- read.csv(path, stringsAsFactors = FALSE)
  absent <- setdiff(columns, names(d))
  if (length(absent) > 0) {
    stop(path, " lacks column(s): ", paste(absent, collapse = ", "), call. = FALSE)
  }
  d
}

runtime <- read_table(runtime_csv, c("sample", "seconds", "genes", "rxns", "entries"))
qc      <- read_table(qc_csv, c("sample", "n_pathways", "integrated_frac", "was_zero_in_demo"))

# ---- Measured constants -----------------------------------------------------
FULL_DB_ENTRIES <- 48838075   # full_mapping_v4_alpha gene-reaction entries
DEMO_DB_ENTRIES <- 21974      # utility_DEMO gene-reaction entries
FULL_STRAT_ROWS <- 83333      # stratified output rows
DEMO_STRAT_ROWS <- 2023
DEMO_INTEGRATED <- 4.3        # median integrated fraction, %

BATCH_WALL_H  <- 12.6         # wall time, workers and failures of the 499-sample batch
BATCH_WORKERS <- 24
BATCH_FAILED  <- 0

MAX_REL_DIFF <- 3.52e-15      # SRR26276613, sample-filtered vs full database
SCALE_RATIO  <- 0.1473726724  # SRR26276155, Adjusted CPMs / raw RPKs

# ---- Style ------------------------------------------------------------------
# Okabe-Ito. Vermilion = utility_DEMO, blue = full database, green = optimized or exact.
VERMILION <- "#D55E00"
BLUE      <- "#0072B2"
GREEN     <- "#009E73"
GREY      <- "#A6A6A6"
INK       <- "#222222"
MUTED     <- "#5A5A5A"

# Escapes keep this file ASCII, so it parses the same in every locale.
TIMES <- "\u00d7"
ARROW <- "\u2192"
DASH  <- "\u2013"
SUP_M15 <- "10\u207b\u00b9\u2075"
SUP_M16 <- "10\u207b\u00b9\u2076"
SUP_M6  <- "10\u207b\u2076"

times_label <- function(x, accuracy = 1) paste0(comma(x, accuracy = accuracy), TIMES)

theme_set(
  theme_minimal(base_size = 9) +
    theme(
      text                = element_text(colour = INK),
      plot.title          = element_text(size = 10, face = "bold", margin = margin(b = 3)),
      plot.subtitle       = element_text(size = 8, colour = MUTED, lineheight = 1.1,
                                         margin = margin(b = 6)),
      plot.title.position = "plot",
      axis.title          = element_text(size = 8.5),
      axis.text           = element_text(size = 8, colour = MUTED),
      axis.ticks          = element_line(colour = "grey70", linewidth = 0.3),
      panel.grid.minor    = element_blank(),
      panel.grid.major    = element_line(colour = "grey93", linewidth = 0.3),
      legend.position     = "bottom",
      legend.title        = element_text(size = 8),
      legend.text         = element_text(size = 8),
      legend.margin       = margin(0, 0, 0, 0),
      plot.background     = element_rect(fill = "white", colour = NA),
      plot.margin         = margin(6, 12, 6, 8)
    )
)

# For panels whose rows are labelled inside the plot.
theme_rows <- theme(
  panel.grid.major = element_blank(),
  axis.text.y      = element_blank(),
  axis.ticks.y     = element_blank()
)

figure_annotation <- function(title, subtitle) {
  plot_annotation(
    title = title, subtitle = subtitle,
    theme = theme(
      plot.title      = element_text(size = 14, face = "bold", margin = margin(b = 3)),
      plot.subtitle   = element_text(size = 9.5, colour = MUTED, margin = margin(b = 6)),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin     = margin(10, 10, 8, 10)
    )
  )
}

# ---- Cohort statistics ------------------------------------------------------
qc$integrated_pct <- 100 * qc$integrated_frac
qc$was_zero <- tolower(as.character(qc$was_zero_in_demo)) %in% c("true", "t", "1", "yes")
if (!any(qc$was_zero)) stop("no sample is flagged in was_zero_in_demo", call. = FALSE)

med_pathways   <- median(qc$n_pathways)
med_integrated <- median(qc$integrated_pct)
n_zero_demo    <- sum(qc$was_zero)
n_zero_full    <- sum(qc$n_pathways == 0)

runtime$minutes   <- runtime$seconds / 60
runtime$reduction <- FULL_DB_ENTRIES / runtime$entries

med_reduction <- median(runtime$reduction)
minutes_q     <- quantile(runtime$minutes, c(0.25, 0.5, 0.75))
rho           <- cor(runtime$genes, runtime$minutes, method = "spearman")

# ---- Figure 1A: utility_DEMO vs full database -------------------------------
# The metrics have different units, so each is drawn relative to its utility_DEMO value.
# The last one drops to zero, which has no position on a log scale and is written out.
metrics <- data.frame(
  y    = 4:1,
  name = c(paste0("DB gene", DASH, "reaction entries"), "Stratified output rows",
           "Integrated fraction (median)", "Zero-pathway failed samples"),
  demo = c("22.0K", comma(DEMO_STRAT_ROWS), sprintf("%.1f%%", DEMO_INTEGRATED), n_zero_demo),
  full = c("48.8M", comma(FULL_STRAT_ROWS), sprintf("%.1f%%", med_integrated), n_zero_full),
  fold = c(FULL_DB_ENTRIES / DEMO_DB_ENTRIES, FULL_STRAT_ROWS / DEMO_STRAT_ROWS,
           round(med_integrated, 1) / DEMO_INTEGRATED, NA)
)
metrics$badge <- c(
  times_label(metrics$fold[1]), times_label(metrics$fold[2:3], 0.1),
  sprintf("%.0f%%\nrecovered", 100 * (1 - n_zero_full / n_zero_demo))
)
paired <- metrics[!is.na(metrics$fold), ]
db_levels <- c("utility_DEMO", "full_mapping_v4_alpha")
dots <- rbind(
  data.frame(x = 0, y = metrics$y, label = metrics$demo, db = db_levels[1]),
  data.frame(x = log10(paired$fold), y = paired$y, label = paired$full, db = db_levels[2])
)
dots$db <- factor(dots$db, levels = db_levels)

fig1a <- ggplot(dots, aes(x, y)) +
  geom_hline(yintercept = c(1.5, 2.5, 3.5), colour = "grey88", linewidth = 0.3) +
  geom_segment(data = paired, aes(x = 0, xend = log10(fold), y = y, yend = y),
               colour = "grey75", linewidth = 1) +
  geom_point(aes(colour = db), size = 3.6) +
  geom_text(aes(y = y - 0.27, label = label), size = 2.8, colour = INK) +
  geom_text(data = metrics, aes(x = -0.4, y = y + 0.32, label = name),
            hjust = 0, size = 3, fontface = "bold", colour = INK) +
  annotate("text", x = 0.3, y = 1, hjust = 0, size = 2.8, colour = INK,
           label = paste(ARROW, n_zero_full, "with the full DB")) +
  geom_rect(data = metrics, inherit.aes = FALSE,
            aes(xmin = 3.95, xmax = 4.95, ymin = y - 0.23, ymax = y + 0.23), fill = "#E3EFF7") +
  geom_text(data = metrics, aes(x = 4.45, label = badge),
            size = 2.9, fontface = "bold", lineheight = 0.9, colour = INK) +
  scale_colour_manual(values = setNames(c(VERMILION, BLUE), db_levels), name = NULL) +
  scale_x_continuous(breaks = 0:3, labels = times_label(10^(0:3)),
                     limits = c(-0.4, 5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, 4.5), expand = c(0, 0)) +
  labs(title = "A  utility_DEMO fallback vs full MetaCyc DB",
       subtitle = sprintf("PRJNA1023797 (n = %d)\nEach metric relative to its utility_DEMO value", nrow(qc)),
       x = "Fold change over utility_DEMO (log scale)", y = NULL) +
  theme_rows

# ---- Figure 1B: single-sample runtime ---------------------------------------
steps <- data.frame(
  y       = 3:1,
  name    = c("Full 278 MB DB (NFS)", "Sample-filtered DB (NFS, busy)",
              "Sample-filtered DB (local /tmp)"),
  detail  = c(paste0("48.8M entries, ~6", DASH, "8 GB RAM"),
              "64.7K entries, 31.4 min lost to NFS MinPath I/O",
              "64.7K entries, ~0.1 GB RAM"),
  minutes = c(64.0, 40.1, 11.5),
  fill    = c(GREY, GREY, GREEN)
)

fig1b <- ggplot(steps, aes(y = y)) +
  geom_rect(aes(xmin = 0, xmax = minutes, ymin = y - 0.16, ymax = y + 0.16, fill = fill)) +
  geom_text(aes(x = minutes + 1, label = sprintf("%.1f min", minutes)),
            hjust = 0, size = 3, fontface = "bold", colour = INK) +
  geom_text(aes(x = 0, y = y + 0.28, label = name),
            hjust = 0, size = 3, fontface = "bold", colour = INK) +
  geom_text(aes(x = 0, y = y - 0.27, label = detail), hjust = 0, size = 2.7, colour = MUTED) +
  annotate("text", x = 28, y = 1, hjust = 0, size = 3.1, fontface = "bold", colour = INK,
           label = paste0(times_label(steps$minutes[1] / steps$minutes[3], 0.1),
                          " faster, ~60", TIMES, " less RAM")) +
  annotate("rect", xmin = 0, xmax = 78, ymin = 0.08, ymax = 0.5, fill = "#E0F2EC") +
  annotate("text", x = 39, y = 0.29, size = 2.8, lineheight = 1, colour = INK,
           label = paste0("Same result: 5,200 / 5,200 rows\nmax relative difference 3.52 ",
                          TIMES, " ", SUP_M15)) +
  scale_fill_identity() +
  scale_x_continuous(breaks = seq(0, 60, 20), limits = c(0, 80), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 3.5), expand = c(0, 0)) +
  labs(title = "B  Single-sample runtime optimization",
       subtitle = "SRR26276613, 1 thread\nSame gene families table in every run",
       x = "Wall time (min)", y = NULL) +
  theme_rows

# ---- Figure 1C: cohort-wide recovery ----------------------------------------
# The callouts sit in a band above the data, spread evenly and ordered by x, so they can
# overlap neither each other nor a point.
recovered <- qc[qc$was_zero, ]
recovered <- recovered[order(recovered$n_pathways), ]
x_range <- range(qc$n_pathways)
y_range <- range(qc$integrated_pct)
x_span <- diff(x_range)
y_span <- diff(y_range)
recovered$label_x <- x_range[1] + x_span * seq(0.15, 0.85, length.out = nrow(recovered))
recovered$label <- sprintf("%s\n%d pathways", recovered$sample, as.integer(recovered$n_pathways))

group_levels <- c(sprintf("All-zero under utility_DEMO (n = %d)", n_zero_demo),
                  sprintf("Other samples (n = %d)", nrow(qc) - n_zero_demo))
qc$group <- factor(ifelse(qc$was_zero, group_levels[1], group_levels[2]), levels = group_levels)

fig1c <- ggplot(qc, aes(n_pathways, integrated_pct)) +
  annotate("segment", x = med_pathways, xend = med_pathways, y = y_range[1], yend = y_range[2],
           linetype = "dashed", colour = MUTED, linewidth = 0.4) +
  annotate("segment", x = x_range[1], xend = x_range[2], y = med_integrated, yend = med_integrated,
           linetype = "dashed", colour = MUTED, linewidth = 0.4) +
  geom_point(data = qc[!qc$was_zero, ], aes(colour = group), size = 1.3, alpha = 0.45) +
  geom_segment(data = recovered,
               aes(x = label_x, xend = n_pathways,
                   y = y_range[2] + 0.13 * y_span, yend = integrated_pct),
               colour = INK, linewidth = 0.3) +
  geom_point(data = qc[qc$was_zero, ], aes(colour = group), size = 3) +
  geom_text(data = recovered, aes(x = label_x, y = y_range[2] + 0.22 * y_span, label = label),
            size = 2.7, lineheight = 0.95, colour = INK) +
  scale_colour_manual(values = setNames(c(VERMILION, BLUE), group_levels), name = NULL) +
  scale_y_continuous(limits = c(y_range[1], y_range[2] + 0.3 * y_span),
                     expand = expansion(mult = c(0.03, 0))) +
  labs(title = "C  Cohort-wide pathway recovery",
       subtitle = sprintf(
         "PRJNA1023797 (n = %d), %d zero-pathway samples\nDashed: medians, %.0f pathways and %.1f%% integrated",
         nrow(qc), n_zero_full, med_pathways, med_integrated),
       x = "MetaCyc pathways detected per sample",
       y = "Abundance integrated into pathways (%)") +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2.5, alpha = 1)))

fig1 <- (fig1a | fig1b | fig1c) +
  figure_annotation(
    "HUMAnN 4 alpha: recovering pathways lost to the utility_DEMO fallback, without the full-DB cost",
    "Re-profiling existing gene families tables against the full MetaCyc mapping, filtered to each sample's genes"
  )

# ---- Figure 2A: database compression ----------------------------------------
fig2a <- ggplot(runtime, aes(reduction)) +
  geom_histogram(bins = 36, fill = BLUE, colour = "white", linewidth = 0.25) +
  geom_vline(xintercept = med_reduction, linetype = "dashed", colour = INK, linewidth = 0.5) +
  annotate("text", x = med_reduction * 1.06, y = Inf, hjust = 0, vjust = 1.3,
           size = 3, lineheight = 1, colour = INK,
           label = sprintf("median %s reduction\n(%s of %s entries)", times_label(med_reduction),
                           comma(median(runtime$entries), accuracy = 1),
                           comma(FULL_DB_ENTRIES, accuracy = 1))) +
  scale_x_log10(breaks = c(100, 250, 500, 1000, 5000), labels = times_label) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  coord_cartesian(xlim = c(100, 6000)) +
  labs(title = "A  Per-sample DB compression",
       subtitle = sprintf("PRJNA1023797 (n = %d)\nRange %s%s%s", nrow(runtime),
                          times_label(min(runtime$reduction)), DASH,
                          times_label(max(runtime$reduction))),
       x = "Entries, full DB / sample-filtered DB (log scale)", y = "Samples")

# ---- Figure 2B: batch throughput --------------------------------------------
fig2b <- ggplot(runtime, aes(genes / 1000, minutes)) +
  geom_point(aes(colour = rxns), size = 1.6, alpha = 0.85) +
  geom_hline(yintercept = minutes_q[[2]], linetype = "dashed", colour = INK, linewidth = 0.4) +
  geom_smooth(method = "lm", formula = y ~ x, colour = VERMILION, fill = VERMILION,
              alpha = 0.15, linewidth = 0.9) +
  scale_colour_gradient(low = "#9ECAE1", high = "#08306B", name = "Matched reactions",
                        labels = comma, breaks = breaks_pretty(3)) +
  labs(title = sprintf("B  Batch throughput: %d workers, %.1f h wall time",
                       BATCH_WORKERS, BATCH_WALL_H),
       subtitle = sprintf(
         "%d / %d done (%d fail), Spearman \u03c1 = %.2f, line = linear fit\nDashed: median %.1f min (IQR %.1f%s%.1f)",
         nrow(runtime), nrow(runtime) + BATCH_FAILED, BATCH_FAILED, rho,
         minutes_q[[2]], minutes_q[[1]], DASH, minutes_q[[3]]),
       x = "Unique gene families per sample (thousands)", y = "Runtime per sample (min)") +
  theme(legend.key.width = unit(0.8, "cm"), legend.key.height = unit(0.25, "cm"))

# ---- Figure 2C, top: numerical exactness ------------------------------------
accuracy <- data.frame(
  x      = c(.Machine$double.eps, MAX_REL_DIFF),
  colour = c(GREY, GREEN),
  text_y = c(0.62, 1.38),
  label  = c(paste0("float64 \u03b5 2.22 ", TIMES, " ", SUP_M16),
             paste0("max rel. diff 3.52 ", TIMES, " ", SUP_M15))
)

fig2c_top <- ggplot(accuracy, aes(x, 1)) +
  geom_hline(yintercept = 1, colour = "grey85", linewidth = 0.6) +
  geom_vline(xintercept = 1e-6, linetype = "dashed", colour = VERMILION, linewidth = 0.5) +
  geom_point(aes(colour = colour), size = 3.2) +
  geom_text(aes(y = text_y, label = label), hjust = 0, size = 2.7, colour = INK) +
  annotate("text", x = 5e-7, y = 0.62, hjust = 1, size = 2.7, colour = INK,
           label = paste(SUP_M6, "threshold")) +
  scale_colour_identity() +
  scale_x_log10(limits = c(1e-17, 1e-5), breaks = 10^seq(-16, -6, 2),
                labels = trans_format("log10", math_format(10^.x))) +
  scale_y_continuous(limits = c(0.4, 1.6), expand = c(0, 0)) +
  labs(title = "C  Numerical exactness and stage scale",
       subtitle = "Filtered vs full DB (SRR26276613)\n5,200 / 5,200 features matched, key_diff = 0",
       x = "Relative difference (log scale)", y = NULL) +
  theme_rows

# ---- Figure 2C, bottom: stage 1 -> 2 scale ----------------------------------
features <- c("Pathways\n713 / 713", "Reactions\n43,448 / 43,448",
              "UNINTEGRATED", "UNGROUPED", "UNMAPPED")
scale_check <- data.frame(
  feature = factor(features, levels = features),
  ratio   = c(rep(SCALE_RATIO, 4), 1),
  label   = c(rep(sprintf("%.10f", SCALE_RATIO), 4), "1.0000"),
  colour  = c(rep(BLUE, 4), VERMILION)
)

fig2c_bottom <- ggplot(scale_check, aes(ratio, feature)) +
  geom_segment(aes(x = 0, xend = ratio, yend = feature), colour = "grey80", linewidth = 0.8) +
  geom_point(aes(colour = colour), size = 2.8) +
  geom_text(aes(x = ratio + 0.05, label = label), hjust = 0, size = 2.7, colour = INK) +
  scale_colour_identity() +
  scale_x_continuous(limits = c(0, 1.35), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(title = paste0("Stage 1", ARROW, "2 scale (SRR26276155), key_diff = 0"),
       subtitle = "UNMAPPED is not rescaled: exclude it before\nrenormalizing (--special n)",
       x = "Adjusted CPMs / raw RPKs", y = NULL) +
  theme(plot.title = element_text(size = 9), panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 7, lineheight = 0.85))

fig2c <- (fig2c_top / fig2c_bottom) + plot_layout(heights = c(1, 1.8))

fig2 <- wrap_plots(fig2a, fig2b, fig2c, nrow = 1) +
  figure_annotation(
    "Sample-specific reaction databases scale to a full cohort and keep the numbers exact",
    "Each sample sees only the reactions its own genes can support; HUMAnN does the quantification unchanged"
  )

# ---- Save -------------------------------------------------------------------
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
save_png <- function(name, plot) {
  path <- file.path(out_dir, name)
  ggsave(path, plot, width = 13.5, height = 5, dpi = 300, bg = "white")
  message("wrote ", path)
}
save_png("fig1_bug_recovery_and_speedup.png", fig1)
save_png("fig2_scalability_and_exactness.png", fig2)

message(sprintf("QC:      n = %d | median %.0f pathways, %.1f%% integrated | %d all-zero samples (DEMO), %d (full)",
                nrow(qc), med_pathways, med_integrated, n_zero_demo, n_zero_full))
message(sprintf("Runtime: n = %d | median %.1f min (IQR %.1f-%.1f) | rho = %.3f",
                nrow(runtime), minutes_q[[2]], minutes_q[[1]], minutes_q[[3]], rho))
message(sprintf("DB size: median %s entries | reduction median %.0fx, range %.0f-%.0fx",
                comma(median(runtime$entries), accuracy = 1), med_reduction,
                min(runtime$reduction), max(runtime$reduction)))
