# Generate publication figures (Fig1-Fig3 and FigS1-FigS3)
# Specifications:
#   - Width: 174 mm (full page width)
#   - Font: Arial, 8.4-11 pt throughout
#   - No internal panel titles (lowercase bold panel labels a, b, c, d only)
#   - Line widths >= 0.35 pt
#   - Accessibility: diagonal stripe / cross-hatch patterns + distinct marker shapes + high contrast
#   - Outputs: figures/publication/Fig1-3.{eps,tif}, figures/publication_preview/*.{pdf,png}

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(ggrepel)
  library(jsonlite)
  library(grid)
})

FIG_DATA <- "results/fig_data"
PREV_DIR <- "figures/publication_preview"
SUB_DIR  <- "figures/publication"
dir.create(PREV_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SUB_DIR,  recursive = TRUE, showWarnings = FALSE)

BLUE   <- "#1f5aa6"
NAVY   <- "#163a59"
ORANGE <- "#c85200"
TEAL   <- "#117a65"
PURPLE <- "#5e3c99"
GRAY   <- "#8c8c8c"
LGRAY  <- "#bdbdbd"
INK    <- "#111111"
MUTED  <- "#333333"

PT_MM <- ggplot2::.pt  # ~2.845276 pt per mm

theme_pub <- function() {
  theme_classic(base_size = 9.0, base_family = "Arial") +
    theme(
      line = element_line(linewidth = 0.42, colour = INK),
      axis.line = element_line(linewidth = 0.42, colour = INK),
      axis.ticks = element_line(linewidth = 0.42, colour = INK),
      axis.ticks.length = unit(1.2, "mm"),
      axis.text = element_text(size = 8.5, family = "Arial", colour = INK),
      axis.title = element_text(size = 9.2, family = "Arial", colour = INK),
      legend.text = element_text(size = 8.4, family = "Arial", colour = INK),
      legend.title = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.height = unit(3.6, "mm"),
      legend.key.width = unit(4.6, "mm"),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.margin = margin(3.5, 4.0, 3.0, 3.0, "mm")
    )
}

make_stripes_rect <- function(xmin, xmax, ymin, ymax, xrng, yrng, n_steps = 44, angle_sign = 1) {
  if (xmax <= xmin || ymax <= ymin) return(data.frame())
  u0 <- xmin / xrng; u1 <- xmax / xrng
  v0 <- ymin / yrng; v1 <- ymax / yrng
  step <- 1.0 / n_steps
  segs <- list()
  if (angle_sign > 0) {
    cs <- seq(floor((v0 - u1) / step) * step, ceiling((v1 - u0) / step) * step, by = step)
    for (cc in cs) {
      ua <- max(u0, v0 - cc)
      ub <- min(u1, v1 - cc)
      if (ub > ua + 1e-6) {
        segs[[length(segs) + 1]] <- data.frame(
          x = ua * xrng, xend = ub * xrng,
          y = (ua + cc) * yrng, yend = (ub + cc) * yrng
        )
      }
    }
  } else {
    cs <- seq(floor((v0 + u0) / step) * step, ceiling((v1 + u1) / step) * step, by = step)
    for (cc in cs) {
      ua <- max(u0, cc - v1)
      ub <- min(u1, cc - v0)
      if (ub > ua + 1e-6) {
        segs[[length(segs) + 1]] <- data.frame(
          x = ua * xrng, xend = ub * xrng,
          y = (cc - ua) * yrng, yend = (cc - ub) * yrng
        )
      }
    }
  }
  if (length(segs) == 0) return(data.frame(x=numeric(0), xend=numeric(0), y=numeric(0), yend=numeric(0)))
  do.call(rbind, segs)
}

save_main_fig <- function(plot_obj, stem, w_mm = 174, h_mm = 150) {
  w_in <- w_mm / 25.4
  h_in <- h_mm / 25.4
  pdf_p <- file.path(PREV_DIR, paste0(stem, ".pdf"))
  png_p <- file.path(PREV_DIR, paste0(stem, ".png"))
  eps_p <- file.path(SUB_DIR,  paste0(stem, ".eps"))
  tif_p <- file.path(SUB_DIR,  paste0(stem, ".tif"))

  cairo_pdf(pdf_p, width = w_in, height = h_in, family = "Arial")
  print(plot_obj)
  invisible(dev.off())

  cairo_ps(eps_p, width = w_in, height = h_in, family = "Arial", fallback_resolution = 600)
  print(plot_obj)
  invisible(dev.off())

  png(png_p, width = w_in, height = h_in, units = "in", res = 600, type = "cairo", family = "Arial")
  print(plot_obj)
  invisible(dev.off())

  tiff(tif_p, width = w_in, height = h_in, units = "in", res = 600, compression = "lzw", type = "cairo", family = "Arial")
  print(plot_obj)
  invisible(dev.off())
}

save_supp_fig <- function(plot_obj, stem, w_mm = 174, h_mm = 150) {
  w_in <- w_mm / 25.4
  h_in <- h_mm / 25.4
  pdf_p <- file.path(PREV_DIR, paste0(stem, ".pdf"))
  png_p <- file.path(PREV_DIR, paste0(stem, ".png"))

  cairo_pdf(pdf_p, width = w_in, height = h_in, family = "Arial")
  print(plot_obj)
  invisible(dev.off())

  png(png_p, width = w_in, height = h_in, units = "in", res = 450, type = "cairo", family = "Arial")
  print(plot_obj)
  invisible(dev.off())
}

# --- Fig. 1: Concordance across benchmarks and subgroups (174 x 164 mm; a+b top, c bottom) ---
d1a <- read.csv(file.path(FIG_DATA, "fig1a_hist.csv"))
d1a_ce  <- subset(d1a, group == "Common-essential")
d1a_clm <- subset(d1a, group == "Claimed genes")
d1a_rnd <- subset(d1a, group == "Matched random")
step_rnd <- rbind(
  data.frame(x = d1a_rnd$xmin, y = d1a_rnd$density),
  data.frame(x = tail(d1a_rnd$xmax, 1), y = tail(d1a_rnd$density, 1))
)
step_ce <- rbind(
  data.frame(x = d1a_ce$xmin, y = d1a_ce$density),
  data.frame(x = tail(d1a_ce$xmax, 1), y = tail(d1a_ce$density, 1))
)

p1a <- ggplot() +
  geom_rect(data = d1a_ce, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = density), fill = "#d9d9d9", colour = NA) +
  geom_step(data = step_ce, aes(x = x, y = y), colour = "#666666", linetype = "dotted", linewidth = 0.45, show.legend = FALSE) +
  geom_rect(data = d1a_clm, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = density), fill = alpha(BLUE, 0.48), colour = NA) +
  geom_step(data = step_rnd, aes(x = x, y = y), colour = INK, linetype = "solid", linewidth = 0.65, show.legend = FALSE) +
  geom_vline(xintercept = -0.5, linetype = "dashed", colour = MUTED, linewidth = 0.45) +
  annotate("text", x = -0.60, y = 2.05, label = "Chronos\n= \u22120.5", hjust = 1, vjust = 0.5, size = 8.4 / PT_MM, family = "Arial", colour = INK) +
  # Custom legend swatches matching plotted geometries (solid blue shaded area, solid black line, gray shaded + dotted)
  annotate("rect", xmin = -3.82, xmax = -3.44, ymin = 2.94, ymax = 3.12, fill = alpha(BLUE, 0.52), colour = NA) +
  annotate("text", x = -3.34, y = 3.03, label = "Claimed genes", hjust = 0, vjust = 0.5, size = 8.4 / PT_MM, family = "Arial", colour = INK) +
  annotate("segment", x = -3.82, xend = -3.44, y = 2.74, yend = 2.74, colour = INK, linewidth = 0.70) +
  annotate("text", x = -3.34, y = 2.74, label = "Matched random", hjust = 0, vjust = 0.5, size = 8.4 / PT_MM, family = "Arial", colour = INK) +
  annotate("rect", xmin = -3.82, xmax = -3.44, ymin = 2.36, ymax = 2.54, fill = "#d9d9d9", colour = "#666666", linetype = "dotted", linewidth = 0.40) +
  annotate("text", x = -3.34, y = 2.45, label = "Common-essential", hjust = 0, vjust = 0.5, size = 8.4 / PT_MM, family = "Arial", colour = INK) +
  coord_cartesian(xlim = c(-4.0, 0.6), ylim = c(0, 3.35), expand = FALSE) +
  scale_x_continuous(breaks = c(-4, -3, -2, -1, 0), labels = c("\u22124", "\u22123", "\u22122", "\u22121", "0")) +
  labs(x = "Median Chronos (72 HNSCC lines)", y = "Density") +
  theme_pub()

d1b <- read.csv(file.path(FIG_DATA, "fig1b_benchmarks.csv"))
d1b$y_pos <- ifelse(d1b$series == "Published claims", d1b$order + 0.18, d1b$order - 0.18)
stripes_1b <- do.call(rbind, lapply(seq_len(nrow(d1b)), function(i) {
  if (d1b$series[i] != "Matched random") return(NULL)
  make_stripes_rect(0, d1b$pct[i], d1b$y_pos[i] - 0.15, d1b$y_pos[i] + 0.15, xrng = 36, yrng = 6.5, n_steps = 34)
}))
ylabs_1b <- unique(d1b[, c("order", "benchmark")])
ylabs_1b <- ylabs_1b[order(ylabs_1b$order), ]

p1b <- ggplot(d1b) +
  geom_vline(xintercept = c(10, 20, 30), colour = "#eaeaea", linewidth = 0.4) +
  geom_rect(aes(xmin = 0, xmax = pct, ymin = y_pos - 0.15, ymax = y_pos + 0.15, fill = series), colour = INK, linewidth = 0.4) +
  geom_segment(data = stripes_1b, aes(x = x, xend = xend, y = y, yend = yend), colour = "#ffffff", linewidth = 0.42) +
  geom_errorbar(aes(xmin = lo, xmax = hi, y = y_pos), width = 0.12, colour = INK, linewidth = 0.42, orientation = "y") +
  geom_text(aes(x = hi + 0.8, y = y_pos, label = sprintf("%.1f%%", pct)), hjust = 0, vjust = 0.5, size = 8.4 / PT_MM, family = "Arial", colour = INK) +
  scale_fill_manual(
    breaks = c("Published claims", "Matched random"),
    values = c("Published claims" = BLUE, "Matched random" = GRAY),
    labels = c("Published claims", "Matched random")
  ) +
  scale_y_continuous(breaks = ylabs_1b$order, labels = ylabs_1b$benchmark, limits = c(0.4, 6.6)) +
  scale_x_continuous(limits = c(0, 36.5), expand = c(0, 0), breaks = c(0, 10, 20, 30)) +
  labs(x = "Dependencies (%)", y = NULL) +
  theme_pub() +
  theme(legend.position = "top", legend.location = "plot", legend.justification = c(0.55, 0.5), legend.margin = margin(0, 0, 1, 0, "mm"))

d1c <- read.csv(file.path(FIG_DATA, "fig1c_subgroups.csv"))
d1c$stratum <- gsub(">=", "\u2265", d1c$stratum)
d1c$y_pos <- ifelse(d1c$series == "Published claims", d1c$order + 0.15, d1c$order - 0.15)
ylabs_1c <- unique(d1c[, c("order", "stratum")])
ylabs_1c <- ylabs_1c[order(ylabs_1c$order), ]

p1c <- ggplot(d1c, aes(x = pct, y = y_pos, colour = series, shape = series)) +
  geom_vline(xintercept = c(10, 20, 30, 40), colour = "#eaeaea", linewidth = 0.4) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.14, linewidth = 0.48, orientation = "y") +
  geom_point(size = 2.3, stroke = 0.45) +
  geom_text(aes(x = hi + 0.6, label = sprintf("%.1f%%", pct)), hjust = 0, vjust = 0.5, size = 8.4 / PT_MM, family = "Arial", colour = INK, show.legend = FALSE) +
  scale_colour_manual(
    breaks = c("Published claims", "Matched random"),
    values = c("Published claims" = BLUE, "Matched random" = "#666666")
  ) +
  scale_shape_manual(
    breaks = c("Published claims", "Matched random"),
    values = c("Published claims" = 16, "Matched random" = 15)
  ) +
  scale_y_continuous(breaks = ylabs_1c$order, labels = ylabs_1c$stratum, limits = c(0.4, 6.6)) +
  scale_x_continuous(limits = c(8, 42.0), expand = c(0, 0), breaks = c(10, 20, 30, 40)) +
  labs(x = "CRISPR dependencies, median of 72 HNSCC lines (%)", y = NULL) +
  theme_pub() +
  theme(legend.position = "inside", legend.position.inside = c(0.79, 0.23))

top_1 <- plot_grid(
  p1a, p1b, ncol = 2, rel_widths = c(0.90, 1.30),
  labels = c("a", "b"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
fig1_all <- plot_grid(
  top_1, p1c, ncol = 1, rel_heights = c(1.06, 0.94),
  labels = c("", "c"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
save_main_fig(fig1_all, "Fig1", w_mm = 174, h_mm = 164)

# --- Fig. 2: Target selection and experimental design simulation (174 x 158 mm, 2x2) ---
d2a <- read.csv(file.path(FIG_DATA, "fig2a_tcga_selection.csv"))
grp_levels_2a <- unique(d2a$group)
d2a$is_uncl <- grepl("^Unclaimed", d2a$group)
d2a$x_pos <- ifelse(d2a$is_uncl, d2a$idx + 0.17, d2a$idx - 0.17)
stripes_2a <- do.call(rbind, lapply(seq_len(nrow(d2a)), function(i) {
  if (!d2a$is_uncl[i]) return(NULL)
  make_stripes_rect(d2a$x_pos[i] - 0.15, d2a$x_pos[i] + 0.15, 0, d2a$pct[i], xrng = 2.6, yrng = 42, n_steps = 30)
}))
or_2a <- aggregate(pct ~ idx + feature + or_txt, data = d2a, FUN = max)

p2a <- ggplot(d2a) +
  geom_rect(aes(xmin = x_pos - 0.15, xmax = x_pos + 0.15, ymin = 0, ymax = pct, fill = group), colour = INK, linewidth = 0.4) +
  geom_segment(data = stripes_2a, aes(x = x, xend = xend, y = y, yend = yend), colour = "#ffffff", linewidth = 0.42) +
  geom_text(aes(x = x_pos, y = pct + 1.2, label = sprintf("%.1f%%", pct)), size = 8.4 / PT_MM, family = "Arial", colour = INK) +
  geom_text(data = or_2a, aes(x = idx, y = pct + 5.2, label = or_txt), fontface = "bold", size = 8.5 / PT_MM, family = "Arial", colour = NAVY) +
  scale_fill_manual(
    breaks = grp_levels_2a,
    values = setNames(c(BLUE, GRAY), grp_levels_2a),
    labels = grp_levels_2a
  ) +
  scale_x_continuous(breaks = c(1, 2), labels = c("Overexpressed\n(log2FC > 1)", "Adverse OS\n(Cox P < 0.05)"), limits = c(0.45, 2.55)) +
  scale_y_continuous(limits = c(0, 42), expand = c(0, 0)) +
  labs(x = NULL, y = "Genes with feature (%)") +
  theme_pub() +
  theme(legend.position = "inside", legend.position.inside = c(0.48, 0.88))

d2b <- read.csv(file.path(FIG_DATA, "fig2b_tcga_dep.csv"))
d2b$is_abs <- d2b$status == "Feature absent"
d2b$x_pos <- ifelse(d2b$is_abs, d2b$idx + 0.19, d2b$idx - 0.19)
d2b$x_txt <- ifelse(d2b$is_abs, d2b$x_pos + 0.03, d2b$x_pos - 0.03)
stripes_2b <- do.call(rbind, lapply(seq_len(nrow(d2b)), function(i) {
  if (!d2b$is_abs[i]) return(NULL)
  make_stripes_rect(d2b$x_pos[i] - 0.15, d2b$x_pos[i] + 0.15, 0, d2b$pct[i], xrng = 3.5, yrng = 34, n_steps = 32)
}))
or_2b <- aggregate(pct ~ idx + feature + or_txt, data = d2b, FUN = max)

p2b <- ggplot(d2b) +
  geom_rect(aes(xmin = x_pos - 0.15, xmax = x_pos + 0.15, ymin = 0, ymax = pct, fill = status), colour = INK, linewidth = 0.4) +
  geom_segment(data = stripes_2b, aes(x = x, xend = xend, y = y, yend = yend), colour = "#ffffff", linewidth = 0.42) +
  geom_text(aes(x = x_txt, y = pct + 1.1, label = sprintf("%.1f%%", pct)), size = 8.4 / PT_MM, family = "Arial", colour = INK) +
  geom_text(data = or_2b, aes(x = idx, y = pct + 4.7, label = or_txt), fontface = "bold", size = 8.4 / PT_MM, family = "Arial", colour = NAVY) +
  scale_fill_manual(
    breaks = c("Feature present", "Feature absent"),
    values = c("Feature present" = ORANGE, "Feature absent" = GRAY),
    labels = c("Present", "Absent")
  ) +
  scale_x_continuous(breaks = c(1, 2, 3), labels = c("Overexpressed", "Adverse OS", "Both\n(n=100)"), limits = c(0.45, 3.55)) +
  scale_y_continuous(limits = c(0, 35), expand = c(0, 0)) +
  labs(x = NULL, y = "CRISPR dependencies (%)") +
  theme_pub() +
  theme(legend.position = "inside", legend.position.inside = c(0.68, 0.88))

d2cd <- read.csv(file.path(FIG_DATA, "fig2cd_designs.csv"))
d2cd$label_u <- gsub(">=", "\u2265", d2cd$label)
d2cd$pos_pct <- d2cd$positive_rate * 100
d2cd$sens_pct <- d2cd$P_pos_dep * 100
d2cd$ppv_pct <- d2cd$PPV * 100
obs_ppv_val <- d2cd$obs_ppv_line[1]
br_min <- min(d2cd$base_rate) * 100
br_max <- max(d2cd$base_rate) * 100
br_mean <- mean(unique(d2cd$base_rate)) * 100
drv_pts <- subset(d2cd, lib == "DRIVE")
drv_pts$nx_c <- ifelse(drv_pts$label == "2/2", 5.2, ifelse(drv_pts$label == "3/3", 3.6, ifelse(drv_pts$label == ">=1/5", -1.0, 2.2)))
drv_pts$ny_c <- ifelse(drv_pts$label == "2/2", 2.0, 3.4)
drv_pts$nx_d <- ifelse(drv_pts$label == "2/2", 5.8, ifelse(drv_pts$label == "3/3", 3.8, ifelse(drv_pts$label == ">=1/5", -1.5, 2.2)))
drv_pts$ny_d <- ifelse(drv_pts$label == "2/2", 2.0, 3.4)

p2c <- ggplot(d2cd, aes(x = pos_pct, y = ppv_pct, colour = lib, shape = lib, linetype = lib)) +
  geom_hline(yintercept = obs_ppv_val, colour = BLUE, linewidth = 0.5) +
  geom_hline(yintercept = br_mean, colour = GRAY, linetype = "dotted", linewidth = 0.45) +
  geom_line(linewidth = 0.55) +
  geom_point(size = 2.3) +
  geom_text(
    data = drv_pts, aes(x = pos_pct + nx_c, y = ppv_pct + ny_c, label = label_u),
    size = 8.4 / PT_MM, family = "Arial", colour = INK, show.legend = FALSE
  ) +
  annotate("text", x = 98, y = obs_ppv_val - 1.5, label = sprintf("Published (%.1f%%)", obs_ppv_val), hjust = 1, vjust = 1, size = 8.4 / PT_MM, family = "Arial", fontface = "bold", colour = BLUE) +
  annotate("text", x = 3, y = br_mean - 1.5, label = sprintf("Base rate (%.1f\u2013%.1f%%)", br_min, br_max), hjust = 0, vjust = 1, size = 8.4 / PT_MM, family = "Arial", colour = MUTED) +
  scale_colour_manual(breaks = c("DRIVE", "Achilles98k"), values = c("DRIVE" = TEAL, "Achilles98k" = NAVY), labels = c("DRIVE (10 lines)", "Achilles 98k (15 lines)")) +
  scale_shape_manual(breaks = c("DRIVE", "Achilles98k"), values = c("DRIVE" = 16, "Achilles98k" = 17), labels = c("DRIVE (10 lines)", "Achilles 98k (15 lines)")) +
  scale_linetype_manual(breaks = c("DRIVE", "Achilles98k"), values = c("DRIVE" = "solid", "Achilles98k" = "dashed"), labels = c("DRIVE (10 lines)", "Achilles 98k (15 lines)")) +
  coord_cartesian(xlim = c(0, 100), ylim = c(10, 70), expand = FALSE) +
  labs(x = "Expressed genes called positive (%)", y = "Positive predictive value (%)") +
  theme_pub() +
  theme(legend.position = "inside", legend.position.inside = c(0.64, 0.86))

ach_33 <- subset(d2cd, lib == "Achilles98k" & label == "3/3")
p2d <- ggplot(d2cd, aes(x = sens_pct, y = ppv_pct, colour = lib, shape = lib, linetype = lib)) +
  geom_hline(yintercept = obs_ppv_val, colour = BLUE, linewidth = 0.5) +
  geom_line(linewidth = 0.55) +
  geom_point(size = 2.3) +
  geom_text(
    data = drv_pts, aes(x = sens_pct + nx_d, y = ppv_pct + ny_d, label = label_u),
    size = 8.4 / PT_MM, family = "Arial", colour = INK, show.legend = FALSE
  ) +
  annotate("segment", x = 7.4, xend = ach_33$sens_pct - 0.6, y = 42.6, yend = ach_33$ppv_pct - 0.8, colour = "#777777", linewidth = 0.4) +
  annotate("text", x = 1.8, y = 42.2, label = sprintf("%.1f%%\n(3/3)", ach_33$ppv_pct), hjust = 0, vjust = 1, size = 8.4 / PT_MM, family = "Arial", colour = NAVY, lineheight = 0.95) +
  annotate("text", x = 98, y = obs_ppv_val - 1.5, label = sprintf("Published (%.1f%%)", obs_ppv_val), hjust = 1, vjust = 1, size = 8.4 / PT_MM, family = "Arial", fontface = "bold", colour = BLUE) +
  scale_colour_manual(breaks = c("DRIVE", "Achilles98k"), values = c("DRIVE" = TEAL, "Achilles98k" = NAVY), labels = c("DRIVE", "Achilles 98k")) +
  scale_shape_manual(breaks = c("DRIVE", "Achilles98k"), values = c("DRIVE" = 16, "Achilles98k" = 17), labels = c("DRIVE", "Achilles 98k")) +
  scale_linetype_manual(breaks = c("DRIVE", "Achilles98k"), values = c("DRIVE" = "solid", "Achilles98k" = "dashed"), labels = c("DRIVE", "Achilles 98k")) +
  coord_cartesian(xlim = c(0, 100), ylim = c(10, 70), expand = FALSE) +
  labs(x = "Sensitivity, P(pos | dep) (%)", y = "Positive predictive value (%)") +
  theme_pub() +
  theme(legend.position = "inside", legend.position.inside = c(0.73, 0.86))

fig2_all <- plot_grid(
  p2a, p2b, p2c, p2d, ncol = 2, nrow = 2, align = "hv",
  labels = c("a", "b", "c", "d"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
save_main_fig(fig2_all, "Fig2", w_mm = 174, h_mm = 158)

# --- Fig. 3: Corpus attention vs selective HNSCC dependencies (174 x 102 mm) ---
d3a <- read.csv(file.path(FIG_DATA, "fig3a_scatter.csv"))
d3a$claimed_b     <- tolower(as.character(d3a$claimed)) == "true"
d3a$zero_hilite_b <- tolower(as.character(d3a$zero_hilite)) == "true"
d3a$is_labeled_b  <- tolower(as.character(d3a$is_labeled)) == "true"

d3a_uncl <- d3a[!d3a$claimed_b, ]
d3a_clm  <- d3a[d3a$claimed_b, ]
d3a_zero <- d3a[d3a$zero_hilite_b, ]
d3a_lab  <- d3a[d3a$is_labeled_b, ]
n_uncl_s <- format(nrow(d3a_uncl), big.mark = ",")
n_clm_s  <- format(nrow(d3a_clm), big.mark = ",")

# Pass all claimed + highlighted points to ggrepel (unlabeled points have label = "") so labels repel every scatter point
d3a_repel <- subset(d3a, claimed_b | zero_hilite_b)
d3a_repel$lbl <- ifelse(d3a_repel$is_labeled_b, d3a_repel$gene, "")

nx_map <- c(
  EFR3A = -0.20, NSMCE1 = -0.20, RRAGC = -0.22, ARHGEF7 = -0.22,
  EDF1 = -0.20, ATP6V0E1 = -0.22,
  ADAR = -0.32, KLF5 = 0.02, CCND1 = 0.12, EGFR = 0.05,
  TP63 = 0.24, ITGB1 = -0.22, ERBB2 = 0.36, YAP1 = 0.44,
  FOXM1 = 0.56, EZH2 = 0.32, CTNNB1 = 0.28,
  IGF2BP2 = -0.12, NOTCH1 = 0.02, HIF1A = 0.22
)
ny_map <- c(
  EFR3A = 7.5, NSMCE1 = 3.5, RRAGC = 0.5, ARHGEF7 = -2.0,
  EDF1 = -3.5, ATP6V0E1 = -6.5,
  ADAR = 3.5, KLF5 = 8.0, CCND1 = 7.0, EGFR = -7.5,
  TP63 = 7.5, ITGB1 = 6.5, ERBB2 = 1.5, YAP1 = -2.5,
  FOXM1 = 8.5, EZH2 = 12.5, CTNNB1 = 9.5,
  IGF2BP2 = -7.2, NOTCH1 = -7.8, HIF1A = -7.2
)
d3a_repel$nx <- ifelse(d3a_repel$gene %in% names(nx_map) & d3a_repel$is_labeled_b, nx_map[d3a_repel$gene], 0)
d3a_repel$ny <- ifelse(d3a_repel$gene %in% names(ny_map) & d3a_repel$is_labeled_b, ny_map[d3a_repel$gene], 0)
d3a_left <- subset(d3a_repel, zero_hilite_b)
d3a_right <- subset(d3a_repel, !zero_hilite_b)

p3a <- ggplot() +
  geom_point(data = d3a_uncl, aes(x = x_jitter, y = dep_pct, colour = "Unclaimed"), shape = 16, size = 0.85, alpha = 0.45) +
  geom_point(data = d3a_clm,  aes(x = x_jitter, y = dep_pct, colour = "Claimed"), shape = 16, size = 1.65, alpha = 0.85) +
  geom_point(data = d3a_zero, aes(x = x_jitter, y = dep_pct, colour = "Unmentioned6"), shape = 5, size = 2.4, stroke = 0.55) +
  geom_text_repel(
    data = d3a_left, aes(x = x_jitter, y = dep_pct, label = lbl),
    xlim = c(-0.88, -0.12), ylim = c(24, 92), hjust = 1, direction = "y",
    nudge_x = d3a_left$nx, nudge_y = d3a_left$ny,
    fontface = "italic", family = "Arial", size = 8.4 / PT_MM, colour = INK,
    bg.color = "#ffffff", bg.r = 0.14,
    box.padding = 0.18, point.padding = 0.25, force = 1.8, max.overlaps = Inf,
    min.segment.length = 0, segment.size = 0.4, segment.colour = "#666666", seed = 61037, show.legend = FALSE
  ) +
  geom_text_repel(
    data = d3a_right, aes(x = x_jitter, y = dep_pct, label = lbl),
    xlim = c(0.18, 3.38), ylim = c(-10.5, 108),
    nudge_x = d3a_right$nx, nudge_y = d3a_right$ny,
    fontface = "italic", family = "Arial", size = 8.4 / PT_MM, colour = INK,
    bg.color = "#ffffff", bg.r = 0.14,
    box.padding = 0.22, point.padding = 0.26, force = 2.6, max.overlaps = Inf,
    min.segment.length = 0, segment.size = 0.4, segment.colour = "#666666", seed = 61037, show.legend = FALSE
  ) +
  scale_colour_manual(
    breaks = c("Claimed", "Unclaimed", "Unmentioned6"),
    values = c("Claimed" = BLUE, "Unclaimed" = "#999999", "Unmentioned6" = INK),
    labels = c(paste0("\u22651 LOF claim (n=", n_clm_s, ")"), paste0("No LOF claim (n=", n_uncl_s, ")"), "Labeled unmentioned")
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(
        shape = c(16, 16, 5),
        size = c(2.1, 1.4, 2.4),
        alpha = c(0.95, 0.70, 1.0)
      )
    )
  ) +
  scale_x_continuous(breaks = log10(c(1, 11, 101, 1001)), labels = c("0", "10", "100", "1,000"), limits = c(-0.88, 3.42)) +
  scale_y_continuous(limits = c(-11, 112), breaks = c(0, 25, 50, 75, 100)) +
  labs(x = "Corpus abstracts mentioning gene", y = "Dependent HNSCC lines (%)") +
  theme_pub() +
  theme(legend.position = "inside", legend.position.inside = c(0.65, 0.91))

d3b <- read.csv(file.path(FIG_DATA, "fig3b_tiers.csv"))
d3b$tier_u <- gsub(">=", "\u2265", d3b$tier)
s_3b_1  <- make_stripes_rect(1 - 0.28, 1 + 0.28, 0, d3b$pct[1], xrng = 3.5, yrng = 92, n_steps = 28, angle_sign = 1)
s_3b_2a <- make_stripes_rect(2 - 0.28, 2 + 0.28, 0, d3b$pct[2], xrng = 3.5, yrng = 92, n_steps = 28, angle_sign = 1)
s_3b_2b <- make_stripes_rect(2 - 0.28, 2 + 0.28, 0, d3b$pct[2], xrng = 3.5, yrng = 92, n_steps = 28, angle_sign = -1)

p3b <- ggplot(d3b) +
  geom_rect(aes(xmin = idx - 0.26, xmax = idx + 0.26, ymin = 0, ymax = pct), fill = c(GRAY, LGRAY, BLUE), colour = INK, linewidth = 0.4) +
  geom_segment(data = s_3b_1,  aes(x = x, xend = xend, y = y, yend = yend), colour = "#ffffff", linewidth = 0.42) +
  geom_segment(data = s_3b_2a, aes(x = x, xend = xend, y = y, yend = yend), colour = "#ffffff", linewidth = 0.40) +
  geom_segment(data = s_3b_2b, aes(x = x, xend = xend, y = y, yend = yend), colour = "#ffffff", linewidth = 0.40) +
  geom_text(aes(x = idx, y = pct + 2.2, label = sprintf("%.1f%%\n(n=%d)", pct, count)), vjust = 0, size = 8.4 / PT_MM, family = "Arial", colour = INK, lineheight = 0.95) +
  scale_x_continuous(breaks = d3b$idx, labels = d3b$tier_u, limits = c(0.35, 3.65)) +
  scale_y_continuous(limits = c(0, 92), expand = c(0, 0), breaks = c(0, 20, 40, 60, 80)) +
  labs(x = NULL, y = sprintf("Share of %d selective dependencies (%%)", d3b$n_tot[1])) +
  theme_pub()

fig3_all <- plot_grid(
  p3a, p3b, ncol = 2, rel_widths = c(1.38, 1.08),
  labels = c("a", "b"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
save_main_fig(fig3_all, "Fig3", w_mm = 174, h_mm = 102)

# --- Fig. S1: Corpus assembly, filtering, and validation flow (174 x 156 mm) ---
fl <- fromJSON(file.path(FIG_DATA, "figs1_flow.json"))
fmt_c <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

boxes_s1 <- data.frame(
  x = c(32, 32, 83.5, 32, 32, 83.5, 32, 83.5, 32, 16.5, 50.0, 83.5),
  y = c(93, 78.5, 78.5, 64, 48.5, 48.5, 33, 33, 18.5, 4.8, 4.8, 4.8),
  w = c(61, 61, 31, 61, 61, 31, 61, 31, 61, 31.2, 31.2, 31.2),
  h = c(10.0, 10.0, 10.0, 10.0, 11.2, 11.2, 10.0, 10.0, 10.0, 9.2, 9.2, 9.2),
  fill = c("#f8f9fa", "#f8f9fa", "#f2faf7", "#f8f9fa", "#f8f9fa", "#fafafa", "#f8f9fa", "#f2faf7", "#eef4fb", "#f5f8fc", "#f5f8fc", "#f5f8fc"),
  edge = c(INK, INK, TEAL, INK, INK, GRAY, INK, TEAL, BLUE, BLUE, BLUE, BLUE),
  txt = c(
    sprintf("PubMed retrieval (%s records; %s articles)\nOSCC/HNSCC \u00d7 perturbation \u00d7 growth (23 Nov 2026)", fmt_c(fl$n_pm_raw), fmt_c(fl$n_pm_art)),
    sprintf("Candidate abstracts (n = %s)\nEnglish >200 chars; LOF + growth terms", fmt_c(fl$n_cand)),
    sprintf("Recall audit (n = %d)\nRecall %.1f%% (%d/%d)\nDice = %.3f", fl$recall_n_abs, fl$recall_pct, fl$recall_tp, fl$recall_ref, fl$recall_dice),
    sprintf("Extracted records (n = %s)\n%s articles with \u2265 1 record; %s with none", fmt_c(fl$n_rec_all), fmt_c(fl$n_art_clm), fmt_c(fl$n_no_clm)),
    sprintf("Primary HNSCC genetic LOF pairs (n = %s)\n%s records; %s articles; %s genes", fmt_c(fl$n_pg), fmt_c(fl$n_prim_rec), fmt_c(fl$n_pg_art), fmt_c(fl$n_pg_genes)),
    sprintf("Other primary pairs\nGrowth up: %d | Null: %d\nApoptosis only: %d", fl$n_pg_sup, fl$n_pg_null, fl$n_pg_apop),
    sprintf("Primary growth-decrease claims (n = %s)\n(%d in vivo-only / unscreened excluded)", fmt_c(fl$n_pg_dep), fl$n_excl_iv),
    sprintf("Precision audit (n = %d)\nInv.1 %.1f%%, Inv.2 %.1f%%\nConsensus %.1f%% (%.1f%%)", fl$prec_n, fl$prec_p1, fl$prec_p2, fl$prec_cons, fl$prec_comp),
    sprintf("Main comparison cohort (n = %s claims)\n%s articles (1996\u20132026); %s genes in DepMap", fmt_c(fl$n_main_claims), fmt_c(fl$n_main_art), fmt_c(fl$n_main_genes)),
    sprintf("Lineage screens (%s)\n72-line, Avana, KY,\nRNAi & Chai OSCC", fmt_c(fl$n_main_claims)),
    sprintf("Named lines (n = %s)\nMatched to paper\nDepMap cell line(s)", fmt_c(fl$n_named)),
    sprintf("Virtual shRNA (%d)\n%s instances\n(\u22653 hairpins)", fl$n_vr_claims, fmt_c(fl$n_vr_inst))
  ),
  stringsAsFactors = FALSE
)

arrows_s1 <- data.frame(
  x0 = c(32, 62.5, 32, 32, 62.5, 32, 62.5, 32, 16.5, 50.0, 83.5),
  y0 = c(88.0, 78.5, 73.5, 59.0, 48.5, 42.9, 33.0, 28.0, 11.4, 11.4, 11.4),
  x1 = c(32, 68.0, 32, 32, 68.0, 32, 68.0, 32, 16.5, 50.0, 83.5),
  y1 = c(83.5, 78.5, 69.0, 54.1, 48.5, 38.0, 33.0, 23.5, 9.4, 9.4, 9.4)
)

ps1 <- ggplot() +
  annotate("segment", x = 32, xend = 32, y = 13.5, yend = 11.4, colour = INK, linewidth = 0.45) +
  annotate("segment", x = 16.5, xend = 83.5, y = 11.4, yend = 11.4, colour = INK, linewidth = 0.45) +
  geom_segment(data = arrows_s1, aes(x = x0, y = y0, xend = x1, yend = y1), colour = INK, linewidth = 0.45, arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  geom_rect(data = boxes_s1, aes(xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2), fill = boxes_s1$fill, colour = boxes_s1$edge, linewidth = 0.48) +
  geom_text(data = boxes_s1, aes(x = x, y = y, label = txt), family = "Arial", size = 8.4 / PT_MM, colour = INK, lineheight = 1.05) +
  coord_cartesian(xlim = c(0, 100), ylim = c(-0.5, 99), expand = FALSE) +
  theme_void() +
  theme(plot.margin = margin(2, 2, 2, 2, "mm"))
save_supp_fig(ps1, "FigS1", w_mm = 174, h_mm = 156)

# --- Fig. S2: 22-stratum forest plot & threshold/secreted sensitivity (174 x 215 mm) ---
ds2a <- read.csv(file.path(FIG_DATA, "figs2a_strata.csv"))
ds2a$label <- gsub(">=", "\u2265", ds2a$label)
ds2a$y_pos <- ifelse(ds2a$series == "Published claims", ds2a$order + 0.16, ds2a$order - 0.16)
ylabs_s2a <- unique(ds2a[, c("order", "label")])
ylabs_s2a <- ylabs_s2a[order(ylabs_s2a$order), ]

ps2a <- ggplot(ds2a, aes(x = pct, y = y_pos, colour = series, shape = series)) +
  geom_vline(xintercept = c(10, 20, 30), colour = "#eaeaea", linewidth = 0.4) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.14, linewidth = 0.44, orientation = "y") +
  geom_point(size = 1.9) +
  scale_colour_manual(breaks = c("Published claims", "Matched random"), values = c("Published claims" = BLUE, "Matched random" = "#666666")) +
  scale_shape_manual(breaks = c("Published claims", "Matched random"), values = c("Published claims" = 16, "Matched random" = 15)) +
  scale_y_continuous(breaks = ylabs_s2a$order, labels = ylabs_s2a$label, limits = c(0.4, 22.6)) +
  scale_x_continuous(limits = c(0, 38), expand = c(0, 0), breaks = c(0, 10, 20, 30)) +
  labs(x = "CRISPR dependencies, 72-line median (%)", y = NULL) +
  theme_pub() +
  theme(legend.position = "top", legend.location = "plot")

ds2b <- read.csv(file.path(FIG_DATA, "figs2b_sens.csv"))
ds2b$label <- gsub("-(?=[0-9])", "\u2212", ds2b$label, perl = TRUE)
ds2b$y_pos <- ifelse(ds2b$series == "Published claims", ds2b$order + 0.21, ds2b$order - 0.21)
ds2b$y_txt <- ifelse(ds2b$series == "Published claims", ds2b$y_pos + 0.03, ds2b$y_pos - 0.03)
stripes_s2b <- do.call(rbind, lapply(seq_len(nrow(ds2b)), function(i) {
  if (ds2b$series[i] != "Matched random") return(NULL)
  make_stripes_rect(0, ds2b$pct[i], ds2b$y_pos[i] - 0.16, ds2b$y_pos[i] + 0.16, xrng = 44, yrng = 8.5, n_steps = 34)
}))
ylabs_s2b <- unique(ds2b[, c("order", "label")])
ylabs_s2b <- ylabs_s2b[order(ylabs_s2b$order), ]

ps2b <- ggplot(ds2b) +
  geom_vline(xintercept = c(10, 20, 30, 40), colour = "#eaeaea", linewidth = 0.4) +
  geom_rect(aes(xmin = 0, xmax = pct, ymin = y_pos - 0.16, ymax = y_pos + 0.16, fill = series), colour = INK, linewidth = 0.4) +
  geom_segment(data = stripes_s2b, aes(x = x, xend = xend, y = y, yend = yend), colour = "#ffffff", linewidth = 0.42) +
  geom_errorbar(aes(xmin = lo, xmax = hi, y = y_pos), width = 0.13, colour = INK, linewidth = 0.42, orientation = "y") +
  geom_text(aes(x = hi + 0.7, y = y_txt, label = sprintf("%.1f%%", pct)), hjust = 0, vjust = 0.5, size = 8.4 / PT_MM, family = "Arial", colour = INK) +
  scale_fill_manual(
    breaks = c("Published claims", "Matched random"),
    values = c("Published claims" = BLUE, "Matched random" = GRAY),
    labels = c("Published claims", "Matched random")
  ) +
  scale_y_continuous(breaks = ylabs_s2b$order, labels = ylabs_s2b$label, limits = c(0.35, 8.65)) +
  scale_x_continuous(limits = c(0, 44.0), expand = c(0, 0), breaks = c(0, 10, 20, 30, 40)) +
  labs(x = "Dependencies (%)", y = NULL) +
  theme_pub() +
  theme(legend.position = "top", legend.location = "plot")

figs2_all <- plot_grid(
  ps2a, ps2b, ncol = 1, rel_heights = c(1.48, 1.08),
  labels = c("a", "b"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
save_supp_fig(figs2_all, "FigS2", w_mm = 174, h_mm = 234)

# --- Fig. S3: Pan-lineage base rates & multi-reagent shRNA PPVs (174 x 154 mm) ---
ds3 <- read.csv(file.path(FIG_DATA, "figs3_panlineage.csv"))
build_pan_panel <- function(lib_key, main_col) {
  sub_p <- subset(ds3, Library == lib_key)
  sub_p <- sub_p[order(sub_p$PPV_3of3), ]
  sub_p$y <- seq_len(nrow(sub_p))
  sub_p$lbl <- gsub("Ovary/Fallopian Tube", "Ovary", sub_p$Lineage)
  sub_p$lbl <- gsub("Bladder/Urinary Tract", "Bladder", sub_p$lbl)
  sub_p$lbl <- gsub("Peripheral Nervous System", "Periph. Nervous", sub_p$lbl)
  sub_p$lbl <- sprintf("%s (n=%d)", sub_p$lbl, sub_p$N_Lines)
  sub_p$is_hn <- grepl("HNSCC", sub_p$Lineage)

  pts_long <- rbind(
    data.frame(y = sub_p$y, val = sub_p$Base_Rate * 100, metric = "Base rate"),
    data.frame(y = sub_p$y, val = sub_p$PPV_1of5 * 100,  metric = "\u22651 of 5"),
    data.frame(y = sub_p$y, val = sub_p$PPV_2of3 * 100,  metric = "\u22652 of 3"),
    data.frame(y = sub_p$y, val = sub_p$PPV_3of3 * 100,  metric = "3 of 3")
  )
  ggplot() +
    geom_vline(xintercept = c(20, 30, 40, 50, 60), colour = "#eaeaea", linewidth = 0.4) +
    geom_segment(data = sub_p, aes(x = Base_Rate * 100, xend = PPV_3of3 * 100, y = y, yend = y),
                 colour = ifelse(sub_p$is_hn, ORANGE, "#c7c7c7"),
                 linewidth = ifelse(sub_p$is_hn, 0.85, 0.45)) +
    geom_point(data = pts_long, aes(x = val, y = y, colour = metric, shape = metric), size = 2.1) +
    scale_colour_manual(
      breaks = c("Base rate", "\u22651 of 5", "\u22652 of 3", "3 of 3"),
      values = setNames(c("#777777", BLUE, PURPLE, main_col), c("Base rate", "\u22651 of 5", "\u22652 of 3", "3 of 3"))
    ) +
    scale_shape_manual(
      breaks = c("Base rate", "\u22651 of 5", "\u22652 of 3", "3 of 3"),
      values = setNames(c(15, 16, 17, 18), c("Base rate", "\u22651 of 5", "\u22652 of 3", "3 of 3"))
    ) +
    guides(
      colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(shape = c(15, 16, 17, 18), size = 2.3)),
      shape = "none"
    ) +
    scale_y_continuous(breaks = sub_p$y, labels = sub_p$lbl) +
    scale_x_continuous(limits = c(12, 66), expand = c(0, 0), breaks = c(20, 30, 40, 50, 60)) +
    labs(x = "PPV / base rate (%)", y = NULL) +
    theme_pub() +
    theme(legend.position = "top", legend.location = "plot")
}

ps3a <- build_pan_panel("Achilles98k", NAVY)
ps3b <- build_pan_panel("DRIVE", TEAL)
figs3_all <- plot_grid(
  ps3a, ps3b, ncol = 2, rel_widths = c(1, 1),
  labels = c("a", "b"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
save_supp_fig(figs3_all, "FigS3", w_mm = 174, h_mm = 154)

cat("[FIGURES] Rendered Fig1-Fig3 (EPS, 600 dpi TIFF, PDF, PNG) and FigS1-FigS3 (PDF, PNG)\n")
