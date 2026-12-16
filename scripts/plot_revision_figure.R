# Render the hospital expenditure figure (Figure 7) from the local model outputs.
suppressPackageStartupMessages(library(ggplot2))

main <- function(run_dir) {
  output <- file.path(run_dir, "results")
  annual <- read.csv(file.path(output, "adjusted", "调整后年度费用.csv"),
                     fileEncoding = "UTF-8-BOM")
  annual <- annual[annual$model_id == "A_main", ]
  cost <- read.csv(file.path(output, "revision", "hospital_expenditure_sensitivity.csv"),
                   fileEncoding = "UTF-8-BOM")
  cost <- cost[cost$scope == "A", ]
  surgery <- read.csv(file.path(output, "adjusted", "2025相对2020比较.csv"),
                      fileEncoding = "UTF-8-BOM")
  procedure_labels <- c(
    P1 = "Thoracolumbar spine: balloon/kyphoplasty",
    P2 = "Thoracolumbar spine: open reduction and internal fixation*",
    P3 = "Hip: closed reduction and intramedullary nailing",
    P4 = "Hip: total hip arthroplasty",
    P5 = "Hip: femoral-head replacement/hemiarthroplasty",
    P6 = "Hip: closed reduction and screw fixation",
    P7 = "Hip: open reduction and intramedullary nailing"
  )
  surgery <- surgery[surgery$model_id %in% names(procedure_labels), ]
  surgery <- surgery[match(names(procedure_labels), surgery$model_id), ]
  stopifnot(nrow(annual) == 6L, nrow(cost) == 3L,
            identical(surgery$model_id, names(procedure_labels)), capabilities("cairo"))

  publication_theme <- function() {
    theme_classic(base_size = 11, base_family = "Arial") +
      theme(
        axis.line = element_line(linewidth = .3, colour = "#333333"),
        axis.ticks = element_line(linewidth = .25),
        axis.ticks.length = grid::unit(1.2, "mm"),
        axis.text = element_text(size = 9, color = "#292929"),
        axis.title = element_text(margin = margin(3, 3, 3, 3)),
        plot.title = element_text(size = 12, face = "bold", margin = margin(b = 5)),
        plot.title.position = "plot",
        legend.position = "bottom", legend.text = element_text(size = 10),
        legend.key.height = grid::unit(3, "mm"), legend.key.width = grid::unit(9, "mm"),
        legend.spacing.x = grid::unit(1, "mm"), legend.margin = margin(1, 1, 1, 1),
        legend.box.margin = margin(0, 0, 0, 0), plot.margin = margin(5, 5, 5, 5)
      )
  }
  cost_colors <- c("Crude mean" = "#767676", "Adjusted mean (95% CI)" = "#246892")
  annual_plot <- ggplot(annual, aes(year)) +
    geom_line(aes(y = crude_mean / 1000, color = "Crude mean"), linewidth = .7, linetype = "22") +
    geom_point(aes(y = crude_mean / 1000, color = "Crude mean"), size = 1.8) +
    geom_line(aes(y = adjusted_mean / 1000, color = "Adjusted mean (95% CI)"), linewidth = .8) +
    geom_pointrange(
      aes(y = adjusted_mean / 1000, ymin = mean_ci_low / 1000, ymax = mean_ci_high / 1000,
          color = "Adjusted mean (95% CI)"),
      linewidth = .45
    ) +
    scale_color_manual(values = cost_colors, name = NULL) +
    scale_x_continuous(breaks = 2020:2025, labels = c(2020:2024, "2025\nJan–Oct")) +
    labs(title = "A  Annual mean total expenditure", x = NULL, y = "Nominal CNY, thousands") +
    publication_theme()

  scenarios <- c(
    submitted_nominal = "Full 2020 vs Jan–Oct 2025, nominal",
    JanOct_nominal = "Jan–Oct in both years, nominal",
    JanOct_2020prices_all_items_CPI = "Jan–Oct in both years, 2020 prices"
  )
  stopifnot(setequal(cost$scenario, names(scenarios)))
  cost$label <- factor(scenarios[cost$scenario], levels = rev(scenarios))
  wrapped <- vapply(procedure_labels, function(label) {
    paste(strwrap(label, 43), collapse = "\n")
  }, character(1))
  surgery$label <- factor(wrapped[surgery$model_id], levels = rev(wrapped))
  surgery$reduction_pct <- 100 * (1 - surgery$ratio_vs_2020)
  surgery$reduction_lo <- 100 * (1 - surgery$ratio_ci_high)
  surgery$reduction_hi <- 100 * (1 - surgery$ratio_ci_low)

  cost_forest <- function(data, title) {
    ggplot(data, aes(reduction_pct, label)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "#999999") +
      geom_segment(aes(x = reduction_lo, xend = reduction_hi, yend = label),
                   linewidth = .6, color = "#246892") +
      geom_point(size = 2, color = "#246892") +
      scale_x_continuous(breaks = scales::breaks_pretty(6), expand = expansion(mult = .06)) +
      labs(title = title, x = "Reduction in adjusted mean, % (95% CI)", y = NULL) +
      publication_theme() + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
  }
  figure <- patchwork::wrap_plots(
    patchwork::free(annual_plot, side = "l"),
    cost_forest(cost, "B  Adjusted expenditure in 2025 versus 2020"),
    cost_forest(surgery, "C  Expenditure within seven procedure groups"),
    ncol = 1, heights = c(2.55, 1.5, 3.25)
  )
  directory <- file.path(output, "revision", "figures")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(directory, "Figure_7_hospital_expenditure")
  ggsave(paste0(stem, ".pdf"), figure, width = 7.3, height = 8.9,
         device = grDevices::cairo_pdf, family = "Arial", bg = "white")
  ggsave(paste0(stem, ".png"), figure, width = 7.3, height = 8.9,
         dpi = 270, device = ragg::agg_png, bg = "white")
  ggsave(paste0(stem, ".tiff"), figure, width = 7.3, height = 8.9,
         dpi = 600, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/plot_revision_figure.R <run-dir>")
main(args[1])
