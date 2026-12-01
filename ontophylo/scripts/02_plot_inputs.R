# Plot the prepared dated trees and retained matrix coverage.
if (!file.exists("ontophylo.Rproj")) setwd("ontophylo")
library(ape)
source("scripts/figure_style.R")
silva <- readRDS("data/processed/silva_moreira.rds")
savi <- readRDS("data/processed/savimatrix.rds")
audit <- list(trees = list(silva_moreira = silva$tree, savimatrix = savi$tree),
              taxon_coverage = read.csv("results/input-checks/taxon-coverage.csv"))
plot_files <- c(silva_moreira = "results/input-checks/figures/silva_moreira_paired_tree.pdf",
                savimatrix = "results/input-checks/figures/savimatrix_paired_tree.pdf")
dir.create("results/input-checks/figures", recursive = TRUE, showWarnings = FALSE)

for (dataset in names(audit$trees)) {
  tree <- ladderize(audit$trees[[dataset]])
  tree <- reorder.phylo(tree, "cladewise")
  tip_order <- tree$edge[tree$edge[, 2] <= Ntip(tree), 2]
  y <- rep(NA_real_, Ntip(tree) + Nnode(tree))
  y[tip_order] <- rev(seq_len(Ntip(tree)))
  for (node in rev(unique(tree$edge[, 1]))) {
    children <- tree$edge[tree$edge[, 1] == node, 2]
    y[node] <- mean(y[children])
  }
  stopifnot(!anyNA(y))
  x <- node.depth.edgelength(tree)
  span <- max(x)
  horizontal <- data.frame(x = x[tree$edge[, 1]], xend = x[tree$edge[, 2]], y = y[tree$edge[, 2]])
  vertical <- data.frame()
  for (node in unique(tree$edge[, 1])) {
    children <- tree$edge[tree$edge[, 1] == node, 2]
    vertical <- rbind(vertical, data.frame(x = x[node], ymin = min(y[children]), ymax = max(y[children])))
  }
  tips <- data.frame(taxon = tree$tip.label, x = x[seq_len(Ntip(tree))], y = y[seq_len(Ntip(tree))])
  coverage <- audit$taxon_coverage[audit$taxon_coverage$dataset == dataset, ]
  coverage <- coverage[match(tips$taxon, coverage$taxon), ]
  stopifnot(identical(coverage$taxon, tips$taxon))
  bars <- data.frame()
  for (i in seq_len(nrow(coverage))) {
    counts <- c(coverage$scored[i], coverage$missing[i], coverage$gap[i])
    fractions <- counts / sum(counts)
    starts <- c(0, cumsum(fractions)[1:2])
    bars <- rbind(bars, data.frame(y = tips$y[i],
      xmin = span * (2.02 + 0.30 * starts),
      xmax = span * (2.02 + 0.30 * (starts + fractions)), cell_type = names(cell_colours)))
  }
  bars$cell_type <- factor(bars$cell_type, levels = names(cell_colours))
  axis_breaks <- pretty(c(0, span), n = 4)
  axis_breaks <- axis_breaks[axis_breaks <= span]
  plot <- ggplot() +
    geom_segment(data = horizontal, aes(x = x, xend = xend, y = y, yend = y),
                 linewidth = 0.25, colour = "#333333") +
    geom_segment(data = vertical, aes(x = x, xend = x, y = ymin, yend = ymax),
                 linewidth = 0.25, colour = "#333333") +
    geom_segment(data = tips, aes(x = x, xend = span * 1.025, y = y, yend = y),
                 linewidth = 0.15, colour = "#D6D6D6", linetype = "dotted") +
    geom_text(data = tips, aes(x = span * 1.04, y = y, label = taxon),
              hjust = 0, family = figure_font, size = figure_text_mm) +
    geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = y - 0.32,
                               ymax = y + 0.32, fill = cell_type), linewidth = 0) +
    annotate("text", x = span * 2.17, y = Ntip(tree) + 2, label = "Character coverage",
              family = figure_font, size = figure_text_mm) +
    scale_fill_manual(values = cell_colours, drop = FALSE) +
    scale_x_continuous(limits = c(0, span * 2.36), breaks = axis_breaks, expand = expansion(mult = 0)) +
    scale_y_continuous(limits = c(0, Ntip(tree) + 3), expand = expansion(mult = 0)) +
    labs(x = "Time from retained root (source units)", y = NULL) +
    theme_audit() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), axis.line.x = element_blank(),
          legend.position = "bottom", legend.key.width = grid::unit(4, "mm"))
  save_audit_figure(plot, plot_files[dataset], width_mm = 330, height_mm = 60 + 4 * Ntip(tree))
}
cat("Saved both prepared-tree PDFs and PNG previews.\n")
