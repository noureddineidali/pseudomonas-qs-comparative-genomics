#!/usr/bin/env Rscript
# Inputs: round 1 whole-genome Newick and curated TYGS annotation table.
# Output: circular tree with merged species and segmented subspecies rings.
options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(TZ = "UTC", XDG_CACHE_HOME = file.path(tempdir(), "pchlor-trees-cache"))
dir.create(Sys.getenv("XDG_CACHE_HOME"), recursive = TRUE, showWarnings = FALSE)
argv <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub("^--file=", "", argv[grepl("^--file=", argv)]))
ROOT <- normalizePath(file.path(dirname(script), ".."))
source(file.path(ROOT, "scripts/phylogeny_theme.R"))
settings <- figure_options(file.path(ROOT, "results/figure_reproduction/tygs_round1"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
})

tree <- read_tygs_tree(file.path(ROOT, "results/trees/tygs_round1_gbdp.nwk"))
meta <- read.delim(file.path(ROOT, "metadata/tygs_round1_annotations.tsv"), quote = "")
if (length(tree$tip.label) != 22 || anyDuplicated(meta$tip_id) ||
    !setequal(tree$tip.label, meta$tip_id)) stop("Expected 22 uniquely annotated tips")
meta <- meta[match(tree$tip.label, meta$tip_id), ]
meta$submitted <- toupper(as.character(meta$submitted)) == "TRUE"
stopifnot(length(unique(meta$sc_id)) == 17, length(unique(meta$ssc_id)) == 19,
          sum(meta$submitted) == 2)
# Preserve the curated PA23/NBRC relationship and separate PCL1606 cluster.
pa <- meta[grepl("000698865", meta$tip_id), ]
nb <- meta[meta$tip_id == "Pseudomonas chlororaphis subsp. aureofaciens NBRC 3521", ]
pc <- meta[grepl("000963835", meta$tip_id), ]
stopifnot(pa$sc_id == nb$sc_id, pa$ssc_id == nb$ssc_id, pc$sc_id != pa$sc_id)

figure_dir <- file.path(settings$output, "figures")
dir.create(figure_dir, recursive = TRUE)
# Fix the graphics device used for label metrics before building the layout.
ragg::agg_png(file.path(tempdir(), "tygs_layout_metrics.png"), width = 1600, height = 1600, res = 150)

p <- ggtree(tree, layout = "circular", ladderize = FALSE, linewidth = .45, colour = "#354B58") %<+% meta
# Move the radial origin without changing branch lengths or the source root.
p$data$x <- p$data$x + .035
p$data$branch <- p$data$branch + .035
support <- p$data[!p$data$isTip & !is.na(p$data$label) & nzchar(p$data$label), ]
support$value <- as.numeric(support$label)
p <- p + geom_point(data = support[support$value == 100, ], aes(x = x, y = y),
  inherit.aes = FALSE, size = 1.25, colour = "#354B58")
lower <- support[support$value != 100, ]
lower$label_x <- lower$x
lower$label_y <- lower$y
p <- rotate_tree(p, 120)
# Offset the two nearby weak-support labels to keep them legible.
lower$label_x[lower$value == 36] <- lower$x[lower$value == 36] + .011
lower$label_x[lower$value == 54] <- lower$x[lower$value == 54] + .020
p <- p + geom_segment(data = lower[lower$value < 60, ],
  aes(x = x, y = y, xend = label_x, yend = label_y), inherit.aes = FALSE,
  colour = "#81939F", linewidth = .25)
p <- p + geom_label(data = lower, aes(x = label_x, y = label_y, label = label),
  inherit.aes = FALSE, size = 2.8, label.padding = grid::unit(.7, "mm"), linewidth = 0,
  fill = "white", colour = "#354B58", vjust = -0.5, family = "DejaVu Sans")
p <- p + geom_tippoint(aes(subset = submitted), shape = 18, colour = "#263A46",
  size = 2.7, show.legend = FALSE)

first_ring_layer <- length(p$layers) + 1L
p <- p + colored_cluster_rings(meta, tree_span = max(p$data$x), offset = .08, pwidth = .11)
ring_layers <- seq.int(first_ring_layer, length(p$layers))
ring_end <- p$plot_env$xmaxtmp
if (is.null(ring_end)) ring_end <- max(p$data$x) * 1.30
p <- p + geom_tiplab2(aes(label = label_expression, colour = documented_lineage),
  parse = TRUE, align = TRUE, offset = ring_end - max(p$data$x) + .009,
  linetype = 3, linesize = .2, size = 3.8, show.legend = FALSE) +
  xlim(0, ring_end + .105) + scale_colour_manual(values = phylogeny_palette, guide = "none") +
  theme_phylogeny() + theme(plot.margin = margin(0, 15, 0, 15))
# Draw ring cells after the dotted label leaders so lines cannot cross the fills.
p$layers <- c(p$layers[-ring_layers], p$layers[ring_layers])
p <- merge_species_ring(p, species_count = 17)
check_plot_tree(tree, p)
body <- distance_scale_inset(p, circular = TRUE)
figure <- compose_circular_phylogeny(body, meta)
save_phylogeny(figure, file.path(figure_dir, "tygs_round1_circular_r_speciesmerged"),
  13, 12, settings$preview_only)
invisible(dev.off())
cat("Figures written to ", figure_dir, "\n", sep = "")
