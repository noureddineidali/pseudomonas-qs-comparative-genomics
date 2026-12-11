#!/usr/bin/env Rscript
# Inputs: original 19-genome ML Newick and curated figure annotations.
# Output: rectangular phylogeny in the original unrooted IQ-TREE orientation.
options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(TZ = "UTC", XDG_CACHE_HOME = file.path(tempdir(), "pchlor-trees-cache"))
dir.create(Sys.getenv("XDG_CACHE_HOME"), recursive = TRUE, showWarnings = FALSE)
argv <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub("^--file=", "", argv[grepl("^--file=", argv)]))
ROOT <- normalizePath(file.path(dirname(script), ".."))
source(file.path(ROOT, "code/phylogeny_theme.R"))
settings <- figure_options(file.path(ROOT, "results/figure_reproduction/marker19"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
})

tree <- ape::read.tree(file.path(ROOT, "data/marker19_primary.nwk"))
meta <- read.delim(file.path(ROOT, "../metadata/figure_annotations.tsv"), quote = "")
if (length(tree$tip.label) != 19 || ape::is.rooted(tree) || anyDuplicated(meta$tip_id) ||
    !setequal(meta$tip_id, tree$tip.label)) stop("Expected 19 uniquely annotated tips and an unrooted tree")
meta <- meta[match(tree$tip.label, meta$tip_id), ]
meta$type_strain <- meta$type_strain == "True"
meta$highlight <- meta$highlight == "True"
lineage_colors <- c(
  phylogeny_palette[c("chlororaphis", "phenazini", "aureofaciens", "aurantiaca", "piscium")],
  unresolved = "#929BA2", morbosilactucae = "#32777D",
  fluorescens = "#5A769A", protegens = "#755E87"
)
meta$lineage_color <- unname(lineage_colors[meta$working_lineage])
if (anyNA(meta$lineage_color)) stop("Missing lineage color in figure annotations")
meta$label_expression <- vapply(seq_len(nrow(meta)), function(index) {
  row <- meta[index, ]
  label <- sprintf('"%s"', row$strain)
  if (row$highlight) label <- paste0("bold(", label, ")")
  if (row$type_strain) label <- paste0(label, '^"T"')
  if (row$strain %in% c("MAFF 302030", "NCTC 10038", "CHA0")) {
    label <- paste0('atop(italic("P. ', row$working_lineage, '"),', label, ')')
  }
  label
}, character(1))
meta$label_color <- ifelse(meta$working_lineage == "unresolved", "#263A46", meta$lineage_color)

make_key <- function() {
  key <- ggplot() + xlim(0, 1) + ylim(0, 1) +
    annotate("text", x = 0, y = .95, label = "Conserved-marker phylogeny", hjust = 0,
      size = 6, fontface = "bold", colour = "#243B49")
  lineages <- names(lineage_colors)
  for (index in seq_along(lineages)) {
    column <- (index - 1) %% 3
    row <- (index - 1) %/% 3
    x <- column / 3
    y <- .73 - row * .21
    lineage <- lineages[index]
    label <- if (lineage %in% c("morbosilactucae", "fluorescens", "protegens")) {
      paste("P.", lineage)
    } else if (lineage == "unresolved") {
      "Unresolved"
    } else {
      lineage
    }
    key <- key + annotate("point", x = x + .008, y = y, shape = 15, size = 3.4,
      colour = lineage_colors[index]) +
      annotate("text", x = x + .025, y = y, label = label, hjust = 0, size = 3.1,
        fontface = if (lineage == "unresolved") "plain" else "italic", colour = "#354B58")
  }
  key + annotate("point", x = .008, y = .13, size = 1.5, colour = "#354B58") +
    annotate("text", x = .025, y = .13, hjust = 0,
      label = "100/100; labels: SH-aLRT / UFBoot (%)", size = 2.9) +
    annotate("point", x = .55, y = .13, shape = 18, size = 2.7, colour = "#263A46") +
    annotate("text", x = .567, y = .13, hjust = 0, label = "Highlighted comparison", size = 2.9) +
    annotate("text", x = .86, y = .13, hjust = 0, label = "ᵀ Type strain", size = 2.9) +
    theme_void(base_family = "DejaVu Sans") + theme(plot.margin = margin(10, 22, 0, 22))
}

figure_dir <- file.path(settings$output, "figures")
dir.create(figure_dir, recursive = TRUE)
ragg::agg_png(file.path(tempdir(), "marker19_metrics.png"), width = 1800, height = 1600, res = 150)
p <- ggtree(tree, layout = "rectangular", ladderize = FALSE,
  linewidth = .45, colour = "#354B58") %<+% meta
support <- p$data[!p$data$isTip & !is.na(p$data$label) & nzchar(p$data$label), ]
full <- support$label == "100/100"
p <- p + geom_point(data = support[full, ], aes(x = x, y = y), inherit.aes = FALSE,
  size = 1.25, colour = "#354B58")
p <- p + ggrepel::geom_label_repel(data = support[!full, ], aes(x = x, y = y, label = label),
  inherit.aes = FALSE, size = 2.8, seed = 17, min.segment.length = 0,
  max.overlaps = Inf, box.padding = .28, point.padding = .12, nudge_x = .001,
  nudge_y = .2, force = 1, label.size = 0, fill = "white", colour = "#354B58",
  segment.colour = "#8D9DA7", segment.size = .25)
p <- p + geom_tippoint(aes(subset = highlight), shape = 18, size = 2.7,
  colour = "#263A46", show.legend = FALSE)

first_annotation_layer <- length(p$layers) + 1L
annotation <- data.frame(tip = meta$tip_id, track = 1, color = meta$lineage_color)
p <- p + geom_fruit(data = annotation, geom = geom_tile,
  aes(y = tip, x = track, fill = I(color)), offset = .045, pwidth = .02,
  width = max(p$data$x) * .025, height = 1, colour = "white", linewidth = .3)
annotation_layers <- seq.int(first_annotation_layer, length(p$layers))
tile_layer <- which(vapply(p$layers, function(layer) inherits(layer$geom, "GeomTile"), logical(1)))
annotation_end <- max(ggplot_build(p)$data[[tile_layer]]$xmax)
p <- p + geom_tiplab(aes(label = label_expression, colour = I(label_color)),
  parse = TRUE, align = TRUE, offset = annotation_end - max(p$data$x) + .002,
  linetype = 3, linesize = .18, size = 3.7, show.legend = FALSE) +
  xlim(-.001, annotation_end + .034) + ylim(-.6, 20) +
  annotate("text", x = annotation_end, y = 19.8, label = "Lineage", hjust = .5,
    size = 2.6, colour = "#63737E") +
  theme_phylogeny() + theme(plot.margin = margin(0, 10, 0, 10))
# Place annotation fills above dotted leaders and support labels above both.
p$layers <- c(p$layers[-annotation_layers], p$layers[annotation_layers])
callouts <- which(vapply(p$layers, function(layer) inherits(layer$geom, "GeomLabelRepel"), logical(1)))
p$layers <- c(p$layers[-callouts], p$layers[callouts])
check_plot_tree(tree, p)
body <- distance_scale_inset(p, value = .02, label = "substitutions / site")
footer <- ggplot() + annotate("text", x = 0, y = 0, hjust = 0, size = 2.9, colour = "#63737E",
  label = "Unrooted ML · original IQ-TREE orientation   |   Sidebar: working annotation") +
  xlim(0, 1) + ylim(-.5, .5) + theme_void() + theme(plot.margin = margin(0, 22, 6, 22))
figure <- patchwork::wrap_plots(make_key(), body, footer, ncol = 1, heights = c(.18, .79, .03))
save_phylogeny(figure, file.path(figure_dir, "marker_phylogeny_19"), 13, 11, settings$preview_only)
invisible(dev.off())
cat("Figures written to ", figure_dir, "\n", sep = "")
