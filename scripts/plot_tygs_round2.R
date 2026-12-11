#!/usr/bin/env Rscript
# Inputs: round 2 whole-genome Newick and curated TYGS annotation table.
# Output: circular tree with merged species and segmented subspecies rings.
options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(TZ = "UTC", XDG_CACHE_HOME = file.path(tempdir(), "pchlor-trees-cache"))
dir.create(Sys.getenv("XDG_CACHE_HOME"), recursive = TRUE, showWarnings = FALSE)
argv <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub("^--file=", "", argv[grepl("^--file=", argv)]))
ROOT <- normalizePath(file.path(dirname(script), ".."))
source(file.path(ROOT, "scripts/phylogeny_theme.R"))
settings <- figure_options(file.path(ROOT, "results/figure_reproduction/tygs_round2"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
})

tree <- read_tygs_tree(file.path(ROOT, "results/trees/tygs_round2_gbdp.nwk"))
meta <- read.delim(file.path(ROOT, "metadata/tygs_round2_annotations.tsv"), quote = "")
if (length(tree$tip.label) != 35 || anyDuplicated(meta$tip_id) ||
    !setequal(tree$tip.label, meta$tip_id)) stop("Expected 35 uniquely annotated tips")
meta <- meta[match(tree$tip.label, meta$tip_id), ]
meta$submitted <- toupper(as.character(meta$submitted)) == "TRUE"
stopifnot(sum(meta$submitted) == 4, sum(meta$kind == "type strain") == 31,
          length(unique(meta$species_cluster)) == 29,
          length(unique(meta$subspecies_cluster)) == 31)
colors <- setNames(meta$species_ring_color[match(unique(meta$species_cluster), meta$species_cluster)],
                   unique(meta$species_cluster))
# Keep the cluster relationship reported by TYGS, without assigning new taxonomy.
query <- meta[meta$tip_id == "14D6", ]
reference <- meta[meta$tip_id == "Pseudomonas morbosilactucae MAFF 302030", ]
stopifnot(query$species_cluster == reference$species_cluster,
          query$subspecies_cluster == reference$subspecies_cluster)
figure_dir <- file.path(settings$output, "figures")
dir.create(figure_dir, recursive = TRUE)

ragg::agg_png(file.path(tempdir(), "tygs_round2_layout.png"), width = 1800, height = 1800, res = 150)
p <- ggtree(tree, layout = "circular", ladderize = FALSE, linewidth = .45, colour = "#354B58") %<+% meta
p$data$x <- p$data$x + .035
p$data$branch <- p$data$branch + .035
p <- rotate_tree(p, 115)
support <- p$data[!p$data$isTip & nzchar(p$data$label) & !is.na(p$data$label), ]
support$value <- as.numeric(support$label)
p <- p + geom_point(data = support[support$value == 100, ], aes(x = x, y = y),
  inherit.aes = FALSE, size = 1.25, colour = "#354B58")
lower <- support[support$value != 100, ]
p <- p + geom_label(data = lower, aes(x = x, y = y, label = label), inherit.aes = FALSE,
  size = 2.6, label.padding = grid::unit(.45, "mm"), linewidth = 0,
  fill = "white", colour = "#354B58", vjust = -0.65, family = "DejaVu Sans")
p <- p + geom_tippoint(aes(subset = submitted), shape = 18, colour = "#263A46", size = 2.8, show.legend = FALSE)
first <- length(p$layers) + 1L
p <- p + colored_cluster_rings(meta, tree_span = max(p$data$x), offset = .075, pwidth = .10)
fruit_layers <- seq.int(first, length(p$layers))
ring_layer <- which(vapply(p$layers, function(x) inherits(x$geom, "GeomTile"), logical(1)))
stopifnot(length(ring_layer) == 1)
ring_end <- max(ggplot_build(p)$data[[ring_layer]]$xmax)
p <- p + geom_tiplab2(aes(label = label_expression, colour = documented_lineage),
  parse = TRUE, align = TRUE, offset = ring_end - max(p$data$x) + .008,
  linetype = 3, linesize = .18, size = 3.5, show.legend = FALSE)
p <- p + xlim(0, ring_end + .102) + scale_colour_manual(values = phylogeny_palette, guide = "none") +
  theme_phylogeny() + theme(plot.margin = margin(0, 10, 0, 10))
p$layers <- c(p$layers[-fruit_layers], p$layers[fruit_layers])
p <- merge_species_ring(p, species_count = 29)
check_plot_tree(tree, p)
body <- distance_scale_inset(p, value = .02, label = "GBDP d5", circular = TRUE)

# Legend for annotation rings, submissions and support values.
key <- ggplot() + xlim(0, 1) + ylim(0, 1) +
  annotate("text", x = 0, y = .90, label = "Whole-genome GBDP relationships", hjust = 0,
           size = 6.2, fontface = "bold", colour = "#243B49")
legend_colors <- colors[1:3]
for (j in 1:2) {
  y <- if (j == 1) .56 else .26
  for (i in 1:3) key <- key + annotate("rect", xmin = (i - 1) * .018, xmax = i * .018,
    ymin = y - .06, ymax = y + .06, fill = legend_colors[i], colour = "white", linewidth = .35)
  key <- key + annotate("text", x = .070, y = y, hjust = 0, size = 3.6,
    label = if (j == 1) "Outer ring: species clusters (29)" else "Inner ring: subspecies clusters (31)")
}
key <- key + annotate("point", x = .53, y = .56, shape = 18, size = 3, colour = "#263A46") +
  annotate("text", x = .548, y = .56, label = "Submitted genomes", hjust = 0, size = 3.5) +
  annotate("text", x = .80, y = .56, label = "ᵀ Type strain", hjust = 0, size = 3.5) +
  annotate("point", x = .53, y = .26, size = 1.5, colour = "#354B58") +
  annotate("text", x = .548, y = .26, label = "Support 100", hjust = 0, size = 3.5) +
  annotate("text", x = .80, y = .26, label = "Other values shown", hjust = 0, size = 3.5) +
  theme_void(base_family = "DejaVu Sans") + theme(plot.margin = margin(12, 25, 0, 25))
figure <- patchwork::wrap_plots(key, body, ncol = 1, heights = c(.105, .895))
save_phylogeny(figure, file.path(figure_dir, "tygs_round2_circular_r_speciesmerged"), 15, 14.4, settings$preview_only)
invisible(dev.off())
cat("Figures written to ", figure_dir, "\n", sep = "")
