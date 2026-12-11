# Colors, annotation tracks, scale bars and figure exports.
phylogeny_palette <- c(
  chlororaphis = "#0072B2", aureofaciens = "#D55E00", aurantiaca = "#B47B00",
  phenazini = "#009E73", piscium = "#AA65A0", submitted = "#202F3A", other = "#5B6871"
)

theme_phylogeny <- function(base_size = 11, family = "DejaVu Sans") {
  ggtree::theme_tree(base_family = family, base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(family = family, colour = "#263640"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.title = ggplot2::element_text(size = 17, face = "bold", margin = ggplot2::margin(b = 8)),
      plot.subtitle = ggplot2::element_text(size = 10, colour = "#63737E", margin = ggplot2::margin(b = 10)),
      legend.position = "top", legend.box = "vertical", legend.justification = "left",
      legend.title = ggplot2::element_text(size = 9, face = "bold"),
      legend.text = ggplot2::element_text(size = 9),
      legend.key.height = grid::unit(3, "mm"),
      legend.spacing.y = grid::unit(1, "mm"),
      plot.margin = ggplot2::margin(15, 20, 15, 20)
    )
}

save_phylogeny <- function(plot, stem, width, height, preview_only = FALSE) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  if (!preview_only) {
    ggplot2::ggsave(paste0(stem, ".pdf"), plot, device = grDevices::cairo_pdf,
                 width = width, height = height, units = "in", bg = "white")
    ggplot2::ggsave(paste0(stem, ".svg"), plot, device = svglite::svglite,
                 width = width, height = height, units = "in", bg = "white")
    ggplot2::ggsave(paste0(stem, ".png"), plot, device = ragg::agg_png,
                 width = width, height = height, units = "in", dpi = 600, bg = "white")
  }
  ggplot2::ggsave(paste0(stem, "_preview.png"), plot, device = ragg::agg_png,
                 width = width, height = height, units = "in", dpi = 150, bg = "white")
}

# Adjacent species/subspecies cluster tracks with numerical keys.
cluster_tracks <- function(annotation, tree_span, offset = .04, pwidth = .16, text_size = 2.3) {
  d <- rbind(
    data.frame(tip = annotation$tip_id, track = 1, key = sub("SSC", "", annotation$ssc_id),
               shade = ifelse(as.integer(sub("SSC", "", annotation$ssc_id)) %% 2, "#E4EBEF", "#F5F7F8")),
    data.frame(tip = annotation$tip_id, track = 2, key = sub("SC", "", annotation$sc_id),
               shade = ifelse(as.integer(sub("SC", "", annotation$sc_id)) %% 2, "#D6E1E7", "#EEF3F6"))
  )
  ggtreeExtra::geom_fruit_list(
    ggtreeExtra::geom_fruit(data = d, geom = geom_tile,
      mapping = ggplot2::aes(y = tip, x = track, fill = I(shade)),
      offset = offset, pwidth = pwidth, width = tree_span * .16, height = .94,
      colour = "white", linewidth = .3),
    ggtreeExtra::geom_fruit(data = d, geom = geom_text,
      mapping = ggplot2::aes(y = tip, x = track, label = key),
      offset = offset, pwidth = pwidth, size = text_size,
      colour = "#394E5B", family = "DejaVu Sans")
  )
}

# Colored rings for TYGS species/subspecies clusters.
colored_cluster_rings <- function(annotation, tree_span, offset = .08, pwidth = .11) {
  d <- rbind(
    data.frame(tip = annotation$tip_id, track = 1, color = annotation$subspecies_ring_color),
    data.frame(tip = annotation$tip_id, track = 2, color = annotation$species_ring_color)
  )
  ggtreeExtra::geom_fruit(data = d, geom = geom_tile,
    mapping = ggplot2::aes(y = tip, x = track, fill = I(color)),
    offset = offset, pwidth = pwidth, width = tree_span * .09, height = 1,
    colour = "white", linewidth = .35)
}

compose_circular_phylogeny <- function(body, annotation,
                                      title = "Whole-genome GBDP relationships") {
  key <- ggplot2::ggplot() + ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::annotate("text", x = 0, y = .87, label = title, hjust = 0,
      size = 6, fontface = "bold", colour = "#243B49", family = "DejaVu Sans")
  for (j in 1:2) {
    colors <- unique(if (j == 1) annotation$species_ring_color else annotation$subspecies_ring_color)[1:3]
    left <- if (j == 1) 0 else .50
    for (i in 1:3) key <- key + ggplot2::annotate("point", x = left + .008 + (i - 1) * .013,
                y = .46, shape = 15, size = 3.6, colour = colors[i])
    key <- key + ggplot2::annotate("text", x = left + .056, y = .46, hjust = 0,
                label = if (j == 1) "Outer ring · species clusters" else "Inner ring · subspecies clusters",
                size = 3.3, colour = "#354B58", family = "DejaVu Sans")
  }
  key <- key +
    ggplot2::annotate("point", x = .008, y = .10, shape = 18, size = 2.7, colour = "#263A46") +
    ggplot2::annotate("text", x = .028, y = .10, hjust = 0, label = "Submitted genome", size = 3.0) +
    ggplot2::annotate("text", x = .32, y = .10, hjust = 0, label = "ᵀ Verified focal type", size = 3.0) +
    ggplot2::annotate("point", x = .66, y = .10, size = 1.5, colour = "#354B58") +
    ggplot2::annotate("text", x = .676, y = .10, hjust = 0, label = "Support 100", size = 3.0) +
    ggplot2::theme_void(base_family = "DejaVu Sans") +
    ggplot2::theme(plot.margin = ggplot2::margin(10, 20, 0, 20))
  patchwork::wrap_plots(key, body, ncol = 1, heights = c(.105, .895))
}

# Calibrate a horizontal inset bar from the final coordinate transformation.
# Circular coordinates use square-normalized panel units; Cartesian uses x NPC.
# This is a distance scale, never substitutions/site unless the caller says so.
distance_scale_inset <- function(p, value = .02, label = "GBDP d5", circular = FALSE,
                                 calibration_file = NULL) {
  b <- ggplot2::ggplot_build(p)
  xy <- b$layout$coord$transform(data.frame(x = c(0, value), y = c(0, 0)), b$layout$panel_params[[1]])
  len <- sqrt(diff(xy$x)^2 + diff(xy$y)^2)
  stopifnot(is.finite(len), len > 0)
  unit <- if (circular) "snpc" else "npc"
  if (!is.null(calibration_file)) {
    params <- b$layout$panel_params[[1]]
    domain <- if (circular) params$r.range else params$x.range
    write.table(data.frame(source_distance = value, units = label,
      panel_domain_min = domain[1], panel_domain_max = domain[2],
      transformed_bar_length = len, grid_unit = unit), calibration_file,
      sep = "\t", quote = FALSE, row.names = FALSE)
  }
  x0 <- grid::unit(.035, "npc")
  x1 <- x0 + grid::unit(len, unit)
  grob <- grid::grobTree(
    grid::segmentsGrob(x0 = x0, x1 = x1, y0 = .05, y1 = .05,
      gp = grid::gpar(col = "#354B58", lwd = 1.3)),
    grid::segmentsGrob(x0 = grid::unit.c(x0, x1), x1 = grid::unit.c(x0, x1), y0 = .044, y1 = .056,
      gp = grid::gpar(col = "#354B58", lwd = .8)),
    grid::textGrob(paste(format(value), label), x = x0 + grid::unit(len / 2, unit), y = .025,
      gp = grid::gpar(col = "#354B58", fontsize = 9, fontfamily = "DejaVu Sans")))
  # Add directly to the panel gtable: ggtree's plot class can otherwise lose
  # its tree layer when an inset patchwork is nested in a second patchwork.
  g <- ggplot2::ggplotGrob(p)
  panel <- g$layout[g$layout$name == "panel", ]
  stopifnot(nrow(panel) == 1)
  g <- gtable::gtable_add_grob(g, grob, t = panel$t, l = panel$l,
                              b = panel$b, r = panel$r, z = Inf, clip = "off")
  patchwork::wrap_elements(full = g)
}

compose_phylogeny <- function(body, title = "Whole-genome GBDP relationships") {
  # Shared legend for the tree layouts.
  key <- ggplot2::ggplot() + ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::annotate("text", x = 0, y = .91, label = title, hjust = 0,
      size = 6, fontface = "bold", colour = "#243B49", family = "DejaVu Sans")
  levels <- c("chlororaphis", "phenazini", "aureofaciens", "aurantiaca", "piscium")
  for (i in seq_along(levels)) {
    x <- (i - 1) * .195
    key <- key + ggplot2::annotate("point", x = x + .008, y = .49, shape = 15, size = 3,
                                   colour = phylogeny_palette[levels[i]]) +
      ggplot2::annotate("text", x = x + .025, y = .49, label = levels[i], fontface = "italic",
                       hjust = 0, size = 3.25, colour = "#354B58", family = "DejaVu Sans")
  }
  key <- key +
    ggplot2::annotate("point", x = .008, y = .12, shape = 18, size = 2.6, colour = "#263A46") +
    ggplot2::annotate("text", x = .025, y = .12, label = "Submitted genome", size = 3.0, hjust = 0) +
    ggplot2::annotate("text", x = .275, y = .12, label = "ᵀ Verified focal type", size = 3.0, hjust = 0) +
    ggplot2::annotate("point", x = .56, y = .12, size = 1.5, colour = "#354B58") +
    ggplot2::annotate("text", x = .575, y = .12, label = "Support 100", size = 3.0, hjust = 0) +
    ggplot2::annotate("text", x = .78, y = .12, label = "Other values shown", size = 3.0, hjust = 0) +
    ggplot2::theme_void(base_family = "DejaVu Sans") +
    ggplot2::theme(plot.margin = ggplot2::margin(10, 20, 0, 20))
  footer <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, hjust = 0,
       label = "TYGS cluster keys: inner/left track SSC · outer/right track SC", size = 3.0,
       colour = "#63737E", family = "DejaVu Sans") +
    ggplot2::xlim(0, 1) + ggplot2::ylim(-.5, .5) + ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 20, 8, 20))
  patchwork::wrap_plots(key, body, footer, ncol = 1, heights = c(.12, .85, .03))
}

# Common input and preservation checks for the public tree plotters.
figure_options <- function(default_directory) {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--help" %in% args) {
    cat("Options: --outdir NEW_DIRECTORY  --preview-only\n")
    quit(status = 0)
  }
  output <- default_directory
  preview_only <- FALSE
  index <- 1L
  while (index <= length(args)) {
    if (args[index] == "--preview-only") {
      preview_only <- TRUE
    } else if (args[index] == "--outdir" && index < length(args) &&
               !startsWith(args[index + 1L], "--")) {
      output <- args[index + 1L]
      index <- index + 1L
    } else {
      stop("Unrecognized or incomplete argument: ", args[index])
    }
    index <- index + 1L
  }
  if (file.exists(output)) stop("Use a fresh output directory: ", output)
  list(output = output, preview_only = preview_only)
}

read_tygs_tree <- function(path) {
  # TYGS labels contain spaces; quoting them prevents ape from removing spaces.
  text <- paste(readLines(path, warn = FALSE), collapse = "")
  quoted <- gsub("(?<=[(,])([^():,;]+)(?=:)", "'\\1'", text, perl = TRUE)
  tree <- ape::read.tree(text = quoted)
  tree$tip.label <- sub("^'(.*)'$", "\\1", tree$tip.label)
  tree
}

tree_signatures <- function(tree) {
  tip_count <- length(tree$tip.label)
  descendants <- function(node) {
    if (node <= tip_count) return(tree$tip.label[node])
    children <- tree$edge[tree$edge[, 1] == node, 2]
    unlist(lapply(children, descendants), use.names = FALSE)
  }
  nodes <- seq_len(tip_count + tree$Nnode)
  signatures <- vapply(nodes, function(node) {
    paste(sort(descendants(node)), collapse = "|")
  }, character(1))
  incoming <- match(nodes, tree$edge[, 2])
  labels <- c(tree$tip.label, tree$node.label)
  result <- data.frame(
    signature = signatures, label = labels,
    branch_length = tree$edge.length[incoming], root = is.na(incoming)
  )
  result <- result[order(result$signature), ]
  rownames(result) <- NULL
  result
}

check_plot_tree <- function(reference, plot) {
  # Descendant sets tie lengths and support labels to edges, not row order.
  candidate <- ape::as.phylo(plot)
  if (!identical(tree_signatures(reference), tree_signatures(candidate)) ||
      !identical(reference$root.edge, candidate$root.edge)) {
    stop("Plotting changed tree relationships, branch lengths or node labels")
  }
  data <- plot$data
  children <- which(data$node != data$parent)
  parents <- match(data$parent[children], data$node)
  error <- abs(data$x[children] - data$x[parents] - data$branch.length[children])
  if (anyNA(error) || max(error) > 1e-12) stop("Plot coordinates do not preserve branch lengths")
  invisible(TRUE)
}

merge_species_ring <- function(plot, species_count) {
  # Merge touching, equally colored outer cells; preserve every inner cell.
  tile_layer <- which(vapply(plot$layers, function(layer) {
    inherits(layer$geom, "GeomTile")
  }, logical(1)))
  if (length(tile_layer) != 1) stop("Expected one two-ring annotation layer")
  cells <- ggplot2::ggplot_build(plot)$data[[tile_layer]]
  inner <- cells[cells$x == min(cells$x), ]
  outer <- cells[cells$x == max(cells$x), ]
  outer <- outer[order(outer$ymin), ]
  tip_count <- sum(plot$data$isTip)
  if (nrow(cells) != 2 * tip_count || nrow(inner) != tip_count ||
      nrow(outer) != tip_count || length(unique(outer$fill)) != species_count) {
    stop("Annotation ring cells do not match the tree and cluster metadata")
  }
  blocks <- list()
  for (index in seq_len(nrow(outer))) {
    cell <- outer[index, ]
    last <- length(blocks)
    if (last > 0 && identical(blocks[[last]]$fill, cell$fill) &&
        abs(blocks[[last]]$ymax - cell$ymin) < 1e-12) {
      blocks[[last]]$ymax <- cell$ymax
    } else {
      blocks[[last + 1L]] <- cell
    }
  }
  plot$layers[[tile_layer]] <- ggplot2::geom_rect(
    data = rbind(inner, do.call(rbind, blocks)),
    mapping = ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill)),
    inherit.aes = FALSE, colour = unique(cells$colour),
    linewidth = unique(cells$linewidth), linetype = unique(cells$linetype), show.legend = FALSE
  )
  plot
}
