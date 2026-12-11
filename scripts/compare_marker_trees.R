#!/usr/bin/env Rscript
# Compare the primary and filtered marker trees on their common strain panel.
# Run from the repository root. Optional arguments supply two other Newick files.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
  args <- file.path("study/data", c("marker19_primary.nwk", "marker19_sensitivity.nwk"))
}
if (length(args) != 2L) stop("Supply two Newick files or use the default panel.")
trees <- lapply(args, ape::read.tree)
tips <- lapply(trees, function(tree) tree$tip.label)
if (anyDuplicated(tips[[1]]) || anyDuplicated(tips[[2]]) ||
    !setequal(tips[[1]], tips[[2]])) {
  stop("Both trees must contain the same unique tip identifiers.")
}

# Branch lengths and the Newick display root do not enter the split comparison.
unrooted <- lapply(trees, ape::unroot)
rf <- ape::dist.topo(unrooted[[1]], unrooted[[2]], method = "PH85")
cat(sprintf("%d tips; unrooted Robinson–Foulds distance: %g\n", length(tips[[1]]), rf))
