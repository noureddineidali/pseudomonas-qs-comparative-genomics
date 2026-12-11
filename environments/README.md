# Computational environments

These are versioned snapshots of installed Conda environments on Linux x86-64. Each YAML was exported with `conda env export --no-builds`; the installation prefix was removed. Dependency versions and the public channel order are preserved. The [software and database inventory](../study/data/manuscript_software.tsv) records versions and roles attributed to the analyses themselves. An installed dependency may have served a different project or changed since a particular run.

| Environment | Documented use in this study |
|---|---|
| [pchlor-genomics](pchlor-genomics.yml) | Genome acquisition and QC (NCBI Datasets, SeqKit), FastANI, GToTree, IQ-TREE, HMMER and MAFFT. |
| [pchlor-anib](pchlor-anib.yml) | pyANI 0.2.13.1 and BLAST+ for the reciprocal genome comparisons. |
| [pchlor-bakta](pchlor-bakta.yml) | Standardized annotation with Bakta 1.12.2 and the external Full 6.0 database. Use this environment for the reported annotation version. |
| [pchlor-trees](pchlor-trees.yml) | R, ape, ggtree and ggplot2 for phylogenetic figures and tree comparisons. |
| [pchlor-bgc](pchlor-bgc.yml) | antiSMASH 8.0.4 and GECCO 0.11.0 for independent biosynthetic predictions; also used for downstream locus analyses. |
| [genome-viz](genome-viz.yml) | Clinker, gggenomes and Biopython for synteny and genomic comparisons. pyGenomeViz was evaluated in the visualization pilot. The regulatory comparison used Python from this environment and MAFFT from pchlor-genomics. |

From the repository root, select the YAML for the task. For example:

```bash
conda env create --file environments/pchlor-trees.yml
conda activate pchlor-trees
```

To keep an existing environment, give the new one a different name with `--name pchlor-trees-review`. The exports were parsed and checked against the installed package exports. Fresh solves, installations and independent workflow reruns have not been tested. Package availability and platform affect whether a solver can reproduce these versions. Separately installed R libraries and external reference databases are outside a Conda export. TYGS was a remote service. Quarto and an early Python plotting session are documented in the software inventory; the plotting record gives package versions but no verified Conda environment name.
