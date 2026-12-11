# Research roadmap

## From bacterial communication to microbial ecology

*Talking, Listening and Responding* establishes a comparative genomic framework for investigating the relationships between bacterial communication, specialized metabolism and regulatory architecture in plant-associated pseudomonads.

The next phase of this research will extend this framework toward a broader understanding of the evolutionary and functional processes shaping microbial interactions, ecological specialization and plant-associated microbial communities.

[![Research roadmap from the completed 19-genome study to ecological and functional genomics, population genomics and multi-omics integration](study/assets/research-roadmap.png)](study/assets/research-roadmap.png)

## Scalable and reproducible comparative genomics

The curated 19-genome dataset provides a valuable reference for developing and validating scalable comparative genomic workflows. Migration to high-performance computing infrastructure will enable the integration of existing analytical environments into reproducible workflows using Snakemake and SLURM, with versioned reference databases and controlled computational environments.

The completed analyses will serve as a benchmark for evaluating consistency in genome annotation, protein characterization, biosynthetic predictions, phylogenetic reconstruction and comparative genomic results. This foundation will support subsequent investigations involving substantially larger genomic collections and more computationally demanding analyses.

## Ecological and functional genomics

Following HPC migration and workflow validation, the first extension of the scientific investigation will examine the broader functional repertoires of the same 19 reference genomes. Communication and specialized metabolism operate alongside numerous cellular processes contributing to microbial establishment, persistence and competition within plant-associated environments.

Seven interconnected biological dimensions will be investigated:

| Research component | Principal scientific focus |
|---|---|
| Plant growth promotion | Nutrient mobilization, iron acquisition and other plant-beneficial functions |
| Root colonization | Motility, chemotaxis, adhesion and biofilm formation |
| Microbial competition | Secretion systems, bacteriocins, tailocins and antimicrobial strategies |
| Environmental adaptation | Osmotic, oxidative and nutrient-stress responses |
| Metabolic adaptation | Transport systems, resource utilization and plant-associated metabolic pathways |
| Communication and interference | Signal synthesis, perception, turnover and quorum-sensing interference |
| Ecological integration | Relationships among communication, metabolism, colonization and competitive strategies |

These investigations will be integrated with the existing phylogenomic framework and reviewed signaling and biosynthetic repertoires.

The contrasting interactions of PCL1601, PCL1606 and PCL1607 on avocado roots provide a particularly informative experimental context for this research. Comparative characterization of their functional repertoires may help identify candidate determinants of coexistence, persistence and microbial competition. [Villar-Moreno et al. (2022)](https://doi.org/10.3389/fpls.2022.1063182)

## Population-scale and evolutionary genomics

Expansion beyond the reference panel will enable investigation of the prevalence, distribution and evolutionary diversification of communication systems and specialized-metabolite pathways across larger populations of *Pseudomonas*.

Lineage-level pangenome reconstruction and comparative functional genomics will be used to examine the relationships between core and accessory genomic repertoires, signaling-system diversity and ecological specialization.

Recombination-aware phylogenomics and comparative reconstruction of local sequence ancestry will provide a framework for investigating the contrasting evolutionary relationships identified in DSM 19603ᵀ and DSM 50083ᵀ. Broader representation of related lineages may help distinguish localized evolutionary diversification of signaling proteins from more extensive changes involving biosynthetic neighborhoods.

Candidate analytical approaches include Panaroo for lineage-level pangenome reconstruction and recombination-aware methods such as Gubbins for suitably related genomic populations.

## Biosynthetic and regulatory diversification

Sequence-based classification of BGCs will extend the characterization of specialized-metabolite repertoires beyond individual reference-supported pathways. Candidate approaches such as BiG-SCAPE 2 and BiG-SLiCE 2 will facilitate comparative investigation of biosynthetic families, their evolutionary distributions and their relationships with communication systems.

Particular attention will be directed toward alternative cyclic lipopeptide architectures, the necroxime-related hybrid locus of B25 and the conserved five-protein genomic neighborhood. Comparative characterization of NRPS and PKS catalytic domains, substrate-selecting regions and associated tailoring enzymes may provide further insight into potential chemical diversification.

The regulatory investigation will likewise be extended to larger genomic populations, examining the conservation and diversification of upstream sequences, regulatory landmarks and associated transcriptional regulators. These analyses will explore whether the relationships observed between phenazine-core evolution, modifier distribution and regulatory architecture recur across broader evolutionary lineages.

## Functional and multi-omics integration

The integration of genomic evidence with transcriptomic, metabolomic and phenotypic information represents an important step toward understanding the functional consequences of genomic variation.

Publicly available transcriptomic data from PA23, including GEO series [GSE114924](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114924), provide an opportunity to investigate the expression patterns associated with QS and global-regulator mutations. The dataset comprises 18 samples representing six genetic backgrounds with three biological replicates per background. Comparative expression analysis and orthology-based integration could help identify candidate regulatory relationships across the investigated lineages.

Published measurements of phenazine production, antimicrobial activity and plant-associated microbial interactions will provide complementary opportunities for population-aware genotype–phenotype investigations.

For B25, examination of available sequencing evidence and comparative structural bioinformatics could further characterize its shorter annotated PhzI sequence. Functional investigations of signal production, regulatory activity and phenazine biosynthesis would subsequently help distinguish the biological mechanisms contributing to its reported metabolic phenotype.

## Toward integrated microbial biotechnology

The long-term objective is to establish a framework connecting genomic diversity, evolutionary history, chemical communication, specialized metabolism and ecological function.

Integration of comparative genomic investigations with experimental collaborations could help identify the molecular and ecological determinants underlying microbial compatibility, competitive interactions and plant-associated functional specialization.

Such an approach may contribute to the development of beneficial bacterial consortia informed not only by individual plant-beneficial traits but also by the communication, metabolic and ecological relationships among their constituent microorganisms.
