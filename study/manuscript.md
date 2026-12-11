# Talking, Listening and Responding

*Comparative genomics of quorum sensing, antimicrobial biosynthesis and regulatory architecture in Pseudomonas*

Noureddine IDALI · Independent computational research

## Abstract

Chemical communication and specialized metabolism are central to bacterial interactions, particularly within plant-associated microbial communities, where signaling systems coordinate collective behaviors and influence the production of bioactive metabolites. However, the extent to which signal production, perception and downstream biosynthetic machinery share common evolutionary histories remains incompletely understood. Here, we investigated the genomic and evolutionary relationships between quorum-sensing systems, specialized-metabolite biosynthesis and regulatory architecture across 19 genomes of *Pseudomonas chlororaphis* and related lineages.

Protein-domain screening and reference-guided characterization identified 33 adjacent LuxI/LuxR candidate pairs belonging to three signaling families (PhzIR-like, CsaIR-like and AurIR-like), together with ten additional dual-domain LuxR candidates. Complementary genome mining using antiSMASH and GECCO identified 349 biosynthetic regions and 230 predicted clusters, respectively. Subsequent characterization of individual biosynthetic components and their genomic organization supported the identification of 14 phenazine, 12 pyrrolnitrin and ten dialkylresorcinol biosynthetic loci, alongside diverse siderophore and lipopeptide systems.

Despite the conservation of the PhzIR–PhzA–G genomic organization across 14 genomes, comparative phylogenetic analyses revealed distinct evolutionary patterns. DSM 19603ᵀ exhibited strongly supported discordance between the PhzI synthase and species phylogenies, whereas DSM 50083ᵀ displayed an evolutionary conflict involving the phenazine biosynthetic core, associated with the distribution of PhzH-like modification machinery. Comparative analysis of upstream regulatory DNA revealed conserved regulatory landmarks within variable nucleotide sequences, with sequence divergence showing stronger correspondence with phenazine-core evolutionary distances (Spearman’s ρ = 0.935 across the 14 loci) than with signaling-protein or species-tree distances. Of particular interest, strain B25 retained the ordered phenazine biosynthetic core but carried a shorter annotated PhzI of 151 amino acids and upstream regulatory variation. These observations raise questions about the contribution of signaling and regulatory variation to the previously reported absence of detectable phenazines under specific growth conditions.

Collectively, these findings demonstrate that conserved genomic organization can accommodate contrasting evolutionary histories of signaling and biosynthetic components. By integrating signal synthesis, perception, regulatory architecture and specialized metabolism, this investigation provides a foundation for exploring the evolutionary diversification of bacterial communication and its relationship with microbial function and ecological interactions.

**Keywords:** *Pseudomonas chlororaphis*; quorum sensing; acyl-homoserine lactones; specialized metabolism; phenazines; comparative genomics; regulatory evolution.

**Graphical abstract.** This comparative investigation connects AHL-mediated signal synthesis (talking), signal perception (listening), upstream regulatory architecture (regulating) and specialized-metabolite biosynthesis (responding). Comparative genomic organization and phylogenetic reconstruction reveal contrasting evolutionary relationships within conserved signaling–biosynthetic neighborhoods in *Pseudomonas*.

[Full-resolution illustration](assets/graphical-abstract.png)

## 1. Introduction

The ability of microorganisms to establish, persist and compete within complex communities depends not only on their metabolic capacities but also on their ability to perceive and respond to their surroundings. In terrestrial ecosystems, the rhizosphere represents a particularly dynamic environment in which microorganisms encounter heterogeneous nutrient availability, environmental fluctuations and continuous interactions with plants and other microbial inhabitants. Within this environment, bacteria exchange chemical information and produce a wide range of extracellular compounds that influence microbial physiology, resource acquisition and competitive interactions. These processes contribute to the organization of microbial communities and can have important consequences for plant health, nutrient cycling and disease suppression <span class="citation" cites="loper2012 dar2020 zhou2025">(Loper et al. 2012; Dar et al. 2020; Zhou et al. 2025)</span>. Understanding the relationships between bacterial communication and the biochemical mechanisms through which microorganisms interact with their environment therefore represents an important challenge in microbial ecology.

Quorum sensing (QS) is one of the most extensively investigated mechanisms of bacterial chemical communication. Through the production, accumulation and perception of signaling molecules, bacteria can coordinate gene expression and regulate physiological processes in response to population density and local environmental conditions. In many Gram-negative bacteria, communication is mediated by N-acyl-homoserine lactones (AHLs), synthesized by LuxI-family enzymes and perceived by LuxR-family transcriptional regulators. These molecules share a homoserine lactone moiety but exhibit considerable structural diversity in the length, saturation and substitution of their acyl chains. Such chemical variation contributes to the specificity of signal recognition and provides a molecular basis for the diversification of bacterial communication systems. AHL-mediated regulation has been associated with numerous biological processes, including motility, biofilm formation, extracellular enzyme production and specialized metabolism <span class="citation" cites="williams2007">(Williams et al. 2007)</span>.

The analogy of bacteria “talking” and “listening” has long provided a conceptual framework for distinguishing signal production from perception <span class="citation" cites="fuqua1998 joint2007">(Fuqua and Greenberg 1998; Joint, Downie, and Williams 2007)</span>. However, bacterial communication extends beyond conventional interactions between cognate signal synthases and receptors. The occurrence of multiple signaling circuits within individual genomes, together with LuxR-family regulators lacking an associated canonical LuxI synthase, introduces additional complexity into the chemical interactions occurring within microbial communities. These additional regulators, commonly referred to as LuxR solos, may participate in the perception of signals produced by neighboring microorganisms, host-derived compounds or other environmental cues <span class="citation" cites="solos">(Subramoni and Venturi 2009)</span>. Their diversity suggests that the capacity to perceive chemical information can diversify independently of the machinery responsible for its production.

Recent comparative genomic investigations have provided further insight into the evolutionary organization of these communication systems. Through the analysis of 1,740 genomes representing more than 200 species of *Pseudomonas*, <span class="citation" cites="aldarwish2026">Al-Darwish et al. (2026)</span> documented extensive diversity in the distribution and organization of LuxI/LuxR systems and LuxR solo regulators. Their findings emphasize the importance of receptor diversification in shaping the communication potential of pseudomonads. This evolutionary perspective was further discussed by <span class="citation" cites="venturi2026">Venturi (2026)</span> in *More listening than talking? Rethinking bacterial communication*, highlighting the potential ecological significance of bacterial signal perception within complex microbial communities. These observations provide an opportunity to consider another interconnected dimension of bacterial communication: responding. Beyond the capacity to produce and perceive chemical information, how does the genomic machinery underlying downstream biological functions diversify alongside bacterial signaling systems?

Plant-associated members of the genus *Pseudomonas* offer a particularly informative system for investigating this question. Their ecological versatility is reflected in diverse genomic repertoires associated with nutrient acquisition, root colonization, environmental adaptation, microbial competition and specialized-metabolite biosynthesis. Within the *Pseudomonas fluorescens* species complex, several lineages have attracted considerable attention because of their capacity to suppress plant pathogens and contribute to plant health. Among these, strains belonging to or historically classified within *Pseudomonas chlororaphis* are particularly interesting owing to their production of biologically active metabolites and the involvement of quorum-sensing systems in their regulation. Comparative genomic investigations have revealed substantial diversity in the functional repertoires of plant-beneficial pseudomonads, including differences in the distribution and organization of biosynthetic pathways associated with phenazines, pyrrolnitrin, dialkylresorcinols, cyclic lipopeptides and siderophores <span class="citation" cites="loper2012 biessy2019">(Loper et al. 2012; Biessy et al. 2019)</span>. This diversity provides a valuable framework for exploring the genomic relationships between bacterial communication and the biochemical functions implicated in microbial interactions.

Among the specialized metabolites produced by pseudomonads, phenazines represent a particularly well-characterized family of compounds linking bacterial communication, microbial physiology and ecological interactions. These nitrogen-containing heterocyclic compounds possess redox-active properties that contribute to their diverse biological activities. In addition to their antimicrobial effects, phenazines participate in processes associated with redox homeostasis, extracellular electron transfer, biofilm development and microbial competition <span class="citation" cites="mavrodi2025">(Mavrodi et al. 2025)</span>. Their ecological significance extends beyond interactions with individual pathogens. Recent investigations have demonstrated that phenazines can influence the composition and dynamics of rhizosphere microbial communities, illustrating the broader ecological consequences of bacterial specialized metabolism <span class="citation" cites="dar2020 zhou2025">(Dar et al. 2020; Zhou et al. 2025)</span>.

Phenazine biosynthesis in fluorescent pseudomonads involves a conserved core pathway responsible for the production of phenazine-1-carboxylic acid (PCA). Additional modifying enzymes contribute to the structural diversification of the phenazine scaffold and generate derivatives with distinct biological properties. For example, the PhzH enzyme mediates the conversion of PCA into phenazine-1-carboxamide (PCN), whereas PhzO participates in the formation of hydroxylated phenazine derivatives <span class="citation" cites="chin2001 delaney2001">(Chin-A-Woeng, Thomas-Oates, et al. 2001; Delaney et al. 2001)</span>. Experimental investigations have demonstrated that differences in phenazine composition can influence biological activity and the spectrum of pathogen suppression. Consequently, the conservation of a common biosynthetic core, combined with variation in associated modifying enzymes, provides a natural comparative system for investigating the genomic basis of chemical diversification among related bacterial lineages.

An additional feature that makes phenazine-associated neighborhoods particularly interesting is their close genomic and functional relationship with quorum-sensing systems. In experimentally characterized strains such as *Pseudomonas chlororaphis* 30-84 and PCL1391, and *Pseudomonas synxantha* 2-79, the PhzI/PhzR communication system plays a central role in regulating phenazine biosynthesis <span class="citation" cites="signals chin khan2005">(Khan et al. 2007, 2005; Chin-A-Woeng, Broek, et al. 2001)</span>. PhzI synthesizes AHL signaling molecules, whose perception by PhzR contributes to the transcriptional activation of phenazine biosynthetic genes. The physical organization of these signaling components alongside the structural genes creates a genomic interface connecting chemical communication with specialized-metabolite production (<a href="#fig-phzir" class="quarto-xref">Figure 1</a>).

However, the regulation of phenazine biosynthesis involves more than the presence of a functional synthase–regulator pair. Multiple regulatory mechanisms, including the Gac/Rsm pathway, additional transcriptional regulators and local cis-regulatory elements, contribute to the control of phenazine production <span class="citation" cites="wang2013 mavrodi2025">(Wang et al. 2013; Mavrodi et al. 2025)</span>. Experimental comparisons of the PhzIR, CsaIR and AurIR systems have also demonstrated that individual signaling circuits can make different contributions to phenazine production within the same organism <span class="citation" cites="stfrb morohoshi2022">(Morohoshi et al. 2017, 2022)</span>. Furthermore, investigations of the upstream regulatory region of the phenazine operon in strain 30-84 have shown that variation within noncoding sequences can influence phenazine production through transcriptional and translational regulation <span class="citation" cites="yu2018">(J. M. Yu et al. 2018)</span>. Together, these findings illustrate how variation in signal production, perception, regulatory architecture and biosynthetic machinery may contribute to differences in specialized-metabolic output.

Figure 1: **Molecular framework connecting AHL-mediated quorum sensing and phenazine biosynthesis in *Pseudomonas*.** PhzI-mediated synthesis of acyl-homoserine lactone signals (talking), signal perception by the PhzR transcriptional regulator (listening), and transcriptional activation of the phenazine biosynthetic genes (responding). The conserved biosynthetic core supports PCA production, while alternative phenazine-modifying enzymes, PhzH and PhzO, contribute to chemical diversification. The lower panel illustrates the genomic organization connecting the signaling components, upstream regulatory DNA and phenazine biosynthetic machinery. The mechanism represents experimentally characterized PhzIR systems.

[Full-resolution illustration](assets/phzir-mechanism.png)

The evolutionary relationships among these interconnected genomic components remain an important dimension of their functional diversification. Previous investigations have examined the evolution and taxonomic distribution of phenazine biosynthetic pathways <span class="citation" cites="mavrodi2010">(Mavrodi et al. 2010)</span>, the genomic diversity of plant-beneficial phenazine-producing pseudomonads <span class="citation" cites="biessy2019">(Biessy et al. 2019)</span>, and the evolutionary diversification of bacterial communication systems <span class="citation" cites="aldarwish2026">(Al-Darwish et al. 2026)</span>. Population genomics has also been successfully employed to identify genetic determinants associated with phenazine production, demonstrating the contribution of genomic variation beyond the structural genes directly involved in biosynthesis <span class="citation" cites="thorwall2023">(Thorwall et al. 2023)</span>. These complementary investigations provide a substantial foundation for examining the relationships between chemical communication, regulatory diversity and specialized metabolism.

Nevertheless, the physical conservation of signaling and biosynthetic genes raises a more specific evolutionary question: to what extent do neighboring components of a communication-associated biosynthetic locus share the same evolutionary history? The signal synthase, its associated receptor, the regulatory sequences and the biosynthetic genes may experience different selective constraints or histories of genetic exchange, even when their genomic organization remains conserved. Comparative analysis of these components within a common phylogenomic framework provides an opportunity to investigate how the evolutionary diversification of bacterial communication relates to that of specialized-metabolite pathways.

In this study, we investigated these relationships across a selected panel of 19 *Pseudomonas* genomes centered on *P. chlororaphis* and related lineages. Our first objective was to characterize their quorum-sensing repertoires and establish the distribution, genomic organization and evolutionary relationships of candidate signal synthases and receptors. Our second objective was to investigate specialized-metabolite diversity through complementary biosynthetic gene-cluster prediction, reference-guided gene characterization and comparative genomic organization. Finally, we sought to integrate these analyses through component-specific phylogenetic comparisons and comparative regulatory-sequence analysis, with particular emphasis on phenazine-associated neighborhoods.

By bringing together these complementary dimensions of bacterial communication and specialized metabolism, this investigation aims to identify conserved genomic architectures, characterize their evolutionary diversification and establish biologically meaningful hypotheses concerning the relationship between genomic variation, regulatory organization and microbial function.

## 2. Materials and Methods

The comparative genomic investigation was organized around an integrated analytical framework connecting genome-based taxonomy, functional characterization, comparative genomic organization and molecular evolution. Following the establishment of a common phylogenomic framework, quorum-sensing systems and specialized-metabolite biosynthetic pathways were independently characterized and subsequently integrated through comparative synteny, component-specific phylogenetic reconstruction and regulatory-sequence analysis (Figure 2).

Figure 2: **Analytical framework of the comparative genomic investigation.** Genome selection, taxonomic characterization, conserved-marker phylogenomics and standardized annotation establish the genomic foundation for parallel investigations of quorum-sensing systems and specialized-metabolite biosynthetic pathways. Protein-domain characterization, reference-guided sequence comparisons and complementary genome-mining approaches resolve the diversity and organization of signaling and biosynthetic components. Comparative synteny, molecular phylogenetics and regulatory-sequence analysis subsequently integrate these observations to investigate the conservation and evolutionary diversification of signaling–biosynthetic neighborhoods in *Pseudomonas*.

[Full-resolution illustration](assets/analytical-framework.png)

### 2.1. Genome selection and assembly characterization

A panel of 19 publicly available *Pseudomonas* genomes was assembled to investigate the diversity and evolutionary relationships of quorum-sensing systems and specialized-metabolite biosynthetic pathways. Genome selection centered on *Pseudomonas chlororaphis*, including representatives of its recognized subspecies, strains with experimentally characterized quorum-sensing or biocontrol properties, and related lineages of taxonomic or functional interest.

The initial comparative panel comprised 13 genomes. Preliminary genomic similarity analyses motivated the inclusion of PCL1601, B25 and 14D6 alongside PCL1606, four strains previously identified as requiring further taxonomic consideration (Lalucat et al. 2020). The type strain of *Pseudomonas morbosilactucae*, MAFF 302030ᵀ, was subsequently included to investigate the taxonomic affinity of 14D6. The addition of *Pseudomonas protegens* CHA0ᵀ and *Pseudomonas fluorescens* NCTC 10038ᵀ provided a broader comparative phylogenomic framework, bringing the final panel to 19 genomes.

Genome assemblies and associated metadata were retrieved from the National Center for Biotechnology Information (NCBI) using NCBI Datasets CLI v18.39.0. Versioned assembly accessions, strain identifiers, deposited taxonomic classifications and assembly metadata were retained throughout the investigation.

Genome assembly characteristics in the initial 13-genome panel were evaluated using SeqKit v2.14.0 (Shen et al. 2016), including genome size, G+C content, sequence number, N50 and ambiguous nucleotide content. Available NCBI-reported completeness and contamination estimates were considered alongside assembly contiguity. Standardized annotation statistics subsequently provided complementary information on genome composition and coding capacity across the complete 19-genome panel.

### 2.2. Genomic similarity and taxonomic classification

Genome-wide relatedness was investigated in the initial and expanded ANI panels (13 and 16 genomes, respectively) using two complementary approaches for calculating average nucleotide identity (ANI). FastANI v1.34 was employed to estimate nucleotide identity between genome assemblies through approximate mapping of genomic fragments (Jain et al. 2018). BLAST-based average nucleotide identity (ANIb) was calculated using pyANI v0.2.13.1 and BLAST+ v2.17.0 (Richter and Rosselló-Móra 2009; Pritchard et al. 2016; Camacho et al. 2009).

Pairwise comparisons were performed in both query–reference orientations. Reciprocal identity estimates were averaged for each unique genome pair, while directional alignment coverage values were retained. Agreement between the two ANI approaches was evaluated using Pearson’s correlation coefficient, Spearman’s rank correlation coefficient, mean signed difference, mean absolute error and root mean squared difference. Self-comparisons were excluded from these analyses.

To further investigate strains displaying uncertain taxonomic affiliations, genome-based comparisons against a broader collection of type strains were performed using the Type (Strain) Genome Server (TYGS) (Meier-Kolthoff and Göker 2019). Two complementary submissions were conducted, initially examining PA23 and PCL1606, followed by an expanded comparison involving PCL1606, PCL1601, B25 and 14D6.

Digital DNA–DNA hybridization (dDDH) estimates and their associated confidence intervals were obtained using the Genome-to-Genome Distance Calculator (GGDC v4.0). Species-level relationships were interpreted with reference to the conventional 95–96% ANI and 70% dDDH boundaries, using formula d4 for dDDH. TYGS genome-based phylogenetic analyses employed Genome BLAST Distance Phylogeny (GBDP), with phylogenetic reconstruction using FastME v2.1.6.1 and 100 pseudo-bootstrap replicates.

Taxonomic assignments were evaluated collectively using genomic similarity, type-strain comparisons, phylogenomic relationships and previously published taxonomic evidence.

### 2.3. Conserved-marker phylogenomics

A genome-wide evolutionary framework was established using GToTree v1.8.10 (Lee 2019), employing its Gammaproteobacteria-specific collection of 172 conserved marker targets. The workflow integrates protein prediction with Prodigal, profile-based marker identification using HMMER, multiple sequence alignment using MUSCLE and alignment filtering using trimAl.

Individual marker alignments were concatenated while retaining their respective partition boundaries. Maximum-likelihood phylogenetic reconstruction was performed using IQ-TREE v3.1.4 (Wong et al. 2026). Partition-specific amino acid substitution models were evaluated using ModelFinder under the Bayesian information criterion, with partition merging and an edge-linked proportional partition model (Kalyaanamoorthy et al. 2017). A relaxed clustering search of 10% was employed during model selection.

Branch support was evaluated using 1,000 Shimodaira–Hasegawa approximate likelihood-ratio test (SH-aLRT) replicates and 1,000 ultrafast bootstrap (UFBoot) replicates, incorporating nearest-neighbor interchange refinement of bootstrap trees (Hoang et al. 2018). The final 19-genome analysis was performed using eight computational threads and a random seed of 20261102.

To assess the robustness of the inferred phylogenetic relationships to marker selection, a complementary sensitivity analysis was conducted. Identical marker-alignment blocks were identified and redundant representation was removed. Marker blocks containing recognizable amino acid sequences in fewer than ten genomes were also excluded. The filtered concatenated alignment was subjected to the same phylogenetic reconstruction and model-selection procedure as the primary dataset.

Topological agreement between the primary and filtered phylogenies was evaluated using the Robinson–Foulds (RF) distance calculated from nontrivial unrooted bipartitions. The resulting conserved-marker phylogeny served as the reference evolutionary framework for subsequent comparisons of quorum-sensing systems, biosynthetic pathways and regulatory architecture.

### 2.4. Standardized genome annotation

To ensure consistency in gene prediction and functional annotation across the investigated genomes, all 19 assemblies were annotated using Bakta v1.12.2 with the Full v6.0 annotation database (Schwengers et al. 2021).

The resulting annotations provided predicted coding sequences, protein translations, RNA features, functional descriptions and genomic coordinates. Protein FASTA files were used for domain-based screening, sequence-similarity searches and phylogenetic analyses, whereas GenBank files supplied the genomic context required for biosynthetic gene-cluster prediction and comparative synteny. Structured annotation files and feature tables were additionally used for comparative summaries of genome composition and functional repertoires.

Bakta locus tags were retained as the primary identifiers connecting protein sequences, genomic features and subsequent analytical results. Original functional annotations were preserved alongside refined gene-family assignments derived from reference-guided comparative analyses.

Where differences in predicted translation boundaries were relevant to the interpretation of individual proteins, standardized Bakta annotations were compared with the corresponding deposited GenBank annotations and underlying genomic sequences.

### 2.5. Identification and characterization of quorum-sensing systems

Candidate AHL-mediated quorum-sensing components were initially identified through systematic screening of annotated gene symbols and protein descriptions. Preliminary candidates included annotated AHL synthases, LuxR-family transcriptional regulators and other proteins potentially associated with AHL-mediated signaling. The genomic neighborhoods surrounding these candidates were extracted within a 10-kb interval on either side of the corresponding coding sequence.

Protein-domain characterization was subsequently performed using HMMER v3.4 and Pfam release 38.2 (Eddy 2011; Mistry et al. 2021). Complete predicted proteomes were screened against three profiles associated with canonical LuxI/LuxR systems:

| Pfam accession | Protein domain | Biological relevance |
|----|----|----|
| PF00765.24 | Autoinducer synthase | Identification of candidate AHL synthases |
| PF03472.22 | Autoinducer-binding domain | Ligand-binding region of canonical LuxR-family regulators |
| PF00196.26 | GerE-family DNA-binding domain | DNA-binding region of LuxR-family regulators and related proteins |

The primary domain searches employed the Pfam profile-specific gathering thresholds. Sequence/domain bit-score thresholds were 24/24 for PF00765, 23/23 for PF03472 and 23.5/23.5 for PF00196. Complementary searches using relaxed sequence and domain reporting E-values of 1 were performed to inspect marginal domain similarities independently of the primary classification.

Candidate LuxI-family synthases were identified through significant correspondence with the autoinducer synthase profile. Candidate canonical LuxR-family regulators were defined by the presence of both the autoinducer-binding and DNA-binding domains within the same protein. Proteins containing only the DNA-binding domain were distinguished from canonical dual-domain LuxR candidates.

Reference-guided characterization was performed using the RefAHL dataset released on 21 April 2025, comprising 134 reference entries associated with experimentally investigated AHL synthases (Schaefer et al. 2025). Protein sequence comparisons were conducted using BLASTp against RefAHL, experimentally documented quorum-sensing proteins and the candidate proteins identified within the genome panel.

BLASTp searches employed the BLOSUM62 substitution matrix, an E-value threshold of 10⁻⁵, SEG filtering, soft masking and composition-based score adjustment. Preliminary family-level assignments required a best high-scoring segment pair with at least 30% amino acid identity and 70% sequence coverage of both the query and reference proteins. Alternative family assignments with bit scores within 5% of the strongest eligible match were retained for comparative evaluation.

Final characterization integrated protein sequence similarity, domain architecture, correspondence between candidate synthases and regulators, and conservation of neighboring genes. Genomic adjacency was defined by consecutive coding sequences located on the same contig. Adjacent LuxI/LuxR candidate pairs were distinguished from additional dual-domain LuxR proteins lacking an adjacent canonical synthase.

Assignments to PhzIR-like, CsaIR-like and AurIR-like systems were based on correspondence with previously characterized loci and conservation of their genomic context. Experimentally documented strain-specific assignments were distinguished from classifications inferred through comparative sequence and neighborhood analyses.

### 2.6. Phylogenetic analysis of quorum-sensing proteins

To investigate the evolutionary diversification of quorum-sensing systems, amino acid sequences of candidate LuxI synthases and dual-domain LuxR regulators were aligned independently using MAFFT v7.525 (Katoh and Standley 2013).

Maximum-likelihood phylogenies were reconstructed using IQ-TREE v3.1.4, with amino acid substitution models selected through ModelFinder. The best-fitting models were Q.MAMMAL+I+R2 for the LuxI dataset and Q.PLANT+G4 for the LuxR dataset. Branch support was evaluated using 1,000 SH-aLRT and 1,000 UFBoot replicates. Both analyses employed four computational threads and a random seed of 20261110.

The inferred phylogenies were annotated according to the reference-guided classification of candidate PhzIR-like, CsaIR-like and AurIR-like systems. Additional dual-domain LuxR candidates were retained in the complete receptor phylogeny.

Evolutionary relationships between paired synthases and regulators were compared within each signaling family using matched strain sets. Corresponding protein phylogenies were also compared with the conserved-marker phylogeny to investigate the extent to which the evolutionary relationships of quorum-sensing components reflected genome-wide relationships.

### 2.7. Biosynthetic gene-cluster prediction

Specialized-metabolite biosynthetic potential was investigated using two complementary biosynthetic gene-cluster (BGC) prediction approaches: antiSMASH v8.0.4 and GECCO v0.11.0 (Blin et al. 2025; Carroll et al. 2021).

Both analyses were performed using the standardized Bakta GenBank annotations, allowing biosynthetic predictions to be associated with a common set of predicted coding sequences and genomic coordinates.

antiSMASH was executed in bacterial mode using relaxed detection stringency, the supplied gene annotations and KnownClusterBlast comparisons against characterized biosynthetic references. GECCO was executed using the corresponding annotated genomes and default prediction thresholds. Both analyses employed eight computational workers.

The predicted biosynthetic regions, protoclusters, associated genes, classification labels and genomic boundaries were extracted for downstream comparative analyses. antiSMASH regions and GECCO predictions were treated as distinct prediction units reflecting their respective detection approaches.

Agreement between the two methods was investigated through genomic coordinate intersections. Predictions were matched according to strain and contig, and overlapping intervals were characterized by their intersection length and reciprocal proportions of overlap. Multipart regions crossing the origin of circular replicons were represented using their corresponding coordinate intervals while retaining a common region identifier.

Predictions supported by both approaches and those identified by only one method were subsequently examined in the context of individual biosynthetic genes and genomic organization.

### 2.8. Reference-guided characterization of biosynthetic pathways

To obtain a more detailed characterization of specialized-metabolite repertoires, automated BGC predictions were complemented by reference-guided identification of individual biosynthetic components.

The investigated pathways included phenazines, pyrrolnitrin, dialkylresorcinols, hydrogen cyanide, 2,4-diacetylphloroglucinol, pyoluteorin, polyynes, cyclic lipopeptides and siderophores, alongside additional candidate biosynthetic systems identified during genome mining.

Experimentally characterized biosynthetic gene clusters were obtained from MIBiG v4.0 (Zdouc et al. 2025). A focused reference dataset comprising 388 protein sequences was assembled for the characterization of targeted biosynthetic pathways. Complete predicted proteomes were screened against this reference collection using BLASTp.

To distinguish homologs belonging to related or potentially competing biosynthetic pathways, candidate proteins and sequences recovered during the focused search were additionally compared against a broader collection of 39,992 biosynthetic reference proteins distributed through the antiSMASH KnownClusterBlast database.

BLASTp searches were performed using an E-value threshold of 10⁻⁵, eight computational threads, SEG filtering, soft masking and composition-based score adjustment. All reference subjects were eligible during focused searches, whereas the broader reference comparison retained up to 100 targets per query.

Complementary domain characterization was conducted using 19 selected Pfam profiles associated with relevant biosynthetic protein families. Domain searches employed the corresponding profile-specific gathering thresholds.

Biosynthetic gene assignments were evaluated using amino acid sequence identity, bidirectional sequence coverage, domain architecture, correspondence with characterized references and conservation of neighboring pathway components. The initial reference-guided screening employed thresholds of at least 40% amino acid identity and 75% union coverage of both query and reference sequences. Category-specific matches were generally required to achieve at least 90% of the strongest focused reference bit score.

Candidate genomic neighborhoods were investigated within 8 kb of antiSMASH core components, extending to 20 kb for selected pathways, including DAPG, pyoluteorin, pyochelin and polyynes. Compact phenazine, pyrrolnitrin, dialkylresorcinol and hydrogen cyanide pathways were examined within 12-kb bounds from their core components.

Particular attention was given to the identification of complete and coherent biosynthetic component sets, the distinction between closely related modular enzymes and the recognition of potentially incomplete or fragmented pathways.

GECCO predictions lacking overlap with antiSMASH regions were additionally investigated in the focal *P. chlororaphis* genomes and unresolved comparative strains. These regions were examined using protein annotations, domain information, reference similarities and genomic context. Recurrent candidate neighborhoods were subsequently screened across the complete genome panel independently of their detection by either BGC prediction method.

Pathway-level assessments were integrated into a comparative genome-by-pathway inventory, distinguishing supported assignments, partial correspondence, ambiguous classifications, non-detection and unassessed categories.

### 2.9. Comparative analysis of genomic organization

Comparative synteny was employed to investigate conservation and diversification of biosynthetic gene organization across the selected genomes.

Six genomic neighborhood families were examined:

- PhzIR-associated phenazine biosynthetic loci.
- Pyrrolnitrin biosynthetic loci.
- Dialkylresorcinol biosynthetic loci and associated regulatory genes.
- Pdm-like and orfamide-like cyclic lipopeptide synthetase architectures.
- The B25 hybrid biosynthetic locus and its corresponding reference pathway.
- A conserved five-protein genomic neighborhood identified through comparative analysis of biosynthetic predictions.

Biologically equivalent intervals were extracted from the standardized GenBank annotations using the reviewed biosynthetic and regulatory gene assignments. Gene order, transcriptional orientation, coding-sequence length and intergenic distances were retained. Equivalent neighborhoods were oriented and anchored to homologous components to facilitate comparative visualization.

Protein similarities were evaluated using existing multiple sequence alignments where available and global pairwise amino acid alignments implemented through Biopython (Cock et al. 2009). Pairwise alignments employed BLOSUM62, a gap-opening penalty of −10 and a gap-extension penalty of −0.5.

Amino acid identity was calculated over aligned residue pairs, with sequence coverage evaluated independently for both proteins. Phenazine-locus similarity links were displayed for reviewed counterparts satisfying at least 60% identity and 70% coverage of both protein sequences.

Interactive genomic neighborhood comparisons were generated using clinker v0.0.32 and clustermap.js (Gilchrist and Chooi 2021). Complementary coordinate-scaled visualizations were developed using gggenomes v1.2.0 (Hackl et al. 2024).

The resulting synteny comparisons were used to investigate conservation of biosynthetic components, differences in accessory genes, variation in transcriptional orientation and the distribution of alternative biosynthetic architectures.

### 2.10. Spatial relationships between signaling and biosynthetic loci

The spatial organization of quorum-sensing systems and specialized-metabolite biosynthetic pathways was investigated through comparative genomic coordinate analysis.

For each candidate LuxI and dual-domain LuxR protein, the nearest reviewed gene belonging to each investigated biosynthetic category was identified within the corresponding genome. Distances were calculated from inclusive coding-sequence coordinates and expressed as the number of intervening nucleotide positions between genomic features. Equally distant components were retained.

For replicons documented as circular, distances were calculated along both possible genomic routes, and the shorter distance was retained. Distances between genes located on separate contigs were considered unresolved.

The spatial analysis additionally examined whether quorum-sensing genes and corresponding biosynthetic components occurred within the same antiSMASH region or GECCO prediction. These comparisons were complemented by the number of intervening coding sequences and the transcriptional orientation of neighboring genes.

Particular emphasis was placed on the spatial organization of PhzI, PhzR and the phenazine biosynthetic core, including variation in the intergenic region between PhzR and the first structural gene.

### 2.11. Molecular evolution of biosynthetic pathways

The evolutionary relationships of selected biosynthetic pathways were investigated through individual protein phylogenies and concatenated amino acid analyses.

Corresponding structural proteins were identified from the reference-guided pathway characterization for three principal biosynthetic systems:

- Phenazine biosynthesis: PhzA–G.
- Pyrrolnitrin biosynthesis: PrnA–D.
- Dialkylresorcinol biosynthesis: DarA–C.

The associated DarR and DarS regulatory proteins were investigated independently.

Individual protein sequences were aligned using MAFFT v7.525 with the local-pair alignment strategy and up to 1,000 iterative refinement steps. Concatenated alignments were subsequently constructed for each biosynthetic pathway, retaining the individual protein boundaries as separate partitions.

Maximum-likelihood phylogenies were inferred using IQ-TREE v3.1.4, with substitution models evaluated through ModelFinder. Branch support was estimated using 1,000 SH-aLRT and 1,000 UFBoot replicates, incorporating nearest-neighbor interchange refinement. These analyses employed four computational threads and a random seed of 41719.

Evolutionary relationships inferred from individual proteins and concatenated biosynthetic pathways were compared with the conserved-marker phylogeny and corresponding quorum-sensing protein phylogenies. Comparisons were restricted to equivalent strain sets to ensure correspondence between the investigated evolutionary relationships.

Topological agreement was evaluated using shared nontrivial bipartitions and Robinson–Foulds distances. Normalized RF distances were calculated by dividing the symmetric difference between split sets by the sum of their sizes.

To distinguish well-supported evolutionary discrepancies from differences involving poorly resolved relationships, incompatible bipartitions were considered strongly supported when both corresponding original tree edges exhibited SH-aLRT values of at least 80% and UFBoot values of at least 95%. Original branch support was retained only where the projected bipartition corresponded unambiguously to a single source edge.

A complementary sensitivity analysis was conducted for the phenazine biosynthetic core by repeating the individual and concatenated phylogenetic analyses after excluding B25. This enabled comparison of the evolutionary relationships inferred with and without the strain carrying the shorter annotated PhzI sequence.

### 2.12. Comparative analysis of protein sequences and functional residues

Detailed sequence comparisons were performed to investigate variation in candidate quorum-sensing proteins, particularly differences in predicted protein length and correspondence with experimentally characterized functional residues.

Alternative translation boundaries were examined by comparing Bakta annotations with deposited GenBank features and the corresponding genomic nucleotide sequences. Reading-frame continuity, potential initiation sites and the occurrence of upstream in-frame stop codons were assessed to investigate whether differences in protein length could be attributed to alternative annotation boundaries.

For the shorter annotated B25 PhzI protein, correspondence with experimentally investigated amino acid positions was examined using reference sequences from characterized LuxI and EsaI synthases (Hanzelka et al. 1997; Gould et al. 2006).

Reference sequences were incorporated into the existing LuxI multiple sequence alignment using independent MAFFT local-pair and global-pair alignment strategies. Experimentally investigated amino acid positions were projected onto the corresponding alignment columns, and agreement between the two alignment approaches was evaluated.

The resulting comparisons distinguished conserved residues, amino acid substitutions and positions lacking correspondence within the annotated B25 protein sequence. Full-length PhzI homologs, including the experimentally characterized 30-84 sequence, were used to differentiate variation shared across homologous synthases from variation specific to the B25 sequence.

Experimentally reported effects of amino acid substitutions in reference synthases were considered alongside the comparative sequence observations to identify candidate functional differences for subsequent investigation.

### 2.13. Conservation and diversification of regulatory architecture

Comparative regulatory-sequence analysis focused on the upstream region separating the divergently oriented PhzR regulator and the phenazine biosynthetic core.

Equivalent genomic intervals were extracted from the 14 reviewed PhzIR-associated neighborhoods and oriented consistently with the transcriptional direction of PhzA. To establish comparable upstream intervals, sequences extending from the conserved PhzR stop boundary to the nucleotide preceding the PhzA coding sequence were initially extracted and aligned.

Variation in annotated PhzR translation starts was investigated through comparison of homologous protein sequences and deposited genome annotations. Potential coding extensions were masked across the corresponding aligned nucleotide intervals, allowing the upstream regulatory region to be compared independently of differences in predicted coding boundaries.

Multiple nucleotide sequence alignments were generated using MAFFT v7.525 with local-pair and global-pair alignment strategies and up to 1,000 iterative refinement steps. Alignment-based comparisons were used to characterize nucleotide substitutions, insertions and deletions, and variation in the length and organization of the upstream region.

Regulatory landmarks were investigated with reference to experimental studies of phenazine gene regulation in strains 2-79 and 30-84 (Khan et al. 2005; Wang et al. 2013; J. M. Yu et al. 2018). Six corresponding sequence features were examined, including the phz-box-associated sequence, a candidate promoter element, the position corresponding to a proposed transcriptional start, two direct repeats and a candidate ribosome-binding site.

An 18-nucleotide comparison window centered on the published phz-box palindrome was used to assess sequence conservation across the investigated genomes. Experimentally characterized regulatory features were distinguished from predicted elements and homologous sequence positions identified through comparative alignment.

Conservation of the PhzR DNA-binding region was additionally examined by mapping significant PF00196 domain matches onto the corresponding protein alignment. Comparative analysis was restricted to alignment columns covered by the domain in all 14 sequences.

To investigate the relationship between regulatory-sequence diversification and the evolutionary histories of neighboring genes, pairwise nucleotide divergence was calculated for all 91 unique strain pairs. Divergence was expressed as the proportion of nucleotide substitutions among aligned, paired bases. A complementary distance measure incorporating gap-containing alignment columns was also evaluated.

Pairwise regulatory-sequence distances were compared with patristic distances derived from the conserved-marker, PhzI, PhzR and concatenated PhzA–G phylogenies using Spearman’s rank correlation coefficient. Additional comparisons were conducted within PhzO-associated and PhzH-associated subsets, together with leave-one-strain-out sensitivity analyses. These correlations were interpreted descriptively because individual strains contributed to multiple pairwise comparisons.

The distribution of alternative phenazine-modifying enzymes was further examined by mapping PhzH and PhzO states onto the species and phenazine-core phylogenies. Minimum numbers of unordered character-state changes were calculated on the corresponding unrooted trees. B25, which lacked a supported local assignment to either modifier, was treated as unassigned for this binary comparison.

### 2.14. Comparative data integration and visualization

The results of genome annotation, quorum-sensing characterization, biosynthetic pathway identification, comparative synteny and phylogenetic reconstruction were integrated using custom Python and R analyses.

Comparative matrices were constructed to examine the distribution of signaling systems, additional LuxR candidates, biosynthetic pathways and phenazine-modifying enzymes within the reference phylogenomic framework. Strain-specific analyses subsequently integrated genomic organization, protein sequence variation, phylogenetic relationships, regulatory architecture and relevant published experimental observations.

Data processing and comparative sequence analyses employed Python and Biopython, with statistical calculations performed using SciPy. Scientific visualizations were generated using Matplotlib and R-based packages, including ape, ggplot2 and ggtree (Cock et al. 2009; G. Yu et al. 2017). Interactive comparative genomic representations were developed using clinker and clustermap.js, complemented by gggenomes-based synteny visualizations.

[Genome accessions](data/genomes.tsv), software versions, reference database releases, comparative data, selected analytical scripts and computational environment definitions accompany the scientific report. Representative command-line analyses and additional methodological resources are available through the [computational methods and evidence page](evidence.html).

## 3. Results

### 3.1. Genomic diversity and taxonomic relationships

Comparative genomic analyses revealed variation in genomic relatedness among strains belonging to or historically classified within *Pseudomonas chlororaphis*. FastANI and ANIb estimates showed strong agreement across the 16-genome panel (Pearson’s *r* = 0.99977; Spearman’s ρ = 0.99507), although ANIb estimates were lower on average, particularly among more divergent genomes.

Type-strain comparisons supported the affiliation of PA23 with *P. chlororaphis* subsp. *aureofaciens* (dDDH = 88.2%) and of 14D6 with *Pseudomonas morbosilactucae* MAFF 302030ᵀ (dDDH = 87.6%). In contrast, B25 exhibited FastANI and ANIb values of 96.03% and 95.81%, respectively, with DSM 19603ᵀ, while its dDDH estimate remained below the conventional species boundary (66.2%; 95% confidence interval: 63.2–69.0%). PCL1601 and PCL1606 displayed substantially lower dDDH values against the available type-strain references, and their direct comparison yielded 38.8%, leaving their species-level affiliations unresolved.

The conserved-marker phylogeny of the final 19-genome panel recovered several strongly supported relationships, including PA23–DSM 6698ᵀ, PCL1391–PCL1607, 14D6–MAFF 302030ᵀ and PCL1601–PCL1606 (100/100). Representatives of subsp. *phenazini* and subsp. *aurantiaca* formed corresponding groups, whereas relationships among the *piscium*-associated strains were less consistent with their deposited subspecies classifications (<a href="report.html#fig-markers" class="quarto-xref">Figure 3</a>).

Figure 3: **Conserved-marker maximum-likelihood phylogeny of the 19 investigated *Pseudomonas* genomes.** Internal branch support is expressed as SH-aLRT/UFBoot values. Branch lengths represent inferred amino acid substitutions per site. The phylogeny is interpreted as unrooted.

[Download phylogeny (PDF)](assets/marker_phylogeny_19.pdf)

Marker filtering reduced the concatenated alignment from 36,549 to 35,448 amino acid positions without altering the inferred topology (RF = 0). The resulting phylogeny provided a common evolutionary framework for subsequent comparisons of signaling and biosynthetic repertoires across the selected lineages.

[ANI comparison (PDF)](assets/ani_concordance_16.pdf) · [Pairwise ANI estimates](data/pairwise_method_comparison.tsv) · [TYGS type-strain comparisons](data/tygs-closest-types.tsv) · [TYGS genome-distance phylogeny](assets/tygs_round2.pdf)

### 3.2. Comparative genome annotation

Genome sizes across the 19 investigated assemblies ranged from 6.52 to 7.23 Mb, with G+C contents of 59.98–64.01% and coding densities of 87.39–89.50%. Standardized annotation identified 116,595 CDSs (5,860–6,696 per genome) and 57 small open reading frames, providing a total of 116,652 predicted protein sequences for downstream characterization. Hypothetical proteins represented 2.04–5.08% of the annotated CDSs.

Assembly continuity varied considerably, particularly for PCL1601, 14D6 and MAFF 302030ᵀ, which comprised 25, 18 and 160 genomic sequence records, respectively. Internal assembly gaps were also recorded in the single-record chromosome of 30-84. These differences were considered during comparative gene-content and genomic neighborhood analyses.

[Genome metadata](data/genomes.tsv) · [Annotation statistics](data/bakta.tsv)

### 3.3. Diversity and genomic organization of quorum-sensing systems

#### 3.3.1. Identification and characterization of quorum-sensing proteins

Initial annotation-based screening identified 286 preliminary QS-associated proteins and 34 potential synthase–regulator pairs. Subsequent protein-domain characterization resolved 33 candidate LuxI synthases and 43 dual-domain LuxR regulators. An additional 529 proteins exhibiting only a significant PF00196 match were excluded from the canonical LuxR candidate repertoire.

All 33 LuxI candidates were located immediately adjacent to a corresponding dual-domain LuxR candidate, forming 33 pairs across 15 genomes. The remaining ten dual-domain LuxR candidates occurred across eight genomes without an adjacent canonical LuxI synthase.

#### 3.3.2. Distribution and genomic organization of LuxI/LuxR systems

Reference-guided characterization supported the classification of the 33 adjacent candidate pairs into three principal families: PhzIR-like (14), CsaIR-like (12) and AurIR-like (7). Five pairs corresponded directly to previously documented QS loci in StFRB508 and 30-84, including all three experimentally characterized systems of StFRB508.

The distribution of these systems revealed contrasting communication repertoires among the investigated lineages (<a href="report.html#fig-repertoire" class="quarto-xref">Figure 4</a>). PCL1601 carried a PhzIR-like system, whereas PCL1606 carried CsaIR-like and AurIR-like systems. Both genomes additionally encoded a PcsR1-related LuxR candidate. Conversely, neither 14D6 nor MAFF 302030ᵀ contained a detected canonical LuxI synthase, although both contained an additional dual-domain LuxR candidate.

Figure 4: **Comparative distribution of quorum-sensing systems and specialized-metabolite biosynthetic repertoires across the 19 investigated *Pseudomonas* genomes.** The comparative matrix presents PhzIR-like, CsaIR-like and AurIR-like systems, additional dual-domain LuxR candidates, reference-supported biosynthetic pathways and alternative phenazine-modification architectures alongside the conserved-marker phylogeny. Unassessed modifier categories are distinguished from non-detection.

[Download PDF](assets/01_repertoire.pdf) · [Editable SVG](assets/01_repertoire.svg) · [Genome repertoire inventory](data/genome_repertoire.tsv)

#### 3.3.3. Reference-guided characterization of AHL synthases

All 33 candidate LuxI synthases exhibited sequence similarities to experimentally characterized proteins represented in RefAHL, with the strongest reference correspondences generally supporting the PhzI-like, CsaI-like and AurI-like assignments.

Among the PhzI-like proteins, B25 exhibited a distinctive sequence-length profile. Its annotated protein shared 94.0% amino acid identity with the StFRB508 PhzI reference, with 99.34% query coverage but only 76.53% reference coverage. Its sequence similarity and conserved genomic neighborhood nevertheless supported its assignment to the PhzI-like family.

#### 3.3.4. Evolutionary relationships of signaling proteins and additional LuxR candidates

Phylogenetic reconstruction recovered the CsaI-like and AurI-like synthase families with maximal branch support (100/100), whereas the PhzI-like family exhibited lower support (75.3/83). All three corresponding regulator families were strongly supported in the LuxR phylogeny.

Comparisons between paired synthase and regulator phylogenies revealed varying degrees of topological agreement, with eight of eleven internal bipartitions shared within the PhzIR-like family, compared with three of nine for CsaIR-like and two of four for AurIR-like systems. None of the incompatible within-family relationships simultaneously satisfied the predefined branch-support criteria in both protein phylogenies.

Among the ten additional LuxR candidates, eight belonged to three strongly supported groups: PcsR1-related proteins from 30-84, PCL1601 and PCL1606 (100/100); proteins from PA23, NCTC 10038ᵀ and CHA0ᵀ (97.6/97); and the corresponding candidates from 14D6 and MAFF 302030ᵀ (100/100). Their distributions revealed both conservation among closely associated lineages and evolutionary associations across more divergent genomes.

[LuxI phylogeny](assets/figure_01_luxi33_scaled.pdf) · [LuxR phylogeny](assets/figure_02_luxr43_scaled.pdf) · [Matched-family comparisons](data/family_concordance.tsv)

### 3.4. Diversity and comparative characterization of biosynthetic pathways

#### 3.4.1. Comparative biosynthetic gene-cluster prediction and pathway distribution

Genome mining identified 349 antiSMASH regions encompassing 433 protoclusters and 230 GECCO predictions. Coordinate comparisons revealed that 176 antiSMASH regions (50.4%) overlapped at least one GECCO prediction, whereas 184 GECCO intervals (80.0%) overlapped at least one antiSMASH region. The remaining 173 antiSMASH regions and 46 GECCO intervals exhibited no corresponding overlap (<a href="report.html#fig-biosynthetic-diversity" class="quarto-xref">Figure 5</a>, panel A).

Integration of reference-guided protein comparisons, domain characterization and genomic organization supported 544 gene–category assignments corresponding to 521 distinct proteins and established a comparative inventory of 304 genome–pathway assessments.

The principal biosynthetic repertoires included phenazine, pyrrolnitrin and dialkylresorcinol-associated pathways in 14, 12 and ten genomes, respectively. Pyoverdine-family components were detected across all 19 genomes, whereas pyochelin-associated pathways were supported in PCL1606 and CHA0ᵀ. Hydrogen cyanide-associated components were supported in 18 genomes, with an ambiguous assignment in NCTC 10038ᵀ. Six genomes carried supported cyclic lipopeptide-associated loci (<a href="report.html#fig-biosynthetic-diversity" class="quarto-xref">Figure 5</a>, panel B).

CHA0ᵀ exhibited a distinctive biosynthetic repertoire, including DAPG, pyoluteorin, pyochelin, protegencin and orfamide-associated pathways. Contrasting repertoires were also observed between PCL1601, which contained a phenazine biosynthetic core and local PhzH homolog, and PCL1606, which carried a supported DarABC-like pathway.

#### 3.4.2. Reference-guided refinement of biosynthetic gene assignments

Gene-level characterization resolved several inconsistencies within the original functional annotations. Across the 14 phenazine-associated loci, proteins occupying the fourth structural-gene position exhibited full bidirectional coverage with PhzD references and contained PF00857. Proteins occupying the fifth position, initially annotated as PhzB, exhibited sequence similarities and domain architectures supporting their assignment to PhzE.

Similarly, five DUF1864-containing proteins occupying the conserved position between PrnA and PrnC exhibited full-length correspondence with characterized PrnB references, supporting the identification of 12 ordered PrnABCD-like pathways.

In DSM 19603ᵀ and JD37, GECCO predictions excluded all three DarABC structural genes despite overlapping the corresponding antiSMASH regions. Reference-guided characterization nevertheless supported the complete structural-gene sets in both strains.

These observations resolved individual biosynthetic gene assignments that were not fully represented by the original annotations or predicted BGC boundaries.

#### 3.4.3. Diversification of modular biosynthetic systems

Five cyclic lipopeptide-associated loci, identified in DSM 19603ᵀ, DSM 21509ᵀ, PCL1391, PCL1601 and PCL1607, exhibited preferential correspondence with the viscosinamide/pseudodesmin reference pathway (MIBiG BGC0002522.3). All 15 associated synthetases favored the Pdm family in the broader reference comparison. In contrast, the three corresponding synthetases in CHA0ᵀ exhibited 99.49–99.79% amino acid identity to the characterized OfaA, OfaB and OfaC proteins of Pf-5 across their best-aligned segments.

A distinct hybrid biosynthetic neighborhood in B25 contained eight neighboring proteins exhibiting preferential similarities to NecB–NecI reference components, with approximately 54–61% amino acid identity and greater than 94% query and reference coverage. A weaker NecJ-related correspondence remained ambiguous because of competing reference similarities. The combined evidence supported partial correspondence with a necroxime-related hybrid biosynthetic pathway, although its metabolite identity remained unresolved.

#### 3.4.4. Additional biosynthetic candidates and conserved genomic neighborhoods

Among the 46 GECCO predictions lacking overlap with antiSMASH, 28 occurred within the focal *P. chlororaphis* group. Of these, 24 belonged to two recurrent neighborhoods predominantly associated with metabolic, transport or repair-related functions.

A conserved five-protein neighborhood initially identified in GECCO-specific predictions from 30-84, S1Bt23 and DSM 50083ᵀ exhibited correspondence with an ordered genomic block in Pf-5. Extension of this comparative analysis across the complete panel identified the corresponding neighborhood in 16 genomes.

Among these 16 genomes, three blocks overlapped GECCO predictions alone, one overlapped an antiSMASH prediction alone, four overlapped both prediction types, and eight exhibited no intersection with either approach (<a href="report.html#fig-biosynthetic-diversity" class="quarto-xref">Figure 5</a>, panel C). Despite its widespread conservation, the biochemical function of this neighborhood remained unresolved.

Figure 5: **Comparative characterization of specialized-metabolite biosynthetic repertoires across the 19 investigated *Pseudomonas* genomes.** (A) Correspondence between antiSMASH regions and GECCO predictions based on genomic coordinate intersections. Percentages are calculated independently for each prediction approach. (B) Number of genomes carrying supported assignments to the principal biosynthetic pathway families. These categories are non-exclusive and represent genomic potential rather than experimentally measured metabolite production. (C) Distribution of BGC predictions intersecting the conserved five-protein genomic neighborhood across the 16 carrier genomes.

[Vector figure (SVG)](assets/biosynthetic_diversity_refined.svg) · [Full-resolution PNG](assets/biosynthetic_diversity_refined.png)

[Coordinate intersections](data/region-overlap.tsv) · [Biosynthetic gene evidence](data/biosynthetic_gene_identity19.tsv) · [Pathway inventory](data/pathway_by_genome19.tsv) · [GECCO-only candidates](data/gecco_only_candidate_evidence.tsv) · [Five-protein neighborhood screen](data/block_screen19.tsv)

### 3.5. Spatial relationships between quorum sensing and biosynthetic loci

Among 1,292 comparisons between candidate QS proteins and biosynthetic categories, 374 yielded measurable same-contig distances, 16 involved targets located exclusively on separate contigs, and 902 lacked corresponding targets in the coordinate dataset. Hydrogen cyanide-associated pathways were not included in the spatial measurements because reviewed gene-level coordinates were unavailable.

Across all 14 phenazine-associated neighborhoods, *phzR* was located immediately adjacent to *phzA*, with annotated intergenic distances of 428–607 bp. The distance between *phzI* and *phzA* ranged from 1,185 to 1,207 bp, with *phzR* intervening. Both signaling genes and *phzA* occurred within the same antiSMASH region and GECCO prediction in all 14 loci.

This conserved spatial association was also observed in the coordinate-scaled comparisons of DSM 19603ᵀ, DSM 50083ᵀ and B25, despite differences in the genomic boundaries assigned by the two prediction approaches (<a href="report.html#fig-spatial" class="quarto-xref">Figure 6</a>).

Figure 6: **Spatial organization of quorum-sensing components and phenazine biosynthetic genes in three representative *Pseudomonas* strains.** Coordinate-scaled genomic neighborhoods illustrate gene positions, transcriptional orientations and the corresponding intervals predicted by antiSMASH and GECCO.

[Download PDF](assets/02_spatial.pdf) · [Editable SVG](assets/02_spatial.svg) · [Spatial relationships and coordinate evidence](data/qs_pathway_distances.tsv)

### 3.6. Conservation and diversification of biosynthetic gene organization

#### 3.6.1. Phenazine-associated genomic neighborhoods

Comparative synteny revealed conservation of the PhzIR–PhzA–G framework across all 14 phenazine-associated neighborhoods (<a href="report.html#fig-synteny" class="quarto-xref">Figure 7</a>). The *phzI* and *phzR* genes exhibited convergent transcriptional orientations, whereas *phzR* and *phzA* were divergently oriented. The seven structural genes retained their conserved order and transcriptional orientation across the investigated strains.

The principal architectural variation involved the distribution of alternative phenazine-modifying enzymes. Eight genomes contained a local PhzO homolog, while five (DSM 50083ᵀ, DSM 21509ᵀ, PCL1391, PCL1601 and PCL1607) contained a local PhzH homolog. B25 retained the ordered phenazine core but lacked a supported local assignment to either modifier.

Figure 7: **Comparative genomic organization of phenazine-associated neighborhoods across 14 *Pseudomonas* genomes.** The restricted conserved-marker phylogeny is presented alongside coordinate-scaled genomic neighborhoods, illustrating conserved signaling and structural genes and the distribution of alternative PhzH- and PhzO-associated architectures. Shaded connections represent reviewed protein similarities between neighboring displayed loci. The shorter annotated PhzI sequence of B25 is highlighted.

[Download PDF](assets/synteny-supported.pdf) · [Editable SVG](assets/synteny-supported.svg) · [Interactive phenazine synteny map](assets/phenazine-clinker.html)

#### 3.6.2. Comparative organization of additional biosynthetic neighborhoods

Pyrrolnitrin and dialkylresorcinol-associated loci exhibited substantial structural conservation. The 12 co-oriented PrnABCD arrangements spanned 5,560–5,565 bp, while the ten DarABC-associated neighborhoods spanned 4,322–4,391 bp and retained an oppositely oriented DarS between DarC and DarR.

The five Pdm-like synthetase triplets occupied genomic intervals of 31,333–31,474 bp, compared with 34,519 bp for the Ofa-like arrangement in CHA0ᵀ. In B25, the hybrid biosynthetic neighborhood retained the relative order of NecB–NecI-related components, with a phosphoesterase-annotated CDS separating the NecI-like protein from the weaker NecJ-related candidate.

The recurrent five-protein neighborhood exhibited conserved gene order across all 16 carrier genomes, with genomic intervals ranging from 3,709 to 3,751 bp.

[Explore all six genomic neighborhood comparisons](evidence.html#synteny-atlas)

### 3.7. Evolutionary diversification of signaling and phenazine biosynthetic systems

Despite the conservation of phenazine-associated genomic neighborhoods, comparisons of the conserved-marker, PhzI, PhzR and concatenated PhzA–G phylogenies revealed contrasting evolutionary relationships among their constituent components.

#### 3.7.1. Evolutionary discordance of PhzI in DSM 19603ᵀ

The conserved-marker phylogeny grouped DSM 19603ᵀ with JD37 and StFRB508 (99.6/100), whereas the PhzI phylogeny grouped it with PA23 and DSM 6698ᵀ (91.8/96). These incompatible relationships satisfied the predefined joint branch-support criteria. Neither grouping was recovered in the PhzR phylogeny.

None of the seven individual biosynthetic-protein phylogenies recovered the alternative PhzI grouping. Their concatenated alignment comprised 2,070 amino acid positions, including 107 parsimony-informative sites, and recovered the conserved-marker grouping with support values of 85/77.

Exclusion of B25 preserved the concatenated topology among the remaining 13 strains (RF = 0), but support for the conserved-marker grouping remained below the joint threshold (84.3/72).

Thus, the strongly supported discordance involving PhzI was not recovered among the neighboring biosynthetic proteins, although the evolutionary placement of DSM 19603ᵀ within the phenazine-core phylogeny remained incompletely resolved.

#### 3.7.2. Evolutionary diversification of the phenazine biosynthetic core in DSM 50083ᵀ

In the conserved-marker phylogeny, DSM 50083ᵀ grouped with 30-84, ATCC 15926 and S1Bt23 (100/100). This relationship was also recovered by PhzI and PhzR, although with lower support (75/84 and 69.6/60, respectively).

In contrast, the concatenated PhzA–G phylogeny grouped DSM 50083ᵀ with DSM 21509ᵀ, PCL1391, PCL1601 and PCL1607 (100/100), revealing a strongly supported evolutionary conflict involving the phenazine biosynthetic core (<a href="report.html#fig-splits" class="quarto-xref">Figure 8</a>).

Figure 8: **Comparative phylogenetic support for contrasting evolutionary relationships within PhzIR-associated phenazine neighborhoods.** SH-aLRT/UFBoot values for four focal bipartitions are compared across the conserved-marker, PhzI, PhzR and concatenated PhzA–G phylogenies restricted to the same 14 strains.

[Download PDF](assets/04_evolutionary_splits.pdf) · [Editable SVG](assets/04_evolutionary_splits.svg)

These five strains corresponded precisely to the five genomes carrying local PhzH homologs, although PhzH sequences were not included in the concatenated alignment (<a href="report.html#fig-core" class="quarto-xref">Figure 9</a>).

Figure 9: **Evolutionary relationships of the phenazine biosynthetic core across 14 *Pseudomonas* genomes.** The concatenated PhzA–G maximum-likelihood phylogeny reveals a strongly supported grouping of the five PhzH-associated genomes. Internal branch labels represent SH-aLRT/UFBoot support.

[Download PDF](assets/phenazine-core-tree.pdf) · [Editable SVG](assets/phenazine-core-tree.svg)

With B25 unassigned for the binary modifier comparison, mapping the PhzH and PhzO states required a minimum of one unordered character-state change on the phenazine-core phylogeny and two on the conserved-marker phylogeny.

Published experimental evidence was available for two members of the PhzH-associated group. Morohoshi et al. (2022) demonstrated that disruption of *phzI* abolished detectable PCA and PCN production in JCM 2778ᵀ and DSM 21509ᵀ under the tested conditions, whereas disruption of *csaI* did not significantly affect their production. Comparison of strain collection identifiers confirmed that JCM 2778ᵀ corresponds to DSM 50083ᵀ.

#### 3.7.3. Distinctive variation of PhzI in B25

Among the 14 investigated PhzI proteins, 12 comprised 196 amino acids and one comprised 195 amino acids. In contrast, the annotated B25 PhzI comprised 151 amino acids, despite its association with PhzR and the ordered phenazine biosynthetic core.

The Bakta and deposited GenBank annotations agreed on the predicted B25 translation. An upstream in-frame stop codon prevented simple extension of the annotated reading frame to the commonly observed 196-amino-acid form. Comparative alignments localized the principal difference in sequence extent to the N-terminal region.

Of the 17 examined positions previously investigated in experimentally characterized LuxI and EsaI proteins, 11 corresponding residues were retained, four exhibited substitutions, and two lacked correspondence in the annotated B25 sequence (<a href="report.html#fig-b25" class="quarto-xref">Figure 10</a>).

Figure 10: **Comparative characterization of experimentally investigated amino acid positions within the annotated B25 PhzI synthase.** Selected positions from characterized LuxI and EsaI proteins are compared with their corresponding positions in B25 and 30-84 PhzI. Residue numbering follows the experimental references.

[Download PDF](assets/05_B25_alignment.pdf) · [Editable SVG](assets/05_B25_alignment.svg) · [Reference-site evidence](data/B25_reference_sites.tsv)

All four substitutions relative to the experimental references were also present in full-length 30-84 PhzI. The two positions lacking correspondence in B25, equivalent to Arg25 and Glu44 of *Vibrio fischeri* LuxI, were represented in the 30-84 sequence.

These genomic observations were accompanied by a previously reported phenazine phenotype. Biessy et al. (2021) detected none of the three quantified phenazines (PCA, PCN and 2-hydroxyphenazine) in B25 following five days of cultivation in King’s B broth. The study did not quantify 2-hydroxyphenazine-1-carboxylic acid.

B25 therefore retained an ordered phenazine biosynthetic core alongside a shorter annotated signal synthase and a published condition-specific phenazine non-detection phenotype.

### 3.8. Evolutionary relationships of pyrrolnitrin and dialkylresorcinol biosynthetic systems

The concatenated PrnABCD and DarABC phylogenies exhibited topological differences relative to the corresponding conserved-marker phylogenies. However, neither comparison revealed incompatible relationships satisfying the joint branch-support criteria, in contrast to the phenazine-core comparison.

| Phylogenetic comparison | Strains | Shared bipartitions | Normalized RF | Strongly supported incompatible edge pairs |
|----|----|----|----|----|
| PhzA–G / conserved markers | 14 | 8/11 | 0.273 | 1 |
| PrnABCD / conserved markers | 12 | 6/9 | 0.333 | 0 |
| DarABC / conserved markers | 10 | 5/7 | 0.286 | 0 |
| DarR / DarABC | 10 | 2/7 | 0.714 | 0 |
| DarS / DarABC | 10 | 5/7 | 0.286 | 0 |

The DarS phylogeny exhibited greater topological agreement with DarABC than did the DarR phylogeny. Nevertheless, neither regulatory-protein comparison revealed strongly supported incompatible relationships with the biosynthetic core. The DarR and DarS alignments contained only 16 and 13 parsimony-informative sites, respectively.

[Comparative phylogenetic analyses](data/core-comparisons.tsv) · [Focal bipartitions and support values](data/focal_splits.tsv)

### 3.9. Conservation and diversification of regulatory architecture

#### 3.9.1. Upstream sequence diversity and conservation of regulatory landmarks

Following the exclusion of potentially coding extensions associated with alternative PhzR translation boundaries, the comparable upstream regulatory intervals ranged from 425 to 433 nucleotides across the 14 phenazine-associated neighborhoods.

Among the 415 unambiguously aligned nucleotide positions, 140 (33.7%) exhibited sequence variation. PCL1391 and PCL1607 shared an identical upstream sequence haplotype. In contrast to this nucleotide diversity, all 55 amino acid positions within the commonly aligned PhzR DNA-binding segment were identical across the 14 strains.

The 18-nucleotide sequence window centered on the phz-box palindrome was conserved in 13 strains. B25 represented the only exception, containing adenine at position 13, whereas 30-84 and the other 12 strains contained guanine in the PhzA coding orientation. The candidate −10 promoter element and the nucleotide position corresponding to the proposed transcriptional initiation site remained conserved across all 14 strains (<a href="report.html#fig-spacer" class="quarto-xref">Figure 11</a>).

[Complete regulatory-sequence alignment](assets/01_spacer_alignment.pdf) · [Comparative regulatory architecture](assets/02_interval_architecture.pdf)

#### 3.9.2. Relationships between regulatory-sequence divergence and component-specific phylogenies

Across the 91 unique strain pairs, upstream nucleotide divergence exhibited the strongest correlation with patristic distances derived from the concatenated PhzA–G phylogeny (Spearman’s ρ = 0.935), followed by PhzI (0.669), PhzR (0.622) and conserved markers (0.503). Inclusion of gap-containing alignment positions yielded a comparable correlation with the phenazine-core phylogeny (ρ = 0.934).

However, subgroup comparisons revealed contrasting patterns. Within the eight PhzO-associated genomes, the correlation with conserved-marker distances (ρ = 0.699) exceeded that with phenazine-core distances (ρ = 0.663). Within the five PhzH-associated genomes, the phenazine-core correlation reached 1.000 across ten strain pairs.

Figure 11: **Comparative conservation and evolutionary diversification of upstream regulatory architecture within PhzIR-associated phenazine neighborhoods.** Left: Spearman correlations between pairwise upstream nucleotide divergence and patristic distances derived from the four investigated phylogenies, across the complete dataset and within modifier-associated groups. Right: conservation of the 18-nucleotide phz-box-associated comparison window, highlighting the distinctive nucleotide at position 13 in B25.

[Download PDF](assets/regulatory-comparison.pdf) · [Editable SVG](assets/regulatory-comparison.svg)

#### 3.9.3. Regulatory variation in the three focal strains

The upstream regulatory sequence of DSM 19603ᵀ differed from JD37 and StFRB508 at three and nine of 430 paired nucleotide positions, respectively, exhibiting close correspondence with its conserved-marker grouping rather than the alternative PhzI relationship.

For DSM 50083ᵀ, DSM 21509ᵀ exhibited the closest correspondence when divergence was evaluated using substitutions alone (44 differences across 427 paired positions), whereas inclusion of gap-containing positions favored ATCC 15926. The regulatory sequence therefore did not consistently favor either of the conflicting phylogenetic groupings.

B25 exhibited the closest upstream sequence correspondence with StFRB508 under both distance measures while retaining its distinctive phz-box-associated nucleotide difference.

Collectively, the regulatory-sequence analyses revealed conserved regulatory landmarks within variable upstream regions and contrasting associations between regulatory DNA and the evolutionary relationships of neighboring signaling and biosynthetic components.

## 4. Discussion

Bacterial communication is inseparable from the biological functions it helps coordinate. While the production and perception of chemical signals enable bacteria to exchange information, the regulation of downstream cellular processes determines how this information translates into biological activity. Whether these interconnected components also share common evolutionary histories is a less explored dimension of bacterial communication. Our findings reveal that, even within highly conserved genomic neighborhoods, the machinery responsible for signal synthesis, perception and specialized-metabolite biosynthesis can exhibit contrasting evolutionary relationships. The phenazine-associated loci of *Pseudomonas* provide a particularly informative example of this evolutionary complexity.

The identification of PhzIR-like, CsaIR-like and AurIR-like systems is consistent with previous experimental investigations demonstrating the coexistence of multiple AHL-dependent signaling circuits in plant-associated pseudomonads. However, the presence of several communication systems within a genome does not necessarily imply equivalent contributions to specialized metabolism. In StFRB508, disruption of *phzI* reduced phenazine production, whereas individual disruptions of *aurI* and *csaI* did not produce the same phenotype (Morohoshi et al. 2017). Similarly, experimental investigations of *P. chlororaphis* type strains demonstrated distinct contributions of PhzIR and CsaIR to phenazine production (Morohoshi et al. 2022). These observations suggest that the diversification of bacterial communication may involve the specialization of individual signaling circuits, differences in their regulatory targets and interactions among coexisting systems. The contrasting combinations of signaling families identified in the present study provide a comparative framework for investigating such functional differentiation.

An additional dimension of communication diversity concerns the relationship between signal production and perception. The recent genus-wide investigation by Al-Darwish et al. (2026) demonstrated extensive evolutionary diversification of canonical QS systems and LuxR solo regulators across *Pseudomonas*. Within our more focused comparative panel, the occurrence of additional LuxR candidates alongside different combinations of paired signaling systems reflects a similar diversity of communication architectures. Particularly interesting is the conservation of PcsR1-related proteins in 30-84, PCL1601 and PCL1606 despite differences in their associated QS repertoires. The evolutionary relationships of these regulators suggest that diversification of signal perception can occur independently of changes in the complement of canonical synthases. Previous investigations of LuxR solos have demonstrated that members of this regulatory family can participate in interactions extending beyond conventional AHL-mediated communication, including the perception of host-associated signals (Subramoni and Venturi 2009; Bez et al. 2023). Determining the ligands and regulatory targets of the additional LuxR candidates identified here would therefore contribute to a broader understanding of the chemical information available to plant-associated pseudomonads.

Beyond communication, the biological significance of these systems depends on the cellular functions with which they interact. Previous comparative genomic investigations have documented extensive diversity in the specialized-metabolite repertoires of plant-beneficial pseudomonads (Loper et al. 2012; Biessy et al. 2019). Our analyses reinforce this observation while demonstrating the importance of investigating individual biosynthetic components beyond automated BGC predictions. The recurrent annotation discrepancies involving phenazine biosynthetic enzymes and the identification of PrnB homologs among previously unnamed DUF1864-containing proteins illustrate how differences in functional annotation can obscure otherwise conserved pathways. Similarly, the exclusion of DarABC structural genes from some GECCO intervals despite their overlap with antiSMASH regions emphasizes the distinction between predicted cluster boundaries and the biological organization of a biosynthetic pathway. Integrating protein sequence similarity, domain architecture and genomic context consequently provided a more informative representation of specialized-metabolite diversity than regional predictions alone.

Among the investigated pathways, phenazine-associated neighborhoods exhibited particularly strong conservation of the genomic organization connecting QS components with biosynthetic machinery. Previous studies have documented the evolutionary diversity of phenazine biosynthetic pathways across bacterial taxa and established their functional relationships with multiple regulatory systems (Mavrodi et al. 2010, 2025). The present investigation extends this perspective by comparing the evolutionary relationships of individual signaling and biosynthetic components within structurally conserved neighborhoods. The contrasting phylogenetic patterns identified in DSM 19603ᵀ and DSM 50083ᵀ suggest that evolutionary diversification within these neighborhoods can involve different functional components, rather than necessarily affecting the entire genomic region as a single evolutionary unit (<a href="report.html#fig-three-strains" class="quarto-xref">Figure 12</a>).

Figure 12: **Contrasting evolutionary and regulatory patterns within conserved phenazine-associated genomic neighborhoods.** DSM 19603ᵀ exhibits strongly supported phylogenetic discordance involving the PhzI synthase, whereas DSM 50083ᵀ exhibits discordance involving the phenazine biosynthetic core associated with the distribution of PhzH-like modifiers. B25 retains the ordered biosynthetic core alongside a shorter annotated PhzI and distinctive upstream regulatory variation. Together, these observations illustrate different dimensions of diversification within conserved signaling–biosynthetic architectures.

[Full-resolution illustration](assets/three-focal-strains.png)

In DSM 19603ᵀ, the evolutionary discordance involving PhzI was not recovered among the neighboring biosynthetic proteins. Moreover, the upstream regulatory sequence exhibited close correspondence with the strains associated with its conserved-marker grouping. These observations are compatible with localized evolutionary diversification involving the synthase or a limited surrounding genomic segment. Recombination or genetic exchange affecting part of the signaling region represents one possible explanation, although the limited phylogenetic resolution of the individual biosynthetic proteins prevents a definitive reconstruction of the underlying event. This contrasts with the pattern observed in DSM 50083ᵀ, where the strongest evolutionary discordance involved the phenazine biosynthetic core itself.

The evolutionary placement of DSM 50083ᵀ is particularly interesting because its biosynthetic relationships coincide with the distribution of alternative phenazine-modifying enzymes. The five genomes grouped together in the phenazine-core phylogeny all carry local PhzH homologs, despite their contrasting relationships in the conserved-marker phylogeny. Because PhzH was excluded from the structural-protein concatenation, this association reflects evolutionary variation within the biosynthetic core rather than the direct inclusion of the modifier sequence. The physical linkage between the core and its associated modifier raises the possibility that their diversification reflects related local evolutionary histories. Experimental investigations have established that PhzH and PhzO redirect phenazine chemistry toward derivatives with distinct biological properties and potentially different contributions to antagonistic activity (Chin-A-Woeng, Thomas-Oates, et al. 2001; Delaney et al. 2001; Mavrodi et al. 2025). Furthermore, the demonstrated dependence of PCA and PCN production on PhzI in DSM 50083ᵀ and DSM 21509ᵀ provides a functional context for investigating the relationship between signaling and phenazine diversification within the PhzH-associated group (Morohoshi et al. 2022).

The comparative analyses of pyrrolnitrin and dialkylresorcinol biosynthesis provide an informative contrast to these phenazine-associated observations. Although their biosynthetic and regulatory phylogenies exhibited varying degrees of topological agreement with genome-wide relationships, none of the identified conflicts satisfied the joint branch-support criteria. This distinction emphasizes that conservation of biosynthetic gene organization does not necessarily imply identical sequence histories, while differences between inferred phylogenies do not automatically establish genetic exchange. Broader comparative sampling will be necessary to determine whether the supported evolutionary patterns identified in the phenazine neighborhoods reflect more general processes affecting specialized-metabolite biosynthesis.

The regulatory-sequence analyses extend this evolutionary perspective to the molecular interface connecting signal perception with biosynthetic gene expression. Despite substantial nucleotide variation across the upstream regions, the conservation of the phz-box-associated sequence and the examined PhzR DNA-binding segment suggests the retention of important features of the regulatory architecture. Experimental studies in strain 2-79 established the functional significance of the phz box, while investigations of 30-84 demonstrated that variation in upstream sequences can influence phenazine production through transcriptional and translational mechanisms (Khan et al. 2005; J. M. Yu et al. 2018). Consequently, the conservation of particular regulatory landmarks may coexist with differences in gene expression arising from surrounding nucleotide sequences, RNA structure or interactions with broader regulatory networks.

The strong correspondence between upstream nucleotide divergence and phenazine-core evolutionary distances provides an additional indication that regulatory and biosynthetic sequences may share aspects of their local evolutionary histories. Nevertheless, the different pattern observed within the PhzO-associated genomes indicates that this relationship is not uniform across lineages. The overall correlation may partly reflect the differentiation between modifier-associated groups and the physical linkage of regulatory and structural genes. Rather than establishing a universal pattern of co-evolution, these findings identify a relationship between local regulatory diversification and biosynthetic sequence evolution that merits investigation across a broader genomic collection. In this respect, the integration of regulatory-sequence comparisons with signaling and biosynthetic phylogenies provides a complementary perspective to previous investigations of phenazine regulatory variation (J. M. Yu et al. 2018).

The genomic characteristics of B25 provide a particularly interesting opportunity to connect evolutionary and regulatory variation with specialized-metabolic phenotypes. Despite retaining an ordered phenazine biosynthetic core, B25 carries a substantially shorter annotated PhzI sequence and exhibits a distinctive nucleotide difference within the phz-box-associated comparison window. These observations are biologically relevant in light of the previously reported non-detection of PCA, PCN and 2-hydroxyphenazine under the growth conditions investigated by Biessy et al. (2021). The presence of conserved biosynthetic genes alongside this experimental phenotype raises the possibility that variation in signal synthesis, regulatory responsiveness or other cellular processes contributes to differences in phenazine production.

The shorter annotated PhzI sequence is particularly informative because its N-terminal difference encompasses positions corresponding to experimentally investigated residues in other AHL synthases. In *Vibrio fischeri* LuxI, Hanzelka et al. (1997) demonstrated that substitutions at Arg25 and Glu44 reduced detectable autoinducer concentrations to below 5 nM, compared with 15,000 nM for the wild-type enzyme under the corresponding assay conditions. More recent experimental work in *Pseudomonas aeruginosa* has similarly demonstrated that mutations affecting QS synthases can alter autoinducer output (Simanek et al. 2023). Although these findings cannot directly establish the functional consequences of the B25 sequence variation, they provide a biological rationale for investigating its effects on signal synthesis. The additional nucleotide difference within the upstream regulatory region introduces a separate potential mechanism affecting pathway expression. Together with the broader regulatory and metabolic determinants of phenazine production identified in previous investigations (Wang et al. 2013; Thorwall et al. 2023), these observations make B25 a useful comparative model for distinguishing the contributions of signal production, regulatory activity and downstream metabolic capacity.

The wider biosynthetic repertoire also provides opportunities for investigating chemical diversification beyond phenazines. The distinction between the five Pdm-like synthetase architectures and the orfamide-like system of CHA0ᵀ is consistent with the extensive diversity of cyclic lipopeptides characterized in pseudomonads, where related synthetase organizations can generate chemically distinct products (Cesa-Luna et al. 2023). Similarly, the partial correspondence between the B25 hybrid biosynthetic neighborhood and the necroxime reference pathway raises questions concerning the diversification of modular biosynthetic machinery. The characterized necroxime pathway and the related oximidine pathway of *Pseudomonas baetica* illustrate the chemical diversity associated with related biosynthetic architectures (Niehs et al. 2020; Vriens et al. 2023). Comparative characterization of their catalytic domains and associated tailoring enzymes could therefore provide further insight into the biosynthetic potential of the B25 locus.

The recurrent five-protein neighborhood represents a complementary example of how comparative genomic organization can reveal conserved biological features beyond the original genome-mining predictions. Its identification across 16 genomes, including strains without a corresponding prediction from either antiSMASH or GECCO, demonstrates the value of investigating homologous genomic neighborhoods independently of computational cluster boundaries. Its conserved organization and poorly characterized components provide an interesting starting point for functional characterization, although its biochemical role remains unresolved.

Ultimately, the ecological significance of the identified communication and biosynthetic architectures depends on their interactions with the surrounding microbial community. Phenazines, for example, influence not only the growth of susceptible microorganisms but also redox processes, metabolite transformation and microbial community composition (Dar et al. 2020; Mavrodi et al. 2025; Zhou et al. 2025). This broader ecological context is particularly relevant to PCL1601, PCL1606 and PCL1607, for which experimental investigations have documented contrasting patterns of coexistence and persistence on avocado roots (Villar-Moreno et al. 2022). Our comparative analyses identify differences in their signaling and biosynthetic repertoires that could contribute to such interactions. Importantly, the substantial genomic divergence between PCL1601 and PCL1606, consistent with previously recognized taxonomic uncertainties (Lalucat et al. 2020), indicates that these differences must be interpreted within a broader context of lineage-specific functional diversification rather than as simple variation within a single genomic species.

These observations suggest that the development of beneficial bacterial consortia could benefit from an integrated consideration of chemical communication, metabolic complementarity, microbial compatibility and adaptation to plant-associated environments. Rather than selecting strains solely according to the number of predicted antimicrobial pathways, comparative genomic investigations can help identify combinations of functional traits and potential interactions that warrant experimental evaluation. By connecting signal synthesis, perception, regulatory architecture and specialized-metabolite biosynthesis, the present investigation provides a framework for examining how the evolutionary diversification of bacterial communication relates to microbial function and ecological interactions. Such integration may contribute to a more mechanistic understanding of plant-associated microbial communities and inform the development of microbial biotechnology applications.

## 5. Limitations and perspectives

### 5.1. Limitations of the study

The selected genome panel enabled detailed comparative characterization of signaling and biosynthetic architectures across lineages centered on *P. chlororaphis*. However, the targeted nature of genome selection and the limited representation of individual lineages restrict the generalization of the observed patterns across the wider genus. Phylogenetic relationships and regulatory-sequence correlations must also be interpreted in the context of shared ancestry, limited sequence variation and statistical non-independence among pairwise comparisons. Differences in assembly continuity and predicted coding boundaries introduce additional uncertainties, particularly when interpreting incomplete pathways, gene non-detection and regulatory-sequence organization.

Although the integration of protein sequence similarities, domain architecture and genomic context strengthens the characterization of individual components, genomic evidence does not establish their biological activity. The predicted signaling systems, biosynthetic pathways and regulatory elements require experimental characterization to determine their contributions to signal production, perception, gene expression and specialized metabolism. Similarly, the strongly supported phylogenetic discrepancies identified in the present study establish contrasting evolutionary relationships but do not resolve the historical mechanisms responsible for their emergence.

### 5.2. Research perspectives

The relationships between bacterial communication and specialized metabolism investigated here represent only part of the functional complexity underlying plant-associated microbial interactions. An important extension of the present study would therefore involve integrating these systems with the broader genomic machinery associated with root colonization, nutrient acquisition, metabolic resource utilization, microbial competition and environmental adaptation. Particular attention could be directed toward motility, adhesion, biofilm formation, secretion systems, bacteriocins, tailocins and mechanisms of quorum-sensing interference. Examining these functions alongside the signaling and biosynthetic repertoires characterized here would provide a more comprehensive framework for investigating ecological specialization and compatibility among plant-associated pseudomonads.

This ecological perspective is particularly relevant to strains such as PCL1601, PCL1606 and PCL1607, whose contrasting interactions and persistence on avocado roots have been experimentally investigated (Villar-Moreno et al. 2022). Integrating comparative genomic information with measured microbial interactions could help identify combinations of functional traits associated with coexistence, competitive exclusion and successful colonization. Such investigations would contribute to a more mechanistic approach to the selection and development of beneficial bacterial consortia.

At the evolutionary level, extending the investigation to a larger and more diverse genomic collection would enable population-scale characterization of signaling systems, biosynthetic gene families and regulatory architectures. Pangenome analysis, recombination-aware phylogenomics and comparative reconstruction of local sequence ancestry could provide further insight into the evolutionary processes underlying the discordance observed in DSM 19603ᵀ and DSM 50083ᵀ. Broader sampling would also help determine whether the association between phenazine-core evolution, modifier distribution and regulatory-sequence diversification extends beyond the selected genome panel.

Complementary investigations of biosynthetic diversity could incorporate sequence-based BGC classification and comparative characterization of individual catalytic domains. These approaches would be particularly informative for the alternative cyclic lipopeptide architectures, the necroxime-related hybrid locus of B25 and the conserved five-protein neighborhood of unresolved biochemical function. Integrating such analyses with metabolomic characterization would provide opportunities to investigate the relationships between genomic architecture and chemical diversity.

The integration of genomic, transcriptomic and phenotypic information represents another promising direction. Publicly available transcriptomic datasets, including those generated for QS and global-regulator mutants of PA23, provide an opportunity to investigate potential regulatory targets within a comparative genomic framework (Shah et al. 2020). Similarly, published measurements of phenazine production and microbial antagonism could support population-aware investigations of genotype–phenotype relationships (Biessy et al. 2021; Thorwall et al. 2023).

Among the individual strains investigated, B25 offers a particularly informative opportunity for functional characterization. Confirmation of its expressed PhzI sequence, characterization of its AHL profile and examination of its upstream regulatory activity could help distinguish the contributions of signal synthesis, regulatory responsiveness and downstream metabolic processes to its reported phenazine phenotype. Comparative structural bioinformatics could further guide the selection of experimentally relevant protein regions and residues.

Together, these perspectives extend the present investigation toward an integrated understanding of bacterial communication, evolutionary diversification and microbial ecology. The combination of population-scale comparative genomics, multi-omics integration and targeted experimental investigations could help establish how variation in chemical communication and specialized metabolism contributes to microbial interactions and functional specialization within plant-associated environments.

Figure 13: **From comparative genomics to an integrated understanding of plant-associated microbial ecology.** The present characterization of bacterial communication, specialized metabolism and regulatory architecture provides a foundation for broader investigations of ecological functions, population-level genomic diversity, biosynthetic and regulatory evolution, and multi-omics relationships. Integration of comparative genomic evidence with targeted experimental characterization offers opportunities to investigate the functional consequences of genomic diversification within plant-associated microbial communities.

[Full-resolution illustration](assets/research-roadmap.png)

Further details of the proposed research directions illustrated in <a href="report.html#fig-programme" class="quarto-xref">Figure 13</a> are presented in the accompanying [research roadmap](roadmap.html).

## 6. Conclusion

The evolutionary diversification of bacterial communication extends beyond the machinery responsible for signal production and perception to include the regulatory and biosynthetic components through which chemical information is translated into biological activity. Comparative analysis of 19 *Pseudomonas* genomes revealed that these interconnected components can retain conserved genomic organization while exhibiting contrasting evolutionary relationships.

The phenazine-associated neighborhoods provided a particularly informative example of this evolutionary complexity. The phylogenetic discordance involving PhzI in DSM 19603ᵀ and the biosynthetic core in DSM 50083ᵀ revealed distinct patterns of diversification within a conserved genomic architecture. The association between phenazine-core evolution, alternative modifying enzymes and upstream regulatory-sequence variation further highlighted the importance of examining signaling and specialized metabolism within a common evolutionary framework. In B25, the conservation of the biosynthetic core alongside distinctive signaling and regulatory variation raised additional questions concerning the relationship between genomic potential and realized metabolic activity.

Together, these findings demonstrate the value of integrating comparative genomics, biosynthetic characterization and regulatory-sequence analysis to investigate the relationships between bacterial communication and specialized metabolism. Extending this framework through population-scale genomics, multi-omics integration and functional characterization could provide deeper insight into the evolutionary and ecological processes shaping microbial interactions within plant-associated environments.

## Data and code availability

All genome assemblies analyzed in this study are publicly available through the National Center for Biotechnology Information (NCBI). [Versioned assembly accessions and strain metadata](data/genomes.tsv), comparative genomic datasets, reviewed functional assignments, phylogenetic trees, regulatory-sequence alignments and interactive genomic neighborhood comparisons are provided in the accompanying research repository.

Selected analytical scripts, representative computational commands, software and database versions, and computational environment definitions are available through the [computational workflow and supporting evidence](evidence.html) page. The [manuscript](manuscript.md), [interactive synteny atlas](evidence.html#synteny-atlas) and [research roadmap](roadmap.html) provide complementary resources for scientific interpretation and further investigation.

The study was conducted using publicly available genomic data and previously published experimental evidence.

## References

Al-Darwish, Hashem, Oumaima Ezzahidi, Wafa Achouak, Elmahdi Diab, Hayat Ait El Aouad, Ouissal Essamdi, Marco Sollitto, Cristina Bez, and Vittorio Venturi. 2026. “<span class="nocase">Ecological and evolutionary diversification of LuxI/R quorum sensing and LuxR solo regulators in Pseudomonas</span>.” *Microbiology* 172 (10). <https://doi.org/10.1099/mic.0.001762>.

Bez, Cristina, Alexander Martin Geller, Asaf Levy, and Vittorio Venturi. 2023. “<span class="nocase">Cell-Cell Signaling Proteobacterial LuxR Solos: a Treasure Trove of Subgroups Having Different Origins, Ligands, and Ecological Roles</span>.” *mSystems* 8 (2): e01039–22. <https://doi.org/10.1128/msystems.01039-22>.

Biessy, Adrien, Amy Novinscak, Jochen Blom, Geneviève Léger, Linda S. Thomashow, Francisco M. Cazorla, Dragana Josic, and Martin Filion. 2019. “<span class="nocase">Diversity of phytobeneficial traits revealed by whole‐genome analysis of worldwide‐isolated phenazine‐producing Pseudomonas spp.</span>” *Environmental Microbiology* 21 (1): 437–55. <https://doi.org/10.1111/1462-2920.14476>.

Biessy, Adrien, Amy Novinscak, Renée St-Onge, Geneviève Léger, Antoine Zboralski, and Martin Filion. 2021. “<span class="nocase">Inhibition of Three Potato Pathogens by Phenazine-Producing Pseudomonas spp. Is Associated with Multiple Biocontrol-Related Traits</span>.” *mSphere* 6 (3): e00427–21. <https://doi.org/10.1128/msphere.00427-21>.

Blin, Kai, Simon Shaw, Lisa Vader, Judit Szenei, Zachary L Reitz, Hannah E Augustijn, José D D Cediel-Becerra, et al. 2025. “<span class="nocase">antiSMASH 8.0: extended gene cluster detection capabilities and analyses of chemistry, enzymology, and regulation</span>.” *Nucleic Acids Research* 53 (W1): W32–38. <https://doi.org/10.1093/nar/gkaf334>.

Camacho, Christiam, George Coulouris, Vahram Avagyan, Ning Ma, Jason Papadopoulos, Kevin Bealer, and Thomas L Madden. 2009. “<span class="nocase">BLAST+: architecture and applications</span>.” *BMC Bioinformatics* 10 (1): 421. <https://doi.org/10.1186/1471-2105-10-421>.

Carroll, Laura M., Martin Larralde, Jonas Simon Fleck, Ruby Ponnudurai, Alessio Milanese, Elisa Cappio, and Georg Zeller. 2021. “<span class="nocase">Accurate de novo identification of biosynthetic gene clusters with GECCO</span>.” *bioRxiv (Preprint)*. <https://doi.org/10.1101/2021.05.03.442509>.

Cesa-Luna, Catherine, Niels Geudens, Léa Girard, Vic De Roo, Hassan R. Maklad, José C. Martins, Monica Höfte, and René De Mot. 2023. “<span class="nocase">Charting the Lipopeptidome of Nonpathogenic Pseudomonas</span>.” *mSystems* 8 (1): e00988–22. <https://doi.org/10.1128/msystems.00988-22>.

Chin-A-Woeng, Thomas F. C., Daan van den Broek, Gert de Voer, Koen M. G. M. van der Drift, Sietske Tuinman, Jane E. Thomas-Oates, Ben J. J. Lugtenberg, and Guido V. Bloemberg. 2001. “<span class="nocase">Phenazine-1-Carboxamide Production in the Biocontrol Strain Pseudomonas chlororaphis PCL1391 Is Regulated by Multiple Factors Secreted into the Growth Medium</span>.” *Molecular Plant-Microbe Interactions®* 14 (8): 969–79. <https://doi.org/10.1094/mpmi.2001.14.8.969>.

Chin-A-Woeng, Thomas F. C., Jane E. Thomas-Oates, Ben J. J. Lugtenberg, and Guido V. Bloemberg. 2001. “<span class="nocase">Introduction of the phzH Gene of Pseudomonas chlororaphis PCL1391 Extends the Range of Biocontrol Ability of Phenazine-1-Carboxylic Acid-Producing Pseudomonas spp. Strains</span>.” *Molecular Plant-Microbe Interactions®* 14 (8): 1006–15. <https://doi.org/10.1094/mpmi.2001.14.8.1006>.

Cock, Peter J. A., Tiago Antao, Jeffrey T. Chang, Brad A. Chapman, Cymon J. Cox, Andrew Dalke, Iddo Friedberg, et al. 2009. “<span class="nocase">Biopython: freely available Python tools for computational molecular biology and bioinformatics</span>.” *Bioinformatics* 25 (11): 1422–23. <https://doi.org/10.1093/bioinformatics/btp163>.

Dar, Daniel, Linda S Thomashow, David M Weller, and Dianne K Newman. 2020. “<span class="nocase">Global landscape of phenazine biosynthesis and biodegradation reveals species-specific colonization patterns in agricultural soils and crop microbiomes</span>.” *eLife* 9: e59726. <https://doi.org/10.7554/elife.59726>.

Delaney, Shannon M., Dmitri V. Mavrodi, Robert F. Bonsall, and Linda S. Thomashow. 2001. “<span class="nocase">phzO , a Gene for Biosynthesis of 2-Hydroxylated Phenazine Compounds in Pseudomonas aureofaciens 30-84</span>.” *Journal of Bacteriology* 183 (1): 318–27. <https://doi.org/10.1128/jb.183.1.318-327.2001>.

Eddy, Sean R. 2011. “Accelerated Profile HMM Searches.” *PLoS Computational Biology* 7 (10): e1002195. <https://doi.org/10.1371/journal.pcbi.1002195>.

Fuqua, Clay, and E. P. Greenberg. 1998. “Cell-to-Cell Communication in <span class="nocase">Escherichia coli</span> and <span class="nocase">Salmonella typhimurium</span>: They May Be Talking, but Who’s Listening?” *Proceedings of the National Academy of Sciences* 95 (12): 6571–72. <https://doi.org/10.1073/pnas.95.12.6571>.

Gilchrist, Cameron L M, and Yit-Heng Chooi. 2021. “<span class="nocase">clinker & clustermap.js: automatic generation of gene cluster comparison figures</span>.” *Bioinformatics* 37 (16): 2473–75. <https://doi.org/10.1093/bioinformatics/btab007>.

Gould, Ty A., Jake Herman, Jessica Krank, Robert C. Murphy, and Mair E. A. Churchill. 2006. “<span class="nocase">Specificity of Acyl-Homoserine Lactone Synthases Examined by Mass Spectrometry</span>.” *Journal of Bacteriology* 188 (2): 773–83. <https://doi.org/10.1128/jb.188.2.773-783.2006>.

Hackl, Thomas, Markus J. Ankenbrand, Bart van Adrichem, David Wilkins, and Kristina Haslinger. 2024. “<span class="nocase">gggenomes: effective and versatile visualizations for comparative genomics</span>.” *arXiv (Preprint)*. <https://doi.org/10.48550/arXiv.2411.13556>.

Hanzelka, B L, A M Stevens, M R Parsek, T J Crone, and E P Greenberg. 1997. “<span class="nocase">Mutational analysis of the Vibrio fischeri LuxI polypeptide: critical regions of an autoinducer synthase</span>.” *Journal of Bacteriology* 179 (15): 4882–87. <https://doi.org/10.1128/jb.179.15.4882-4887.1997>.

Hoang, Diep Thi, Olga Chernomor, Arndt von Haeseler, Bui Quang Minh, and Le Sy Vinh. 2018. “<span class="nocase">UFBoot2: Improving the Ultrafast Bootstrap Approximation</span>.” *Molecular Biology and Evolution* 35 (2): 518–22. <https://doi.org/10.1093/molbev/msx281>.

Jain, Chirag, Luis M. Rodriguez-R, Adam M. Phillippy, Konstantinos T. Konstantinidis, and Srinivas Aluru. 2018. “<span class="nocase">High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries</span>.” *Nature Communications* 9 (1): 5114. <https://doi.org/10.1038/s41467-018-07641-9>.

Joint, Ian, J. Allan Downie, and Paul Williams. 2007. “Bacterial Conversations: Talking, Listening and Eavesdropping. An Introduction.” *Philosophical Transactions of the Royal Society B: Biological Sciences* 362 (1483): 1115–17. <https://doi.org/10.1098/rstb.2007.2038>.

Kalyaanamoorthy, Subha, Bui Quang Minh, Thomas K F Wong, Arndt von Haeseler, and Lars S Jermiin. 2017. “<span class="nocase">ModelFinder: fast model selection for accurate phylogenetic estimates</span>.” *Nature Methods* 14 (6): 587–89. <https://doi.org/10.1038/nmeth.4285>.

Katoh, K., and D. M. Standley. 2013. “<span class="nocase">MAFFT Multiple Sequence Alignment Software Version 7: Improvements in Performance and Usability</span>.” *Molecular Biology and Evolution* 30 (4): 772–80. <https://doi.org/10.1093/molbev/mst010>.

Khan, Sharik R., Jake Herman, Jessica Krank, Natalie J. Serkova, Mair E. A. Churchill, Hiroaki Suga, and Stephen K. Farrand. 2007. “<span class="nocase">N -(3-Hydroxyhexanoyl)- l -Homoserine Lactone Is the Biologically Relevant Quormone That Regulates the phz Operon of Pseudomonas chlororaphis Strain 30-84</span>.” *Applied and Environmental Microbiology* 73 (22): 7443–55. <https://doi.org/10.1128/aem.01354-07>.

Khan, Sharik R., Dmitri V. Mavrodi, Geetanjali J. Jog, Hiroaki Suga, Linda S. Thomashow, and Stephen K. Farrand. 2005. “<span class="nocase">Activation of the phz Operon of Pseudomonas fluorescens 2-79 Requires the LuxR Homolog PhzR, N -(3-OH-Hexanoyl)- l -Homoserine Lactone Produced by the LuxI Homolog PhzI, and a cis -Acting phz Box</span>.” *Journal of Bacteriology* 187 (18): 6517–27. <https://doi.org/10.1128/jb.187.18.6517-6527.2005>.

Lalucat, Jorge, Magdalena Mulet, Margarita Gomila, and Elena García-Valdés. 2020. “<span class="nocase">Genomics in Bacterial Taxonomy: Impact on the Genus Pseudomonas</span>.” *Genes* 11 (2): 139. <https://doi.org/10.3390/genes11020139>.

Lee, Michael D. 2019. “<span class="nocase">GToTree: a user-friendly workflow for phylogenomics</span>.” *Bioinformatics* 35 (20): 4162–64. <https://doi.org/10.1093/bioinformatics/btz188>.

Loper, Joyce E., Karl A. Hassan, Dmitri V. Mavrodi, Edward W. Davis, Chee Kent Lim, Brenda T. Shaffer, Liam D. H. Elbourne, et al. 2012. “<span class="nocase">Comparative Genomics of Plant-Associated Pseudomonas spp.: Insights into Diversity and Inheritance of Traits Involved in Multitrophic Interactions</span>.” *PLoS Genetics* 8 (7): e1002784. <https://doi.org/10.1371/journal.pgen.1002784>.

Mavrodi, Dmitri V., Wulf Blankenfeldt, Olga V. Mavrodi, David M. Weller, and Linda S. Thomashow. 2025. “<span class="nocase">Microbial phenazines: biosynthesis, structural diversity, evolution, regulation, and biological significance</span>.” *Microbiology and Molecular Biology Reviews* 89 (4): e00147–23. <https://doi.org/10.1128/mmbr.00147-23>.

Mavrodi, Dmitri V., Tobin L. Peever, Olga V. Mavrodi, James A. Parejko, Jos M. Raaijmakers, Philippe Lemanceau, Sylvie Mazurier, et al. 2010. “<span class="nocase">Diversity and Evolution of the Phenazine Biosynthesis Pathway</span>.” *Applied and Environmental Microbiology* 76 (3): 866–79. <https://doi.org/10.1128/aem.02009-09>.

Meier-Kolthoff, Jan P., and Markus Göker. 2019. “<span class="nocase">TYGS is an automated high-throughput platform for state-of-the-art genome-based taxonomy</span>.” *Nature Communications* 10 (1): 2182. <https://doi.org/10.1038/s41467-019-10210-3>.

Mistry, Jaina, Sara Chuguransky, Lowri Williams, Matloob Qureshi, Gustavo A Salazar, Erik L L Sonnhammer, Silvio C E Tosatto, et al. 2021. “<span class="nocase">Pfam: The protein families database in 2021</span>.” *Nucleic Acids Research* 49 (D1): D412–19. <https://doi.org/10.1093/nar/gkaa913>.

Morohoshi, Tomohiro, Naoka Yabe, Naoya Yaguchi, Xiaonan Xie, and Nobutaka Someya. 2022. “<span class="nocase">Regulation of phenazine-1-carboxamide production by quorum sensing in type strains of Pseudomonas chlororaphis subsp. chlororaphis and Pseudomonas chlororaphis subsp. piscium</span>.” *Journal of Bioscience and Bioengineering* 133 (6): 541–46. <https://doi.org/10.1016/j.jbiosc.2022.03.004>.

Morohoshi, Tomohiro, Takahito Yamaguchi, Xiaonan Xie, Wen-zhao Wang, Kasumi Takeuchi, and Nobutaka Someya. 2017. “<span class="nocase">Complete Genome Sequence of Pseudomonas chlororaphis subsp. aurantiaca Reveals a Triplicate Quorum-Sensing Mechanism for Regulation of Phenazine Production</span>.” *Microbes and Environments* 32 (1): 47–53. <https://doi.org/10.1264/jsme2.me16162>.

Niehs, Sarah P., Benjamin Dose, Sophie Richter, Sacha J. Pidot, Hans‐Martin Dahse, Timothy P. Stinear, and Christian Hertweck. 2020. “<span class="nocase">Mining Symbionts of a Spider‐Transmitted Fungus Illuminates Uncharted Biosynthetic Pathways to Cytotoxic Benzolactones</span>.” *Angewandte Chemie International Edition* 59 (20): 7766–71. <https://doi.org/10.1002/anie.201916007>.

Pritchard, Leighton, Rachel H. Glover, Sonia Humphris, John G. Elphinstone, and Ian K. Toth. 2016. “<span class="nocase">Genomics and taxonomy in diagnostics for food security: soft-rotting enterobacterial plant pathogens</span>.” *Analytical Methods* 8 (1): 12–24. <https://doi.org/10.1039/c5ay02550h>.

Richter, Michael, and Ramon Rosselló-Móra. 2009. “<span class="nocase">Shifting the genomic gold standard for the prokaryotic species definition</span>.” *Proceedings of the National Academy of Sciences* 106 (45): 19126–31. <https://doi.org/10.1073/pnas.0906412106>.

Schaefer, Amy L., Ethan G. Murdock, Dale A. Pelletier, Caroline S. Harwood, E. Peter Greenberg, and Aaron W. Puri. 2025. “<span class="nocase">RefAHL: a curated quorum sensing reference linking diverse LuxI-type signal synthases with their acyl-homoserine lactone products</span>.” *Microbiology Resource Announcements* 14 (6): e00407–25. <https://doi.org/10.1128/mra.00407-25>.

Schwengers, Oliver, Lukas Jelonek, Marius Alfred Dieckmann, Sebastian Beyvers, Jochen Blom, and Alexander Goesmann. 2021. “<span class="nocase">Bakta: rapid and standardized annotation of bacterial genomes via alignment-free sequence identification</span>.” *Microbial Genomics* 7 (11). <https://doi.org/10.1099/mgen.0.000685>.

Shah, Nidhi, April S. Gislason, Michael Becker, Mark F. Belmonte, W. G. Dilantha Fernando, and Teresa R. de Kievit. 2020. “<span class="nocase">Investigation of the quorum-sensing regulon of the biocontrol bacterium Pseudomonas chlororaphis strain PA23</span>.” *PLOS ONE* 15 (2): e0226232. <https://doi.org/10.1371/journal.pone.0226232>.

Shen, Wei, Shuai Le, Yan Li, and Fuquan Hu. 2016. “<span class="nocase">SeqKit: A Cross-Platform and Ultrafast Toolkit for FASTA/Q File Manipulation</span>.” *PLOS ONE* 11 (10): e0163962. <https://doi.org/10.1371/journal.pone.0163962>.

Simanek, Kayla A., Megan L. Schumacher, Caleb P. Mallery, Stella Shen, Lingyun Li, and Jon E. Paczkowski. 2023. “<span class="nocase">Quorum-sensing synthase mutations re-calibrate autoinducer concentrations in clinical isolates of Pseudomonas aeruginosa to enhance pathogenesis</span>.” *Nature Communications* 14 (1): 7986. <https://doi.org/10.1038/s41467-023-43702-4>.

Subramoni, Sujatha, and Vittorio Venturi. 2009. “<span class="nocase">LuxR-family ‘solos’: bachelor sensors/regulators of signalling molecules</span>.” *Microbiology* 155 (5): 1377–85. <https://doi.org/10.1099/mic.0.026849-0>.

Thorwall, Sarah, Varun Trivedi, Eva Ottum, and Ian Wheeldon. 2023. “<span class="nocase">Population genomics-guided engineering of phenazine biosynthesis in Pseudomonas chlororaphis</span>.” *Metabolic Engineering* 78: 223–34. <https://doi.org/10.1016/j.ymben.2023.06.008>.

Venturi, Vittorio. 2026. “More Listening Than Talking? Rethinking Bacterial Communication.” Microbiology Society. 2026. <https://microbiologysociety.org/resource/more-listening-than-talking-rethinking-bacterial-communication.html>.

Villar-Moreno, Rafael, Sandra Tienda, Jose A. Gutiérrez-Barranquero, Víctor J. Carrión, Antonio de Vicente, Francisco M. Cazorla, and Eva Arrebola. 2022. “<span class="nocase">Interplay between rhizospheric Pseudomonas chlororaphis strains lays the basis for beneficial bacterial consortia</span>.” *Frontiers in Plant Science* 13: 1063182. <https://doi.org/10.3389/fpls.2022.1063182>.

Vriens, Eveline, Dries De Ruysscher, Angus N. M. Weir, Sofie Dekimpe, Gert Steurs, Ahmed Shemy, Leentje Persoons, et al. 2023. “<span class="nocase">Polyketide Synthase‐Mediated O‐Methyloxime Formation in the Biosynthesis of the Oximidine Anticancer Agents</span>.” *Angewandte Chemie International Edition* 62 (34): e202304476. <https://doi.org/10.1002/anie.202304476>.

Wang, Dongping, Sung‐Hee Lee, Candace Seeve, Jun Myoung Yu, Leland S. Pierson, and Elizabeth A. Pierson. 2013. “<span class="nocase">Roles of the Gac‐Rsm pathway in the regulation of phenazine biosynthesis in Pseudomonas chlororaphis 30‐84</span>.” *MicrobiologyOpen* 2 (3): 505–24. <https://doi.org/10.1002/mbo3.90>.

Williams, Paul, Klaus Winzer, Weng C. Chan, and Miguel Cámara. 2007. “Look Who’s Talking: Communication and Quorum Sensing in the Bacterial World.” *Philosophical Transactions of the Royal Society B: Biological Sciences* 362 (1483): 1119–34. <https://doi.org/10.1098/rstb.2007.2039>.

Wong, Thomas K F, Nhan Ly-Trong, Huaiyan Ren, Piyumal Demotte, Hector Baños, Andrew J Roger, Edward Susko, et al. 2026. “<span class="nocase">IQ-TREE 3: phylogenomic inference software using complex evolutionary models</span>.” *Molecular Biology and Evolution* 43 (5): msag117. <https://doi.org/10.1093/molbev/msag117>.

Yu, Guangchuang, David K. Smith, Huachen Zhu, Yi Guan, and Tommy Tsan‐Yuk Lam. 2017. “<span class="nocase">ggtree : an r package for visualization and annotation of phylogenetic trees with their covariates and other associated data</span>.” *Methods in Ecology and Evolution* 8 (1): 28–36. <https://doi.org/10.1111/2041-210x.12628>.

Yu, Jun Myoung, Dongping Wang, Tessa R. Ries, Leland S. Pierson, and Elizabeth A. Pierson. 2018. “<span class="nocase">An upstream sequence modulates phenazine production at the level of transcription and translation in the biological control strain Pseudomonas chlororaphis 30-84</span>.” *PLOS ONE* 13 (2): e0193063. <https://doi.org/10.1371/journal.pone.0193063>.

Zdouc, Mitja M, Kai Blin, Nico L L Louwen, Jorge Navarro, Catarina Loureiro, Chantal D Bader, Constance B Bailey, et al. 2025. “<span class="nocase">MIBiG 4.0: advancing biosynthetic gene cluster curation through global collaboration</span>.” *Nucleic Acids Research* 53 (D1): D678–90. <https://doi.org/10.1093/nar/gkae1115>.

Zhou, Yaqi, Hongkai Wang, Jiaxin Sun, Wisnu Adi Wicaksono, Chao Liu, Yinghao He, Yuxuan Qin, et al. 2025. “<span class="nocase">Phenazines contribute to microbiome dynamics by targeting topoisomerase IV</span>.” *Nature Microbiology* 10 (10): 2396–2411. <https://doi.org/10.1038/s41564-025-02118-0>.
