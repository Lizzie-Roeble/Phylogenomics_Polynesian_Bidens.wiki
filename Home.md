
# Target Capture Bioinformatics
## Overview

This document contains notes and code for running the Pacific *Bidens* bioinformatics.

**Dataset:** *Bidens* pilot samples. Full 150+ Pacific *Bidens* dataset planned for late autumn 2025. 

### HybSeq Intro

**Hyb-Seq** (Hybridization-based target enrichment followed by high-throughput sequencing) is a powerful approach for generating genomic data from many loci across multiple samples. It combines targeted sequencing of specific genes (often 100s to 1000s) with genome skimming of off-target reads, enabling both phylogenomic and plastid genome analyses from the same library preparation.

**Key publications:**
* Weitemier et al. (2014). Hyb-Seq: Combining Target Enrichment and Genome Skimming for Plant Phylogenomics. _Applications in Plant Sciences_, _2_(9), 1400042. https://doi.org/10.3732/apps.1400042
* Dodsworth et al. (2019). Hyb-Seq for Flowering Plant Systematics. _Trends in Plant Science_, _24_(10), 887–891. https://doi.org/10.1016/j.tplants.2019.07.011
* Johnson et al. (2019). A Universal Probe Set for Targeted Sequencing of 353 Nuclear Genes from Any Flowering Plant Designed Using k-Medoids Clustering. _Systematic Biology_, _68_(4), 594–606. https://doi.org/10.1093/sysbio/syy086
- Forrest et al. (2019). The Limits of Hyb-Seq for Herbarium Specimens: Impact of Preservation Techniques. _Frontiers in Ecology and Evolution_, _7_, 439. https://doi.org/10.3389/fevo.2019.00439

**Helpful resources:** 
- HybPiper: 
  - GitHub: [https://github.com/mossmatters/HybPiper](https://github.com/mossmatters/HybPiper). Includes installation instructions, running examples, paralog handling, and output explanations.

**Basic Hyb-Seq Bioinformatics Workflow**
QC & Trim → Assemble & Extract (HybPiper) → Paralogy Check → Align → Clean → Build Phylogeny
1. QC & Trim – Check raw read quality, remove adapters/low-quality bases.  
   _Tools:_ `trimmomatic` `fastqc`, `multiqc`, `fastp`
2. Assemble & Extract Targets – Map reads to target references, assemble contigs, extract exon/intron sequences.  
   _Tools:_ `HybPiper` (does assembly, extraction, and paralog detection in one step); `Phluce` (extraction, matching, and alignment for ultraconserved element workflows)
3. Paralogy Check & Resolution – Review `paralog_report.txt` from HybPiper to identify loci with multiple high-coverage copies; choose to keep main copy, inspect, or remove from downstream analyses. 
   *Paralogy Resolution*: `ParaGone`
4. Align – Align recovered sequences for each locus.  
   _Tools:_ - `MAFFT` (fast and accurate multiple alignment); `PRANK`; `MUSCLE` 
5. Clean – Trim poorly aligned regions and filter out low-quality or paralogous loci.  
   _Tools:_ `trimAl`; `AMAS` (alignment manipulation and statistics)
6. Build Phylogeny – Concatenate loci or use coalescent methods to infer species trees.  
   _Tools:_ Concatenated: `IQ-TREE`, `RAxML-NG`, `PhyML`; Coalescent: `ASTRAL`, `SVDquartets`.