# Overview

This document contains notes and code for running the Pacific *Bidens* bioinformatics.

**Dataset:** *Bidens* pilot samples. Full 150+ Pacific *Bidens* dataset planned for late autumn 2025. 

## HybSeq Intro

**Hyb-Seq** (Hybridization-based target enrichment followed by high-throughput sequencing) is a powerful approach for generating genomic data from many loci across multiple samples. It combines targeted sequencing of specific genes (often 100s to 1000s) with genome skimming of off-target reads, enabling both phylogenomic and plastid genome analyses from the same library preparation.

Key publications:
* Weitemier et al. (2014). Hyb-Seq: Combining Target Enrichment and Genome Skimming for Plant Phylogenomics. _Applications in Plant Sciences_, _2_(9), 1400042. https://doi.org/10.3732/apps.1400042
* Dodsworth et al. (2019). Hyb-Seq for Flowering Plant Systematics. _Trends in Plant Science_, _24_(10), 887–891. https://doi.org/10.1016/j.tplants.2019.07.011
* Johnson et al. (2019). A Universal Probe Set for Targeted Sequencing of 353 Nuclear Genes from Any Flowering Plant Designed Using k-Medoids Clustering. _Systematic Biology_, _68_(4), 594–606. https://doi.org/10.1093/sysbio/syy086
* Forrest et al. (2019). The Limits of Hyb-Seq for Herbarium Specimens: Impact of Preservation Techniques. _Frontiers in Ecology and Evolution_, _7_, 439. https://doi.org/10.3389/fevo.2019.00439

Helpful resources: 
- HybPiper: 
  - GitHub: [https://github.com/mossmatters/HybPiper](https://github.com/mossmatters/HybPiper). Includes installation instructions, running examples, paralog handling, and output explanations.

Basic Hyb-Seq Bioinformatics Workflow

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

# Koa Cluster

Koa is the University of Hawai‘i (UH) high performance computing (HPC) cluster. 

Koa login links:  
* Koa web portal: [[koa.its.hawaii.edu](http://koa.its.hawaii.edu/)]([http://koa.its.hawaii.edu/](http://koa.its.hawaii.edu/))  
* ssh [username@koa.its.hawaii.edu](mailto:username@koa.its.hawaii.edu) → password → 2 factor  

Wiki: [https://uhawaii.atlassian.net/wiki/spaces/HPC/](https://uhawaii.atlassian.net/wiki/spaces/HPC/)

## Setting up modules on Koa

Set up software and modules on the cluster.

First make a directory for all software in personal home directory:

```
mkdir /home/$USER/software
```

### Install miniconda

Miniconda is a lightweight version of Anaconda, a Python distribution that includes the `conda` package manager. Using Miniconda allows you to install and manage your own Python environments in your home directory without needing administrative (sudo) access. On this cluster, `zsh` is preferred over `bash` because the standard bash startup files are restricted and cannot be modified reliably; initializing conda in zsh ensures that the `conda` command and environments are correctly recognized.

Load zsh. Switch to zsh because conda cannot be reliably initialized in bash on this cluster.

```
module load tools/zsh
```

Start an interactive session on a compute node. 

```
srun -p sandbox --mem=6G -c 2 -t 1:00:00 --pty zsh
```

Download and install Miniconda.
- Accept the license.
- Install to the default location (`$HOME/miniconda3`).
- **Important:** When asked _“Do you wish to update your shell profile?”_, answer _no_ to avoid sudo errors.

```
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

Initialize conda manually for zsh. This sets up conda in your `~/.zshrc`.

```
$HOME/miniconda3/condabin/conda init zsh
```

Re-load zsh to apply changes

```
exec zsh
```

Check conda worked

```
conda --version
```

### Install Hybpiper

HybPiper is a Python-based bioinformatics pipeline designed to assemble target gene sequences from Hyb-Seq data. It takes raw sequencing reads and maps them to a set of reference target sequences, extracting coding sequences and introns for downstream phylogenetic or genomic analyses. HybPiper handles challenges like multiple paralogs by identifying the best matching sequences and provides summary statistics for each sample. Using HybPiper in a dedicated conda environment ensures that all dependencies — such as Biopython, samtools, BWA, Exonerate, and SPAdes — are correctly installed and isolated, making analyses reproducible and easier to manage on HPC clusters.

Load zsh:
- The cluster restricts bash startup files, so zsh is required for conda initialization

```
module load tools/zsh
```

Start an interactive compute session:

```
srun -p sandbox --mem=6G -c 2 -t 1:00:00 --pty zsh
```

Initialize conda: 

```
source $HOME/miniconda3/etc/profile.d/conda.sh
conda --version   # check that conda is recognized
```

Create a dedicated environment for HybPiper (only done once):

```
mkdir -p $HOME/software/hybpiper
conda create -p $HOME/software/hybpiper python=3.9
```

Activate the environment:

```
conda activate $HOME/software/hybpiper
```

Add conda channels (only once)

```
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

Install Hybpiper

```
conda install hybpiper
```

Check the install:

```
hybpiper check_dependencies
hybpiper assemble -h
```

Example of running hybpiper in a job script:

```
#!/bin/bash
#SBATCH -p sandbox          # partition
#SBATCH --mem=6G            # memory
#SBATCH -c 2                # CPU cores
#SBATCH -t 1:00:00          # time limit

# Initialize conda (path to your miniconda installation)
source $HOME/miniconda3/etc/profile.d/conda.sh

# Activate your HybPiper environment
conda activate $HOME/software/hybpiper

# Your commands here
hybpiper assemble ...

```

Also install scipy and pandas into the hybpiper environment: 

```
conda install scipy
conda install pandas
```


### Preprocessing Environment Setup (Trimming & QC)

Before running any HybSeq analyses, raw sequencing reads must be cleaned and quality-checked. This includes trimming adapters, filtering low-quality bases, and generating quality reports. To keep the workflow organized and reproducible, we create a dedicated **preprocessing environment** using Conda. Basically we want to avoid conflicts and make it easier to share or recreate. 

Useful preprocessing software
- Trimmomatic (adapter trimming and quality filtering)
- FastQC (per-sample quality checks),
- MultiQC (aggregated QC reports)

Start a compute session. Load zsh (needed for conda on this cluster) and start an interactive compute session>

```
module load tools/zsh
srun -p sandbox --mem=6G -c 2 -t 1:00:00 --pty zsh
```

Initialize conda. Ensure your Miniconda installation is recognized in zsh/:

```
source $HOME/miniconda3/etc/profile.d/conda.sh
conda --version   # verify conda works
```

Create the preprocessing environment. Make a dedicated environment for preprocessing tools (FastQC, Trimmomatic, etc.):

```
conda create -p $HOME/software/preprocessing python=3.11 trimmomatic fastqc multiqc
```

Activate the environment:

```
conda activate $HOME/software/preprocessing
```

Test that all tools are working:

```
conda list # See all installed packages 
trimmomatic -version 
fastqc --version 
multiqc --version 
```

### Phylogenetics 

TBW


# Preparation

## Setting up project directory

**Working in the scratch directory**

On most HPC clusters, you should not (or cannot) run jobs directly in your home directory — it’s small and often backed up, so it will fill up quickly and slow things down. Instead, use the scratch directory. 

Here is the Koa wiki page detailing the storage options: [Storage Systems - High Performance Computing - Confluence](https://uhawaii.atlassian.net/wiki/spaces/HPC/pages/1112604696/Storage+Systems)

Important note: Koa purges (removed) files on scratch after 90 days…so save your files!

Tip: Your scratch directory sits `/mnt/lustre/koa/scratch/${USER}` but can be accessed with the symlink `~/koa_scratch/`

**Project directory structure**

We will keep all our files organized in a single, consistent project structure. This makes it easy to follow the workflow, share results, and troubleshoot issues.

Below is the directory structure for this project:

````
Bidens_phylogenomics/
├── scripts/                             # All helper scripts from GitHub
├── data/
│   ├── namelists/                       # Sample name lists
│   │   └── namelist.txt
│   ├── target_files/                    # HybPiper target files 
│   │   ├── targets_comp1061.fasta
│   │   ├── targets_mega353_asterales.fasta
│   │   └── targets_mega353_comp1061.fasta
│   ├── 0_raw_sequences/                 # Raw FASTQ files (copied here before trimming)
│   ├── 1_trimmed/                       # Trimmed FASTQs
│   │   ├── paired/
│   │   └── unpaired/
│   ├── 2_Hybpiper/                      # HybPiper outputs
│   ├── 2_Hybpiper_summary/              # HybPiper summary stats
│   ├── 2_Hybpiper_sequences/            # Recovered gene sequences
│   ├── 2_Hybpiper_paralogs/             # Detected paralogs
│   ├── 3_Paralogy_resolution/           # Paralogy resolution
│   ├── 4_Alignments/                    # Sequence alignments
│   │   ├── Hybpiper/
│   │   ├── Paralogs/
│   │   └── Paragone/
│   │       ├── PF/                      # Paralog-free (PF) datasets
│   │       └── MO/                      # Multi-ortholog (MO) datasets
│   └── 5_Phylogeny_coalescent/          # Gene trees & species tree inference
│       ├── Hybpiper/
│       │   ├── Gene_trees/
│       │   └── Species_tree/
│       ├── Paralogs/
│       │   ├── Gene_trees/
│       │   └── Species_tree/
│       └── Paragone/
│           ├── Gene_trees/
│           │   ├── PF/
│           │   └── MO/
│           └── Species_tree/
│               ├── PF/
│               └── MO/

````

This structure keeps the workflow organized by major steps: raw data, trimming, gene recovery, paralogy handling, alignments, and phylogenetics.

**Initial setup**

1. Create directories. 

Run this once to set up the structure:

```
mkdir -p Bidens_phylogenomics/{scripts,data/{namelists,target_files,0_raw_sequences,1_trimmed/{paired,unpaired},2_Hybpiper,2_Hybpiper_summary,2_Hybpiper_sequences,2_Hybpiper_paralogs,3_Paralogy_resolution,4_Alignments/{Hybpiper,Paralogs,Paragone/{PF,MO}},5_Phylogeny_coalescent/{Hybpiper/{Gene_trees,Species_tree},Paralogs/{Gene_trees,Species_tree},Paragone/{Gene_trees/{PF,MO},Species_tree/{PF,MO}}}}}
```

2. Upload scripts

All helper scripts for running this pipeline are stored in the `/scripts/` directory of this GitHub repository. The input misc files (sample name lists and cleaned target files) are stored in `/resources/`.

There are two ways to get them onto the cluster:

Option 1: Clone the GitHub repo

```
git clone https://github.com/Lizzie-Roeble/Phylogenomics_Polynesian_Bidens.git
```

Option 2: Download manually

Download the repository as a ZIP from GitHub and upload to the cluster. Once you have the files, copy them into your project directory in the correct locations:

```
# Copy scripts
cp -r Phylogenomics_Polynesian_Bidens/scripts Bidens_phylogenomics/

# Copy resources (namelist + target files) into /data
cp Phylogenomics_Polynesian_Bidens/resources/namelist.txt Bidens_phylogenomics/data/namelists/
cp Phylogenomics_Polynesian_Bidens/resources/*.fasta Bidens_phylogenomics/data/target_files/
```

4. Prepare the namelist

`namelist.txt`  is a file containing the list of sample names, one per line. A template `namelist.txt` is provided in the GitHub repo under `/resources/.`  This namelist file has all the Bidens pilot samples. 

If you are running the pilot, no changes needed. Otherwise, update with the sample names for the current project. 

5. Target files note 

Target FASTA files are provided as starting points here, but we will update and improve them in the next section before running HybPiper.

6. Upload the raw sequences to `Bidens_phylogenomics/data/0_raw_sequences`

There are several options (SFTP, scp, rsync) for uploading data to Koa and are described in the [wiki](https://uhawaii.atlassian.net/wiki/spaces/HPC/pages/9339086/SFTP+scp+rsync). The easiest but most time-consuming option is to upload manually with the web portal; while not feasible for large projects, it is a straightforward approach to getting sequence data into the project directory for small runs.  

## Improving the target file

Expanding and fixing the reference target file has been shown to be an important process in the read mapping step with Hybpiper (https://bsapubs.onlinelibrary.wiley.com/doi/10.1002/aps3.11420). Chris Jackson has expanded the angio353 target file (mega353) and developed some useful tools to improve/expand target files, check reading frame, check for stop codons, and remove low-complexity loci that significantly slow down the read mapping assembly. 

Resources and references: 
* HybPiper wiki:
  * [Fixing and filtering target files](https://github.com/mossmatters/HybPiper/wiki/Troubleshooting,-common-issues,-and-recommendations#14-fixing-and-filtering-your-target-file)
  * [check_targetfile](https://github.com/mossmatters/HybPiper/wiki/Full-pipeline-parameters#70-hybpiper-check_targetfile)
  * [fix_targetfile](https://github.com/mossmatters/HybPiper/wiki/Full-pipeline-parameters#80-hybpiper-fix_targetfile)
* Chris Jackson’s [NewTargets repository](https://github.com/chrisjackson-pellicle/NewTargets)

The samples for the *Bidens* pilot data were dual-capture with the Asteraceae-specific bait kit (Comp1061) and Angiosperm-wide bait kit (angio353). So we have two target reference files for each. 

**Target files in this repository:** 
Original target files:
* `comp1061_hybpiper_reference.fasta` (Asteraceae-specific, compositae1061 loci)
* `angio353_hybpiper_reference.fasta` (standard Angiosperms353 set)

Improved target files (we will generate by following this section):
* `mega353_asterales_fixed.fasta`
* `comp1061_hybpiper_reference_fixed.fasta`
* `targets_mega353_comp1061.fasta` (combined set for downstream HybPiper runs)

The Github repo includes the originals AND the improved for reference and use (provided under `/resources/`). The key cleaned target file is `targets_mega353_comp1061.fasta` which includes the cleaned angio353 loci filtered to Asterales and the cleaned comp1061 loci. Below is a step-by-step run through of how that file was generated. 

**Step 1. Set up environment (on Koa)**

```
mkdir -p ~/koa_scratch/Bidens_phylogenomics/target_file_improvement
cd ~/koa_scratch/Bidens_phylogenomics/target_file_improvement
```

Load required hybpiper environment with:

````
module load tools/zsh
srun -p sandbox --mem=6G -c 2 -t 1:00:00 --pty zsh

source $HOME/miniconda3/etc/profile.d/conda.sh
conda activate $HOME/software/hybpiper
````

**Step 2. Improve the 353 targets with the filtered mega353 target file**

Chris Jackson’s [NewTargets](https://github.com/chrisjackson-pellicle/NewTargets) repository contains an expanded mega353.fasta. We will filter it for Asterales.

Download the NewTargets repository and unzip the mega353 fasta

```
git clone https://github.com/chrisjackson-pellicle/NewTargets.git
cd NewTargets
unzip mega353.fasta.zip
```

Next make a select file to select for the Asterales targets. More info at Chris Jackson’s [wiki](https://github.com/chrisjackson-pellicle/NewTargets/wiki/filter_mega353.py:-filtering-the-mega353.fasta-target-file)

```
echo -e "[Order]\nAsterales" > select_Asterales.txt
```

Filter the mega353 script to add sequences from Asterales to the standard 353 target sequences:

```
python3 filter_mega353.py mega353.fasta select_Asterales.txt -filtered_target_file mega353_asterales.fasta -report_filename mega353_asterales_report.csv
```

**Step 3. Check the target file (for low complexity regions)**

Next, check for any issues with the target files. See HybPiper [troubleshooting wiki](https://github.com/mossmatters/HybPiper/wiki/Troubleshooting,-common-issues,-and-recommendations#14-fixing-and-filtering-your-target-file) for details on this step. 

mega353_asterales:

```
hybpiper check_targetfile -t_dna mega353_asterales.fasta
```

comp1061:

```
# copy the orginal comp1061 reference file into this directory where we are working on the improvement..just to stay organized
cp ../../data/target_files/comp1061_hybpiper_reference.fasta .

# check file
hybpiper check_targetfile -t_dna comp1061_hybpiper_reference.fasta
```

**Step 4. Fix the target files**

mega353_asterales 

Note: The `.ctl` file, as output by the command "hybpiper check_targetfile". Replace with correct file name.

```
# update .ctl file
hybpiper fix_targetfile --targetfile_dna mega353_asterales.fasta fix_targetfile_2025-09-18-23_00_54.ctl --allow_gene_removal
```

comp1061 

```
# update .ctl file
hybpiper fix_targetfile --targetfile_dna comp1061_hybpiper_reference.fasta fix_targetfile_2025-09-23-00_15_23.ctl --allow_gene_removal
```

Combine the `mega353_asterales_fixed.fasta` with `comp1061_fixed.fasta` => `targets_mega353_comp1061.fasta` 

```
cat comp1061_hybpiper_reference_fixed.fasta mega353_asterales_fixed.fasta > targets_mega353_comp1061.fasta
```

Now we have an improved target file with both bait kits for read mapping. 

# 1: Trim and clean the reads

Before we can assemble target sequences with HybPiper, we need to clean our raw reads. Illumina sequencing produces FASTQ files that contain not only our real sequence data but also adapters, low-quality bases, and sometimes sequencing artifacts.

Trimming ensures that:
* Adapters (extra short sequences added during library prep) are removed.
* Low-quality bases at the ends of reads are clipped.
* Very short reads (too small to be useful in assembly) are discarded.

We will use `Trimmomatic` for this step, a widely used tool for read preprocessing. The result will be a set of paired and unpaired reads that are cleaner and better for assembly.

In this workflow:
* Copy the raw files to the trimmed folder to do the work there
* Change the file ending  to end up with *R1/2.fastq.gz, so we need to remove everything until that
* Run trimmomatic on each sample
* Organize the results into paired/ and unpaired/ directories, while keeping an archive of the unzipped original raw reads for reference.

Code tips: To check the unique file endings for the raw sequences, use: 

`find . -type f -name '*_001_*.fastq.gz' | awk -F"_001_" '{print $2}' | sort -u`

From `~/koa_scratch/Bidens_phylogenomics/data/0_raw_sequences/`, 
Run `sbatch ~/koa_scratch/Bidens_phylogenomics/scripts/trim.sh`:

```
#!/bin/bash
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8GB
#SBATCH --job-name=trimmomatic_batch
#SBATCH --output=../1_trimmed/logs/trimmomatic_%j.out
#SBATCH --error=../1_trimmed/logs/trimmomatic_%j.err

# Start: Run this from the 0_raw_sequences/Island directory

# Make trimmed directory (if not already) and copy raw reads there
mkdir -p ../1_trimmed/
cp *.fastq.gz ../1_trimmed/

# move into the trimmed reads directory
cd ../1_trimmed/

# Standardize file names (remove extra Illumina suffixes)
# remove the filter extension (.filt.)
rename _001_AHGTCYDMXY.filt.fastq.gz .fastq.gz *_001_AHGTCYDMXY.filt.fastq.gz
rename _001_BHT35KDRX2.filt.fastq.gz .fastq.gz *_001_BHT35KDRX2.filt.fastq.gz
# This is updated to the run specific file name, but generalized command:
# rename .filt.fastq.gz .fastq.gz *.filt.fastq.gz

# Unzip fastq.gz files
for zip in *.fastq.gz; do
    gunzip "$zip"
done

# Load environment with Trimmomatic
module load tools/zsh    # needed for conda on Koa
source $HOME/miniconda3/etc/profile.d/conda.sh
conda activate $HOME/software/preprocessing

# Run Trimmomatic

Total=$(ls *_R1.fastq | wc -l)

for i in $(eval echo {1..$Total}); do
    seq1=$(ls *_R1.fastq | head -n $i | tail -1)
    seq2=$(echo $seq1 | sed 's/_R1/_R2/g')
    name=$(basename $seq1 _R1.fastq)

    trimmomatic PE -threads 4 -trimlog Trimlog.txt \
      $seq1 $seq2 \
      ${name}_1P.fastq ${name}_1U.fastq \
      ${name}_2P.fastq ${name}_2U.fastq \
      ILLUMINACLIP:$CONDA_PREFIX/share/trimmomatic*/adapters/TruSeq3-PE-2.fa:2:30:10:1:true \
      LEADING:10 TRAILING:10 SLIDINGWINDOW:4:20 MINLEN:40
done

# Organize output

# Create paired and unpaired directories
mkdir -p paired unpaired
mv *P.fastq paired/
mv *U.fastq unpaired/

# Delete unnecessary files to free up storage space
rm ${name}_R*.fastq
```

## SLURM Jobs Tips

Since this is the first job we submitted on Koa, for reference, here are a few quick tips and commands for job management. 

See only your jobs: `squeue -u $USER`

* JOBID → the ID you’ll use for logs or cancelling.
* ST (state): R = running, PD = pending/queued, CG = completing, F = failed, CD = completed.
* TIME → how long it’s been running.
* NODELIST → which node it’s running on.

See all jobs in the queue (including others): `squeue`

Cancel a job: `scancel <job-id-number>`

Logs:
* Slurm writes slurm-<jobid>.out by default, or your --output/--error paths.
* Always check `.out` and `.err` after a job finishes, even if it looks “done.”

# 2: Hybpiper

