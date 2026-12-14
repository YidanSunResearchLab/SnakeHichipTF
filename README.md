# SnakeHichipTF

**A Comprehensive Snakemake Pipeline for integrating HiChIP / PLAC-Seq Processing and Transcription Factor Binding Analysis**

---

## Overview

**SnakeHichipTF** is a modular, reproducible, and scalable Snakemake-based workflow for integrative analysis of **HiChIP** and **PLAC-seq** datasets, with optional integration of **ATAC-seq–based transcription factor (TF) footprinting**.

![Image](snakehichiptf/docs/overview.png)


The pipeline supports:

* End-to-end processing from FASTQ → interaction maps → loop calling → TF binding inference
* Multiple mapping engines: **HiC-Pro**, **Chromap**
* Multiple loop callers: **MAPS**, **FitHiChIP**, **HiChipper**, **HiCDCPlus**
* AI-based TF binding inference via **scPrinter**
* Footprinting-based TF analysis using **TOBIAS**
* Genome setup utilities (restriction fragments, indices)
* Read downsampling and QC reporting
* Fully reproducible execution via **Snakemake**

SnakeHichipTF is designed for flexible experimental designs, including bulk HiChIP, PLAC-seq, and integration with matched ATAC-seq data.

---

## Key Features

### 1. Modular Architecture

Each analytical stage is implemented as an independent Snakemake rule:

* Genome preparation
* Significant interaction analysis
* Differential interaction analysis
* TF binding and footprint analysis

This allows selective execution and easy customization.

---

### 2. Multi-Algorithm Loop Calling for HiChIP/PLAC-seq 

Supported loop callers:

* **MAPS**
* **FitHiChIP**
* **HiChipper**
* **HiCDCPlus**

Users can benchmark across algorithms within a single workflow.

---

### 3. AI-Based TF Binding Inference (scPrinter)

SnakeHichipTF integrates **scPrinter**, enabling:

* seq2PRINT model training
* TF binding signal inference
* Motif scanning and TFBS scoring
* Comparative TF activity visualization

---

### 4. ATAC-Seq Footprinting (TOBIAS)

For chromatin accessibility-based TF analysis:

* Bias correction
* Footprint detection
* Motif enrichment
* TF activity scoring

---

### 5. Reproducibility and Scalability

* Snakemake-managed dependency control
* Conda environment integration
* HPC cluster compatibility
* Parallelized execution
* Resume capability

---

# Installation

## 1. Clone Repository

```bash
git clone https://github.com/YidanSunResearchLab/SnakeHichipTF.git
cd SnakeHichipTF
```

## 2. Create Environment

```bash
conda create -n SnakeHichipTF -c conda-forge python=3.13
conda activate SnakeHichipTF
pip install .
```

(Advanced users may use a dedicated environment for GPU-enabled scPrinter workflows.)

## 3. Verify Installation

```bash
Snakehichip --help
```

---

## 🖥️ Optional: Launch GUI

For a graphical interface, install Streamlit (optional, not installed with the pipeline) and start the GUI:

```bash
pip install streamlit
snakehichiptf-ui
```

---
# Test Run with the Bundled Example Data

The repository ships a small, self-consistent test set (hg38 chromosome 22; H3K27ac HiChIP and ATAC-seq of the
human middle frontal gyrus (MFG) and substantia nigra (SN), GEO GSE147672) so that every module can be checked end to end:

* `snakehichiptf/data/example_data/hg38.fa` — hg38 chr22
* `snakehichiptf/data/example_data/test_fastq/MFG1chr22_R{1,2}.fastq.gz` — 300,000 read pairs from the MFG HiChIP
  library (replicate 1) whose two ends map to chr22 (input of `Snakehichip`)
* `snakehichiptf/data/example_data/test_diffhichip/` — HiC-DC+ interaction counts of chr22:37–40 Mb for two MFG and two
  SN HiChIP libraries and the samplesheet (input of `Diffhichip`)
* `snakehichiptf/data/example_data/test_atac/` — about 200,000 chr21 and 200,000 chr22 ATAC-seq reads each from one
  MFG and one SN library (input of `TFtobias` and `TFscprinter`; `TFscprinter` trains on chr22 and validates on chr21)

Run the commands below from the root of the cloned repository (relative paths are supported).

**1. Genome setup and HiChIP processing**

```bash
Genomesetup \
  --organism hg38 \
  --organism_fasta snakehichiptf/data/example_data/hg38.fa \
  -o ./genome \
  --restriction_enzyme mboi \
  --bin_size 5000 \
  --threads 12

Snakehichip \
  -i snakehichiptf/data/example_data/test_fastq \
  --genome_dir ./genome \
  -o ./test_output \
  --organism hg38 \
  --bin_size 5000 \
  --threads 12
```

Expected results (in `./test_output`): ~300,000 HiC-Pro valid pairs, MACS2 peaks in `peaks/` and `maps_peaks/`,
loop calls from FitHiChIP, HiC-DC+ and hichipper in `significant_interactions/`, a consensus set in
`consensus_interactions/`, and a MultiQC report in `qc/`. MAPS is conservative and reports only a few (or no)
significant interactions on this small single-chromosome test set.

Messages that are expected in this test run:

* FastQC flags *Per base sequence content*. HiChIP libraries are made by Tn5 tagmentation, whose insertion
  preference makes the base composition of the first bases of the reads uneven (as in ATAC-seq data).
* `logs/maps_regression.*.log` reports that the MAPS regression failed and default expected values were used: the
  test set has too few candidate interactions to fit the MAPS model. With real data the regression is fitted.
* `maps_feather/*/*.feather.log` notes that `samtools markdup` runs without the newer `-m/-f/-d` options: the MAPS
  environment uses samtools 1.9.

**2. Differential analysis (two MFG vs two SN libraries)**

```bash
Diffhichip \
  -s snakehichiptf/data/example_data/test_diffhichip/samplesheet_MFG_vs_SN.tsv \
  -o ./test_diff \
  --threads 4 \
  --bin_size 5000 \
  --fitType mean \
  --fdr 0.05
```

Expected results (in `./test_diff/differential_interactions_hicdcplus_samplesheet_MFG_vs_SN/`): the hicdcdiff table of
chr22 (`diff_res*_chr22.txt.gz`) with log2 fold changes and P values for every tested interaction, and diagnostic plots.

**3. TF footprinting of the interaction anchors**

```bash
TFtobias \
  -o ./test_tf \
  --organism hg38 \
  --genome_dir ./genome \
  --atacseq_bam "snakehichiptf/data/example_data/test_atac/MFG1_chr21_chr22_ATAC.bam snakehichiptf/data/example_data/test_atac/SN1_chr21_chr22_ATAC.bam" \
  --enhancer_bedpe "test_output/significant_interactions/Hicdcplus.MFG1chr22.significant_interactions.bedpe" \
  --samples "MFG1 SN1" \
  --threads 12

TFscprinter \
  -o ./test_tf \
  --organism hg38 \
  --genome_dir ./genome \
  --atacseq_bam "snakehichiptf/data/example_data/test_atac/MFG1_chr21_chr22_ATAC.bam snakehichiptf/data/example_data/test_atac/SN1_chr21_chr22_ATAC.bam" \
  --enhancer_bedpe "test_output/significant_interactions/Hicdcplus.MFG1chr22.significant_interactions.bedpe" \
  --samples "MFG1 SN1" \
  --threads 12
```

Expected results (in `./test_tf`): TOBIAS footprint tracks, BINDetect results comparing MFG1 and SN1, bound sites per
sample and aggregate plots in `tobias/MFG1_SN1/`, and scPrinter TF binding scores (`TFBS_scores.csv`) in
`scprinter/MFG1_SN1/seq2print/`. `TFscprinter` trains seq2PRINT models and therefore requires an NVIDIA GPU (it stops
with an error message on machines without one). On first use, scPrinter downloads its hg38 resources (genome, Tn5 bias
model and motif databases) and builds a bias track, about 31 GB in total, into `~/.cache/scprinter`; to store them on a
disk with more space, set `export SCPRINTER_DATA=/path/to/scprinter_cache` before running `TFscprinter`.

TOBIAS BINDetect keeps the output files of all motifs open at the same time, more than the common default limit of
1,024 open files. `TFtobias` raises the limit of the BINDetect job to the hard limit of your account (check it with
`ulimit -Hn`). If BINDetect still stops with `Errno 24: Too many open files`, your hard limit is too low; ask your system
administrator to raise it (a few thousand is enough for the default JASPAR motifs).

The first run of each module builds its Conda environments, which takes most of the time. In a fresh installation with `--threads 12` (Conda environments included), the commands above took about 24 min (Genomesetup), 31–47 min (Snakehichip), 6 min (Diffhichip) and 59 min (TFtobias); later runs reuse the environments and are much faster.

---

## What's new in v0.2.1

* **Reproducibility:** the default peak calling reproduces the published analysis of the human middle frontal gyrus
  and substantia nigra H3K27ac HiChIP data exactly (peaks, calls of all four callers, FRiP and differential results).
  MAPS now uses its own, stricter peaks from its short-range reads (`maps_peaks/`), because the permissive peaks
  used by FitHiChIP and hichipper would make almost every bin a peak bin in the MAPS model.
* **Diffhichip** tests the interactions of any caller or the consensus (`--interactions_bedpe`, alias
  `--consensus_bedpe`; `--min_support`).
* **TFtobias:** `--motifs` accepts motif files or directories; fixed empty bound-site files; raises the open file
  limit for BINDetect (avoids `Errno 24: Too many open files`).
* **TFscprinter:** clear error message without a GPU; robust train/validation split for small test sets; runs on a
  single GPU; works with low-depth data and with scPrinter 3cb30bb.
* The QC summary (`qc/<sample>_hichip_qc.tsv`) reports the correct number of hichipper loops and their median distance
  (before, the header line was counted as a loop).
* `snakehichiptf-ui` explains how to install Streamlit when it is missing.
* **Conda environments** pinned to versions tested in a fresh installation.
* **Test data** for every module (`test_diffhichip/`, `test_atac/`) and a complete test section in this README.
* The HiC-DC+ `.hic` file for Juicebox (`hicdcplus/<sample>/Hicdcplus.<sample>.all_interactions.hic`) is built
  correctly (before, Juicer Tools stopped at the header line of its input and the file was empty; the interaction calls
  were not affected).

---

# Quick Start Guide

SnakeHichipTF provides several high-level commands.

---

## 1️⃣ Genome Setup

Prepare genome indices and restriction fragments.

```bash
Genomesetup \
  --organism hg38 \
  --organism_fasta /path/to/genome.fa \
  -o ./genome \
  --restriction_enzyme mboi \
  --bin_size 5000 \
  --threads 32
```

### Outputs:

* Indexed genome
* Restriction fragment BED
* Precomputed binning files

---

## 2️⃣ HiChIP / PLAC-Seq Processing

Process FASTQ files into interaction matrices and loop calls.

```bash
Snakehichip \
  -i /path/to/input_fastqs/ \
  --genome_dir /path/to/genome \
  -o /path/to/output_directory/ \
  --organism hg38 \
  --bin_size 5000 \
  --threads 32 \
  --downsample_size 50000000
```

### Steps Performed:

1. Read alignment
2. Filtering & deduplication
3. Contact matrix construction
4. Peak calling with MACS2 (two peak sets):
   * `peaks/`: from the HiC-Pro BAM (`-q 0.1 --extsize 200 --nomodel --keep-dup all`), used by FitHiChIP, hichipper and the FRiP QC
   * `maps_peaks/`: from the deduplicated short-range reads of the MAPS preprocessing (`-q 0.01 --extsize 200 --nomodel`), used by MAPS

   A peak file given with `--macs2_peaks` (e.g., from ChIP-seq) replaces both sets.
5. Loop calling (multiple algorithms) and a consensus set of interactions reported by at least two callers
6. Quality control reporting

---

## 3️⃣ Differential HiChIP Analysis

```bash
Diffhichip \
  -s /path/to/sample_sheet.tsv \
  -o /path/to/output_directory/ \
  --threads 16 \
  --bin_size 5000 \
  --fitType mean \
  --fdr 0.05
```

### Inputs:

* Sample sheet describing sample file paths and condition labels, examples are in the data/ folder

### Outputs:

* hicdcdiff results for every tested interaction (log2 fold change, P value, adjusted P value), per chromosome
* Diagnostic plots

---

## 4️⃣ TF Binding Analysis via scPrinter

Run AI-based TF binding inference using ATAC-seq input and loop regions (requires an NVIDIA GPU).

```bash
TFscprinter \
  -o /path/to/output_directory/ \
  --organism hg38 \
  --genome_dir /path/to/genome \
  --atacseq_bam "/path/to/sample.bam" \
  --enhancer_bedpe "/path/to/significant_loops.bedpe" \
  --samples "Sample1" \
  --threads 32
```

### Outputs:

* seq2PRINT trained models
* TFBS bigWig tracks
* Motif scanning results
* TFBS score tables
* Scatter plot comparisons

---

## 5️⃣ ATAC-Seq Footprinting with TOBIAS

```bash
TFtobias \
  -o /path/to/output_directory/ \
  --organism hg38 \
  --genome_dir /path/to/genome \
  --atacseq_bam "/path/to/sample1.bam /path/to/sample2.bam" \
  --enhancer_bedpe "/path/to/sample1.bedpe /path/to/sample2.bedpe" \
  --samples "Sample1 Sample2" \
  --threads 32 \
  --motifs "/path/to/JASPAR2024_CORE_non-redundant_pfms.meme"
```

### Outputs:

* Corrected bigWig tracks
* Footprint regions
* Motif enrichment reports
* TF activity scores

---

# Directory Structure

```
SnakeHichipTF/
│
├── snakehichiptf/
│   ├── workflows/
│   ├── rules/
│   ├── scripts/
│   ├── docs/
│
└── setup.py
```

---

# Documentation

Detailed documentation for each module:

- [Genomesetup](snakehichiptf/docs/Genomesetup.md)
- [Snakehichip](snakehichiptf/docs/Snakehichip.md)
- [Diffhichip](snakehichiptf/docs/Diffhichip.md)
- [TFscprinter](snakehichiptf/docs/TFscprinter.md)
- [TFtobias](snakehichiptf/docs/TFtobias.md)

See the `docs/` directory for command-level explanations.

---

# Recommended Usage Strategy

For large-scale projects:

1. Perform genome setup once.
2. Run Snakehichip for each sample.
3. Aggregate and run Diffhichip if comparing conditions.
4. Perform TFscprinter or TFtobias for mechanistic interpretation.

---

# Contributing

Issues and pull requests are welcome:

[https://github.com/YidanSunResearchLab/SnakeHichipTF](https://github.com/YidanSunResearchLab/SnakeHichipTF)

---

# License

See [LICENSE](LICENSE) for details.
