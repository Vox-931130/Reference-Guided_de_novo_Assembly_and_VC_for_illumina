# 🧬 Viral Illumina Reference-Guided Iterative Assembly Pipeline

This repository provides an automated bioinformatics pipeline specifically designed for **Illumina short-read sequencing data (supporting both Paired-End and Single-End reads)** to perform viral genome assembly and variant calling. By integrating environment auditing, quality filtering, paired-end read synchronization, multi-reference indexing, dynamic best-reference selection, and multi-round iterative consensus assembly, this workflow enables researchers to generate high-accuracy viral consensus genomes (Consensus FASTA) and VCF variant files directly from raw FASTQ files with a single command.

## 📋 Table of Contents

* [Pipeline Architecture](#-pipeline-architecture)
* [Project Directory Structure](#-project-directory-structure)
* [Prerequisites & Dependencies](#-prerequisites--dependencies)
* [Configuration (`config.sh`)](#-configuration-configsh)
* [Quick Start & Usage](#-quick-start--usage)
* [Output Description](#-output-description)
* [Module Scripts Overview](#-module-scripts-overview)

## 🔄 Pipeline Architecture

When the master controller script `main.sh` is executed, the pipeline sequentially orchestrates the core modules in `07_Code/` across six automated stages:

```mermaid
graph TD
    A[01_Data_FASTQ Raw Reads & 04-2_Reference_Data Reference Genomes] --> B(Stage 1: env_check.sh Environment & Dependency Preflight)
    B --> C(Stage 2: fastp_filtering.sh Quality Filtering & FastQC)
    C --> D(Stage 2.5: repair_batch.sh Paired-End Read Synchronization)
    D --> E(Stage 3: ref_prepare.sh Reference Merging & Indexing)
    E --> F(Stage 4: iterative_assembly.sh Best-Ref Selection & Iterative Assembly)
    F --> G(Stage 5 & 6: post_processing.sh Normalization & validation_check.sh Integrity Audit)
    G --> H[Final Consensus FASTA, VCF Variants & Full Audit Reports]
```

1. **Stage 1 — Environment Preflight & Dependency Check (`env_check.sh`)**: Validates directory structure and write permissions, checks required bioinformatics tools, verifies available disk space ($\ge 5\text{ GB}$ recommended), and records system specs, Git metadata, and tool versions.
2. **Stage 2 — Quality Filtering and Trimming (`fastp_filtering.sh`)**: Automatically detects Paired-End (PE) and Single-End (SE) samples, trims low-quality bases using `fastp` (default $Q \ge 20$, minimum length $\ge 50\text{ bp}$), and evaluates filtered reads with `FastQC`.
3. **Stage 2.5 — Paired-End FASTQ Synchronization (`repair_batch.sh`)**: Runs BBMap's `repair.sh` to verify and restore read pairing synchronization across PE FASTQ files, separating singleton reads to prevent downstream alignment errors.
4. **Stage 3 — Reference Genome Preparation & Indexing (`ref_prepare.sh`)**: Merges single or multiple candidate reference genomes from `04-2_Reference_Data(FASTA)/` into a unified `reference.fasta` and builds `BWA` and `Samtools faidx` indices.
5. **Stage 4 — Iterative Assembly & Variant Calling (`iterative_assembly.sh`)**:
   * Performs an initial alignment against the merged reference pool to automatically identify the optimal reference sequence (`best_contig`) based on mapped read counts.
   * Executes up to 3 rounds (`MAX_ITERATIONS=3`) of an iterative loop (`bwa mem` alignment $\rightarrow$ `bcftools` variant calling $\rightarrow$ consensus sequence update), checking the MD5 hash of variant calls between iterations to detect convergence and terminate early when stabilized.
6. **Stage 5 & 6 — Post-Processing & Computational Integrity Audit (`post_processing.sh` & `validation_check.sh`)**: Provides header normalization, coverage depth calculation, VCF quality filtering, and a final pipeline-wide audit covering base composition, mapping statistics, and consensus sequence integrity.

## 📁 Project Directory Structure

Upon executing `main.sh`, the pipeline automatically initializes and maintains the following standardized directory layout (all core scripts reside in `07_Code/`):

```text
Project_Root/
├── 01_Data_FASTQ/                        # [Input] Raw Illumina sequencing files (.fastq / .fq / .gz)
├── 02_FastQC/
│   └── 02-1_clean/                       # [Output] FastQC quality reports for post-filtering clean reads
├── 03_Clean_FASTQ/                       # [Output] Quality-filtered and synchronized clean FASTQ files
├── 04_Reference/
│   ├── 04-1_Merged_Reference(FASTA)/     # [Intermediate] Unified reference genome (reference.fasta) & indices
│   ├── 04-2_Reference_Data(FASTA)/       # [Input] One or more candidate viral reference genomes (.fasta/.fa/.fna)
│   └── 04-3_Temp_Selected_Ref/           # [Temp] Dynamically updated per-sample references across iterations
├── 05_Assembly(FASTA_and_FASTQ)/
│   ├── 05-1_Merged_FASTA_files/          # [Output] Final iterative consensus genomes (*_consensus.fasta)
│   ├── 05-2_Intermediate_product/        # [Intermediate] Per-sample BAMs, VCFs & consensus per iteration
│   └── 05-3_VC/                          # [Output] Final converged variant call files (*.vcf.gz & .csi index)
├── 06_Report/
│   ├── 06-1_All_sample_location/         # [Record] Audit trails of raw, clean, and reference file paths
│   ├── 06-2_Version_History/             # [Record] Snapshots of tool versions, Git commits & hardware specs
│   └── 06-3_Logs/                        # [Record] Master/module logs, fastp reports & final audit logs
├── 07_Code/                              # [Scripts] Core automated pipeline scripts
│   ├── main.sh                           #          Master entry script orchestrating the full pipeline
│   ├── config.sh                         #          Global paths and thread configuration file
│   ├── env_check.sh                      #          Environment preflight, permissions & version audit module
│   ├── fastp_filtering.sh                #          fastp quality filtering & FastQC evaluation module
│   ├── repair_batch.sh                   #          BBMap repair.sh paired-end read synchronization module
│   ├── ref_prepare.sh                    #          Reference merging & BWA/Samtools indexing module
│   ├── iterative_assembly.sh             #          Dynamic best-reference selection & iterative assembly module
│   ├── post_processing.sh                #          Consensus normalization, depth stats & VCF filtering module
│   └── validation_check.sh               #          End-to-end computational integrity & data validity auditor
└── sample_reference_mapping.tsv          # [Output] Master table mapping each sample to its Best_Contig
```

## 🛠 Prerequisites & Dependencies

Ensure the following bioinformatics command-line tools are installed (recommended via Conda / Mamba) and available in your system `PATH`:

* **Core Bioinformatics Tools**:
  * `fastp`: Ultra-fast FASTQ preprocessor for quality filtering and adapter trimming.
  * `fastqc`: Quality control tool for high-throughput sequence data.
  * `bwa`: Short-read aligner (`BWA-MEM`).
  * `samtools`: Utilities for SAM/BAM manipulation, sorting, indexing, and depth calculation.
  * `bcftools`: Utilities for variant calling and consensus sequence generation.
  * `bbmap` (including `repair.sh`): Paired-end FASTQ synchronization tool (optional; skipped automatically by `main.sh` if not installed).

## ⚙️ Configuration (`config.sh`)

Before running the pipeline, review and customize the global variables in `07_Code/config.sh` according to your computing resources:

| Parameter | Default Value | Description |
| :--- | :--- | :--- |
| `THREADS` | `8` | Number of CPU threads allocated for alignment and processing tasks. |
| `REF_DIR` | `${PROJECT_DIR}/04_Reference/04-1_Merged_Reference(FASTA)` | Directory storing the merged reference genome. |
| `REF_GENOME` | `${REF_DIR}/reference.fasta` | File path of the unified reference genome FASTA. |
| `TEMP_REF_DIR` | `${PROJECT_DIR}/04_Reference/04-3_Temp_Selected_Ref` | Temporary directory storing per-sample iterative references. |
| `OUTPUT_DIR` | `${PROJECT_DIR}/05_Assembly(FASTA_and_FASTQ)/05-2_Intermediate_product` | Directory storing sample-level intermediate assembly products. |

> **💡 Advanced Tuning**: To modify the maximum iteration count, edit `MAX_ITERATIONS` in `07_Code/iterative_assembly.sh` (default: `3`). To adjust quality filtering thresholds, edit `--qualified_quality_phred` (default: `20`) and `--length_required` (default: `50`) in `07_Code/fastp_filtering.sh`.

## 🚀 Quick Start & Usage

### Step 1: Place Raw Sequencing Data & Reference Genomes

1. Place your raw Illumina FASTQ files (`.fastq`, `.fq`, `.fastq.gz`, or `.fq.gz`; paired-end files must contain `_R1` / `_R2` identifiers) into `01_Data_FASTQ/`.
2. Place one or more candidate viral reference genomes (`.fasta`, `.fa`, or `.fna`) into `04_Reference/04-2_Reference_Data(FASTA)/`.

### Step 2: Run the Master Pipeline (`main.sh`)

Execute `main.sh` directly from the project root directory:

```bash
bash 07_Code/main.sh
```

During execution, all standard output and error streams are simultaneously logged to `06_Report/06-3_Logs/pipeline_main.log` for real-time monitoring and troubleshooting.

## 📊 Output Description

Once the pipeline completes, primary deliverables and audit records can be found in the following locations:

1. **Final Consensus Genomes (`05_Assembly(FASTA_and_FASTQ)/05-1_Merged_FASTA_files/<sample_name>_consensus.fasta`)**:
   * High-confidence viral whole-genome consensus sequences refined through multi-round iterative mapping.
2. **Final Variant Call Files (`05_Assembly(FASTA_and_FASTQ)/05-3_VC/<sample_name>.vcf.gz`)**:
   * Converged variant call sets relative to each sample's optimal reference contig (accompanied by `.csi` index files and complete `##contig` headers).
3. **Sample-to-Reference Mapping Table (`sample_reference_mapping.tsv`)**:
   * Located in the project root directory, recording the optimal reference sequence (`Best_Contig`) automatically selected for each sample during initial alignment.
4. **Audit Logs & Provenance Records (`06_Report/`)**:
   * `06-2_Version_History/version_*.txt`: Captures tool versions, CPU core counts, and Git commit hashes at runtime.
   * `06-3_Logs/validation_audit_*.txt`: Summarizes final BAM alignment metrics (`samtools flagstat`), average coverage depth, and consensus sequence lengths.

## 🧩 Module Scripts Overview

| Script | Stage | Role | Standalone Execution Syntax |
| :--- | :--- | :--- | :--- |
| `main.sh` | Entrypoint | Orchestrates all six stages and records the master execution log | `bash 07_Code/main.sh` |
| `config.sh` | Config | Centralizes root paths, thread counts, and reference/output variables | Sourced internally by other scripts |
| `env_check.sh` | Stage 1 | Validates directory permissions, dependencies, disk space & versions | `bash 07_Code/env_check.sh` |
| `fastp_filtering.sh` | Stage 2 | Auto-detects PE/SE reads and executes `fastp` trimming + `FastQC` | `bash 07_Code/fastp_filtering.sh` |
| `repair_batch.sh` | Stage 2.5 | Runs BBMap `repair.sh` to batch-synchronize paired-end FASTQ files | `bash 07_Code/repair_batch.sh` |
| `ref_prepare.sh` | Stage 3 | Merges candidate reference FASTAs and builds `BWA`/`Samtools` indices | `bash 07_Code/ref_prepare.sh` |
| `iterative_assembly.sh` | Stage 4 | Selects best reference contig and runs iterative consensus assembly | `bash 07_Code/iterative_assembly.sh` |
| `post_processing.sh` | Stage 5 | Normalizes headers, computes depth stats, and filters single-sample VCFs | `bash 07_Code/post_processing.sh -i <fa> -b <bam> -v <vcf> -o <out>` |
| `validation_check.sh` | Stage 6 | Performs final integrity audit on references, BAM depth & consensus FASTAs | `bash 07_Code/validation_check.sh` |
