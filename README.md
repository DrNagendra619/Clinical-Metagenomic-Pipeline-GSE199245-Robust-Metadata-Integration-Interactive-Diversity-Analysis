# Clinical-Metagenomic-Pipeline-GSE199245-Robust-Metadata-Integration-Interactive-Diversity-Analysis
Clinical Metagenomic Pipeline GSE199245 Robust Metadata Integration  Interactive Diversity Analysis In R Studio
# Clinical Metagenomic Pipeline: GSE199245 (MET4-IO Trial)

![R](https://img.shields.io/badge/Language-R-blue)
![Bioinformatics](https://img.shields.io/badge/Field-Bioinformatics-green)
![Status](https://img.shields.io/badge/Status-Complete-success)

## 📌 Project Overview

This repository contains a fully automated **Exploratory Data Analysis (EDA) Pipeline** for the **GSE199245** clinical microbiome dataset.

The study investigates the effects of **Microbial Ecosystem Therapeutics (MET4)** combined with immune checkpoint inhibitors in patients with advanced solid tumors. The pipeline processes 16S rRNA amplicon sequencing data to visualize how the gut microbiome shifts from **Baseline** to **During Treatment** and **Post Treatment**.

**Data Source:** [NCBI GEO: GSE199245](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199245)

## ⚙️ Key Features

* **🔄 Automated Data Retrieval:** The script bypasses manual downloads by connecting directly to the NCBI FTP server to fetch Count Tables (`.csv.gz`) and Series Matrix Metadata (`.txt.gz`).
* **🔗 Robust ID Bridging:** Implements custom Regex logic to map mismatched Sample IDs between internal lab codes (e.g., `A001_181219`) and public NCBI accessions (e.g., `MET4-A-001`).
* **🏥 Clinical Grouping:** Automatically parses sample titles to categorize patients into trial stages: `Baseline`, `During_Tx`, and `Post_Tx`.
* **🧹 Data Sanitation:** Includes strict numeric validation to prevent "non-numeric matrix" errors common in public datasets.
* **📊 Dual-Format Export:** Generates both high-resolution static plots (`.png`) for publication and interactive web-based visualizations (`.html`) for exploration.

## 🛠️ Prerequisites

The analysis runs in **R** (version 4.0+) and requires the following libraries:

```r
# Core Analysis
install.packages("vegan")
install.packages("ggplot2")

# Visualization & Interaction
install.packages("plotly")
install.packages("DT")
install.packages("htmlwidgets")

# Bioconductor Packages (Phyloseq)
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("phyloseq")
