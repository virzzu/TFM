# Identification of Amyloidogenic BAP-like Sequences in the Human Gut Microbiome

![Bioinformatics](https://img.shields.io/badge/Field-Bioinformatics-blue)
![Nextflow](https://img.shields.io/badge/Workflow-Nextflow-green)
![Python](https://img.shields.io/badge/Language-Python-yellow)
![DeepLearning](https://img.shields.io/badge/Analysis-Deep%20Learning-orange)

## 📌 Project Overview
This Master’s Thesis (TFM) aims to develop a bioinformatics pipeline to identify **Biofilm Associated Proteins (BAP)** with amyloidogenic potential within the human intestinal microbiome. 

Recent studies suggest a link between bacterial amyloids and the aggregation of proteins involved in neurodegenerative diseases like **Parkinson’s Disease (PD)**. This project focuses on quantifying the "amyloid load" in the gut microbiota of PD patients compared to healthy controls.

---

## 🔬 Scientific Context: The Gut-Brain Axis
The pipeline targets BAP sequences that can misfold into amyloid-like structures. By analyzing **Whole Genome Shotgun (WGS)** metagenomic data, we aim to establish a "Propensity Index" for Parkinson's disease based on the microbial amyloid profile.



---

## 🛠️ Pipeline Architecture
The workflow is implemented in **Nextflow** for scalability and reproducibility, following these main stages:

1.  **Pre-processing & QC:**
    * Quality control using `FastQC` and `MultiQC`.
    * Trimming and adapter removal via `fastp`.
    * **Host Depletion:** Removal of human DNA reads by mapping against the `GRCh38` reference genome using `Bowtie2`.
2.  **BAP Identification & Functional Scoring:**
    * Homology search using `Blastp` against a custom BAP seed database (based on *S. aureus* and other reference amiloide proteins).
    * **Deep Learning Scoring:** Evaluation of amyloidogenic potential using a specialized DL model.
3.  **Taxonomic Mapping:**
    * Integration with **HRGMv2 (Human Reference Gut Microbiome)**.
    * Mapping identified proteins to specific bacterial species using the `HRGMv2_Unique_Proteins.taxonomic_map.tsv`.
4.  **Differential Analysis:**
    * Correlation between amyloid sequence abundance and Parkinson’s disease stages.

---

## 📊 Data Sources
* **Reference Genomes:** [HRGMv2](https://github.com/GRYlab/HRGM) (Human Reference Gut Microbiome).
* **Metagenomic Samples:** Public repositories (ENA, MGnify) and private research cohorts.
* **Curated Data:** `curatedMetagenomicData` R package.

---

## 🚀 Getting Started

### Prerequisites
* Nextflow (>= 22.10.0)
* Conda
* Python 3.9+ (with Pandas, numpy)
* PyTorch >=2.6
* Blastp, Bowtie2, CD-Hit, Metaphlan4.2

Component | Specification | Deployment Role
--- | --- | ---
GPU | NVIDIA Quadro P620 (2GB VRAM) | Inference for FA-Amy
CPU/RAM | 64-core / 61GB Free RAM | ESM-C Feature Extraction
CUDA | Version 13.0 | Modern driver stack
OS | Linux | Server-side execution

### Installation
```bash
git clone [https://github.com/your-username/BAP-Parkinson-Pipeline.git](https://github.com/your-username/BAP-Parkinson-Pipeline.git)
cd BAP-Parkinson-Pipeline
```
