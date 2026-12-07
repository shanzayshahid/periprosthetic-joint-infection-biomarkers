# periprosthetic-joint-infection-biomarkers
Independent bioinformatics research analyzing RNA-seq data to identify candidate molecular biomarkers associated with periprosthetic joint infection

# In Silico Identification of Candidate Molecular Biomarkers Associated with Periprosthetic Joint Infection

### Bioinformatics Research Project

## Overview

Periprosthetic joint infection (PJI) is a serious complication of joint replacement surgery. Distinguishing infection-related implant failure from aseptic (non-infectious) mechanical failure can be challenging, despite requiring different clinical management approaches.

This project investigates differences in gene expression between infected and non-infected joint tissue samples to identify potential molecular biomarkers associated with PJI.

Using publicly available RNA sequencing data, I developed an independent bioinformatics workflow in R to perform differential gene expression analysis, investigate immune-related biological pathways, and evaluate candidate biomarkers.

## Research Objectives

- Identify differentially expressed genes between infected and non-infected joint tissue samples.
- Investigate biological pathways associated with infection-related immune responses.
- Evaluate candidate genes for their potential to distinguish PJI from aseptic mechanical failure.

## Dataset

**Source:** NCBI Gene Expression Omnibus (GEO)  
**Accession:** GSE255786  
**Sample size:** 93 human joint tissue samples

- 53 infected samples
- 40 non-infected samples involving mechanical failure

## Computational Methods

The analysis was conducted in R and included:

- Data preprocessing and quality control
- Gene count matrix cleaning and clinical metadata matching
- Sample-level normalization and sequencing quality assessment
- Differential gene expression analysis using DESeq2
- Principal Component Analysis (PCA)
- Hierarchical clustering
- Heatmap and volcano plot visualization
- Biological pathway enrichment analysis
- Candidate biomarker evaluation using ROC curves and AUC analysis

## Key Findings

**1. Immune Response Patterns**

Infected joint samples demonstrated increased expression of genes associated with bacterial recognition and inflammatory responses, including IL1B, IL6, and CCL20.

**2. Previously Identified Biomarkers**

The independent analysis recovered several genes also highlighted in the original research, including F7, FCRL4, and CCL20.

**3. Candidate Biomarker: S1PR2**

S1PR2 demonstrated strong classification performance within the analyzed dataset, achieving an AUC of 0.998 when distinguishing infected from non-infected samples.

This finding is preliminary and requires validation in independent patient cohorts before any clinical application can be considered.

## Repository Structure

- `paper/`: Independent research paper
- `scripts/`: R scripts used throughout the analysis
- `figures/`: Data visualizations and analytical results
- `results/`: Summary outputs from the analysis

## Visualizations

### Principal Component Analysis
![PCA Plot](figures/02_pca_plot.png)

### Differential Gene Expression
![Volcano Plot](figures/03_volcano_plot.png)

### Top 30 Differentially Expressed Genes
![Gene Expression Heatmap](figures/04_top30_heatmap.png)

### S1PR2 Candidate Biomarker Evaluation
![S1PR2 ROC Curve](figures/05_S1PR2_roc_curve.png)

## Limitations

This study is a computational reanalysis of publicly available patient data. Findings are exploratory and do not establish clinical diagnostic performance. Independent cohort validation and further experimental investigation are necessary to assess the potential clinical relevance of identified candidate biomarkers.

## Tools & Technologies

R | DESeq2 | Bioconductor | RNA Sequencing | Differential Gene Expression | PCA | Statistical Analysis | Bioinformatics

## Acknowledgments

Dataset obtained from the NCBI Gene Expression Omnibus (GSE255786).

This project was independently developed as an exploration of computational biology and its potential applications in translational research and patient care.
