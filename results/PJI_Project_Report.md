# Project Report: In Silico Identification of Candidate Molecular Biomarkers Associated with Periprosthetic Joint Infection

## 1. Abstract and Objective
This study presents an independent, reproducible computational reanalysis of public human RNA sequencing data (GEO accession: GSE255786) to identify transcriptomic signatures distinguishing periprosthetic joint infection (PJI) from aseptic implant failure (AF). By applying differential gene expression modeling, functional enrichment analysis, and receiver operating characteristic (ROC) evaluation across 93 clinical samples, this analysis characterizes the host immune response to active joint infection and evaluates candidate diagnostic biomarkers requiring future wet-lab validation.

---

## 2. Methods

### Data Acquisition and Cohort Alignment
Raw gene-level count data (`GSE255786_gene_counts.txt.gz`) and sample metadata were retrieved from the NCBI Gene Expression Omnibus (GEO) for GSE255786. The dataset comprises 93 human joint tissue RNA-seq samples retained after low mapped-read exclusions in the original study, consisting of 53 PJI samples and 40 AF samples. Clinical group assignments were extracted from Supplementary Table 2 (`NIHMS1792307-supplement-1.xlsx`). During metadata alignment, one clinical record contained a malformed floating-point identifier (`261.833333333333`, group PJI, *Cutibacterium acnes* >100) corresponding to sample `262` in both the GEO metadata and raw count matrix. This identifier was provisionally corrected to `262` while preserving the original string in the project record to ensure full sample matching across all 93 samples.

### Count Matrix Processing and Quality Control
The initial count matrix contained 23,398 rows across 93 samples. Because 52 rows represented 49 duplicated gene symbols across distinct genomic coordinates, `make.unique()` was applied to generate unique technical row identifiers while retaining full original genomic annotations (`GeneId`, `GeneName`, `GeneBiotype`, `Chromosome`, `Start`, `End`, `Length`). Features with fewer than 10 total raw counts across all samples were filtered out, retaining 21,931 features for downstream modeling.

Quality control assessments were conducted prior to hypothesis testing:
* **Technical Metadata Inspection:** Recorded GEO technical variables (including instrument model, library selection, and processing protocols) were constant across all 93 samples and were therefore excluded as model covariates.
* **Size Factor Estimation:** DESeq2 median-of-ratios size factors ranged from 0.2412 to 6.5885, with higher size factors skewed toward AF samples and lower size factors toward PJI samples, reflecting compositional differences between infected and aseptic tissues.
* **Principal Component Analysis (PCA):** Variance-stabilized transformation (`vst`, `blind = TRUE`) was performed, and PCA on the top 500 most variable genes showed strong separation between PJI and AF samples along PC1 (45.3% variance explained) and secondary dispersion along PC2 (14.3% variance explained).
* **Outlier Assessment:** Cook's distance diagnostics identified 434 features with influential observations driven by biological heterogeneity across severe infection cases; these were handled via DESeq2's built-in trimmed-mean outlier replacement without removing clinical samples.

### Differential Expression and Functional Analysis
Differential expression analysis was performed in R using `DESeq2` with the design formula `~ group`, setting `AF` as the reference level so positive log2 fold changes represent upregulation in PJI. Multiple-testing correction was applied using the Benjamini-Hochberg false discovery rate (FDR) procedure. Genes meeting $| \log_2 \text{Fold Change} | > 1$ and $p_{\text{adj}} < 0.05$ were classified as significantly differentially expressed.

Gene Ontology (GO) Biological Process enrichment was conducted on significantly upregulated genes using `clusterProfiler` and `org.Hs.eg.db` (Benjamini-Hochberg $p_{\text{adj}} < 0.05$). Diagnostic classification potential for top candidate markers was evaluated using ROC curves and Area Under the Curve (AUC) metrics with 95% DeLong confidence intervals via the `pROC` package.

---

## 3. Results

### Global Transcriptomic Shifts
Out of 21,929 features with nonzero total read counts, 9,349 genes met the exploratory threshold of $p_{\text{adj}} < 0.1$ (5,118 upregulated and 4,231 downregulated in PJI). Applying stricter dual thresholds ($p_{\text{adj}} < 0.05$ and $| \log_2 \text{FC} | > 1$) revealed a pronounced asymmetry toward gene upregulation in PJI relative to AF. Hierarchical clustering of the top 30 differentially expressed genes demonstrated clean separation between AF and PJI patient cohorts.

### Key Candidate Genes and Literature Comparison
Independent reanalysis confirmed strong upregulation of candidate markers highlighted in the original publication alongside top statistical hits from this pipeline:

| Gene Symbol | Base Mean | Log2 Fold Change (PJI vs AF) | Adjusted p-value ($p_{\text{adj}}$) | Biological Role / Context |
| :--- | :--- | :--- | :--- | :--- |
| **S1PR2** | 9485.03 | 8.22 | $< 1.0 \times 10^{-300}$ | Sphingosine-1-phosphate receptor; immune cell trafficking and inflammation |
| **NKX3-1** | 2832.84 | 10.45 | $8.83 \times 10^{-307}$ | Homeobox transcription factor; top statistical hit in PJI cohort |
| **IL1B** | 897.59 | 5.32 | $2.66 \times 10^{-48}$ | Core pro-inflammatory cytokine driving acute infection response |
| **F7** | 27.17 | 7.04 | $1.40 \times 10^{-44}$ | Coagulation factor VII; tissue factor pathway activation (published marker) |
| **FCRL4** | 9.28 | 5.05 | $2.56 \times 10^{-31}$ | Fc receptor-like protein 4; mucosal/tissue B-cell response (published marker) |
| **CCL20** | 40.96 | 6.19 | $1.87 \times 10^{-26}$ | Chemokine ligand 20; lymphocyte and neutrophil recruitment (published marker) |
| **IL6** | 25.19 | 3.80 | $6.09 \times 10^{-16}$ | Pro-inflammatory cytokine and acute-phase mediator |
| **CXCL10** | 17.01 | 2.35 | $1.40 \times 10^{-7}$ | Interferon-gamma inducible chemokine |
| **TNF** | 46.01 | 1.35 | $3.85 \times 10^{-7}$ | Tumor necrosis factor; systemic and local inflammatory regulator |
| **S100A8** | 1588.68 | 1.66 | $1.98 \times 10^{-4}$ | Calprotectin subunit; abundant neutrophil inflammatory marker |

### Pathway Enrichment and Biomarker Classification
GO Biological Process enrichment of upregulated genes confirmed strong overrepresentation of innate immune and bacterial defense pathways, including:
* `GO:0002237`: response to molecule of bacterial origin ($p_{\text{adj}} = 4.25 \times 10^{-12}$, 81 genes)
* `GO:0032496`: response to lipopolysaccharide ($p_{\text{adj}} = 2.47 \times 10^{-11}$, 76 genes)
* `GO:0071219`: cellular response to molecule of bacterial origin ($p_{\text{adj}} = 1.30 \times 10^{-9}$, 59 genes)
* `GO:0071216`: cellular response to biotic stimulus ($p_{\text{adj}} = 5.87 \times 10^{-9}$, 61 genes)

In ROC classification analysis using variance-stabilized expression values, `S1PR2` achieved an AUC of **0.9976** (95% CI: 0.9926 to 1.0000) in distinguishing PJI from AF samples within this cohort.

---

## 4. Discussion and Limitations
This independent computational analysis demonstrates that periprosthetic joint infection induces a massive, coordinated transcriptional shift dominated by bacterial response pathways, neutrophil recruitment, and pro-inflammatory cytokine signaling. Our pipeline independently recovered key markers reported in the primary study (`F7`, `FCRL4`, and `CCL20`) while identifying high-performing individual classifiers such as `S1PR2`.

### Key Methodological Limitations
1. **Computational Discovery vs. Clinical Validation:** All findings represent in silico candidates derived from bulk RNA-seq counts. High AUC performance within the discovery dataset (`GSE255786`) does not guarantee clinical generalizability. Independent external cohorts and protein-level validation (such as synovial fluid ELISA) are required before clinical translation.
2. **Unmodeled Technical Variation:** Because GEO metadata fields were uniform across samples, batch effects or RNA degradation differences could not be explicitly modeled as covariates in the `~ group` design. Additionally, systematic differences in DESeq2 size factors between AF and PJI suggest underlying library composition differences inherent to infected versus aseptic tissues.
3. **Sample Metadata Discrepancy:** Sample `262` required an inferred correction from a malformed spreadsheet value (`261.833333333333`) in the supplementary clinical table.
4. **Gene Symbol Duplication:** The raw count matrix utilized gene symbols rather than stable Ensembl identifiers, necessitating technical deduplication (`make.unique`) for 49 duplicated symbols.
