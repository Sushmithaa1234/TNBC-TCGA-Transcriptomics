# Transcriptional Alterations in Triple-Negative Breast Cancer: Differential Expression, Functional Enrichment and Co-Expression Network Analysis of TCGA-BRCA

A reproducible transcriptomic analysis of Triple-Negative Breast Cancer (TNBC) using bulk RNA-sequencing data from The Cancer Genome Atlas (TCGA-BRCA). This repository presents an end-to-end computational workflow for differential expression analysis, functional enrichment, co-expression network construction, hub gene identification, and survival analysis using clinically annotated TNBC samples.

---

# Overview

Triple-Negative Breast Cancer (TNBC) is an aggressive subtype of breast cancer characterized by the absence of estrogen receptor (ER), progesterone receptor (PR), and HER2 expression. Although numerous transcriptomic studies have characterized TNBC, understanding how differential expression, biological pathways, and co-expression networks collectively describe the disease remains valuable for interpreting its molecular landscape.

This project implements a fully reproducible RNA-seq analysis pipeline using publicly available TCGA-BRCA data. Rather than focusing on individual biomarkers, the study integrates multiple complementary analyses to characterize transcriptional changes associated with TNBC.

---

# Study Objectives

This project aimed to:

- Identify genes differentially expressed between TNBC tumors and normal breast tissue.
- Characterize biological processes enriched among dysregulated genes.
- Construct a TNBC-specific gene co-expression network.
- Identify highly connected hub genes within the network.
- Evaluate whether highly connected hub genes are associated with overall survival.

---

# Dataset

**Data source**

The Cancer Genome Atlas (TCGA-BRCA)

**Data type**

- RNA-seq gene expression (STAR Counts)
- Clinical annotations

**Sample selection**

Clinical annotations were used to identify patients with:

- ER-negative
- PR-negative
- HER2-negative disease

Only primary tumors were retained, with one sample per patient.

| Sample | Number |
|---------|-------:|
| TNBC tumors | 115 |
| Normal breast tissue | 113 |
| Total analyzed samples | 228 |

Following low-count filtering, **26,552 genes** were retained for downstream analyses.

---

# Analysis Workflow

```
TCGA-BRCA
      │
Clinical filtering
      │
TNBC vs Normal
      │
Low-count filtering
      │
Variance Stabilizing Transformation
      │
Differential Expression (DESeq2)
      │
Gene Ontology Enrichment
      │
TNBC Co-expression Network
      │
Hub Gene Identification
      │
Survival Analysis
```

---

# Results

## Differential Expression

Differential expression analysis was performed using **DESeq2** with **ashr log2 fold-change shrinkage**.

Genes were considered differentially expressed using:

- adjusted p-value < 0.05
- |log2FoldChange| > 2

A total of **3,016 differentially expressed genes (DEGs)** were identified.

| Category | Number |
|----------|-------:|
| Total DEGs | 3,016 |
| Upregulated | 1,756 |
| Downregulated | 1,260 |

Among the highest-ranked upregulated genes were several canonical regulators of mitosis and cell-cycle progression, including:

- TPX2
- CDCA8
- AURKA
- PLK1
- CDC20
- CCNB1
- NUF2
- UBE2C

---

## Functional Enrichment

Gene Ontology Biological Process enrichment identified multiple significantly enriched pathways.

The dominant biological themes included:

- Cell cycle progression
- Nuclear division
- Chromosome segregation
- Mitotic spindle checkpoint signaling
- Humoral immune response
- GPCR-mediated signaling
- Neuropeptide signaling

Overall, functional enrichment demonstrated that proliferative and mitotic programs represent the predominant transcriptional signature associated with TNBC.

---

## TNBC Co-expression Network

A TNBC-specific gene co-expression network was constructed using Pearson correlation coefficients between differentially expressed genes.

Network edges were defined using:

- Pearson correlation
- |r| ≥ 0.70

Hub genes were identified using degree centrality.

The highest-ranked hub genes included:

- EBF3
- EPAS1
- TNS2
- ABCA8
- CAV1
- EBF1
- PDE2A
- PREX2
- PALMD
- AKAP12

Unlike the genes identified through differential expression analysis, the highest-ranked hub genes were predominantly associated with structural organization, stromal biology, vascular regulation, and cell–microenvironment interactions.

---

## Survival Analysis

The ten highest-ranked hub genes were evaluated using Cox proportional hazards regression.

None of the evaluated hub genes demonstrated statistically significant associations with overall survival within the TNBC cohort.

These findings suggest that network centrality alone does not necessarily imply prognostic significance.

---

# Biological Interpretation

The different analytical approaches describe complementary aspects of the TNBC transcriptome.

Differential expression and Gene Ontology enrichment consistently identify activation of proliferative and mitotic programs as the dominant molecular signature distinguishing TNBC from normal breast tissue.

In contrast, co-expression network analysis highlights a distinct group of highly connected genes involved in structural organization, vascular biology, and stromal regulation. Although these genes occupy central positions within the TNBC co-expression network, they were not individually associated with overall survival in this cohort.

Together, these analyses demonstrate how differential expression, pathway enrichment, and network topology provide complementary perspectives for interpreting transcriptomic alterations in TNBC.

---

# Repository Structure

```
.
├── code/
│   ├── TNBC_Transcriptomic_Analysis.R
|
├── figures/
├── results/
├── docs/
├── README.md
└── LICENSE
```

---

# Software

The analysis was performed in **R** using:

- TCGAbiolinks
- DESeq2
- clusterProfiler
- org.Hs.eg.db
- WGCNA
- survival
- survminer
- ggplot2
- pheatmap

---

# Reproducibility

All analyses are fully reproducible using the scripts provided in this repository.

Raw TCGA data are downloaded directly through **TCGAbiolinks** and are therefore not distributed with this repository.

---

# Citation

If you use this repository, please cite:

**Sushmithaa Chandrasekar.**

*Transcriptional Alterations in Triple-Negative Breast Cancer: Differential Expression, Functional Enrichment and Co-Expression Network Analysis of TCGA-BRCA.*

*(Preprint DOI will be added upon publication.)*

---

# License

This project is released under the MIT License.
