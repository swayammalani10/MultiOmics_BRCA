# Multi-Omics Cancer Subtype Discovery — TCGA-BRCA

An integrative multi-omics analysis pipeline combining RNA-seq transcriptomics and DNA methylation data from 789 BRCA patients to discover cancer subtypes beyond standard PAM50 classification, using Similarity Network Fusion (SNF).

## Key Finding

We identified a novel high-risk patient subgroup (Cluster 3, n=85) with significantly worse survival (median 7 years vs 18-20 years for other clusters, p < 0.0001) that is misclassified as low-risk by standard PAM50 molecular subtyping. Pathway enrichment revealed this group is driven by ECM remodelling, cytoskeletal contractility, immune evasion and neural reprogramming — a multi-mechanism aggressive phenotype invisible to single-platform analysis.

## Project Structure
MultiOmics_BRCA/
├── data/
│   ├── raw/               
│   └── processed/        
├── results/
│   ├── clustering/        
│   ├── survival/         
│   ├── pathway/           
│   └── plots/            
├── scripts/
│   └── pipeline.R         
├── FINDINGS.md            
└── README.md
## Tools and Methods

| Tool | Version | Purpose |
|------|---------|---------|
| TCGAbiolinks | 2.40.0 | TCGA data download |
| SNFtool | 2.3.1 | Multi-omics integration |
| iClusterPlus | 1.47.3 | Integrative clustering |
| ComplexHeatmap | 2.28.0 | Multi-omics visualization |
| survminer | 0.5.2 | Survival analysis |
| clusterProfiler | 4.20.0 | Pathway enrichment |
| org.Hs.eg.db | 3.18.0 | Human genome annotation |
| R | 4.6.0 | Statistical computing |

## Dataset

- Source: The Cancer Genome Atlas (TCGA-BRCA)
- Patients: 789 with matched RNA-seq + 450K methylation data
- RNA-seq: 60,660 genes (STAR counts, GRCh38)
- Methylation: 486,426 CpG sites (Illumina 450K array)
- Clinical: Overall survival, PAM50 subtypes

## Pipeline Steps

1. Data download via TCGAbiolinks from GDC portal
2. Sample matching across omics layers (789 common patients)
3. Feature selection — top 5,000 most variable genes and CpG sites
4. Log2 normalization of RNA-seq counts
5. SNF integration (K=20, alpha=0.5, 20 iterations)
6. Spectral clustering — optimal k=4 subtypes
7. Validation against known PAM50 subtypes
8. Kaplan-Meier survival analysis (log-rank test)
9. GO Biological Process pathway enrichment (clusterProfiler)

## Results

### Subtype Discovery
| Cluster | n | PAM50 Enrichment | Median Survival |
|---------|---|-----------------|-----------------|
| Cluster 1 | 314 | Luminal (mixed) | 18 years |
| Cluster 2 | 260 | HER2 (89% pure) | Not reached |
| Cluster 3 | 85 | Mixed — HIGH RISK | 7 years |
| Cluster 4 | 129 | Basal (96% pure) | 20 years |

### Survival Analysis
Log-rank test: Chi-squared = 24, p = 3e-05

### Pathway Enrichment (Cluster 3 vs Cluster 1)
- 199 significantly enriched GO terms (p.adj < 0.05)
- Top pathways: muscle system process, ECM organization, humoral immune response, hormone metabolism, neural reprogramming

## How to Run

### Prerequisites
```r
install.packages("BiocManager")
BiocManager::install(c("TCGAbiolinks", "SNFtool", "ComplexHeatmap",
                       "survminer", "clusterProfiler", "org.Hs.eg.db"))
install.packages(c("umap", "Rtsne", "matrixStats"))
```

### Run pipeline
```r
setwd("path/to/MultiOmics_BRCA")
source("scripts/pipeline.R")
```

## Biological Significance

This analysis demonstrates that multi-omics integration reveals clinically meaningful patient subgroups that single-platform classification misses. The novel high-risk Cluster 3 represents approximately 11% of BRCA patients who may benefit from more aggressive treatment protocols, with targetable pathways in ECM remodelling and immune modulation.

See FINDINGS.md for complete biological interpretation.

## Author

Swayam Malani | Biotechnology, MIT World Peace University, Pune
GitHub: github.com/swayammalani10

