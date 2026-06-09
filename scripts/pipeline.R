#!/usr/bin/env Rscript
# =============================================================
# Multi-Omics Cancer Subtype Discovery Pipeline
# Author: Swayam Malani
# Institution: MIT World Peace University, Pune
# Date: June 2026
# Description: SNF-based integration of RNA-seq and DNA methylation
#              data from TCGA-BRCA to discover cancer subtypes
# =============================================================

library(TCGAbiolinks)
library(SummarizedExperiment)
library(SNFtool)
library(ComplexHeatmap)
library(survival)
library(survminer)
library(clusterProfiler)
library(org.Hs.eg.db)
library(circlize)
library(matrixStats)
library(dplyr)

setwd("G:/work/MultiOmics_BRCA")

cat("Step 1: Loading preprocessed data...\n")
rna_common  <- readRDS("data/processed/rna_common.rds")
meth_common <- readRDS("data/processed/meth_common.rds")
common_samples <- readRDS("data/processed/common_samples.rds")

cat("Step 2: Feature selection...\n")
rna_log <- log2(rna_common + 1)
rna_var <- rowVars(rna_log)
rna_filtered <- rna_log[order(rna_var, decreasing=TRUE)[1:5000], ]

meth_complete <- meth_common[complete.cases(meth_common), ]
meth_var <- rowVars(meth_complete)
meth_filtered <- meth_complete[order(meth_var, decreasing=TRUE)[1:5000], ]

cat("Step 3: SNF integration...\n")
K <- 20; alpha <- 0.5; T_iter <- 20
dist_rna  <- dist2(as.matrix(t(rna_filtered)),  as.matrix(t(rna_filtered)))
dist_meth <- dist2(as.matrix(t(meth_filtered)), as.matrix(t(meth_filtered)))
aff_rna   <- affinityMatrix(dist_rna,  K, alpha)
aff_meth  <- affinityMatrix(dist_meth, K, alpha)
fused_matrix <- SNF(list(aff_rna, aff_meth), K, T_iter)

cat("Step 4: Spectral clustering...\n")
clusters_4 <- spectralClustering(fused_matrix, 4)
cat("Cluster distribution:\n")
print(table(clusters_4))

cat("Step 5: Survival analysis...\n")
rna_data <- readRDS("data/processed/BRCA_RNAseq.rds")
clinical <- as.data.frame(colData(rna_data))
rna_barcodes <- substr(rownames(clinical), 1, 12)
clinical_common <- clinical[match(common_samples, rna_barcodes), ]

survival_data <- data.frame(
    sample = common_samples,
    cluster4 = clusters_4,
    days = clinical_common$days_to_death,
    vital_status = clinical_common$vital_status
)
survival_data$days[is.na(survival_data$days)] <-
    clinical_common$days_to_last_follow_up[is.na(survival_data$days)]
survival_data$status <- ifelse(survival_data$vital_status == "Dead", 1, 0)
survival_data <- survival_data[!is.na(survival_data$days), ]

surv_obj <- Surv(survival_data$days, survival_data$status)
fit4 <- survfit(surv_obj ~ cluster4, data=survival_data)

png("results/survival/KM_cluster4.png", width=1200, height=900, res=150)
ggsurvplot(fit4, data=survival_data, pval=TRUE, risk.table=TRUE,
           title="Overall Survival by Multi-Omics Cluster",
           palette=c("#E41A1C","#377EB8","#4DAF4A","#984EA3"))
dev.off()

cat("Step 6: Pathway enrichment...\n")
cluster3_idx <- which(clusters_4 == 3)
cluster1_idx <- which(clusters_4 == 1)
fold_change  <- rowMeans(rna_filtered[, cluster3_idx]) -
                rowMeans(rna_filtered[, cluster1_idx])
deg_genes    <- sub("\\..*", "", names(sort(fold_change, decreasing=TRUE)[1:500]))
gene_ids     <- bitr(deg_genes, fromType="ENSEMBL",
                     toType="ENTREZID", OrgDb=org.Hs.eg.db)
ego <- enrichGO(gene=gene_ids$ENTREZID, OrgDb=org.Hs.eg.db,
                ont="BP", pAdjustMethod="BH",
                pvalueCutoff=0.05, readable=TRUE)

png("results/pathway/GO_cluster3_vs_cluster1.png", width=1400, height=1000, res=150)
dotplot(ego, showCategory=20,
        title="GO Biological Processes — Cluster 3 vs Cluster 1")
dev.off()

cat("Pipeline complete! Check results/ folder for outputs.\n")

