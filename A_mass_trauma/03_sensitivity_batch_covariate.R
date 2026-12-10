################################################################################
#        SENSITIVITY - MASS TRAUMA (Axis A): batch as a DESeq2 covariate
################################################################################
#namefile: 03_sensitivity_batch_covariate.R
#creation dt: 10/12/2026
#
# Run after 00_preprocessing.R and 01_DEG.R in the same R session (it reuses
# pre, norm, deg and cfg). The main analysis corrects the uncorrected counts
# with ComBat_seq and then fits ~ condition. Here the estimated batch
# (PC1 > 10) is instead put in the DESeq2 design (~ batch + condition) on the
# uncorrected counts, as recommended by Nygaard et al. (2016). Same IQR gene
# set and same thresholds as the main analysis.

cond <- cfg$condition_col
meta <- norm$meta
meta$batch <- factor(meta$batch)
meta[[cond]] <- factor(meta[[cond]], levels = c("No", "Yes"))

# 1. Balance between estimated batch and PTSD status
tab_bp <- table(Batch = meta$batch, PTSD = meta[[cond]])
print(tab_bp)
print(prop.table(tab_bp, 1))
print(chisq.test(tab_bp))

# 2. DESeq2 on uncorrected counts with the batch as covariate
counts_raw <- pre$counts[, rownames(meta)]
dds_cov <- DESeqDataSetFromMatrix(countData = counts_raw, colData = meta,
                                  design = as.formula(paste("~ batch +", cond)))
dds_cov <- DESeq(dds_cov)
res_cov <- as.data.frame(results(dds_cov, contrast = c(cond, "Yes", "No"),
                                 alpha = cfg$thr_pval))

# Same candidate genes as the main analysis (IQR filter on the main VST)
genes <- rownames(deg$res_filtered)
res_cov <- res_cov[genes, ]
res_main <- deg$res_filtered[genes, ]

sig_cov <- rownames(res_cov)[which(res_cov$padj <= cfg$thr_pval &
                                   abs(res_cov$log2FoldChange) > log2(cfg$thr_fc))]
sig_main <- deg$sig_genes

# 3. Comparison
cat("DEGs main (ComBat_seq):", length(sig_main), "\n")
cat("DEGs covariate model:  ", length(sig_cov), "\n")
cat("Shared:                ", length(intersect(sig_main, sig_cov)), "\n")
cat("Main DEGs recovered (%):", round(100 * mean(sig_main %in% sig_cov), 1), "\n")
cat("Up/down, covariate model:",
    sum(res_cov[sig_cov, "log2FoldChange"] > 0), "/",
    sum(res_cov[sig_cov, "log2FoldChange"] < 0), "\n")
cat("Same sign of log2FC among main DEGs (%):",
    round(100 * mean(sign(res_main[sig_main, "log2FoldChange"]) ==
                     sign(res_cov[sig_main, "log2FoldChange"])), 1), "\n")
cat("Spearman correlation of Wald statistics (all candidate genes):",
    round(cor(res_main$stat, res_cov$stat, method = "spearman", use = "complete.obs"), 3), "\n")
cat("Pearson correlation of log2FC (all candidate genes):",
    round(cor(res_main$log2FoldChange, res_cov$log2FoldChange, use = "complete.obs"), 3), "\n")

# 4. Save the comparison
out <- data.frame(gene = genes,
                  log2FC_main = res_main$log2FoldChange, padj_main = res_main$padj,
                  log2FC_cov = res_cov$log2FoldChange, padj_cov = res_cov$padj,
                  DEG_main = genes %in% sig_main, DEG_cov = genes %in% sig_cov)
write.csv(out, file.path(cfg$output_dir, "tables", "A03_sensitivity_batch_covariate.csv"),
          row.names = FALSE)
