
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

prepared_dir <- args[1]
output_dir <- args[2]

# ------------------------------------------------------------
# 1. LOAD VERIFIED INPUTS
# ------------------------------------------------------------

counts_df <- read.csv(
    file.path(
        prepared_dir,
        "GSE276544_BOOST_raw_counts.csv"
    ),
    check.names = FALSE,
    stringsAsFactors = FALSE
)

meta <- read.csv(
    file.path(
        prepared_dir,
        "GSE276544_BOOST_metadata.csv"
    ),
    colClasses = c(participant = "character"),
    stringsAsFactors = FALSE
)

gene_ids <- counts_df$gene_id

counts <- as.matrix(
    counts_df[, -1, drop = FALSE]
)

rownames(counts) <- gene_ids
rownames(meta) <- meta$gsm

stopifnot(
    nrow(counts) == 44379,
    ncol(counts) == 32,
    nrow(meta) == 32,
    !anyDuplicated(rownames(counts)),
    identical(colnames(counts), rownames(meta)),
    all(is.finite(counts)),
    all(counts >= 0),
    all(counts == floor(counts))
)

meta$participant <- factor(meta$participant)

meta$timepoint <- factor(
    meta$timepoint,
    levels = c("D0", "D1", "D3", "D7")
)

meta$batch <- factor(meta$batch)

stopifnot(!anyNA(meta$timepoint))

cat("\n--- VERIFIED ANALYSIS INPUT ---\n")

cat("Genes:", nrow(counts), "\n")
cat("Samples:", ncol(counts), "\n")
cat("Participants:", nlevels(meta$participant), "\n")
cat("Exact metadata alignment: TRUE\n")

# ------------------------------------------------------------
# 2. SAMPLE-LEVEL QUALITY CONTROL
# ------------------------------------------------------------

qc <- data.frame(
    gsm = meta$gsm,
    participant = meta$participant,
    timepoint = meta$timepoint,
    batch = meta$batch,
    library_size = colSums(counts),
    detected_genes = colSums(counts > 0),
    zero_fraction = colMeans(counts == 0)
)

lower_iqr <- function(x) {
    unname(quantile(x, 0.25) - 1.5 * IQR(x))
}

upper_iqr <- function(x) {
    unname(quantile(x, 0.75) + 1.5 * IQR(x))
}

library_threshold <- lower_iqr(qc$library_size)
detected_threshold <- lower_iqr(qc$detected_genes)
zero_threshold <- upper_iqr(qc$zero_fraction)

qc$low_library_size <- (
    qc$library_size < library_threshold
)

qc$low_detected_genes <- (
    qc$detected_genes < detected_threshold
)

qc$high_zero_fraction <- (
    qc$zero_fraction > zero_threshold
)

qc$count_qc_flag <- (
    qc$low_library_size |
    qc$low_detected_genes |
    qc$high_zero_fraction
)

cat("\n--- COUNT-BASED SAMPLE QC ---\n")

cat("Library size threshold:", library_threshold, "\n")
cat("Detected genes threshold:", detected_threshold, "\n")
cat("Zero fraction threshold:", zero_threshold, "\n")

cat(
    "Flagged samples:",
    sum(qc$count_qc_flag),
    "\n"
)

# ------------------------------------------------------------
# 3. LONGITUDINAL DESIGN
# ------------------------------------------------------------

design <- model.matrix(
    ~ participant + timepoint,
    data = meta
)

design_rank <- qr(design)$rank

stopifnot(
    design_rank == ncol(design),
    identical(rownames(design), colnames(counts))
)

cat("\n--- LONGITUDINAL DESIGN ---\n")

cat(
    "Design dimensions:",
    paste(dim(design), collapse = " x "),
    "\n"
)

cat("Design rank:", design_rank, "\n")

cat(
    "Residual degrees of freedom:",
    nrow(design) - design_rank,
    "\n"
)

# ------------------------------------------------------------
# 4. EXPRESSION FILTERING
# ------------------------------------------------------------

dge <- DGEList(
    counts = counts,
    samples = meta
)

# Filter using timepoint groups rather than participant
# effects to avoid overly permissive filtering.

keep <- filterByExpr(
    dge,
    group = meta$timepoint,
    min.count = 10,
    min.total.count = 15
)

stopifnot(any(keep))

genes_before <- nrow(dge)

dge <- dge[
    keep,
    ,
    keep.lib.sizes = FALSE
]

genes_after <- nrow(dge)

cat("\n--- GENE FILTERING ---\n")

cat("Genes before filtering:", genes_before, "\n")
cat("Genes after filtering:", genes_after, "\n")
cat("Genes removed:", genes_before - genes_after, "\n")

cat(
    "Retained percentage:",
    round(100 * genes_after / genes_before, 2),
    "\n"
)

# ------------------------------------------------------------
# 5. TMM NORMALIZATION
# ------------------------------------------------------------

dge <- calcNormFactors(
    dge,
    method = "TMM"
)

norm_factors <- dge$samples$norm.factors

stopifnot(
    all(is.finite(norm_factors)),
    all(norm_factors > 0)
)

qc$filtered_library_size <- dge$samples$lib.size
qc$TMM_factor <- norm_factors

qc$effective_library_size <- (
    qc$filtered_library_size *
    qc$TMM_factor
)

cat("\n--- TMM NORMALIZATION ---\n")

print(summary(norm_factors))

cat(
    "Geometric mean:",
    exp(mean(log(norm_factors))),
    "\n"
)

# ------------------------------------------------------------
# 6. NORMALIZED EXPRESSION FOR QC
# ------------------------------------------------------------

log_cpm <- cpm(
    dge,
    log = TRUE,
    prior.count = 2,
    normalized.lib.sizes = TRUE
)

stopifnot(all(is.finite(log_cpm)))

# ------------------------------------------------------------
# 7. WITHIN-TIMEPOINT SAMPLE CORRELATION
# ------------------------------------------------------------

cor_matrix <- cor(
    log_cpm,
    method = "pearson"
)

within_timepoint_cor <- sapply(
    seq_len(nrow(meta)),
    function(i) {

        peers <- which(
            meta$timepoint == meta$timepoint[i] &
            seq_len(nrow(meta)) != i
        )

        if (length(peers) == 0) {
            return(NA_real_)
        }

        median(cor_matrix[i, peers])
    }
)

stopifnot(all(is.finite(within_timepoint_cor)))

cor_threshold <- lower_iqr(within_timepoint_cor)

qc$within_timepoint_correlation <- (
    within_timepoint_cor
)

qc$low_correlation <- (
    within_timepoint_cor < cor_threshold
)

# Combined flag is a review candidate, not an
# automatic exclusion criterion.

qc$combined_qc_flag <- (
    qc$count_qc_flag &
    qc$low_correlation
)

cat("\n--- SAMPLE CORRELATION QC ---\n")

cat(
    "Correlation threshold:",
    round(cor_threshold, 6),
    "\n"
)

cat(
    "Low-correlation samples:",
    sum(qc$low_correlation),
    "\n"
)

cat(
    "Combined QC candidates:",
    sum(qc$combined_qc_flag),
    "\n"
)

print(
    qc[
        qc$count_qc_flag | qc$low_correlation,
        ,
        drop = FALSE
    ],
    row.names = FALSE
)

# ------------------------------------------------------------
# 8. PCA
# ------------------------------------------------------------

gene_variance <- apply(
    log_cpm,
    1,
    var
)

top_n <- min(1000, sum(gene_variance > 0))

stopifnot(top_n >= 2)

top_genes <- order(
    gene_variance,
    decreasing = TRUE
)[seq_len(top_n)]

pca <- prcomp(
    t(log_cpm[top_genes, , drop = FALSE]),
    center = TRUE,
    scale. = FALSE
)

variance_explained <- (
    100 * pca$sdev^2 /
    sum(pca$sdev^2)
)

pca_df <- data.frame(
    gsm = meta$gsm,
    participant = meta$participant,
    timepoint = meta$timepoint,
    batch = meta$batch,
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    combined_qc_flag = qc$combined_qc_flag
)

cat("\n--- PCA SUMMARY ---\n")

cat("Variable genes used:", top_n, "\n")

cat(
    "PC1 variance:",
    round(variance_explained[1], 2),
    "%\n"
)

cat(
    "PC2 variance:",
    round(variance_explained[2], 2),
    "%\n"
)

p1 <- ggplot(
    pca_df,
    aes(
        x = PC1,
        y = PC2,
        color = timepoint,
        shape = batch
    )
) +
    geom_point(size = 3.5) +
    labs(
        title = "GSE276544: normalized expression PCA",
        x = paste0(
            "PC1 (",
            round(variance_explained[1], 1),
            "%)"
        ),
        y = paste0(
            "PC2 (",
            round(variance_explained[2], 1),
            "%)"
        )
    ) +
    theme_classic()

ggsave(
    file.path(output_dir, "PCA_timepoint_batch.png"),
    p1,
    width = 8,
    height = 6,
    dpi = 200
)

p2 <- ggplot(
    pca_df,
    aes(
        x = PC1,
        y = PC2,
        color = participant,
        shape = timepoint
    )
) +
    geom_point(size = 3) +
    theme_classic() +
    labs(title = "PCA by participant")

ggsave(
    file.path(output_dir, "PCA_participant.png"),
    p2,
    width = 9,
    height = 6,
    dpi = 200
)

p3 <- ggplot(
    qc,
    aes(
        x = timepoint,
        y = library_size / 1e6,
        color = batch
    )
) +
    geom_boxplot(
        aes(group = timepoint),
        outlier.shape = NA,
        color = "grey50"
    ) +
    geom_jitter(
        width = 0.12,
        size = 3
    ) +
    theme_classic() +
    labs(
        title = "Library size by timepoint",
        y = "Million counts"
    )

ggsave(
    file.path(output_dir, "Library_size_QC.png"),
    p3,
    width = 7,
    height = 5,
    dpi = 200
)

# ------------------------------------------------------------
# 9. SAVE REUSABLE CHECKPOINTS
# ------------------------------------------------------------

write.csv(
    qc,
    file.path(output_dir, "sample_QC.csv"),
    row.names = FALSE
)

write.csv(
    pca_df,
    file.path(output_dir, "PCA_coordinates.csv"),
    row.names = FALSE
)

write.csv(
    cor_matrix,
    file.path(output_dir, "sample_correlations.csv")
)

write.csv(
    data.frame(
        gene_id = rownames(counts),
        retained = keep
    ),
    file.path(output_dir, "gene_filtering.csv"),
    row.names = FALSE
)

write.csv(
    data.frame(
        gene_id = rownames(log_cpm),
        log_cpm,
        check.names = FALSE
    ),
    file.path(output_dir, "TMM_logCPM.csv"),
    row.names = FALSE
)

checkpoint <- list(
    dge = dge,
    metadata = meta,
    design = design,
    qc = qc,
    filter = keep
)

saveRDS(
    checkpoint,
    file.path(output_dir, "QC_checkpoint.rds")
)

capture.output(
    sessionInfo(),
    file = file.path(output_dir, "sessionInfo.txt")
)

# ------------------------------------------------------------
# 10. SAVE NUMERICAL SUMMARY
# ------------------------------------------------------------

summary_df <- data.frame(
    metric = c(
        "Input_genes",
        "Retained_genes",
        "Removed_genes",
        "Samples",
        "Participants",
        "Design_rank",
        "Design_columns",
        "Residual_DF",
        "Count_QC_flags",
        "Low_correlation_flags",
        "Combined_QC_flags",
        "TMM_min",
        "TMM_max",
        "PC1_variance",
        "PC2_variance",
        "Samples_excluded"
    ),
    value = c(
        genes_before,
        genes_after,
        genes_before - genes_after,
        ncol(dge),
        nlevels(meta$participant),
        design_rank,
        ncol(design),
        nrow(design) - design_rank,
        sum(qc$count_qc_flag),
        sum(qc$low_correlation),
        sum(qc$combined_qc_flag),
        min(norm_factors),
        max(norm_factors),
        variance_explained[1],
        variance_explained[2],
        ncol(counts) - ncol(dge)
    )
)

write.csv(
    summary_df,
    file.path(output_dir, "QC_summary.csv"),
    row.names = FALSE
)

cat("\n--- R QC PIPELINE COMPLETED ---\n")
