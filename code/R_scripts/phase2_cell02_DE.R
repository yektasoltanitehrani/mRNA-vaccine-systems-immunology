
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

checkpoint_file <- args[1]
output_dir <- args[2]

# ------------------------------------------------------------
# 1. REUSE VERIFIED QC CHECKPOINT
# ------------------------------------------------------------

checkpoint <- readRDS(checkpoint_file)

dge <- checkpoint$dge
meta <- checkpoint$metadata
design <- checkpoint$design

stopifnot(
    nrow(dge) == 16236,
    ncol(dge) == 32,
    nlevels(meta$participant) == 10,
    identical(colnames(dge), rownames(meta)),
    identical(colnames(dge), rownames(design)),
    qr(design)$rank == ncol(design),
    all(dge$samples$norm.factors > 0),
    all(is.finite(dge$samples$norm.factors))
)

cat("\n--- VERIFIED ANALYSIS CHECKPOINT ---\n")

cat("Genes:", nrow(dge), "\n")
cat("Samples:", ncol(dge), "\n")
cat("Participants:", nlevels(meta$participant), "\n")
cat("Design rank:", qr(design)$rank, "\n")

cat("\nDesign coefficients:\n")
print(colnames(design))

cat("\nSamples by timepoint:\n")
print(table(meta$timepoint))

# ------------------------------------------------------------
# 2. VOOM TRANSFORMATION
# ------------------------------------------------------------

cat("\n--- VOOM TRANSFORMATION ---\n")

png(
    file.path(output_dir, "Voom_mean_variance.png"),
    width = 1600,
    height = 1200,
    res = 180
)

v <- voom(
    dge,
    design = design,
    normalize.method = "none",
    plot = TRUE
)

invisible(dev.off())

stopifnot(
    identical(dim(v$E), dim(dge$counts)),
    all(is.finite(v$E)),
    all(is.finite(v$weights)),
    all(v$weights > 0)
)

cat(
    "Voom expression dimensions:",
    paste(dim(v$E), collapse = " x "),
    "\n"
)

cat("Voom weight distribution:\n")
print(summary(as.vector(v$weights)))

# ------------------------------------------------------------
# 3. LONGITUDINAL LINEAR MODEL
# ------------------------------------------------------------

cat("\n--- LONGITUDINAL MODEL FITTING ---\n")

fit <- lmFit(
    v,
    design = design
)

contrast_names <- c(
    "D1_vs_D0",
    "D3_vs_D0",
    "D7_vs_D0"
)

coefficient_names <- c(
    "timepointD1",
    "timepointD3",
    "timepointD7"
)

stopifnot(
    all(coefficient_names %in% colnames(design))
)

contrast_matrix <- matrix(
    0,
    nrow = ncol(design),
    ncol = length(contrast_names),
    dimnames = list(
        colnames(design),
        contrast_names
    )
)

for (i in seq_along(contrast_names)) {

    contrast_matrix[
        coefficient_names[i],
        contrast_names[i]
    ] <- 1
}

cat("\nContrast matrix:\n")
print(contrast_matrix)

fit_contrasts <- contrasts.fit(
    fit,
    contrasts = contrast_matrix
)

fit_contrasts <- eBayes(
    fit_contrasts
)

stopifnot(
    all(is.finite(fit_contrasts$coefficients)),
    all(fit_contrasts$df.residual > 0)
)

cat("Model fitting completed.\n")

# ------------------------------------------------------------
# 4. EXTRACT FULL DE RESULTS
# ------------------------------------------------------------

summary_list <- list()
full_tables <- list()

for (contrast in contrast_names) {

    cat("\n--- CONTRAST:", contrast, "---\n")

    tt <- topTable(
        fit_contrasts,
        coef = contrast,
        number = Inf,
        sort.by = "none",
        adjust.method = "BH",
        confint = 0.95
    )

    tt$gene_id <- rownames(tt)

    stopifnot(
        nrow(tt) == nrow(dge),
        !anyDuplicated(tt$gene_id),
        setequal(tt$gene_id, rownames(dge)),
        all(is.finite(tt$logFC)),
        all(is.finite(tt$t)),
        all(is.finite(tt$P.Value)),
        all(is.finite(tt$adj.P.Val)),
        all(tt$P.Value >= 0 & tt$P.Value <= 1),
        all(tt$adj.P.Val >= 0 & tt$adj.P.Val <= 1),
        isTRUE(all.equal(
            tt$adj.P.Val,
            p.adjust(tt$P.Value, method = "BH"),
            tolerance = 1e-10
        ))
    )

    # Moderated standard error:
    # sqrt(posterior residual variance) x unscaled SE.

    moderated_se <- (
        fit_contrasts$stdev.unscaled[, contrast] *
        sqrt(fit_contrasts$s2.post)
    )

    names(moderated_se) <- rownames(
        fit_contrasts$coefficients
    )

    tt$moderated_SE <- moderated_se[tt$gene_id]

    stopifnot(
        all(is.finite(tt$moderated_SE)),
        all(tt$moderated_SE > 0)
    )

    tt$significance <- "Not significant"

    tt$significance[
        tt$adj.P.Val < 0.05 &
        tt$logFC >= 1
    ] <- "Upregulated"

    tt$significance[
        tt$adj.P.Val < 0.05 &
        tt$logFC <= -1
    ] <- "Downregulated"

    tt <- tt[
        ,
        c(
            "gene_id",
            "logFC",
            "moderated_SE",
            "CI.L",
            "CI.R",
            "AveExpr",
            "t",
            "P.Value",
            "adj.P.Val",
            "B",
            "significance"
        )
    ]

    tt <- tt[
        order(tt$adj.P.Val),
        ,
        drop = FALSE
    ]

    deg <- tt[
        tt$significance != "Not significant",
        ,
        drop = FALSE
    ]

    full_tables[[contrast]] <- tt

    write.csv(
        tt,
        file.path(
            output_dir,
            paste0("DE_results_", contrast, ".csv")
        ),
        row.names = FALSE
    )

    write.csv(
        deg,
        file.path(
            output_dir,
            paste0("DEG_", contrast, ".csv")
        ),
        row.names = FALSE
    )

    n_fdr <- sum(tt$adj.P.Val < 0.05)

    n_up <- sum(
        tt$significance == "Upregulated"
    )

    n_down <- sum(
        tt$significance == "Downregulated"
    )

    summary_list[[contrast]] <- data.frame(
        Contrast = contrast,
        Tested_genes = nrow(tt),
        FDR_significant = n_fdr,
        Upregulated_DEG = n_up,
        Downregulated_DEG = n_down,
        Total_DEG = n_up + n_down
    )

    cat("Tested genes:", nrow(tt), "\n")
    cat("FDR-significant genes:", n_fdr, "\n")
    cat("Upregulated DEGs:", n_up, "\n")
    cat("Downregulated DEGs:", n_down, "\n")
    cat("Total DEGs:", n_up + n_down, "\n")

    cat("\nTop 10 genes:\n")

    print(
        head(
            tt[
                ,
                c(
                    "gene_id",
                    "logFC",
                    "t",
                    "adj.P.Val"
                )
            ],
            10
        ),
        row.names = FALSE
    )

    # --------------------------------------------------------
    # 5. VOLCANO PLOTS
    # --------------------------------------------------------

    tt$minus_log10_FDR <- -log10(
        pmax(
            tt$adj.P.Val,
            .Machine$double.xmin
        )
    )

    p <- ggplot(
        tt,
        aes(
            x = logFC,
            y = minus_log10_FDR,
            color = significance
        )
    ) +
        geom_point(
            size = 0.8,
            alpha = 0.5
        ) +
        geom_vline(
            xintercept = c(-1, 1),
            linetype = "dashed"
        ) +
        geom_hline(
            yintercept = -log10(0.05),
            linetype = "dashed"
        ) +
        scale_color_manual(
            values = c(
                "Upregulated" = "#C44E52",
                "Downregulated" = "#4C72B0",
                "Not significant" = "grey75"
            )
        ) +
        theme_classic() +
        labs(
            title = paste(
                "GSE276544:",
                contrast
            ),
            x = "Log2 fold change",
            y = "-log10 BH-adjusted P-value",
            color = "Expression status"
        )

    ggsave(
        file.path(
            output_dir,
            paste0("Volcano_", contrast, ".png")
        ),
        p,
        width = 8,
        height = 6,
        dpi = 220
    )
}

# ------------------------------------------------------------
# 6. TEMPORAL DEG SUMMARY
# ------------------------------------------------------------

de_summary <- do.call(
    rbind,
    summary_list
)

rownames(de_summary) <- NULL

write.csv(
    de_summary,
    file.path(output_dir, "DE_summary.csv"),
    row.names = FALSE
)

cat("\n--- TEMPORAL DE SUMMARY ---\n")
print(de_summary, row.names = FALSE)

temporal <- data.frame(
    Day = c(1, 3, 7),
    DEGs = de_summary$Total_DEG
)

p_time <- ggplot(
    temporal,
    aes(x = Day, y = DEGs)
) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 3) +
    geom_text(
        aes(label = DEGs),
        vjust = -0.8
    ) +
    scale_x_continuous(
        breaks = c(1, 3, 7)
    ) +
    scale_y_continuous(
        expand = expansion(mult = c(0.05, 0.18))
    ) +
    theme_classic() +
    labs(
        title = "Independent cohort: temporal DEG response",
        x = "Days after second vaccination",
        y = "Number of DEGs"
    )

ggsave(
    file.path(output_dir, "Temporal_DEG_response.png"),
    p_time,
    width = 7,
    height = 5,
    dpi = 220
)

# ------------------------------------------------------------
# 7. SAVE REUSABLE ANALYSIS CHECKPOINT
# ------------------------------------------------------------

saveRDS(
    list(
        voom = v,
        fit = fit_contrasts,
        metadata = meta,
        design = design,
        contrasts = contrast_matrix
    ),
    file.path(output_dir, "DE_checkpoint.rds")
)

write.csv(
    design,
    file.path(output_dir, "Design_matrix.csv")
)

write.csv(
    contrast_matrix,
    file.path(output_dir, "Contrast_matrix.csv")
)

capture.output(
    sessionInfo(),
    file = file.path(output_dir, "sessionInfo.txt")
)

cat("\n--- DIFFERENTIAL EXPRESSION COMPLETED ---\n")
