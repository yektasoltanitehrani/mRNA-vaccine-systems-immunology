
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

args <- commandArgs(trailingOnly = TRUE)

checkpoint <- readRDS(args[1])
output_dir <- args[2]

dge_main <- checkpoint$dge
meta_main <- checkpoint$metadata
qc_main <- checkpoint$qc

stopifnot(
    nrow(dge_main) == 16236,
    ncol(dge_main) == 32,
    identical(colnames(dge_main), rownames(meta_main))
)

# ------------------------------------------------------------
# 1. SENSITIVITY MODEL FUNCTION
# ------------------------------------------------------------

run_sensitivity <- function(
    selected_samples,
    selected_meta,
    design,
    coefficients,
    contrast_names,
    analysis_name
) {

    stopifnot(
        identical(
            selected_samples,
            rownames(selected_meta)
        ),
        identical(
            rownames(design),
            selected_samples
        ),
        qr(design)$rank == ncol(design),
        nrow(design) > ncol(design)
    )

    dge <- dge_main[
        ,
        selected_samples,
        keep.lib.sizes = FALSE
    ]

    # Retain the same gene universe as the primary model.
    # Recalculate normalization for the sensitivity subset.

    dge <- calcNormFactors(
        dge,
        method = "TMM"
    )

    stopifnot(
        all(dge$samples$norm.factors > 0),
        all(is.finite(dge$samples$norm.factors)),
        nrow(dge) == nrow(dge_main)
    )

    v <- voom(
        dge,
        design = design,
        normalize.method = "none",
        plot = FALSE
    )

    fit <- eBayes(
        lmFit(v, design)
    )

    cat("\n---", analysis_name, "---\n")

    cat("Samples:", ncol(dge), "\n")
    cat(
        "Participants:",
        length(unique(selected_meta$participant)),
        "\n"
    )

    cat("Design rank:", qr(design)$rank, "\n")

    cat(
        "Residual DF:",
        nrow(design) - qr(design)$rank,
        "\n"
    )

    summaries <- list()

    for (i in seq_along(coefficients)) {

        coefficient <- coefficients[i]
        contrast <- contrast_names[i]

        stopifnot(
            coefficient %in% colnames(design)
        )

        tt <- topTable(
            fit,
            coef = coefficient,
            number = Inf,
            sort.by = "none",
            adjust.method = "BH"
        )

        tt$gene_id <- rownames(tt)

        stopifnot(
            nrow(tt) == 16236,
            !anyDuplicated(tt$gene_id),
            all(is.finite(tt$logFC)),
            all(is.finite(tt$t)),
            all(is.finite(tt$P.Value)),
            all(is.finite(tt$adj.P.Val)),
            all(tt$P.Value >= 0 & tt$P.Value <= 1),
            all(tt$adj.P.Val >= 0 & tt$adj.P.Val <= 1)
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
                "gene_id", "logFC", "AveExpr",
                "t", "P.Value", "adj.P.Val",
                "significance"
            )
        ]

        n_up <- sum(
            tt$significance == "Upregulated"
        )

        n_down <- sum(
            tt$significance == "Downregulated"
        )

        filename <- paste0(
            analysis_name, "_",
            contrast, ".csv"
        )

        write.csv(
            tt,
            file.path(output_dir, filename),
            row.names = FALSE
        )

        summaries[[i]] <- data.frame(
            Analysis = analysis_name,
            Contrast = contrast,
            Participants = length(
                unique(selected_meta$participant)
            ),
            Samples = nrow(selected_meta),
            Genes = nrow(tt),
            Design_rank = qr(design)$rank,
            Residual_DF = nrow(design) - qr(design)$rank,
            FDR_significant = sum(tt$adj.P.Val < 0.05),
            Upregulated_DEG = n_up,
            Downregulated_DEG = n_down,
            Total_DEG = n_up + n_down
        )

        cat(
            contrast,
            "| FDR significant:",
            sum(tt$adj.P.Val < 0.05),
            "| DEGs:",
            n_up + n_down,
            "\n"
        )
    }

    do.call(rbind, summaries)
}

# ------------------------------------------------------------
# 2. COMPLETE-PAIR SENSITIVITY ANALYSIS
# ------------------------------------------------------------

baseline_ids <- as.character(
    meta_main$participant[
        meta_main$timepoint == "D0"
    ]
)

paired_summaries <- list()

expected_pairs <- c(
    D1 = 6,
    D3 = 5,
    D7 = 8
)

for (tp in c("D1", "D3", "D7")) {

    post_ids <- as.character(
        meta_main$participant[
            meta_main$timepoint == tp
        ]
    )

    paired_ids <- intersect(
        baseline_ids,
        post_ids
    )

    stopifnot(
        length(paired_ids) ==
        expected_pairs[[tp]]
    )

    keep <- (
        as.character(meta_main$participant) %in%
        paired_ids
    ) & (
        meta_main$timepoint %in% c("D0", tp)
    )

    meta_pair <- droplevels(
        meta_main[keep, , drop = FALSE]
    )

    meta_pair$timepoint <- factor(
        meta_pair$timepoint,
        levels = c("D0", tp)
    )

    stopifnot(
        nrow(meta_pair) == 2 * length(paired_ids),
        all(table(
            meta_pair$participant,
            meta_pair$timepoint
        ) == 1)
    )

    design_pair <- model.matrix(
        ~ participant + timepoint,
        data = meta_pair
    )

    paired_summaries[[tp]] <- run_sensitivity(
        selected_samples = rownames(meta_pair),
        selected_meta = meta_pair,
        design = design_pair,
        coefficients = paste0("timepoint", tp),
        contrast_names = paste0(tp, "_vs_D0"),
        analysis_name = "Complete_pairs"
    )
}

# ------------------------------------------------------------
# 3. LOW-CORRELATION SAMPLE SENSITIVITY
# ------------------------------------------------------------

flagged_sample <- "GSM8500899"

stopifnot(
    flagged_sample %in% rownames(meta_main),
    flagged_sample %in%
        qc_main$gsm[qc_main$low_correlation]
)

meta_exclusion <- droplevels(
    meta_main[
        rownames(meta_main) != flagged_sample,
        ,
        drop = FALSE
    ]
)

stopifnot(
    nrow(meta_exclusion) == 31,
    nlevels(meta_exclusion$participant) == 10
)

design_exclusion <- model.matrix(
    ~ participant + timepoint,
    data = meta_exclusion
)

exclusion_summary <- run_sensitivity(
    selected_samples = rownames(meta_exclusion),
    selected_meta = meta_exclusion,
    design = design_exclusion,
    coefficients = c(
        "timepointD1",
        "timepointD3",
        "timepointD7"
    ),
    contrast_names = c(
        "D1_vs_D0",
        "D3_vs_D0",
        "D7_vs_D0"
    ),
    analysis_name = "Exclude_low_correlation"
)

# ------------------------------------------------------------
# 4. SAVE SUMMARY AND SESSION INFORMATION
# ------------------------------------------------------------

summary_df <- rbind(
    do.call(rbind, paired_summaries),
    exclusion_summary
)

rownames(summary_df) <- NULL

write.csv(
    summary_df,
    file.path(output_dir, "Sensitivity_DE_summary.csv"),
    row.names = FALSE
)

capture.output(
    sessionInfo(),
    file = file.path(output_dir, "sessionInfo.txt")
)

cat("\n--- SENSITIVITY DE SUMMARY ---\n")

print(summary_df, row.names = FALSE)
