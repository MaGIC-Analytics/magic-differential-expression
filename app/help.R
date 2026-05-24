# ─── Floating help button → modal ──────────────────────────────────────────────

show_deg_help_ui <- function() {
    showModal(modalDialog(
        title     = tagList(icon("circle-question"), " Differential Expression Tool Help"),
        size      = "l",
        easyClose = TRUE,
        footer    = modalButton("Close"),
        tabsetPanel(
            tabPanel("Overview",
                br(),
                h4("Purpose"),
                p("The DE engine of the MaGIC bulk-expression pipeline. Take a raw count matrix and metadata, build a design, run DESeq2 / edgeR-GLM / limma-voom, and export a results table per contrast in the schema the downstream MaGIC tools consume."),
                h4("Workflow"),
                tags$ol(
                    tags$li("Setup & Run → Data: load the demo or upload counts + metadata (and optionally gene info); confirm sample IDs match on the Validation tab."),
                    tags$li("Setup & Run → Design: pick the primary condition, reference level, covariates, and contrasts. Optionally enable ComBat-seq."),
                    tags$li("Setup & Run → Run: choose a method, set its options, and click Run Analysis."),
                    tags$li("Results: inspect/filter/download each contrast. Diagnostics: MA, p-value histogram, dispersion, batch PCA.")
                )
            ),
            tabPanel("Choosing a method",
                br(),
                tags$ul(
                    tags$li(strong("DESeq2:"), " small-to-moderate samples (3–10/group), shrunken LFCs, permissive about low counts. Default."),
                    tags$li(strong("edgeR-GLM:"), " flexible/complex designs, robust, comparable power."),
                    tags$li(strong("limma-voom:"), " larger samples (>10/group), fast, well-calibrated.")
                ),
                p("All three normalize raw counts internally (DESeq2: median-of-ratios; edgeR & limma-voom: TMM). Feed raw integer counts, not normalized values.")
            ),
            tabPanel("Batch correction",
                br(),
                h4("First-line: covariate"),
                p("Add the batch variable as a covariate in Setup & Run → Design. The model adjusts for batch within the statistical framework — no counts modified, fewer assumptions, no inflated Type I error. Try this first."),
                h4("Alternative: ComBat-seq"),
                p("Pre-correct counts only when batch is severely confounded with biology, when covariate fits are unstable, or when you need a corrected count matrix as an output artifact. It discards information and can inflate false positives if used unnecessarily. The Diagnostics → Batch Correction PCA is your sanity check that correction shrank batch without collapsing biology.")
            ),
            tabPanel("Output schema",
                br(),
                p("Every results table uses the canonical columns (plus an optional Symbol):"),
                tags$pre("gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj"),
                tags$ul(
                    tags$li("edgeR FDR and limma adj.P.Val are normalized to padj."),
                    tags$li("edgeR/limma logFC become log2FoldChange."),
                    tags$li("edgeR does not expose a per-gene LFC SE, so lfcSE is NA for that method.")
                ),
                p("This is exactly what magic-volcano, magic-heatmap, and magic-setcomparison expect. If ComBat-seq was used, the corrected count matrix can also be downloaded.")
            )
        )
    ))
}

observeEvent(input$show_help_float, { show_deg_help_ui() })
