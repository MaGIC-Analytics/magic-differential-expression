# ─── Null / empty coalesce ──────────────────────────────────────────────────
`%||%` <- function(a, b) {
    if (is.null(a)) return(b)
    if (length(a) == 0) return(b)
    if (length(a) == 1 && is.character(a) && !nzchar(a)) return(b)
    a
}

# ─── File reader (extension-aware) ─────────────────────────────────────────────
read_delim_auto <- function(path) {
    ext <- tolower(tools::file_ext(path))
    if (ext %in% c("tsv", "txt")) fread(path, sep="\t") else fread(path, sep=",")
}

# Guess a column name from a set of regex patterns (first match wins)
guess_col <- function(cols, patterns, default=NA_character_) {
    for (p in patterns) {
        hit <- grep(p, cols, ignore.case=TRUE, value=TRUE)
        if (length(hit) > 0) return(hit[1])
    }
    default
}

# Make a safe id fragment out of an arbitrary contrast / level label
safe_id <- function(x) gsub("[^A-Za-z0-9]", "_", x)

# ─── Per-group colour helpers ──────────────────────────────────────────────────
group_palette <- function(n) {
    base <- c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#FFD92F",
              "#A65628","#F781BF","#66C2A5","#FC8D62","#8DA0CB","#999999")
    rep(base, length.out=max(n, 1))[seq_len(max(n, 1))]
}

# Save a ggplot/recordedplot to a file in any supported raster/vector format
save_plot_file <- function(file, fmt, plot_expr, height, width) {
    h <- height %||% 600; w <- width %||% 850
    if (fmt == "png")       png(file, height=h, width=w, res=96)
    else if (fmt == "jpeg") jpeg(file, height=h, width=w, res=96)
    else if (fmt == "tiff") tiff(file, height=h, width=w, res=96)
    else if (fmt == "pdf")  pdf(file, height=h/96, width=w/96)
    else if (fmt == "svg")  svg(file, height=h/96, width=w/96)
    else if (fmt == "eps")  { setEPS(); postscript(file, height=h/96, width=w/96) }
    else                    png(file, height=h, width=w, res=96)
    on.exit(dev.off(), add=TRUE)
    print(plot_expr)
}

# ═══════════════════════════════════════════════════════════════════════════════
#  DEMO DATA — raw NB counts with planted DE signal + a batch effect
#  (so the volcano-feeding results table, MA plot, p-value histogram, dispersion,
#   and the ComBat-seq before/after PCA all show meaningful structure).
# ═══════════════════════════════════════════════════════════════════════════════

DemoDataCache <- reactiveVal(NULL)

generate_demo_data <- function() {
    set.seed(42)
    n_per   <- 4
    conds   <- rep(c("Control", "TreatA", "TreatB"), each=n_per)
    n       <- length(conds)
    samples <- paste0(conds, "_", ave(seq_along(conds), conds, FUN=seq_along))
    # Batch partially confounded with condition (Control leans B1, TreatB leans B2)
    batch   <- c("B1","B1","B1","B2",  "B1","B2","B1","B2",  "B2","B2","B1","B2")
    sex     <- rep(c("M","F"), length.out=n)

    n_genes  <- 600
    gene_ids <- sprintf("G%04d", seq_len(n_genes))

    # Baseline per-gene mean expression (wide dynamic range)
    base_mu  <- exp(rnorm(n_genes, mean=4, sd=1.3))
    disp     <- 0.10 + 0.30 / sqrt(base_mu)        # higher dispersion for low counts

    # log2 fold-change matrix (genes × conditions), Control = 0
    lfc <- matrix(0, nrow=n_genes, ncol=3, dimnames=list(gene_ids, c("Control","TreatA","TreatB")))
    a_up <- 1:50;   a_dn <- 51:100                 # TreatA DE genes
    b_up <- 80:130; b_dn <- 131:180                # TreatB DE genes (partial overlap with A)
    lfc[a_up, "TreatA"] <-  runif(length(a_up), 1.0, 3.0)
    lfc[a_dn, "TreatA"] <- -runif(length(a_dn), 1.0, 3.0)
    lfc[b_up, "TreatB"] <-  runif(length(b_up), 1.0, 3.0)
    lfc[b_dn, "TreatB"] <- -runif(length(b_dn), 1.0, 3.0)

    # A batch effect on a subset of genes (multiplicative on the mean)
    batch_genes <- sample(seq_len(n_genes), 150)
    batch_lfc   <- rep(0, n_genes)
    batch_lfc[batch_genes] <- rnorm(length(batch_genes), 0, 0.8)

    counts <- matrix(0L, nrow=n_genes, ncol=n, dimnames=list(gene_ids, samples))
    for (j in seq_len(n)) {
        mu_j <- base_mu * 2^(lfc[, conds[j]]) * 2^(if (batch[j]=="B2") batch_lfc else 0)
        counts[, j] <- rnbinom(n_genes, mu=mu_j, size=1/disp)
    }
    counts[is.na(counts)] <- 0L

    biotypes <- sample(
        c("protein_coding","lncRNA","processed_pseudogene","miRNA"),
        n_genes, replace=TRUE, prob=c(0.78, 0.12, 0.07, 0.03))

    counts_dt <- data.table(GeneID=gene_ids, as.data.table(counts))
    meta_dt   <- data.table(Sample=samples, Condition=conds, Batch=batch, Sex=sex)
    gene_dt   <- data.table(GeneID=gene_ids, Symbol=paste0("Sym_", gene_ids), Biotype=biotypes)

    list(counts=counts_dt, metadata=meta_dt, geneinfo=gene_dt)
}

# ─── Raw data loaders ───────────────────────────────────────────────────────
RawCounts <- reactive({
    if (input$DemoData == FALSE) {
        cached <- DemoDataCache()
        if (is.null(cached)) { cached <- generate_demo_data(); DemoDataCache(cached) }
        cached$counts
    } else {
        shiny::validate(need(!is.null(input$counts_file), "Please upload a raw count matrix."))
        tryCatch(read_delim_auto(input$counts_file$datapath),
            error=function(e){ showNotification(paste("Count parse error:", e$message), type='error', duration=NULL); NULL })
    }
})

MetaRaw <- reactive({
    if (input$DemoData == FALSE) {
        cached <- DemoDataCache()
        if (is.null(cached)) { cached <- generate_demo_data(); DemoDataCache(cached) }
        cached$metadata
    } else {
        shiny::validate(need(!is.null(input$metadata_file), "Please upload a sample metadata file."))
        tryCatch(read_delim_auto(input$metadata_file$datapath),
            error=function(e){ showNotification(paste("Metadata parse error:", e$message), type='error', duration=NULL); NULL })
    }
})

GeneInfoRaw <- reactive({
    if (input$DemoData == FALSE) {
        cached <- DemoDataCache()
        if (is.null(cached)) { cached <- generate_demo_data(); DemoDataCache(cached) }
        cached$geneinfo
    } else {
        if (is.null(input$geneinfo_file)) return(NULL)
        tryCatch(read_delim_auto(input$geneinfo_file$datapath),
            error=function(e){ showNotification(paste("Gene-info parse error:", e$message), type='error', duration=NULL); NULL })
    }
})

# ─── Column-mapping selectors (shown only for custom uploads) ──────────────────
output$mapping_ui <- renderUI({
    req(input$DemoData, input$counts_file, input$metadata_file)
    counts <- RawCounts(); meta <- MetaRaw()
    req(counts, meta)
    cc <- colnames(counts); mc <- colnames(meta)

    gi_block <- NULL
    if (!is.null(input$geneinfo_file)) {
        gi <- GeneInfoRaw()
        if (!is.null(gi)) {
            gc <- colnames(gi)
            gi_block <- tagList(
                hr(),
                div(class="control-group-title", "Gene Info"),
                selectInput("gi_id_col",     "Gene ID column:", choices=gc, selected=guess_col(gc, c("^gene","geneid","^id$"), gc[1])),
                selectInput("gi_symbol_col", "Symbol column:",  choices=c("(none)"="", gc), selected=guess_col(gc, c("symbol","name"), ""))
            )
        }
    }

    tagList(
        div(class="control-group-title", "Column Mapping"),
        selectInput("counts_id_col", "Gene ID column (counts):",     choices=cc, selected=cc[1]),
        selectInput("meta_id_col",   "Sample ID column (metadata):", choices=mc, selected=mc[1]),
        gi_block
    )
})

# Resolve the mapped column names (with sensible fallbacks for demo / no-mapping)
counts_id_col <- reactive({
    cc <- colnames(RawCounts()); id <- input$counts_id_col %||% cc[1]
    if (!id %in% cc) cc[1] else id
})
meta_id_col <- reactive({
    mc <- colnames(MetaRaw()); id <- input$meta_id_col %||% mc[1]
    if (!id %in% mc) mc[1] else id
})

# ─── Shared sample set (intersection of count columns & metadata IDs) ──────────
SharedSamples <- reactive({
    counts <- RawCounts(); meta <- MetaRaw(); req(counts, meta)
    samp_cols <- setdiff(colnames(counts), counts_id_col())
    meta_ids  <- as.character(meta[[meta_id_col()]])
    samp_cols[samp_cols %in% meta_ids]   # keep count-column order
})

# ─── Processed integer count matrix (rownames = genes, cols = shared samples) ──
ProcessedCounts <- reactive({
    counts <- RawCounts(); req(counts)
    samples <- SharedSamples()
    shiny::validate(need(length(samples) >= 2,
        "Fewer than 2 samples match between the count matrix and the metadata. Check the Validation tab."))

    gene_ids <- as.character(counts[[counts_id_col()]])
    m <- as.matrix(counts[, ..samples])
    storage.mode(m) <- "double"
    m[is.na(m)] <- 0
    m <- round(m)
    rownames(m) <- make.unique(gene_ids)
    storage.mode(m) <- "integer"
    m[rowSums(m) > 0, , drop=FALSE]   # drop all-zero genes (uninformative for DE)
})

# ─── Aligned metadata (rows = shared samples, in matrix-column order) ──────────
ProcessedMeta <- reactive({
    meta <- MetaRaw(); req(meta)
    samples <- SharedSamples()
    idx <- match(samples, as.character(meta[[meta_id_col()]]))
    df  <- as.data.frame(meta)[idx, , drop=FALSE]
    rownames(df) <- samples
    df
})

# ─── Processed gene info (GeneID → Symbol; NULL if not provided) ───────────────
ProcessedGeneInfo <- reactive({
    gi <- GeneInfoRaw()
    if (is.null(gi)) return(NULL)
    gc <- colnames(gi)
    id_col     <- input$gi_id_col     %||% guess_col(gc, c("^gene","geneid","^id$"), gc[1])
    symbol_col <- input$gi_symbol_col %||% guess_col(gc, c("symbol","name"), "")
    if (!id_col %in% gc) id_col <- gc[1]
    out <- data.frame(GeneID=as.character(gi[[id_col]]), stringsAsFactors=FALSE)
    out$Symbol <- if (nzchar(symbol_col) && symbol_col %in% gc) as.character(gi[[symbol_col]]) else NA_character_
    out[!duplicated(out$GeneID), , drop=FALSE]
})

# ─── Preview tables ────────────────────────────────────────────────────────────
output$counts_table <- DT::renderDataTable({
    DT::datatable(RawCounts(), style='bootstrap', options=list(pageLength=15, scrollX=TRUE))
})
output$metadata_table <- DT::renderDataTable({
    DT::datatable(MetaRaw(), style='bootstrap', options=list(pageLength=15, scrollX=TRUE))
})
output$geneinfo_table <- DT::renderDataTable({
    gi <- GeneInfoRaw()
    shiny::validate(need(!is.null(gi), "No gene-info table provided. This optional file lets the results tables carry gene symbols."))
    DT::datatable(gi, style='bootstrap', options=list(pageLength=15, scrollX=TRUE))
})

# ─── Validation: green/red sample-ID diff between counts & metadata ────────────
output$validation_ui <- renderUI({
    counts <- RawCounts(); meta <- MetaRaw()
    req(counts, meta)

    count_samples <- setdiff(colnames(counts), counts_id_col())
    meta_samples  <- as.character(meta[[meta_id_col()]])

    shared      <- intersect(count_samples, meta_samples)
    only_counts <- setdiff(count_samples, meta_samples)
    only_meta   <- setdiff(meta_samples, count_samples)
    perfect     <- length(only_counts) == 0 && length(only_meta) == 0 &&
                   length(count_samples) == length(meta_samples)

    chip <- function(x, cls) span(x, class=cls,
        style="display:inline-block; padding:2px 8px; margin:2px; border-radius:4px; background:#fff; border:1px solid #ddd;")

    banner <- if (perfect) {
        div(class="diff-box", style="border-color:#1b7a35; background:#eaf6ed;",
            h4(icon("circle-check"), " Sample IDs match", class="match-ok"),
            p(sprintf("All %d samples in the count matrix are present in the metadata, and vice versa.", length(shared))))
    } else {
        div(class="diff-box", style="border-color:#b21f2d; background:#fbeaec;",
            h4(icon("triangle-exclamation"), " Sample IDs do not fully match", class="match-bad"),
            p(sprintf("%d shared, %d only in counts, %d only in metadata. Only the %d shared samples will be analyzed.",
                      length(shared), length(only_counts), length(only_meta), length(shared))))
    }

    tagList(
        banner,
        fluidRow(
            column(4, div(class="diff-box",
                h5(strong(sprintf("Shared (%d)", length(shared))), class="match-ok"),
                if (length(shared)) lapply(shared, chip, cls="match-ok") else em("none"))),
            column(4, div(class="diff-box",
                h5(strong(sprintf("Only in counts (%d)", length(only_counts))), class=if(length(only_counts)) "match-bad" else "match-ok"),
                if (length(only_counts)) lapply(only_counts, chip, cls="match-bad") else em("none"))),
            column(4, div(class="diff-box",
                h5(strong(sprintf("Only in metadata (%d)", length(only_meta))), class=if(length(only_meta)) "match-bad" else "match-ok"),
                if (length(only_meta)) lapply(only_meta, chip, cls="match-bad") else em("none")))
        )
    )
})

# ─── Populate Design-Setup selectors once data is submitted ─────────────────────
# Valid design / batch factors: 2+ levels, but not all-unique (a per-sample ID column).
factorish_cols <- function(meta) {
    keep <- vapply(colnames(meta), function(cn) {
        v <- meta[[cn]]
        u <- unique(as.character(v[!is.na(v)]))
        length(u) >= 2 && length(u) < nrow(meta)
    }, logical(1))
    colnames(meta)[keep]
}

observe({
    meta <- ProcessedMeta()
    req(meta)
    cols <- factorish_cols(meta)
    req(length(cols) >= 1)
    updateSelectInput(session, "design_condition", choices=cols, selected=input$design_condition %||% cols[1])
    updateSelectInput(session, "batch_col",        choices=cols,
        selected=input$batch_col %||% guess_col(cols, c("batch","run","lane","plate"), cols[length(cols)]))
})

# Reference-level and covariate choices follow the chosen primary condition.
observe({
    meta <- ProcessedMeta(); req(meta)
    cond <- input$design_condition
    req(cond, cond %in% colnames(meta))
    levs <- sort(unique(as.character(meta[[cond]][!is.na(meta[[cond]])])))
    updateSelectInput(session, "design_reference", choices=levs, selected=input$design_reference %||% levs[1])

    cov_choices <- setdiff(factorish_cols(meta), cond)
    updateCheckboxGroupInput(session, "design_covariates", choices=cov_choices,
        selected=intersect(input$design_covariates, cov_choices))

    # Custom-contrast level pickers
    updateSelectInput(session, "cc_num", choices=levs, selected=levs[length(levs)])
    updateSelectInput(session, "cc_den", choices=levs, selected=levs[1])
})

# Biological variables to preserve through ComBat-seq (default = primary condition).
observe({
    meta <- ProcessedMeta(); req(meta)
    cond <- input$design_condition
    cols <- factorish_cols(meta)
    updateCheckboxGroupInput(session, "combat_preserve",
        choices=cols, selected=input$combat_preserve %||% cond)
})
