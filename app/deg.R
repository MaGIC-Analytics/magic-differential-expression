# ═══════════════════════════════════════════════════════════════════════════════
#  DIFFERENTIAL EXPRESSION ENGINE
#  Builds the design, optionally pre-corrects with ComBat-seq, runs DESeq2 /
#  edgeR-GLM / limma-voom, and normalizes every result to the canonical schema:
#      gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
#  This schema is the contract with magic-volcano / magic-heatmap / magic-setcomparison.
# ═══════════════════════════════════════════════════════════════════════════════

# ─── Canonical-schema helpers ───────────────────────────────────────────────────
canonical_table <- function(gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj) {
    data.frame(
        gene           = as.character(gene),
        baseMean       = as.numeric(baseMean),
        log2FoldChange = as.numeric(log2FoldChange),
        lfcSE          = as.numeric(lfcSE),
        stat           = as.numeric(stat),
        pvalue         = as.numeric(pvalue),
        padj           = as.numeric(padj),
        stringsAsFactors = FALSE
    )
}

# Attach an optional Symbol column from the gene-info table (matched on gene id)
attach_symbol <- function(df, gi) {
    if (is.null(gi) || !"GeneID" %in% colnames(gi)) return(df)
    df$Symbol <- gi$Symbol[match(df$gene, gi$GeneID)]
    df
}

# Build a level-vs-level contrast vector over a model.matrix design.
# Reference level has no coefficient column (absorbed in the intercept) → stays 0.
make_contrast_vector <- function(design_mat, cond, num, den) {
    cn <- colnames(design_mat)
    v  <- setNames(rep(0, length(cn)), cn)
    num_col <- paste0(cond, num); den_col <- paste0(cond, den)
    if (num_col %in% cn) v[num_col] <- v[num_col] + 1
    if (den_col %in% cn) v[den_col] <- v[den_col] - 1
    v
}

# ═══════════════════════════════════════════════════════════════════════════════
#  CONTRASTS (Setup & Run tab)
# ═══════════════════════════════════════════════════════════════════════════════

CustomContrasts <- reactiveVal(list())

cond_levels <- reactive({
    meta <- ProcessedMeta(); req(meta)
    cond <- input$design_condition
    req(cond, cond %in% colnames(meta))
    sort(unique(as.character(meta[[cond]][!is.na(meta[[cond]])])))
})

# Default (each non-reference level vs reference) + custom contrasts, de-duplicated.
ContrastList <- reactive({
    levs <- cond_levels()
    ref  <- input$design_reference %||% levs[1]
    req(ref %in% levs)
    non_ref  <- setdiff(levs, ref)
    defaults <- lapply(non_ref, function(l) list(num=l, den=ref))
    all_ct   <- c(defaults, CustomContrasts())
    keys     <- vapply(all_ct, function(x) paste(x$num, x$den, sep="|"), character(1))
    all_ct   <- all_ct[!duplicated(keys)]
    lapply(all_ct, function(x) { x$name <- paste0(x$num, "_vs_", x$den); x })
})

observeEvent(input$cc_add, {
    num <- input$cc_num; den <- input$cc_den
    if (is.null(num) || is.null(den) || num == den) {
        showNotification("Pick two different levels for a custom contrast.", type='warning', duration=5); return()
    }
    cur <- CustomContrasts()
    cur[[length(cur) + 1]] <- list(num=num, den=den)
    CustomContrasts(cur)
})
observeEvent(input$cc_clear, { CustomContrasts(list()) })

output$design_formula <- renderText({
    meta <- ProcessedMeta(); req(meta)
    cond <- input$design_condition; req(cond)
    terms <- c(input$design_covariates, cond)            # condition last
    f <- paste("~", paste(terms, collapse=" + "))
    extra <- if (isTRUE(input$use_combat)) "\n(counts pre-corrected with ComBat-seq before fitting)" else ""
    paste0(f, "      [reference: ", cond, " = ", input$design_reference %||% "?", "]", extra)
})

output$contrast_table <- DT::renderDataTable({
    cts <- ContrastList()
    shiny::validate(need(length(cts) > 0, "Pick a primary condition with at least two levels."))
    ref <- input$design_reference
    df <- data.frame(
        Contrast    = vapply(cts, `[[`, character(1), "name"),
        Numerator   = vapply(cts, `[[`, character(1), "num"),
        Denominator = vapply(cts, `[[`, character(1), "den"),
        stringsAsFactors = FALSE)
    df$Type <- ifelse(df$Denominator == ref, "default (vs reference)", "custom")
    DT::datatable(df, style='bootstrap', rownames=FALSE, options=list(pageLength=10, dom='t'))
})

output$group_sizes_table <- DT::renderDataTable({
    meta <- ProcessedMeta(); req(meta)
    cond <- input$design_condition; req(cond %in% colnames(meta))
    tb <- as.data.frame(table(as.character(meta[[cond]])), stringsAsFactors=FALSE)
    colnames(tb) <- c(cond, "n samples")
    DT::datatable(tb, style='bootstrap', rownames=FALSE, options=list(dom='t'))
})

# Redundancy warning: same column used for both batch correction and a covariate.
output$combat_warning <- renderUI({
    if (!isTRUE(input$use_combat)) return(NULL)
    bc <- input$batch_col
    if (!is.null(bc) && bc %in% (input$design_covariates %||% character(0))) {
        div(class="diff-box", style="border-color:#b21f2d; background:#fbeaec; margin-top:8px;",
            span(class="match-bad", icon("triangle-exclamation"),
                 sprintf(" '%s' is both the ComBat-seq batch and a design covariate.", bc)),
            p("Correcting for batch twice over-corrects. Remove it from the covariates above, or turn off ComBat-seq.",
              style="margin:4px 0 0;"))
    } else NULL
})

# ═══════════════════════════════════════════════════════════════════════════════
#  RUN
# ═══════════════════════════════════════════════════════════════════════════════

DEResults <- reactiveVal(NULL)

run_deseq2 <- function(counts, md, cond, covariates, contrasts, test, indep_filter) {
    terms       <- c(covariates, cond)
    full_form   <- as.formula(paste("~", paste(terms, collapse=" + ")))
    dds <- DESeqDataSetFromMatrix(countData=counts, colData=md, design=full_form)
    if (test == "LRT") {
        reduced <- if (length(covariates) > 0)
            as.formula(paste("~", paste(covariates, collapse=" + "))) else ~ 1
        dds <- DESeq(dds, test="LRT", reduced=reduced)
    } else {
        dds <- DESeq(dds)
    }
    tables <- list()
    for (ct in contrasts) {
        res <- results(dds, contrast=c(cond, ct$num, ct$den), independentFiltering=indep_filter)
        tables[[ct$name]] <- canonical_table(rownames(res), res$baseMean, res$log2FoldChange,
                                             res$lfcSE, res$stat, res$pvalue, res$padj)
    }
    list(tables=tables, aux=list(type="deseq2", dds=dds))
}

run_edger <- function(counts, md, cond, covariates, contrasts, tmm) {
    terms      <- c(covariates, cond)
    full_form  <- as.formula(paste("~", paste(terms, collapse=" + ")))
    design_mat <- model.matrix(full_form, data=md)
    y    <- edgeR::DGEList(counts=counts)
    keep <- edgeR::filterByExpr(y, design=design_mat)
    y    <- y[keep, , keep.lib.sizes=FALSE]
    y    <- edgeR::calcNormFactors(y, method=if (tmm) "TMM" else "none")
    y    <- edgeR::estimateDisp(y, design_mat)
    fit  <- edgeR::glmQLFit(y, design_mat)
    basemean <- rowMeans(edgeR::cpm(y, normalized.lib.sizes=TRUE))
    tables <- list()
    for (ct in contrasts) {
        cv  <- make_contrast_vector(design_mat, cond, ct$num, ct$den)
        qlf <- edgeR::glmQLFTest(fit, contrast=cv)
        tt  <- edgeR::topTags(qlf, n=Inf, sort.by="none")$table
        g   <- rownames(tt)
        # edgeR does not expose a per-gene LFC standard error → lfcSE = NA (schema-stable).
        tables[[ct$name]] <- canonical_table(g, basemean[g], tt$logFC, NA_real_, tt$F, tt$PValue, tt$FDR)
    }
    list(tables=tables, aux=list(type="edger", y=y))
}

run_limma <- function(counts, md, cond, covariates, contrasts, qweights) {
    terms      <- c(covariates, cond)
    full_form  <- as.formula(paste("~", paste(terms, collapse=" + ")))
    design_mat <- model.matrix(full_form, data=md)
    dge  <- edgeR::DGEList(counts=counts)
    keep <- edgeR::filterByExpr(dge, design=design_mat)
    dge  <- dge[keep, , keep.lib.sizes=FALSE]
    dge  <- edgeR::calcNormFactors(dge, method="TMM")
    v    <- if (qweights) limma::voomWithQualityWeights(dge, design_mat, save.plot=TRUE)
            else          limma::voom(dge, design_mat, save.plot=TRUE)
    fit  <- limma::lmFit(v, design_mat)
    tables <- list()
    for (ct in contrasts) {
        cv   <- make_contrast_vector(design_mat, cond, ct$num, ct$den)
        fit2 <- limma::eBayes(limma::contrasts.fit(fit, contrasts=cv))
        tt   <- limma::topTable(fit2, coef=1, number=Inf, sort.by="none")
        g    <- rownames(tt)
        lfc_se <- sqrt(fit2$s2.post) * fit2$stdev.unscaled[, 1]
        tables[[ct$name]] <- canonical_table(g, 2^tt$AveExpr, tt$logFC, lfc_se[g], tt$t, tt$P.Value, tt$adj.P.Val)
    }
    list(tables=tables, aux=list(type="limma", v=v))
}

observeEvent(input$run_de, {
    counts <- tryCatch(ProcessedCounts(), error=function(e) NULL)
    meta   <- tryCatch(ProcessedMeta(),   error=function(e) NULL)
    if (is.null(counts) || is.null(meta)) {
        showNotification("Load or upload valid data in Setup & Run first.", type='error', duration=6); return()
    }
    cond <- input$design_condition; ref <- input$design_reference
    covariates <- setdiff(intersect(input$design_covariates, colnames(meta)), cond)
    contrasts  <- ContrastList()
    if (is.null(cond) || is.null(ref) || length(contrasts) == 0) {
        showNotification("Finish the design (condition, reference, contrasts) on Design Setup.", type='error', duration=6); return()
    }

    # Build a model-ready metadata frame: condition releveled to the reference,
    # character covariates coerced to factors.
    md <- meta
    md[[cond]] <- relevel(factor(as.character(md[[cond]])), ref=ref)
    for (cv in covariates) if (!is.numeric(md[[cv]])) md[[cv]] <- factor(as.character(md[[cv]]))

    method <- input$de_method %||% "deseq2"

    withProgress(message=paste("Running", toupper(method)), value=0.1, {
        out <- tryCatch({
            counts_use   <- counts
            corrected    <- NULL
            combat_used  <- isTRUE(input$use_combat)

            # ── ComBat-seq pre-correction (runs first, feeds the chosen method) ──
            if (combat_used) {
                incProgress(0.1, detail="ComBat-seq batch correction")
                bc <- input$batch_col
                if (is.null(bc) || !bc %in% colnames(meta)) stop("Pick a valid batch column.")
                batch_vec <- as.character(meta[[bc]])
                preserve  <- setdiff(input$combat_preserve %||% character(0), bc)
                group_arg <- NULL; covar_mod <- NULL
                if (length(preserve) == 1) {
                    group_arg <- factor(as.character(meta[[preserve]]))
                } else if (length(preserve) > 1) {
                    covar_mod <- model.matrix(
                        as.formula(paste("~", paste(preserve, collapse=" + "))), data=meta)
                }
                corrected  <- sva::ComBat_seq(as.matrix(counts), batch=batch_vec,
                                              group=group_arg, covar_mod=covar_mod)
                storage.mode(corrected) <- "integer"
                counts_use <- corrected
            }

            incProgress(0.3, detail="Fitting model")
            res <- if (method == "deseq2") {
                run_deseq2(counts_use, md, cond, covariates, contrasts,
                           test=input$deseq2_test %||% "Wald",
                           indep_filter=isTRUE(input$deseq2_indep_filter))
            } else if (method == "edger") {
                run_edger(counts_use, md, cond, covariates, contrasts, tmm=isTRUE(input$edger_tmm))
            } else {
                run_limma(counts_use, md, cond, covariates, contrasts, qweights=isTRUE(input$limma_qweights))
            }

            incProgress(0.4, detail="Assembling results")
            list(
                tables         = res$tables,
                aux            = res$aux,
                method         = method,
                contrast_names = names(res$tables),
                combat_used    = combat_used,
                corrected      = corrected,
                counts_raw     = counts,
                meta           = md,
                cond           = cond,
                ref            = ref,
                batch_col      = if (combat_used) input$batch_col else NULL,
                geneinfo       = ProcessedGeneInfo()
            )
        }, error=function(e) {
            showNotification(paste("Analysis error:", conditionMessage(e)), type='error', duration=NULL); NULL
        })

        if (!is.null(out)) {
            DEResults(out)
            showNotification(
                sprintf("%s complete: %d contrast(s).",
                        c(deseq2="DESeq2", edger="edgeR-GLM", limma="limma-voom")[method],
                        length(out$contrast_names)),
                type='message', duration=5)
        }
    })
})

# ─── Run-tab status / summary ───────────────────────────────────────────────────
method_label <- c(deseq2="DESeq2", edger="edgeR-GLM", limma="limma-voom")

output$run_status <- renderUI({
    res <- DEResults()
    if (is.null(res)) return(helpText("No run yet."))
    tagList(strong("Last run:"),
        p(sprintf("%s · %d contrast(s)%s",
                  method_label[res$method], length(res$contrast_names),
                  if (isTRUE(res$combat_used)) " · ComBat-seq" else ""), style="margin-top:4px;"))
})

output$run_summary <- renderUI({
    res <- DEResults()
    if (is.null(res)) return(helpText("Configure the design and method, then click Run Analysis."))
    rows <- lapply(res$contrast_names, function(cn) {
        df  <- res$tables[[cn]]
        sig <- sum(!is.na(df$padj) & df$padj <= 0.05 & abs(df$log2FoldChange) >= 1)
        tags$tr(tags$td(cn), tags$td(nrow(df)), tags$td(sig))
    })
    tagList(
        h4(sprintf("%s — %d contrast(s)", method_label[res$method], length(res$contrast_names)), style="color:#0F344C;"),
        if (isTRUE(res$combat_used)) p(icon("circle-check"), " Counts were pre-corrected with ComBat-seq.") else NULL,
        tags$table(class="table table-striped",
            tags$thead(tags$tr(tags$th("Contrast"), tags$th("Genes tested"),
                               tags$th("Significant (padj ≤ 0.05, |log2FC| ≥ 1)"))),
            tags$tbody(rows)),
        p(em("Open the Results tab for full per-contrast tables and adjustable thresholds."))
    )
})

# ═══════════════════════════════════════════════════════════════════════════════
#  RESULTS — one dynamic sub-tab per contrast
# ═══════════════════════════════════════════════════════════════════════════════

output$results_tabs_ui <- renderUI({
    res <- DEResults(); req(res)
    tabs <- lapply(res$contrast_names, function(cn) {
        id <- safe_id(cn)
        tabPanel(title=cn,
            hr(),
            fluidRow(
                column(4, sliderInput(paste0("padj_", id), "padj cutoff:",     min=0, max=1, value=0.05, step=0.005)),
                column(4, sliderInput(paste0("lfc_",  id), "|log2FC| cutoff:", min=0, max=5, value=1,    step=0.1)),
                column(4, br(), uiOutput(paste0("nsig_", id)))
            ),
            fluidRow(style="margin-bottom:12px;",
                column(6, downloadButton(paste0("dl_full_", id), "Download full table")),
                column(6, downloadButton(paste0("dl_filt_", id), "Download filtered (significant) table"))
            ),
            DT::dataTableOutput(paste0("restab_", id))
        )
    })
    do.call(tabsetPanel, c(list(id="ResultsTabs"), tabs))
})

# Register the per-contrast outputs whenever a new result set lands.
observeEvent(DEResults(), {
    res <- DEResults(); req(res)
    for (cn in res$contrast_names) local({
        .cn   <- cn
        id    <- safe_id(.cn)
        tbl   <- attach_symbol(res$tables[[.cn]], res$geneinfo)

        output[[paste0("restab_", id)]] <- DT::renderDataTable({
            cols <- intersect(input$result_cols %||% colnames(tbl), colnames(tbl))
            if (length(cols) == 0) cols <- colnames(tbl)
            d   <- tbl[, cols, drop=FALSE]
            num <- intersect(c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"), cols)
            dt  <- DT::datatable(d, style='bootstrap', rownames=FALSE, filter='top',
                                 options=list(pageLength=15, scrollX=TRUE))
            if (length(num) > 0) dt <- DT::formatSignif(dt, num, 4)
            dt
        })

        output[[paste0("nsig_", id)]] <- renderUI({
            p_cut <- input[[paste0("padj_", id)]] %||% 0.05
            f_cut <- input[[paste0("lfc_",  id)]] %||% 1
            n <- sum(!is.na(tbl$padj) & tbl$padj <= p_cut & abs(tbl$log2FoldChange) >= f_cut)
            span(class="nsig-badge", sprintf("%d significant", n))
        })

        output[[paste0("dl_full_", id)]] <- downloadHandler(
            filename = function() paste0(id, "_full.", input$table_format %||% "csv"),
            content  = function(file) {
                sep <- if ((input$table_format %||% "csv") == "tsv") "\t" else ","
                fwrite(tbl, file, sep=sep)
            })

        output[[paste0("dl_filt_", id)]] <- downloadHandler(
            filename = function() paste0(id, "_significant.", input$table_format %||% "csv"),
            content  = function(file) {
                p_cut <- input[[paste0("padj_", id)]] %||% 0.05
                f_cut <- input[[paste0("lfc_",  id)]] %||% 1
                keep  <- !is.na(tbl$padj) & tbl$padj <= p_cut & abs(tbl$log2FoldChange) >= f_cut
                sep   <- if ((input$table_format %||% "csv") == "tsv") "\t" else ","
                fwrite(tbl[keep, , drop=FALSE], file, sep=sep)
            })
    })
})

# ─── ComBat-seq corrected-count export (Results sidebar) ────────────────────────
output$combat_export_ui <- renderUI({
    res <- DEResults()
    if (is.null(res) || !isTRUE(res$combat_used) || is.null(res$corrected)) return(NULL)
    tagList(
        hr(),
        div(class="control-group-title", "ComBat-seq output"),
        p(em("Batch-corrected counts for visualization tools that can't model batch."), style="font-size:12px;"),
        downloadButton("download_corrected", "Download batch-corrected counts", class="btn btn-warning btn-block")
    )
})

output$download_corrected <- downloadHandler(
    filename = function() paste0("combat_seq_corrected_counts.", input$table_format %||% "csv"),
    content  = function(file) {
        res <- DEResults(); req(res$corrected)
        m   <- res$corrected
        df  <- data.frame(GeneID=rownames(m), m, check.names=FALSE)
        sep <- if ((input$table_format %||% "csv") == "tsv") "\t" else ","
        fwrite(df, file, sep=sep)
    })

# ═══════════════════════════════════════════════════════════════════════════════
#  DIAGNOSTICS
# ═══════════════════════════════════════════════════════════════════════════════

observeEvent(DEResults(), {
    res <- DEResults(); req(res)
    updateSelectInput(session, "diag_contrast", choices=res$contrast_names, selected=res$contrast_names[1])
})

diag_dims <- function() list(
    h = if (isTRUE(input$diag_resize)) input$diag_height %||% 600 else 600,
    w = if (isTRUE(input$diag_resize)) input$diag_width  %||% 850 else 850
)

# Shared ggplot theme driven by the per-plot font / legend controls.
diag_theme <- function() {
    theme_bw() +
    theme(
        plot.title   = element_text(size=input$sty_title  %||% 15, face="bold", hjust=0.5),
        axis.title.x = element_text(size=input$sty_xtitle %||% 13),
        axis.title.y = element_text(size=input$sty_ytitle %||% 13),
        axis.text.x  = element_text(size=input$sty_xtext  %||% 11),
        axis.text.y  = element_text(size=input$sty_ytext  %||% 11),
        legend.position = input$sty_legend_pos  %||% "top",
        legend.text  = element_text(size=input$sty_legend_size %||% 11),
        legend.title = element_text(size=input$sty_legend_size %||% 11)
    )
}

# ─── MA plot (per contrast) ─────────────────────────────────────────────────────
ma_plotter <- reactive({
    res <- DEResults(); req(res)
    cn  <- input$diag_contrast %||% res$contrast_names[1]
    req(cn %in% res$contrast_names)
    df  <- res$tables[[cn]]
    df  <- df[is.finite(df$baseMean) & df$baseMean > 0 & is.finite(df$log2FoldChange), , drop=FALSE]
    p_cut <- input$diag_padj %||% 0.05
    df$sig <- factor(!is.na(df$padj) & df$padj <= p_cut, levels=c(FALSE, TRUE))
    ggplot(df, aes(x=log2(baseMean), y=log2FoldChange, color=sig)) +
        geom_point(size=input$sty_point %||% 1.4, alpha=0.6) +
        geom_hline(yintercept=0, linetype="dashed", color="#333333") +
        scale_color_manual(
            values=c("FALSE"=input$ma_nonsig_color %||% "#999999", "TRUE"=input$ma_sig_color %||% "#b21f2d"),
            labels=c("FALSE"="n.s.", "TRUE"=sprintf("padj ≤ %.3g", p_cut)), drop=FALSE, name=NULL) +
        labs(title=paste("MA plot —", cn), x="log2 mean expression (baseMean)", y="log2 fold-change") +
        diag_theme()
})

output$ma_out <- renderPlot({ ma_plotter() },
    height=function() diag_dims()$h, width=function() diag_dims()$w)

output$download_ma <- downloadHandler(
    filename=function() paste0("MA_", safe_id(input$diag_contrast %||% "contrast"), ".", input$ma_fmt %||% "png"),
    content =function(file) save_plot_file(file, input$ma_fmt %||% "png", ma_plotter(), diag_dims()$h, diag_dims()$w))

# ─── P-value histogram (per contrast) ───────────────────────────────────────────
pval_plotter <- reactive({
    res <- DEResults(); req(res)
    cn  <- input$diag_contrast %||% res$contrast_names[1]
    req(cn %in% res$contrast_names)
    df  <- res$tables[[cn]]
    df  <- df[is.finite(df$pvalue), , drop=FALSE]
    ggplot(df, aes(x=pvalue)) +
        geom_histogram(boundary=0, bins=40, fill=input$hist_color %||% "#377EB8", color="white") +
        labs(title=paste("P-value histogram —", cn), x="raw p-value", y="number of genes") +
        diag_theme()
})

output$pval_out <- renderPlot({ pval_plotter() },
    height=function() diag_dims()$h, width=function() diag_dims()$w)

output$download_pval <- downloadHandler(
    filename=function() paste0("pvalue_hist_", safe_id(input$diag_contrast %||% "contrast"), ".", input$pval_fmt %||% "png"),
    content =function(file) save_plot_file(file, input$pval_fmt %||% "png", pval_plotter(), diag_dims()$h, diag_dims()$w))

# ─── Dispersion / mean-variance (per fit, base graphics) ────────────────────────
draw_disp <- function(res, cex=1) {
    aux <- res$aux
    if (aux$type == "deseq2") {
        DESeq2::plotDispEsts(aux$dds, main="DESeq2 dispersion estimates")
    } else if (aux$type == "edger") {
        edgeR::plotBCV(aux$y, main="edgeR biological coefficient of variation")
    } else if (aux$type == "limma") {
        vp <- aux$v$voom.xy; vl <- aux$v$voom.line
        if (!is.null(vp)) {
            plot(vp$x, vp$y, pch=16, cex=0.3, col="#377EB8",
                 xlab=vp$xlab %||% "log2( count size + 0.5 )",
                 ylab=vp$ylab %||% "sqrt( standard deviation )",
                 main="limma-voom mean-variance trend")
            if (!is.null(vl)) lines(vl$x, vl$y, col="#b21f2d", lwd=2)
        } else {
            plot.new(); text(0.5, 0.5, "Mean-variance plot unavailable.")
        }
    }
}

# Description reflects only the method that was actually run.
output$disp_note <- renderUI({
    res <- DEResults(); req(res)
    txt <- switch(res$method,
        deseq2 = "DESeq2 dispersion estimates — per-gene dispersion (black) shrunk toward the fitted mean–dispersion trend (red); final shrunken values in blue. Points should track the trend.",
        edger  = "edgeR biological coefficient of variation (BCV) vs abundance — the common, trended, and tagwise dispersions used for the quasi-likelihood F-tests.",
        limma  = "limma-voom mean–variance trend — the per-observation precision weights. Expect a smooth, decreasing curve.",
        "Dispersion / mean–variance diagnostic for the fitted model.")
    p(em(txt))
})

output$disp_out <- renderPlot({
    res <- DEResults(); req(res)
    ts <- (input$sty_disp_text %||% 12) / 12
    par(cex.axis=ts, cex.lab=ts, cex.main=ts * 1.1)
    draw_disp(res)
}, height=function() diag_dims()$h, width=function() diag_dims()$w)

output$download_disp <- downloadHandler(
    filename=function() paste0("dispersion_", DEResults()$method %||% "fit", ".", input$disp_fmt %||% "png"),
    content =function(file) {
        res <- DEResults(); req(res); ts <- (input$sty_disp_text %||% 12) / 12
        save_plot_file(file, input$disp_fmt %||% "png", {
            par(cex.axis=ts, cex.lab=ts, cex.main=ts * 1.1); draw_disp(res)
        }, diag_dims()$h, diag_dims()$w)
    })

# ─── Batch-correction before/after PCA (only when ComBat-seq was used) ──────────
output$batch_pca_note <- renderUI({
    res <- DEResults()
    if (is.null(res) || !isTRUE(res$combat_used)) {
        return(div(class="diff-box",
            p("This plot only applies when ComBat-seq batch correction was used. Enable it in Setup & Run → Design and re-run.")))
    }
    NULL
})

batch_pca_plotter <- reactive({
    res <- DEResults(); req(res)
    shiny::validate(need(isTRUE(res$combat_used) && !is.null(res$corrected),
        "ComBat-seq was not used in this run."))
    pca_df <- function(m, label) {
        lm <- log2(edgeR::cpm(m) + 1)
        v  <- matrixStats::rowVars(lm)
        top <- order(v, decreasing=TRUE)[seq_len(min(500, nrow(lm)))]
        pc <- prcomp(t(lm[top, , drop=FALSE]), scale.=FALSE)
        ve <- (pc$sdev^2) / sum(pc$sdev^2)
        data.frame(PC1=pc$x[, 1], PC2=pc$x[, 2], Sample=colnames(m), stage=label,
                   ve1=round(100 * ve[1], 1), ve2=round(100 * ve[2], 1), stringsAsFactors=FALSE)
    }
    df <- rbind(pca_df(res$counts_raw, "Before (raw)"),
                pca_df(res$corrected,  "After (ComBat-seq)"))
    df$stage     <- factor(df$stage, levels=c("Before (raw)", "After (ComBat-seq)"))
    df$Batch     <- as.character(res$meta[df$Sample, res$batch_col])
    df$Condition <- as.character(res$meta[df$Sample, res$cond])
    ggplot(df, aes(x=PC1, y=PC2, color=Batch, shape=Condition)) +
        geom_point(size=(input$sty_point %||% 1.4) + 1.6, alpha=0.85) +
        facet_wrap(~stage, scales="free") +
        labs(title="Batch effect: before vs after ComBat-seq", x="PC1", y="PC2") +
        diag_theme()
})

output$batchpca_out <- renderPlot({ batch_pca_plotter() },
    height=function() diag_dims()$h, width=function() max(diag_dims()$w, 900))

output$download_batchpca <- downloadHandler(
    filename=function() paste0("batch_correction_pca.", input$batchpca_fmt %||% "png"),
    content =function(file) save_plot_file(file, input$batchpca_fmt %||% "png", batch_pca_plotter(),
                                           diag_dims()$h, max(diag_dims()$w, 900)))
