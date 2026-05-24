library(shiny)
require(shinyjs)
library(shinythemes)
require(shinycssloaders)
library(shinyWidgets)

library(DT)
library(tidyverse)
library(data.table)
library(colourpicker)
library(RColorBrewer)
library(matrixStats)
library(ggrepel)
library(DESeq2)
library(edgeR)
library(limma)
library(sva)

# Shared widgets / option vectors -------------------------------------------------
file_accept <- c('text/csv', 'text/comma-separated-values, text/plain', '.csv',
                 'text/tsv', 'text/tab-separated-values, text/plain', '.tsv', '.txt')
img_formats <- c('png','pdf','svg','tiff','jpeg','eps')
legend_positions <- c("Top"="top", "Bottom"="bottom", "Right"="right", "Left"="left", "None"="none")

tagList(
    tags$head(
        includeHTML(("www/GA.html")),
        tags$style(type = 'text/css','.navbar-brand{display:none;}'),
        tags$style(HTML("
            .control-group-title { font-weight:bold; font-size:14px; color:#0F344C; margin:6px 0; }
            .step-title { font-weight:bold; font-size:16px; color:#fff; background:#0F344C;
                          border-radius:4px; padding:4px 10px; margin:4px 0 8px; }
            .match-ok   { color:#1b7a35; font-weight:bold; }
            .match-bad  { color:#b21f2d; font-weight:bold; }
            .diff-box   { border:1px solid #ddd; border-radius:6px; padding:10px 14px; margin-bottom:12px; background:#f9f9f9; }
            .nsig-badge { display:inline-block; padding:4px 12px; border-radius:14px; background:#0F344C;
                          color:#fff; font-weight:bold; font-size:15px; }
            #show_help_float {
                position: fixed; bottom: 28px; right: 28px; z-index: 9999;
                border-radius: 50%; width: 46px; height: 46px; font-size: 20px;
                padding: 0; box-shadow: 0 3px 8px rgba(0,0,0,0.25);
            }
        "))
    ),
    ## Global always-visible help button (fixed bottom-right)
    actionButton("show_help_float", label=NULL,
        icon=icon("circle-question"),
        title="Help & documentation",
        class="btn btn-info"
    ),
    fluidPage(theme = shinytheme('yeti'),
            windowTitle = "MaGIC Differential Expression Tool",
            useShinyjs(),
            titlePanel(
                fluidRow(
                column(2, tags$a(href='http://www.bioinformagic.io/', tags$img(height=75, src="MaGIC_Icon_0f344c.svg")), align='center'),
                column(10, fluidRow(
                    column(10, h1(strong('MaGIC Differential Expression Tool'), align='center', style="color:#0F344C;"))
                ))
                ),
                windowTitle = "MaGIC Differential Expression Tool" ),
                tags$style(type='text/css', '.navbar{font-size:20px;}'),
                tags$style(type='text/css', '.nav-tabs{padding-bottom:20px;}'),
                tags$style(type='text/css', '.navbar-default{background-color:#0F344C;}'),
                tags$style(type='text/css', HTML('.navbar { background-color: #0F344C;}
                          .tab-panel{ background-color: #0F344C;}
                          .navbar-default .navbar-nav > .active > a,
                           .navbar-default .navbar-nav > .active > a:focus,
                           .navbar-default .navbar-nav > .active > a:hover {
                                color: white;
                                background-color: #008cba;
                            }')
                          ),
                tags$head(tags$style(".modal-dialog{ width:1300px}")),

        navbarPage(title="", id='NAVTABS',

        ## Intro Page
##########################################################################################################################################################
            tabPanel('Introduction',
                fluidRow(
                    column(2),
                    column(8,
                        column(12, align="center", style="margin-bottom:25px;",
                            h3(markdown("Welcome to the Differential Expression Tool by the
                            [Molecular and Genomics Informatics Core (MaGIC)](http://www.bioinformagic.io)."))),
                        column(12, align="center", style="margin-bottom:25px;",
                            actionButton("goto_setup", "Get Started  →", class="btn btn-info btn-lg")),
                        hr(),
                        h4("What This Tool Does", style="color:#0F344C;"),
                        markdown("This is the **DE engine** of the MaGIC bulk-expression pipeline. Upload a **raw count matrix**
                        and sample metadata, build a design, and run **DESeq2**, **edgeR-GLM**, or **limma-voom**. It produces a
                        results table per contrast — `gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj` — that drops
                        straight into **magic-volcano**, **magic-heatmap**, and **magic-setcomparison**."),
                        hr(),

                        h4("Which DE method should I use?", style="color:#0F344C;"),
                        fluidRow(
                            column(4, div(class="diff-box",
                                h5(strong("DESeq2"), style="color:#0F344C;"),
                                p("Small-to-moderate sample sizes (~3–10 per group). Shrunken fold-change estimates and the most
                                  permissive about low counts. ", strong("The default choice"), " for most experiments."))),
                            column(4, div(class="diff-box",
                                h5(strong("edgeR-GLM"), style="color:#0F344C;"),
                                p("Flexible designs, robust to complex multi-factor models, with power comparable to DESeq2 in
                                  most settings."))),
                            column(4, div(class="diff-box",
                                h5(strong("limma-voom"), style="color:#0F344C;"),
                                p("Larger sample sizes (>10 per group). Fast and well-calibrated when you trust the
                                  mean-variance assumption.")))
                        ),
                        markdown("**All three normalize raw counts internally** — DESeq2 uses median-of-ratios; edgeR and
                        limma-voom use TMM. Feed this tool **raw integer counts**, *not* the normalized output of magic-qc."),
                        hr(),

                        h4("When should I correct for batch?", style="color:#0F344C;"),
                        div(class="diff-box",
                            h5(strong("First-line: add batch as a covariate in your design"), style="color:#1b7a35;"),
                            markdown("In **Setup & Run → Design**, add your batch variable as a **covariate**. The model handles
                            batch within the statistical framework — no counts modified, fewer assumptions, no inflated Type I
                            error. **Try this first for any DE analysis.**")
                        ),
                        div(class="diff-box",
                            h5(strong("Alternative: pre-correct counts with ComBat-seq"), style="color:#b21f2d;"),
                            markdown("Pre-correcting the counts (Setup & Run → *Batch Correction*) is appropriate only when batch
                            is **severely confounded** with biology, when the covariate approach produces **unstable fits**, or when
                            you need a **batch-corrected count matrix as an output artifact** for visualization / clustering tools
                            that cannot model batch themselves. ComBat-seq discards information and can **inflate false positives** if
                            used unnecessarily — don't reach for it by default.")
                        ),
                        hr(),

                        h4("Required Input Data Formats", style="color:#0F344C;"),
                        fluidRow(
                            column(6,
                                div(class="diff-box",
                                    h5(strong("Raw Count Matrix"), style="color:#0F344C;"),
                                    tags$ul(
                                        tags$li("File format: CSV or TSV"),
                                        tags$li("Rows: genes (one gene per row)"),
                                        tags$li("Columns: samples (one sample per column)"),
                                        tags$li("First column: gene identifiers"),
                                        tags$li("Values: raw (un-normalized) integer counts")
                                    ),
                                    tags$pre("GeneID, Control1, Control2, Treat1\nG0001,  149,      122,      218\nG0002,  409,      151,      46")
                                )
                            ),
                            column(6,
                                div(class="diff-box",
                                    h5(strong("Sample Metadata"), style="color:#0F344C;"),
                                    tags$ul(
                                        tags$li("File format: CSV or TSV"),
                                        tags$li("Rows: samples (one sample per row)"),
                                        tags$li("First column: sample names — must match matrix column names"),
                                        tags$li("Additional columns: condition, batch, sex, time, ...")
                                    ),
                                    tags$pre("Sample,    Condition, Batch\nControl1,  Control,   B1\nTreat1,    TreatA,    B2")
                                )
                            )
                        ),
                        div(class="diff-box",
                            h5(strong("Gene Info Table (optional)"), style="color:#0F344C;"),
                            p("Maps gene IDs to symbols so the results tables carry a Symbol column for downstream annotation."),
                            tags$pre("GeneID,  Symbol\nG0001,   TP53\nG0002,   EGFR")
                        ),
                        hr()
                    ),
                    column(2)
                )
            ),

        ## Setup & Run Page (data + design + run, all in one)
##########################################################################################################################################################
            tabPanel('Setup & Run',
                fluidRow(
                    column(3,
                        wellPanel(
                            ## ── 1 · Data ───────────────────────────────────────────────
                            div(class="step-title", "1 · Data"),
                            materialSwitch("DemoData", label="Upload your own data", value=FALSE, right=TRUE, status='info'),
                            conditionalPanel("input.DemoData",
                                fileInput('counts_file', 'Raw count matrix (CSV/TSV)', accept=file_accept, multiple=FALSE),
                                fileInput('metadata_file', 'Sample metadata (CSV/TSV)', accept=file_accept, multiple=FALSE),
                                fileInput('geneinfo_file', 'Gene info (optional, CSV/TSV)', accept=file_accept, multiple=FALSE),
                                uiOutput('mapping_ui')
                            ),
                            conditionalPanel("input.DemoData==false",
                                p(em("Demo data is loaded by default: 600 genes × 12 samples in 3 conditions (Control / TreatA /
                                     TreatB), with a partially confounded batch and ~100 truly DE genes per treatment. Configure the
                                     design below and click Run.")),
                                helpText("Flip the switch above to upload your own counts + metadata.")
                            ),
                            hr(),

                            ## ── 2 · Design ─────────────────────────────────────────────
                            div(class="step-title", "2 · Design"),
                            selectInput("design_condition", "Primary condition column:", choices=NULL),
                            selectInput("design_reference", "Reference level:", choices=NULL),
                            helpText("Fold-changes are reported relative to the reference level."),
                            checkboxGroupInput("design_covariates", "Additive covariates / blocking factors:", choices=NULL),
                            helpText("Added to the model additively (no interactions in v1). Add batch here as the first-line way to correct for it."),
                            hr(),
                            div(class="control-group-title", "Batch Correction (ComBat-seq)"),
                            materialSwitch("use_combat", label="Pre-correct for batch with ComBat-seq", value=FALSE, right=TRUE, status='warning'),
                            div(style="font-size:12px; color:#666; margin-bottom:8px;",
                                icon("circle-info"),
                                " Prefer adding batch as a covariate above. Use ComBat-seq only when batch is severely confounded with",
                                " biology, when covariate fits are unstable, or when you need a corrected count matrix as an output artifact."),
                            conditionalPanel("input.use_combat",
                                selectInput("batch_col", "Batch column:", choices=NULL),
                                checkboxGroupInput("combat_preserve", "Biological variable(s) to preserve:", choices=NULL),
                                helpText("Passed to ComBat-seq's group / covar_mod so real biological differences are not removed."),
                                uiOutput("combat_warning")
                            ),
                            hr(),

                            ## ── 3 · Run ────────────────────────────────────────────────
                            div(class="step-title", "3 · Run"),
                            selectInput("de_method", "Method:",
                                choices=c("DESeq2"="deseq2", "edgeR-GLM"="edger", "limma-voom"="limma"),
                                selected="deseq2"),
                            conditionalPanel("input.de_method == 'deseq2'",
                                radioButtons("deseq2_test", "Test:", inline=TRUE,
                                    choices=c("Wald"="Wald", "LRT"="LRT"), selected="Wald"),
                                helpText("Wald tests each contrast directly. LRT tests the condition term as a whole (reduced model = covariates only)."),
                                materialSwitch("deseq2_indep_filter", label="Independent filtering", value=TRUE, right=TRUE, status='info')
                            ),
                            conditionalPanel("input.de_method == 'edger'",
                                materialSwitch("edger_tmm", label="TMM normalization", value=TRUE, right=TRUE, status='info'),
                                helpText("Quasi-likelihood F-tests (glmQLFit / glmQLFTest) on a filtered count matrix.")
                            ),
                            conditionalPanel("input.de_method == 'limma'",
                                materialSwitch("limma_qweights", label="Sample quality weights", value=FALSE, right=TRUE, status='info'),
                                helpText("voomWithQualityWeights down-weights lower-quality samples. TMM is always applied for limma-voom.")
                            ),
                            actionButton("run_de", "Run Analysis", class="btn btn-info btn-block", icon=icon("play")),
                            uiOutput("run_status")
                        )
                    ),
                    column(9,
                        tabsetPanel(id='SetupTabs',
                            tabPanel(title='Validation', hr(),
                                withSpinner(type=6, color='#5bc0de', uiOutput('validation_ui'))
                            ),
                            tabPanel(title='Contrasts', hr(),
                                h4("Design formula", style="color:#0F344C;"),
                                verbatimTextOutput("design_formula"),
                                hr(),
                                h4("Contrasts to test", style="color:#0F344C;"),
                                p("By default, every non-reference level of the primary condition is compared against the reference. Add custom level-vs-level comparisons below."),
                                fluidRow(
                                    column(4, selectInput("cc_num", "Numerator level:", choices=NULL)),
                                    column(4, selectInput("cc_den", "Denominator level:", choices=NULL)),
                                    column(4, br(), actionButton("cc_add", "Add contrast", class="btn btn-info"))
                                ),
                                actionButton("cc_clear", "Clear custom contrasts", class="btn btn-default btn-sm"),
                                hr(),
                                withSpinner(type=6, color='#5bc0de', DT::dataTableOutput("contrast_table"))
                            ),
                            tabPanel(title='Group Sizes', hr(),
                                p("Replicates per level of the primary condition — a quick check on the power available for each contrast."),
                                withSpinner(type=6, color='#5bc0de', DT::dataTableOutput("group_sizes_table"))
                            ),
                            tabPanel(title='Count Matrix', hr(),
                                withSpinner(type=6, color='#5bc0de', dataTableOutput('counts_table'))
                            ),
                            tabPanel(title='Metadata', hr(),
                                withSpinner(type=6, color='#5bc0de', dataTableOutput('metadata_table'))
                            ),
                            tabPanel(title='Gene Info', hr(),
                                withSpinner(type=6, color='#5bc0de', dataTableOutput('geneinfo_table'))
                            ),
                            tabPanel(title='Run Summary', hr(),
                                withSpinner(type=6, color='#5bc0de', uiOutput("run_summary"))
                            )
                        )
                    )
                )
            ),

        ## Results Page (hidden until run)
##########################################################################################################################################################
            tabPanel('Results',
                fluidRow(
                    column(3,
                        wellPanel(
                            h2('Results Options', align='center'),
                            hr(),
                            div(class="control-group-title", "Significance thresholds"),
                            p(em("Each contrast tab has its own padj and |log2FC| sliders driving its live 'n significant' badge and filtered download.")),
                            hr(),
                            div(class="control-group-title", "Table columns"),
                            checkboxGroupInput("result_cols", "Show columns:",
                                choices=c("gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj","Symbol"),
                                selected=c("gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj","Symbol")),
                            hr(),
                            div(class="control-group-title", "Download"),
                            radioButtons("table_format", "Table format:", inline=TRUE,
                                choices=c("CSV"="csv", "TSV"="tsv"), selected="csv"),
                            uiOutput("combat_export_ui")
                        )
                    ),
                    column(9,
                        withSpinner(type=6, color='#5bc0de', uiOutput("results_tabs_ui"))
                    )
                )
            ),

        ## Diagnostics Page (hidden until run)
##########################################################################################################################################################
            tabPanel('Diagnostics',
                fluidRow(
                    column(3,
                        wellPanel(
                            h2('Diagnostics', align='center'),
                            hr(),
                            ## Contrast selector — only the per-contrast plots use it
                            conditionalPanel("input.DiagPlots == 'MA Plot' || input.DiagPlots == 'P-value Histogram'",
                                div(class="control-group-title", "Contrast"),
                                selectInput("diag_contrast", "MA plot & p-value histogram for:", choices=NULL),
                                hr()
                            ),
                            ## Fonts & legend — for the ggplot-based plots
                            conditionalPanel("input.DiagPlots != 'Dispersion / Mean-Variance'",
                                div(class="control-group-title", "Fonts"),
                                sliderInput("sty_title",  "Title size:",         min=6, max=30, step=1, value=15),
                                sliderInput("sty_xtitle", "X axis label size:",  min=6, max=24, step=1, value=13),
                                sliderInput("sty_xtext",  "X axis font size:",   min=6, max=24, step=1, value=11),
                                sliderInput("sty_ytitle", "Y axis label size:",  min=6, max=24, step=1, value=13),
                                sliderInput("sty_ytext",  "Y axis font size:",   min=6, max=24, step=1, value=11),
                                conditionalPanel("input.DiagPlots == 'MA Plot' || input.DiagPlots == 'Batch Correction PCA'",
                                    hr(),
                                    div(class="control-group-title", "Legend"),
                                    selectInput("sty_legend_pos",  "Legend location:", choices=legend_positions, selected="top"),
                                    sliderInput("sty_legend_size", "Legend size:", min=6, max=24, step=1, value=11),
                                    sliderInput("sty_point",       "Point size:",  min=0.2, max=5, step=0.1, value=1.4)
                                )
                            ),
                            ## MA-specific
                            conditionalPanel("input.DiagPlots == 'MA Plot'",
                                hr(),
                                div(class="control-group-title", "MA highlight"),
                                sliderInput("diag_padj", "padj cutoff:", min=0.001, max=0.25, step=0.001, value=0.05),
                                colourInput("ma_sig_color",    "Significant points:",     "#b21f2d"),
                                colourInput("ma_nonsig_color", "Non-significant points:", "#999999")
                            ),
                            ## Histogram-specific
                            conditionalPanel("input.DiagPlots == 'P-value Histogram'",
                                hr(),
                                div(class="control-group-title", "Histogram"),
                                colourInput("hist_color", "Bar fill:", "#377EB8")
                            ),
                            ## Dispersion-specific (base graphics)
                            conditionalPanel("input.DiagPlots == 'Dispersion / Mean-Variance'",
                                div(class="control-group-title", "Styling"),
                                sliderInput("sty_disp_text", "Text size:", min=6, max=24, step=1, value=12),
                                helpText("This plot is drawn for the differential expression method you ran.")
                            ),
                            hr(),
                            div(class="control-group-title", "Size"),
                            materialSwitch("diag_resize", label="Resize plots", value=FALSE, right=TRUE, status='info'),
                            conditionalPanel("input.diag_resize",
                                sliderInput("diag_height", "Plot height (px):", min=200, max=2000, step=50, value=600),
                                sliderInput("diag_width",  "Plot width (px):",  min=200, max=2000, step=50, value=850)
                            )
                        )
                    ),
                    column(9,
                        tabsetPanel(id='DiagPlots',
                            tabPanel(title='MA Plot', hr(),
                                withSpinner(type=6, color='#5bc0de', plotOutput("ma_out", height='100%')),
                                fluidRow(align='center', style="margin-top:20px; margin-bottom:40px;",
                                    column(12, selectInput("ma_fmt", "Choose download format", choices=img_formats)),
                                    column(12, downloadButton('download_ma', 'Download the MA plot')))
                            ),
                            tabPanel(title='P-value Histogram', hr(),
                                withSpinner(type=6, color='#5bc0de', plotOutput("pval_out", height='100%')),
                                fluidRow(align='center', style="margin-top:20px; margin-bottom:40px;",
                                    column(12, selectInput("pval_fmt", "Choose download format", choices=img_formats)),
                                    column(12, downloadButton('download_pval', 'Download the p-value histogram')))
                            ),
                            tabPanel(title='Dispersion / Mean-Variance', hr(),
                                uiOutput("disp_note"),
                                withSpinner(type=6, color='#5bc0de', plotOutput("disp_out", height='100%')),
                                fluidRow(align='center', style="margin-top:20px; margin-bottom:40px;",
                                    column(12, selectInput("disp_fmt", "Choose download format", choices=img_formats)),
                                    column(12, downloadButton('download_disp', 'Download the plot')))
                            ),
                            tabPanel(title='Batch Correction PCA', hr(),
                                uiOutput("batch_pca_note"),
                                withSpinner(type=6, color='#5bc0de', plotOutput("batchpca_out", height='100%')),
                                fluidRow(align='center', style="margin-top:20px; margin-bottom:40px;",
                                    column(12, selectInput("batchpca_fmt", "Choose download format", choices=img_formats)),
                                    column(12, downloadButton('download_batchpca', 'Download the PCA plot')))
                            )
                        )
                    )
                )
            ),


        ## Footer
##########################################################################################################################################################
            tags$footer(
                wellPanel(
                    fluidRow(
                        column(4, align='center',
                        tags$a(href="https://github.com/MaGIC-Analytics/magic-deg", icon("github", "fa-3x")),
                        tags$h4('GitHub to submit issues/requests')
                        ),
                        column(4, align='center',
                        tags$a(href="http://www.bioinformagic.io/", icon("magic", "fa-3x")),
                        tags$h4('MaGIC Home Page')
                        ),
                        column(4, align='center',
                        tags$a(href="https://github.com/MaGIC-Analytics", icon("address-card", "fa-3x")),
                        tags$h4("Developer's Page")
                        )
                    ),
                    fluidRow(
                        column(12, align='center',
                            HTML('<a href="https://www.youtube.com/watch?v=dQw4w9WgXcQ">
                            <p>&copy;
                                <script language="javascript" type="text/javascript">
                                var today = new Date()
                                var year = today.getFullYear()
                                document.write(year)
                                </script>
                            </p>
                            </a>
                            ')
                        )
                    )
                )
            )
        )# Ends navbarPage
    )# Ends fluidPage
)# Ends tagList
