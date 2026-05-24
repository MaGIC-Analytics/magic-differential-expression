# magic-deg

![GitHub last commit](https://img.shields.io/github/last-commit/MaGIC-Analytics/magic-deg)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![made with Shiny](https://img.shields.io/badge/R-Shiny-blue)](https://shiny.rstudio.com/)

The **MaGIC Differential Expression Tool** — the DE engine of the MaGIC bulk-expression
pipeline. It takes a **raw count matrix** plus sample metadata, builds a design, and runs
**DESeq2**, **edgeR-GLM**, or **limma-voom** to produce a results table per contrast that
flows straight into `magic-volcano`, `magic-heatmap`, and `magic-setcomparison`.

## What it does

- **Data Input** — upload a raw count matrix (genes × samples), sample metadata, and an
  optional gene-info table; map the ID columns and validate that counts and metadata align.
- **Design Setup** — pick the primary condition and reference level, add additive covariates
  / blocking factors, and define contrasts (each non-reference level vs the reference, plus
  arbitrary custom level-vs-level comparisons). Optional **ComBat-seq** batch pre-correction.
- **Run Analysis** — choose DESeq2 (Wald/LRT, independent filtering), edgeR-GLM (TMM), or
  limma-voom (sample quality weights), with a progress indicator.
- **Results** — one dynamic sub-tab per contrast: the full results table (sortable,
  column-filterable), live `padj` and `|log2FC|` sliders that drive a "n significant" badge,
  and downloads for the full and filtered tables.
- **Diagnostics** — MA plot, p-value histogram, dispersion / mean-variance trend, and a
  before/after PCA when ComBat-seq was used.

## Output schema (pipeline contract)

Every results table uses the canonical columns (plus an optional `Symbol`):

```
gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
```

edgeR's `FDR` and limma's `adj.P.Val` are normalized to `padj`; their `logFC` becomes
`log2FoldChange`. **Do not rename these columns** — half the downstream tools depend on them.
If ComBat-seq was used, the batch-corrected count matrix can also be exported.

## Running the App

This Shiny app is built into a Docker container (R only runs inside the container):

```
docker build -t magic-deg .
docker run -d --rm -p 8080:8080 magic-deg
```

Served at http://localhost:8080. The image bundles DESeq2, edgeR, limma (Bioconductor) and
sva (ComBat-seq), so the first build is slow.

## Building / extending

- `app/server.R` sources `ui.R`, `input.R`, `tabmanagement.R`, `deg.R`, `help.R`.
- `app/input.R` — counts/metadata/gene-info loading, sample-ID validation, and the demo data.
- `app/deg.R` — design + contrast handling, the three DE runners, ComBat-seq, the dynamic
  per-contrast results, and the diagnostics.

See `deployment.md` for Cloud Run.
