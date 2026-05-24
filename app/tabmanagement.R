# ─── Tab visibility management ──────────────────────────────────────────────────
# Everything up to and including Setup & Run lives on one tab and is always visible.
# Results + Diagnostics appear once a differential-expression run succeeds.

results_tabs <- c("Results", "Diagnostics")

# Hide the result tabs on first load (runs once — no reactive deps).
observe({
    for (t in results_tabs) hideTab(inputId="NAVTABS", target=t)
})

# Introduction "Get Started" jump.
observeEvent(input$goto_setup, {
    updateTabsetPanel(session, inputId="NAVTABS", selected="Setup & Run")
})

# Reveal results once a run produces tables (DEResults is defined in deg.R).
.results_revealed <- reactiveVal(FALSE)

observeEvent(DEResults(), {
    res <- DEResults()
    if (!is.null(res) && length(res$tables) > 0) {
        for (t in results_tabs) showTab(inputId="NAVTABS", target=t)
        if (!isTRUE(.results_revealed())) {
            .results_revealed(TRUE)
            updateTabsetPanel(session, inputId="NAVTABS", selected="Results")
        }
    }
}, ignoreNULL=TRUE)
