  # ======================= 2. DIFFERENTIAL =======================
  # built with its choices directly so that clicking the box always lists the variables
  output$de_covs_ui <- renderUI({
    app_gen(); req(other_cols())
    sv <- colnames(sva_sv_df() %||% data.frame())
    ch <- c(other_cols(), sv)
    selectizeInput("de_covs", "Additional covariates (e.g. Batch; SVs from the Batch & SVA tab are preselected)",
                   choices = ch, multiple = TRUE, selected = union(intersect(isolate(input$de_covs), ch), sv))
  })

  output$de_engine_ui <- renderUI({
    app_gen()
    if (!count_mode()) return(helpText("Pre-normalised log values: limma-trend."))
    radioButtons("de_engine", "Engine", DE_ENGINES, selected = "voom")
  })

  # the test options belong to the engine: limma eBayes / treat, edgeR QL F-test / glmTreat, DESeq2 lfcThreshold in or after the test
  output$de_test_ui <- renderUI({
    app_gen()
    eng <- if (count_mode()) (input$de_engine %||% "voom") else "trend"
    om <- tagList(
      checkboxInput("de_omnibus", if (eng == "deseq2") "Also run the omnibus LRT (genes that change in any group, the Wald contrasts are unchanged unless limited below)"
                                  else "Also run the omnibus F-test (genes that change in any group, the contrasts are unchanged unless limited below)", isolate(input$de_omnibus) %||% FALSE),
      conditionalPanel("input.de_omnibus", checkboxInput("de_omnibus_gate",
        "Call post-hoc differences only for genes significant in the omnibus test", isolate(input$de_omnibus_gate) %||% FALSE)))
    if (eng == "deseq2") return(tagList(helpText("Wald test per contrast; joint F-tests use the likelihood-ratio test."), om))
    om
  })
  # the test choice sits under the fold change it refers to
  output$de_fc_test_ui <- renderUI({
    app_gen()
    eng <- if (count_mode()) (input$de_engine %||% "voom") else "trend"
    if (eng == "deseq2")
      return(selectInput("de_test", NULL, c("Fold change in the statistical test (lfcThreshold)" = "treat",
                                            "Fold change threshold after the statistical test" = "eBayes"),
                         selected = if (identical(isolate(input$de_test), "treat")) "treat" else "eBayes", width = "100%"))
    ch <- if (eng == "edger") c("QL F-test" = "eBayes", "glmTreat (min. fold change)" = "treat")
          else c("eBayes" = "eBayes", "treat (min. fold change)" = "treat")
    radioButtons("de_test", NULL, ch, selected = isolate(input$de_test) %||% "eBayes", inline = TRUE)
  })

  # voom already models the mean-variance trend, so trend = FALSE for counts; limma-trend (TRUE) for log values
  output$de_trend_ui <- renderUI({
    app_gen()
    eng <- if (count_mode()) (input$de_engine %||% "voom") else "trend"
    if (eng %in% c("edger", "deseq2")) return(NULL)
    if (eng == "voom")      # voom models the mean-variance trend itself: shown, grayed out, not clickable
      return(tagList(div(class = "checkbox disabled", tags$label(tags$input(type = "checkbox", disabled = NA), "trend = TRUE")),
                     helpText("Counts: limma-voom models the mean-variance trend (not available here).")))
    tagList(checkboxInput("de_trend", "trend = TRUE", TRUE), helpText("Pre-normalised log values: limma-trend."))
  })

  # Salmon + DESeq2: the gene lengths of tximport become normalisation offsets (what DESeqDataSetFromTximport does)
  output$de_len_ui <- renderUI({
    app_gen()
    eng <- if (count_mode()) (input$de_engine %||% "voom") else "trend"
    if (eng != "deseq2" || is.null(tryCatch(len_read(), error = function(e) NULL))) return(NULL)
    tagList(checkboxInput("de_len_offset", "Use the gene-length offsets of tximport (as DESeqDataSetFromTximport)", isolate(input$de_len_offset) %||% TRUE),
            helpText("Salmon counts come with the average transcript length of every gene and sample; DESeq2 corrects for changes in it. ",
                     "Untick to use the plain counts."))
  })

  de_meta <- reactive({
    cs <- common()
    md <- sample_meta()[cs, , drop = FALSE]
    sv <- sva_sv_df()                                          # surrogate variables chosen on the Batch & SVA tab
    if (!is.null(sv)) md <- cbind(md, sv[rownames(md), , drop = FALSE])
    md$Group_de <- factor(make.names(md$Group), levels = make.names(unique(md$Group)))
    md
  })
  de_levels <- reactive(order_like(levels(de_meta()$Group_de), make.names(group_levels_all())))   # dropdowns follow the group order of the Sample info tab (design / results keep the file order)

  # data with exactly the covariates of the DE design removed (NULL when the design had none)
  corrected_expr <- reactive({
    r <- de_res(); req(r); covs <- r$covs %||% character(0)
    if (!length(covs)) return(NULL)
    md <- de_meta(); d <- r$design; sm <- rownames(d)
    correct_for_covariates(final_expr()[, sm, drop = FALSE], md[sm, , drop = FALSE], covs, md[sm, "Group_de"])
  })
  corrected_ok <- reactive(!is.null(tryCatch(corrected_expr(), error = function(e) NULL)))

  # ---- gene lists: significant genes of the chosen contrasts, largest |t| first ----
  ordered_lists <- function(contrasts) {
    r <- de_res(); req(r)
    cns <- intersect(contrasts, r$single_names); allp <- rownames(r$dt)
    if (!length(cns)) return(list(sig = character(0), all = allp))
    dtm <- dt_matrix(r$dt)
    tm <- vapply(cns, function(cn) { tt <- r$tops[[cn]]; v <- abs(setNames(tt$t, tt$Gene)[allp]); v[is.na(v)] <- 0; v }, numeric(length(allp)))
    sg <- vapply(cns, function(cn) dtm[allp, cn] != 0, logical(length(allp)))
    tm <- matrix(tm, nrow = length(allp), dimnames = list(allp, cns)); sg <- matrix(sg, nrow = length(allp), dimnames = list(allp, cns))
    is_sig <- rowSums(sg) > 0
    sig <- allp[is_sig][order(-apply(tm[is_sig, , drop = FALSE] * sg[is_sig, , drop = FALSE], 1, max))]
    rest <- allp[!is_sig][order(-apply(tm[!is_sig, , drop = FALSE], 1, max))]
    list(sig = sig, all = c(sig, rest))
  }
  picker_inputs <- function(lists_fn) list(
    sig = reactive(if (is.null(de_res())) character(0) else lists_fn()$sig),
    all = reactive(if (is.null(de_res())) rownames(final_expr()) else lists_fn()$all))

  # ---- volcano search bar: N <-> bar ----
  vol_lists <- reactive(ordered_lists(input$vol_contrasts %||% de_res()$single_names))
  vi <- picker_inputs(vol_lists)
  vol_picker <- gene_picker_server("pp_vol", sig = vi$sig, all = vi$all)
  vol_skip <- reactiveVal(NULL)
  vol_topn <- function(n) {                                    # top n by |t| of every selected volcano
    r <- de_res(); cns <- intersect(input$vol_contrasts %||% character(0), r$single_names)
    dtm <- dt_matrix(r$dt)
    unique(unlist(lapply(cns, function(cn) {
      tt <- r$tops[[cn]]
      sigp <- rownames(dtm)[dtm[, cn] != 0]                     # only significant genes are labelled: fewer than n -> just those
      tt <- tt[tt$Gene %in% sigp, , drop = FALSE]
      utils::head(tt$Gene[order(-abs(tt$t))], n)
    })))
  }
  # N is applied only once the user stops typing / clicking (the last value wins, no flicker through 5, 6, 7 ...)
  vol_n_deb <- shiny::debounce(reactive(input$vol_nlab), 700)
  vol_sent <- list()                                            # label sets we pushed into the bar (to tell them from user edits)
  observeEvent(list(vol_n_deb(), input$vol_contrasts, de_res(), vol_picker$ready()), {
    n <- vol_n_deb(); req(de_res())
    if (is.null(n) || is.na(n) || n < 0) return()
    if (!is.null(vol_skip()) && identical(as.numeric(n), as.numeric(vol_skip()))) { vol_skip(NULL); return() }   # N was set from the bar
    x <- if (n == 0) character(0) else vol_topn(n)
    vol_sent <<- c(list(sort(x)), utils::head(vol_sent, 9))
    vol_picker$set(x)
  })
  observeEvent(vol_picker$selected(), {                         # bar -> N, only for genuine edits of the bar
    if (length(input$vol_contrasts %||% character(0)) != 1) return()
    sel <- sort(vol_picker$selected())
    if (any(vapply(vol_sent, identical, logical(1), sel))) return()   # echo of what we sent (possibly delayed): ignore
    len <- length(sel); n <- input$vol_nlab
    if (!is.null(n) && !is.na(n) && as.numeric(n) != len) { vol_skip(len); updateNumericInput(session, "vol_nlab", value = len) }
  }, ignoreInit = TRUE)

  # ---- gene plots ----
  pp_lists <- reactive(ordered_lists(input$pp_contrasts %||% de_res()$single_names))
  pi_ <- picker_inputs(pp_lists)
  pp_picker <- gene_picker_server("pp_de", sig = pi_$sig, all = pi_$all)
  pp_default <- reactive({                                     # top 2 (largest |t|) of every selected contrast
    r <- de_res(); req(r); cns <- intersect(input$pp_contrasts %||% r$single_names, r$single_names)
    unique(unlist(lapply(cns, function(cn) { tt <- r$tops[[cn]]; utils::head(tt$Gene[order(-abs(tt$t))], 2) })))
  })
  observeEvent(list(input$pp_contrasts, de_res(), pp_picker$ready()), {    # default: top 2 of each contrast, shown in the bar
    req(de_res()); pp_picker$set(pp_default())
  })
  pp_genes <- reactive(pp_picker$selected())
  pp_expr <- reactive(if (corrected_ok()) corrected_expr() else final_expr())      # corrected whenever the design had covariates

  # significance from the limma results (adjusted p of each contrast): plain two-group contrasts get a bracket,
  # other contrasts (interactions ...) a note under the gene name
  pp_stats <- reactive({
    r <- de_res(); req(r); cdf <- r$contrast_df; prot <- pp_genes(); show_ns <- isTRUE(input$pp_ns)
    cns <- intersect(input$pp_contrasts %||% r$single_names, r$single_names)
    star <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
    br <- list(); nt <- list()
    for (cn in cns) {
      row <- cdf[cdf$name == cn, , drop = FALSE]; if (!nrow(row)) next
      tt <- r$tops[[cn]]; padj <- setNames(tt$adj.P.Val, tt$Gene)[prot]; lab <- star(padj)
      keep <- !is.na(padj) & (show_ns | lab != "ns"); if (!any(keep)) next
      mt <- regmatches(row$expr[1], regexec("^\\s*([A-Za-z0-9._]+)\\s*-\\s*([A-Za-z0-9._]+)\\s*$", row$expr[1]))[[1]]
      if (length(mt) == 3) br[[length(br) + 1]] <- data.frame(Gene = prot[keep], g1 = lab_of(mt[3]), g2 = lab_of(mt[2]), label = lab[keep])
      else nt[[length(nt) + 1]] <- data.frame(Gene = prot[keep], txt = paste0(cn, " ", lab[keep]))
    }
    brackets <- if (length(br)) do.call(rbind, br) else NULL
    notes <- if (length(nt)) { d <- do.call(rbind, nt); vapply(split(d$txt, d$Gene), paste, "", collapse = "; ") } else NULL
    list(brackets = brackets, notes = notes, n_brk = if (is.null(brackets)) 0 else max(table(brackets$Gene)))
  })
  pp_obj <- reactive({
    validate(need(length(pp_genes()) > 0, "Select genes in the search bar."))
    st <- pp_stats()
    p <- gene_plot_grid(pp_expr(), pp_genes(), sample_meta(), input$pp_type %||% "boxplot",
                           input$pp_ncol %||% 4, isTRUE(input$pp_free %||% TRUE), group_colors_all(),
                           brackets = st$brackets, notes = st$notes, group_order = group_levels_all())
    validate(need(length(pp_genes()) > 0, "Select genes in the search bar."), need(!is.null(p), "None of the selected genes is in the data."))
    p
  })
  pp_h <- function() gene_plot_height(length(pp_genes()), input$pp_ncol %||% 4, tryCatch(pp_stats()$n_brk, error = function(e) 0))
  output$pp_plot <- renderPlot(pp_obj(), res = 100, height = function() tryCatch(pp_h(), error = function(e) 400))
  output$dl_pp <- downloadHandler(filename = function() "gene_plots.png",
    content = function(file) {
      nc <- input$pp_ncol %||% 4; n <- length(pp_genes())
      ggplot2::ggsave(file, pp_obj(), width = 3.3 * min(nc, max(n, 1)), height = pp_h() / 100 * 1.05,
                      dpi = 300, bg = "white", limitsize = FALSE)
    })

  de_design <- reactive({
    d <- tryCatch(build_design(de_meta(), input$de_covs %||% character(0)),
                  error = function(e) NULL)
    validate(need(!is.null(d), "Could not build the design matrix. Check the covariates."))
    d
  })

  output$design_txt <- renderPrint({
    d <- de_design()
    cat(attr(d, "formula_text"), "\n\n")
    cat("Design columns:", paste(colnames(d), collapse = ", "), "\n")
    ne <- nonEstimable(d)
    if (!is.null(ne)) cat("\nWARNING - non-estimable (confounded) coefficients:",
                          paste(ne, collapse = ", "), "\n")
  })

  # ======================= contrasts =======================
  contrasts_rv <- reactiveVal(data.frame(name = character(), expr = character(), type = character(),
                                         explain = character(), stringsAsFactors = FALSE))
  ct_refresh <- reactiveVal(0)

  # one row per cell of the design: values of the grouping variables + the design-column key
  group_info <- reactive({
    md <- sample_meta()[common(), , drop = FALSE]; gv <- input$group_vars
    cells <- unique(md[, gv, drop = FALSE]); cells[] <- lapply(cells, as.character)
    cells$key <- make.names(vapply(seq_len(nrow(cells)), function(i) paste(unlist(cells[i, gv]), collapse = " "), ""))
    cells
  })
  lab_of <- function(key) {                       # readable group name for a design key
    ci <- group_info(); r <- ci[ci$key == key, input$group_vars, drop = FALSE]
    if (!nrow(r)) key else paste(unlist(r), collapse = " ")
  }
  grp_choices <- reactive({ lv <- de_levels(); setNames(lv, vapply(lv, lab_of, "")) })

  explain_pair <- function(kb, ka) {              # plain-language description of B - A
    ci <- group_info(); gv <- input$group_vars
    rb <- ci[ci$key == kb, gv, drop = FALSE]; ra <- ci[ci$key == ka, gv, drop = FALSE]
    if (!nrow(rb) || !nrow(ra)) return(paste(kb, "vs", ka))
    vb <- unlist(rb); va <- unlist(ra); diff <- gv[vb != va]; same <- setdiff(gv, diff)
    if (length(diff) == 1) {
      txt <- sprintf("Difference of %s vs %s (%s)", vb[[diff]], va[[diff]], diff)
      if (length(same)) txt <- paste0(txt, " in ", paste(sprintf("%s (%s)", vb[same], same), collapse = " and "))
      txt
    } else sprintf("%s vs %s (they differ in %s)", paste(vb, collapse = " "), paste(va, collapse = " "), paste(diff, collapse = " and "))
  }
  auto_name_pair <- function(kb, ka)                # e.g. KO_Con_vs_WT_Con
    clean_contrast_name(paste(lab_of(kb), "vs", lab_of(ka)))

  # an already existing contrast (same name or same expression) is simply ignored
  add_contrast <- function(name, expr, type = "t", explain = "") {
    cur <- contrasts_rv()
    name <- clean_contrast_name(name)
    norm <- function(x) gsub("\\s+", "", x)
    if (name %in% cur$name || norm(expr) %in% norm(cur$expr)) return(invisible())
    comps <- trimws(strsplit(expr, "|", fixed = TRUE)[[1]])
    if (type == "F") {                                    # members must be existing ordinary contrasts
      if (length(comps) < 2 || !all(comps %in% cur$name[cur$type != "F"])) {
        showNotification("An F-test needs two or more existing contrasts.", type = "warning"); return(invisible())
      }
    } else if (!length(comps) || !all(vapply(comps, valid_contrast_expr, logical(1), allowed_names = colnames(de_design())))) {
      showNotification(paste0("Invalid expression: ", expr,
                              " (use group names, + - * / and parentheses only)"), type = "error")
      return(invisible())
    }
    contrasts_rv(rbind(cur, data.frame(name = name, expr = expr, type = type, explain = explain, stringsAsFactors = FALSE)))
  }

  # ---- 1. compare two groups (B - A) ----
  output$pair_builder <- renderUI({
    ch <- grp_choices()
    fluidRow(
      column(5, selectInput("c_b", "B", ch, selected = ch[min(2, length(ch))])),
      column(2, div(style = "text-align:center; font-size:28px; margin-top:22px;", HTML("&minus;"))),
      column(5, selectInput("c_a", "A (reference)", ch)))
  })
  observeEvent(input$add_c, {
    req(input$c_a, input$c_b)
    nm <- trimws(input$cname); if (!nzchar(nm)) nm <- auto_name_pair(input$c_b, input$c_a)
    add_contrast(nm, paste(input$c_b, "-", input$c_a), "t", explain_pair(input$c_b, input$c_a))
    updateTextInput(session, "cname", value = "")
  })
  observeEvent(input$add_all, {
    lv <- de_levels(); if (length(lv) < 2) return()
    for (p in utils::combn(lv, 2, simplify = FALSE))
      add_contrast(auto_name_pair(p[2], p[1]), paste(p[2], "-", p[1]), "t", explain_pair(p[2], p[1]))
  })

  # ---- advanced: manual interaction (D - C) - (B - A), F-test over existing contrasts, custom expression ----
  output$adv_builder <- renderUI({
    req(input$ctype); ch <- grp_choices()
    switch(input$ctype,
      inter = tagList(
        div(style = "border:1px solid #ddd; border-radius:4px; padding:6px 8px; margin-bottom:4px;",
            tags$b("(D - C)"),
            fluidRow(column(6, selectInput("ia_d", "D", ch, selected = ch[min(4, length(ch))])),
                     column(6, selectInput("ia_c", "C (reference)", ch, selected = ch[min(3, length(ch))])))),
        div(style = "text-align:center; font-size:24px; line-height:20px;", HTML("&minus;")),
        div(style = "border:1px solid #ddd; border-radius:4px; padding:6px 8px; margin-bottom:6px;",
            tags$b("(B - A)"),
            fluidRow(column(6, selectInput("ia_b", "B", ch, selected = ch[min(2, length(ch))])),
                     column(6, selectInput("ia_a", "A (reference)", ch)))),
        helpText("Interaction = (D - C) - (B - A): is the difference D - C different from B - A?")),
      fsel = {
        cur <- contrasts_rv(); tn <- cur$name[cur$type != "F"]
        if (length(tn) < 2) helpText("Define at least two contrasts first - the F-test combines existing contrasts.")
        else tagList(
          checkboxGroupInput("fsel_members", "Contrasts tested together (two or more)", choices = tn),
          helpText("Typical uses: several interactions (e.g. Int_KO1 + Int_KO2) or several baseline differences",
                   "(e.g. KO1_vs_WT + KO2_vs_WT). The joint F-test finds genes that change in ANY of them;",
                   "the direction of each contrast comes from decideTests(method = 'global')."))
      },
      custom = tagList(
        textInput("c_custom", "Expression using group names", placeholder = "(KO_Tr - KO_Ct) - (WT_Tr - WT_Ct)"),
        helpText("Groups:", paste(names(ch), collapse = ", "), "- written with dots instead of spaces, e.g. WT.Con")))
  })
  observeEvent(input$add_adv, {
    nm <- trimws(input$cname_adv); n_now <- nrow(contrasts_rv()) + 1
    switch(input$ctype,
      inter = {
        req(input$ia_b, input$ia_a, input$ia_d, input$ia_c)
        add_contrast(if (nzchar(nm)) nm else paste0("Interaction ", n_now),
                     sprintf("(%s - %s) - (%s - %s)", input$ia_d, input$ia_c, input$ia_b, input$ia_a), "t",
                     sprintf("Difference of differences: (%s - %s) - (%s - %s)",
                             lab_of(input$ia_d), lab_of(input$ia_c), lab_of(input$ia_b), lab_of(input$ia_a)))
      },
      fsel = {
        mem <- input$fsel_members
        if (length(mem) < 2) return(showNotification("Select two or more contrasts for the F-test.", type = "warning"))
        add_contrast(if (nzchar(nm)) nm else paste0("F test ", sum(contrasts_rv()$type == "F") + 1),
                     paste(mem, collapse = " | "), "F",
                     sprintf("F-test over %s: does any of them differ from zero? Statistics only (F, adj. p); direction of each contrast from decideTests(method = 'global').",
                             paste(mem, collapse = ", ")))
      },
      custom = {
        ex <- trimws(input$c_custom); req(nzchar(ex))
        add_contrast(if (nzchar(nm)) nm else paste0("Contrast ", n_now), ex, "t", "Custom expression")
      })
    updateTextInput(session, "cname_adv", value = "")
  })

  # ---- contrasts table: expr | name (click to rename) | explanation | reorder / remove ----
  output$contrast_tbl <- renderUI({
    ct_refresh()
    cur <- contrasts_rv()
    if (!nrow(cur)) return(helpText("No contrasts defined yet."))
    n <- nrow(cur)
    btn <- function(i, act, label, disabled) tags$button(
      type = "button", class = "btn btn-xs btn-default", disabled = if (disabled) NA else NULL,
      onclick = sprintf("contrastAct(%d,'%s')", i, act), label)
    rows <- lapply(seq_len(n), function(i) tags$tr(
      tags$td(if (identical(cur$type[i], "F"))
                tags$span(tags$b("F-test: "), tags$code(cur$expr[i]))
              else tags$code(cur$expr[i])),
      tags$td(cur$name[i], contenteditable = "true", title = "Click to rename",
              style = "cursor:text; border-bottom:1px dashed #999; min-width:80px;",
              onblur = sprintf("contrastRename(this, %d)", i),
              onkeydown = "if (event.key === 'Enter') { event.preventDefault(); this.blur(); }"),
      tags$td(tags$small(cur$explain[i])),
      tags$td(style = "white-space:nowrap;",
              btn(i, "up", HTML("&#9650;"), i == 1), btn(i, "down", HTML("&#9660;"), i == n),
              tags$button(type = "button", class = "btn btn-xs btn-link", title = "Remove this contrast",
                          style = "color:#c0392b;", onclick = sprintf("contrastAct(%d,'del')", i), icon("trash")))))
    tagList(
      tags$table(class = "table table-condensed table-hover",
        tags$thead(tags$tr(tags$th("expr"), tags$th("name (editable)"), tags$th("explanation"), tags$th(""))), tags$tbody(rows)),
      actionButton("clr_all", "Clear all", icon = icon("trash"), class = "btn-xs"))
  })
  observeEvent(input$clr_all, contrasts_rv(contrasts_rv()[0, ]))
  observeEvent(input$c_rename, {
    a <- input$c_rename; cur <- contrasts_rv(); i <- a$i
    if (is.null(i) || i < 1 || i > nrow(cur)) return()
    nm <- clean_contrast_name(a$name)
    if (!nzchar(a$name) || nm %in% cur$name[-i]) {
      ct_refresh(ct_refresh() + 1)
      return(showNotification("The name is empty or already used by another contrast.", type = "warning"))
    }
    if (nm != cur$name[i]) {
      old <- cur$name[i]; cur$name[i] <- nm
      isf <- cur$type == "F"                        # F-tests refer to contrasts by name: keep them in sync
      cur$expr[isf] <- vapply(cur$expr[isf], function(e) {
        mem <- trimws(strsplit(e, "|", fixed = TRUE)[[1]]); paste(ifelse(mem == old, nm, mem), collapse = " | ") }, "")
      cur$explain[isf] <- gsub(old, nm, cur$explain[isf], fixed = TRUE)
      contrasts_rv(cur)
    } else ct_refresh(ct_refresh() + 1)
  })
  observeEvent(input$c_action, {
    a <- input$c_action; cur <- contrasts_rv(); n <- nrow(cur); i <- a$i
    if (is.null(i) || i < 1 || i > n) return()
    idx <- seq_len(n)
    if (a$a == "del") {
      idx <- idx[-i]
      gone <- cur$name[i]                           # drop F-tests that used the removed contrast
      uses <- cur$type == "F" & vapply(cur$expr, function(e) gone %in% trimws(strsplit(e, "|", fixed = TRUE)[[1]]), logical(1))
      if (any(uses)) { idx <- setdiff(idx, which(uses)); showNotification("F-test(s) using the removed contrast were removed too.", type = "message") }
    }
    if (a$a == "up" && i > 1) idx[c(i - 1, i)] <- idx[c(i, i - 1)]
    if (a$a == "down" && i < n) idx[c(i, i + 1)] <- idx[c(i + 1, i)]
    contrasts_rv(cur[idx, , drop = FALSE])
  })

  # ---- technical replicates (animals) ----
  output$block_col_ui <- renderUI({
    req(other_cols())
    selectInput("block_col", "Column identifying the biological unit / animal", other_cols())
  })

  de_block <- reactive({
    if (!isTRUE(input$de_block)) return(NULL)
    md <- de_meta()
    b <- if (identical(input$block_src, "col")) {
      req(input$block_col); as.character(md[[input$block_col]])
    } else {
      sub(input$block_regex, "", md$Sample)
    }
    b
  })

  output$block_preview <- renderPrint({
    b <- de_block(); req(b)
    cat(length(b), "samples ->", length(unique(b)), "animals\n")
    cat("Example:", paste(head(paste(de_meta()$Sample, "->", b), 3), collapse = " | "), "\n")
    if (length(unique(b)) == length(b))
      cat("Note: every sample is its own animal (no replicates detected).\n")
  })

  # an empty / invalid fold change means 1 (no threshold)
  fc_val <- function() { x <- input$de_fc; if (is.null(x) || length(x) != 1 || is.na(x) || x < 1) 1 else x }

  # percentage change corresponding to the fold change
  output$de_fc_pct <- renderText({
    fc <- fc_val()
    if (fc <= 1) return("")
    sprintf("= +%.1f%% / -%.1f%%", (fc - 1) * 100, (1 - 1 / fc) * 100)
  })

  # ---- run ----
  de_res <- reactiveVal(NULL)

  observeEvent(input$run_de, {
    tryCatch({
      cdf <- contrasts_rv()
      validate(need(nrow(cdf) > 0, "Add at least one contrast first."))
      om_name <- NULL; hid <- character(0); cdf_user <- cdf
      lv_om <- de_levels()
      if (isTRUE(input$de_omnibus)) {            # omnibus test over ALL groups (independent of the contrasts you defined), listed first
        if (length(lv_om) < 3) showNotification("With two groups the omnibus test is the same as the contrast: it is skipped.", type = "warning")
        else {
          om_name <- "Omnibus test"
          hid <- paste0(".omni ", lv_om[-1])       # helper contrasts (every group against the first): they are removed from the results again
          tt_type <- if (any(cdf$type != "F")) cdf$type[cdf$type != "F"][1] else "t"
          hrows <- cdf[rep(1, length(hid)), , drop = FALSE]
          hrows$name <- hid; hrows$expr <- paste(lv_om[-1], "-", lv_om[1]); hrows$type <- tt_type; hrows$explain <- "helper of the omnibus test"
          orow <- data.frame(name = om_name, expr = paste(hid, collapse = " | "), type = "F",
                             explain = "Omnibus test over all groups", stringsAsFactors = FALSE)[, names(cdf), drop = FALSE]
          cdf <- rbind(orow, hrows, cdf)
        }
      }
      d <- de_design()
      ne <- nonEstimable(d)
      if (!is.null(ne)) stop("Design is not full rank; confounded: ", paste(ne, collapse = ", "))
      cm <- make_contrast_matrix(cdf, d)
      y <- final_expr()[, rownames(d), drop = FALSE]
      # raw counts -> limma-voom (uses the filtered counts and the normalization factors of tab 2);
      # a pre-normalised table -> limma-trend on the log values
      cnt <- if (count_mode()) cnt_input()[, rownames(d), drop = FALSE] else NULL
      nfac <- { nr <- nf_rv(); if (!is.null(nr) && nr$method %in% c("TMM", "RLE", "upperquartile", "none")) nr$factors else NULL }
      eng <- if (count_mode()) (input$de_engine %||% "voom") else "trend"
      lim <- eng %in% c("voom", "trend")
      if (!lim && (isTRUE(input$de_block) || isTRUE(input$de_aw)))
        showNotification("Technical-replicate blocking and sample weights are limma-only: ignored for this engine.", type = "warning")
      res <- withProgress(message = paste("Running", if (eng == "trend") "limma-trend" else names(DE_ENGINES)[match(eng, DE_ENGINES)]), value = 0.5,
        run_de_engine(eng, y, d, cm, counts = cnt, norm_factors = nfac,
                      block = if (lim) de_block() else NULL, use_aw = lim && isTRUE(input$de_aw),
                      test = input$de_test %||% "eBayes", fc = fc_val(),
                      trend = isTRUE(input$de_trend), robust = if (eng == "deseq2") TRUE else isTRUE(input$de_robust),
                      lfc = log2(fc_val()), dt_method = input$dt_method %||% "separate",
                      adjust.method = input$dt_adjust, p.value = input$dt_p, shrink = input$de_shrink %||% "none",
                      avg_len = if (eng == "deseq2" && isTRUE(input$de_len_offset) && !is.null(cnt)) len_for(cnt) else NULL,
                      progress = function(m) setProgress(detail = m)))
      if (length(hid)) {                                    # drop the helper contrasts of the omnibus test from every result
        res$single_names <- setdiff(res$single_names, hid)
        res$tops[intersect(hid, names(res$tops))] <- NULL
        for (k in c("rank_stats", "native")) if (!is.null(res[[k]])) res[[k]][intersect(hid, names(res[[k]]))] <- NULL
        res$dt <- res$dt[, !colnames(res$dt) %in% hid, drop = FALSE]
        if (!is.null(res$n_untested)) res$n_untested <- res$n_untested[!names(res$n_untested) %in% hid]
      }
      if (!is.null(om_name)) res$omni_name <- om_name       # shown once, on top of the contrast summary
      if (!is.null(om_name) && isTRUE(input$de_omnibus_gate) && om_name %in% colnames(res$dt)) {   # post-hoc calls only where the omnibus test is significant
        dtm <- res$dt; ns <- dt_matrix(dtm)[, om_name] == 0
        for (cn in res$single_names) dtm[ns, cn] <- 0L
        res$dt <- dtm
        res$engine <- paste(res$engine, "(post-hoc calls limited to omnibus-significant genes)")
        res$omni_gated <- om_name
      }
      for (w in res$warnings) showNotification(w, type = "warning", duration = 15)
      if (!is.null(cnt)) res$base_mean <- rowMeans(cnt, na.rm = TRUE)      # mean raw count per gene (low-expression note)
      res$gene_info <- tryCatch(gene_info(), error = function(e) NULL)    # gene_id / symbol of every row
      res$covs <- input$de_covs %||% character(0)             # covariates of this design (for the corrected data)
      res$lfc <- log2(fc_val())                              # fold-change threshold of this run (volcano plots)
      res$contrast_df <- cdf_user                                   # contrasts of this run (for the gene-plot significance)
      de_res(res)
      updateTabsetPanel(session, "de_tabs", selected = "Results")
      showNotification("Differential analysis finished.", type = "message")
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })

  fname <- function(x) gsub("[^A-Za-z0-9]+", "_", x)       # file names only; contrast names keep their spaces

  # ordinary contrasts: Up / Down / NS, with a download icon (full limma table) after the last column
  output$de_summary <- renderUI({
    r <- de_res(); req(r)
    m <- dt_matrix(r$dt)[, r$single_names, drop = FALSE]
    rows <- lapply(colnames(m), function(cn) tags$tr(
      tags$td(cn), tags$td(sum(m[, cn] == 1)), tags$td(sum(m[, cn] == -1)), tags$td(sum(m[, cn] == 0)),
      tags$td(tags$a(icon("download"), href = csv_data_uri(result_tbl(r, cn)),
                     download = paste0("limma_", fname(cn), ".csv"), class = "btn btn-xs btn-default",
                     title = "Full limma result of this contrast"))))
    low <- if (is.null(r$base_mean)) NULL else vapply(colnames(m), function(cn) sum(r$base_mean[rownames(m)[m[, cn] != 0]] < 10, na.rm = TRUE), numeric(1))
    om <- r$omni_name
    om_ui <- if (!is.null(om) && om %in% colnames(dt_matrix(r$dt))) {
      calls <- dt_matrix(r$dt)[, om]
      tags$p(tags$b("Omnibus test"), sprintf(" (all groups together, adj. p < %g): %d genes up or down in at least one comparison, %d not significant. ",
                                              r$p_value, sum(calls != 0), sum(calls == 0)),
             tags$a(icon("download"), href = csv_data_uri(as_names(r$tops[[om]])), download = "omnibus_test.csv",
                    class = "btn btn-xs btn-default", title = "Full statistics of the omnibus test"),
             if (!is.null(r$omni_gated)) tags$span(style = "color:#777;", " The contrasts below are limited to these genes."))
    }
    tagList(
      om_ui,
      tags$table(class = "table table-condensed table-hover", style = "width:auto;",
        tags$thead(tags$tr(tags$th("Contrast"), tags$th("Up"), tags$th("Down"), tags$th("NS"), tags$th(""))),
        tags$tbody(rows)),
      if (!is.null(low) && any(low > 0))
        helpText("Significant genes with a mean raw count below 10 (check their counts before using them in a figure): ",
                 paste0(names(low)[low > 0], " (", low[low > 0], ")", collapse = ", "), "."),
      if (!is.null(r$n_untested) && any(r$n_untested > 0))
        helpText("Genes DESeq2 could not test (adjusted p-value NA: Cook's-distance outlier or independent filtering; counted as not significant): ",
                 paste0(names(r$n_untested), " (", r$n_untested, ")", collapse = ", "), "."))
  })

  # model parameters: directly under the contrasts matrix, above the F-test block
  output$de_meta_txt <- renderUI({
    r <- de_res(); req(r)
    w <- r$weights
    # same pattern as the volcano "Show data": a small toggle button, the table scrolls sideways in a bordered box.
    # Rows: Group on top, then the sample, then its weight - one column per sample.
    aw_ui <- if (is.null(w) || !grepl("^limma", r$engine %||% "limma")) "not used" else {
      smp <- names(w) %||% as.character(seq_along(w))
      md <- tryCatch(sample_meta(), error = function(e) NULL)
      grp <- if (!is.null(md) && "Group" %in% colnames(md) && !is.null(rownames(md)))
               as.character(md[smp, "Group"]) else rep("", length(smp))
      grp[is.na(grp)] <- ""
      cell <- "white-space:nowrap; padding:3px 10px; border:1px solid #ddd; text-align:center;"
      tagList("used ",
        actionButton("aw_tog", "Show weights", icon = icon("table"), class = "btn-xs"),
        conditionalPanel("input.aw_tog % 2 == 1",
          div(style = "max-height:300px; overflow:auto; margin-top:6px; max-width:100%; border:1px solid #ddd;",
            tags$table(style = "border-collapse:collapse; font-size:12px;",
              tags$tr(tags$th("Group", style = paste(cell, "text-align:left; background:#f5f5f5;")),
                      lapply(grp, function(g) tags$td(g, style = paste(cell, "background:#f5f5f5; font-weight:bold;")))),
              tags$tr(tags$th("Sample", style = paste(cell, "text-align:left;")),
                      lapply(smp, function(x) tags$td(x, style = cell))),
              tags$tr(tags$th("Weight", style = paste(cell, "text-align:left;")),
                      lapply(seq_along(w), function(i) tags$td(sprintf("%.3f", w[[i]]), style = cell)))))))
    }
    eng <- r$engine %||% "limma"; lim <- grepl("^limma", eng)
    tst <- if (lim) r$test else if (grepl("edgeR", eng)) (if (identical(r$test, "treat")) "glmTreat" else "QL F-test") else "Wald"
    div(style = "color:#555; margin-bottom:10px;",
        paste0("Engine: ", eng, " | test: ", tst),
        if (lim) tagList(sprintf(" | duplicateCorrelation consensus: %s | sample weights: ",
                                 if (is.null(r$correlation)) "not used" else round(r$correlation, 3)), aw_ui))
  })

  # joint F-tests: same Up / Down / NS structure, one row per component contrast
  output$ftest_summary_ui <- renderUI({
    r <- de_res(); req(r); fn <- setdiff(r$ftest_names, r$omni_name)
    if (!length(fn)) return(NULL)
    tagList(
      hr(), h5("Joint F-tests / multi-coefficient effects"),
      lapply(fn, function(nm) {
        tt <- r$tops[[nm]]
        tags$p(tags$b(nm), sprintf(" (joint F-test, adj. p < %g, plus a decideTests call) ", r$p_value),
               tags$a(icon("download"), nm, href = csv_data_uri(as_names(tt)),
                      download = paste0("F_test_", fname(nm), ".csv"), class = "btn btn-xs btn-default",
                      title = "Full statistics of this F-test"))
      }),
      tableOutput("f_summary_tbl"))
  })
  output$f_summary_tbl <- renderTable({
    r <- de_res(); fn <- setdiff(r$ftest_names, r$omni_name); req(r, length(fn) > 0)
    do.call(rbind, lapply(fn, function(nm) {
      tt <- r$tops[[nm]]; cols <- grep("_call$", names(tt), value = TRUE)
      data.frame(`F-test` = nm, Contrast = sub("_call$", "", cols),
                 Up = vapply(cols, function(cn) sum(tt[[cn]] == 1, na.rm = TRUE), numeric(1)),
                 Down = vapply(cols, function(cn) sum(tt[[cn]] == -1, na.rm = TRUE), numeric(1)),
                 NS = vapply(cols, function(cn) sum(tt[[cn]] == 0, na.rm = TRUE), numeric(1)),
                 check.names = FALSE, row.names = NULL)
    }))
  }, digits = 0)

  output$de_results_ui <- renderUI({
    req(de_res())
    cn_all <- names(de_res()$tops)                 # every result (incl. global F-test effects)
    cn <- de_res()$single_names                    # volcano plots need a log fold change
    lfc0 <- isolate(round(log2(fc_val()), 2))
    tagList(
      downloadButton("dl_de_all", "All contrasts (CSV)"),
      hr(), h4("Volcano plots"),
      ctl_row(
        ctl_dd("Contrasts", checkboxGroupInput("vol_contrasts", NULL, choices = cn, selected = cn)),
        selectInput("vol_y", "Y axis", c("P.Value", "adj.P.Val"), selected = "P.Value", width = fit_w("Y axis", c("adj.P.Val", "P.Value"))),
        numericInput("vol_nlab", "Number of labels", 5, min = 0, step = 1, width = fit_w("Number of labels", "10")),
        numericInput("vol_label_size", "Label size", 2.5, min = 1, max = 8, step = 0.5, width = fit_w("Label size", "2.5")),
        checkboxInput("vol_grid", "Grid lines", FALSE)),
      gene_picker_ui("pp_vol", "Search / highlight genes (the labelled genes; the number above fills this bar)"),
      uiOutput("volcano_cards"),
      hr(), h4("Gene plots"),
      ctl_row(
        ctl_dd("Contrasts", checkboxGroupInput("pp_contrasts", NULL, choices = cn, selected = cn)),
        selectInput("pp_type", "Plot type", GENE_PLOT_TYPES, width = fit_w("Plot type", names(GENE_PLOT_TYPES))),
        numericInput("pp_ncol", "Subplots per row", 4, min = 1, max = 8, width = fit_w("Subplots per row", "4")),
        checkboxInput("pp_free", "Free y-axis", FALSE),
        checkboxInput("pp_ns", "show ns", FALSE)),
      gene_picker_ui("pp_de", "Genes to plot (the top 2 of every selected contrast are selected by default)"),
      plotOutput("pp_plot", height = "auto"), downloadButton("dl_pp", "PNG"),
      hr(), h4("Differentially expressed genes per contrast"),
      ctl_row(
        ctl_dd("Comparisons", checkboxGroupInput("bar_contrasts", NULL, choices = cn, selected = cn), btn = "Select comparisons"),
        checkboxInput("bar_labels", "Show contrast names", TRUE),
        numericInput("bar_num_size", "Count font size (pt)", 12, min = 4, max = 30, width = fit_w("Count font size (pt)", "12")),
        div(style = "margin-bottom:15px;", downloadButton("dl_bar", "Download PNG"))),
      plotOutput("deg_bar", height = "360px"),
      hr(), h4("Venn diagram of significant genes"),
      ctl_row(
        ctl_dd("Contrasts", checkboxGroupInput("venn_sig_contrasts", NULL, choices = cn_all,
                                               selected = cn[seq_len(min(2, length(cn)))]),
               helpText("Pick 2-7 contrasts, or ONE F-test: it is shown as the contrasts it combines.",
                        "Choosing an F-test unticks the others and vice versa.")),
        radioButtons("venn_sig_dir", "Direction", c("either", "up", "down"), inline = TRUE)),
      ctl_row(
        sliderInput("vs_font", "Overall font scale", 0.5, 3, 1, step = 0.1, width = "190px"),
        numericInput("vs_count", "Number size (blank = auto)", NA, min = 1, step = 0.5, width = fit_w("Number size (blank = auto)", "5")),
        numericInput("vs_label", "Contrast-name size (blank = auto)", NA, min = 1, step = 0.5, width = fit_w("Contrast-name size (blank = auto)", "5")),
        sliderInput("vs_ratio", "Circle size vs numbers (higher = smaller circles)", 1, 3, 1.5, step = 0.1, width = "250px")),
      uiOutput("vs_titles_ui"),
      uiOutput("venn_note"),
      plotOutput("venn_sig_plot", height = "520px"),
      downloadButton("dl_venn_sig", "Download PNG"))
  })

  # ---- volcano cards: side by side, "Show data" toggle + PNG download under each ----
  output$volcano_cards <- renderUI({
    sel <- input$vol_contrasts; req(length(sel) > 0)
    cn <- names(de_res()$tops)
    div(style = "display:grid; grid-template-columns:repeat(2, minmax(0, 1fr)); gap:14px;",   # two equal columns
      lapply(sel, function(s) {
        i <- match(s, cn)
        div(style = "min-width:0;",
          plotOutput(paste0("vol_plot_", i), width = "100%", height = "520px"),
          div(actionButton(paste0("vol_tog_", i), "Show data", icon = icon("table"), class = "btn-xs"),
              downloadButton(paste0("vol_dl_", i), "Download PNG", class = "btn-xs")),
          conditionalPanel(sprintf("input.vol_tog_%d %% 2 == 1", i),
            div(style = "max-height:300px; overflow:auto; margin-top:6px;",
                tableOutput(paste0("vol_tbl_", i)))),
          # MA plot of the same contrast: same labelled genes, label size and grid option as the volcano
          plotOutput(paste0("ma_plot_", i), width = "100%", height = "480px"),
          div(actionButton(paste0("ma_tog_", i), "Show data", icon = icon("table"), class = "btn-xs"),
              downloadButton(paste0("ma_dl_", i), "Download PNG", class = "btn-xs")),
          conditionalPanel(sprintf("input.ma_tog_%d %% 2 == 1", i),
            div(style = "max-height:300px; overflow:auto; margin-top:6px;",
                tableOutput(paste0("ma_tbl_", i)))))
      }))
  })

  # the result table of a contrast: DESeq2 gives its own columns (baseMean, log2FoldChange, lfcSE, pvalue, padj), sorted by p-value
  result_tbl <- function(r, cn) {
    nt <- r$native[[cn]]
    d <- if (!is.null(nt)) { nt <- nt[order(nt$pvalue), , drop = FALSE]; rownames(nt) <- NULL; nt }
         else { tt <- r$tops[[cn]]; tt[order(-abs(tt$t)), , drop = FALSE] }
    gi <- r$gene_info                                          # Salmon / GENCODE: gene_id (with version) and symbol, like the Tau22 tables
    if (!is.null(gi) && "Gene" %in% names(d)) {
      k <- match(d$Gene, gi$row)
      d <- cbind(data.frame(gene_id = gi$gene_id[k], symbol = gi$symbol[k], stringsAsFactors = FALSE), d[, setdiff(names(d), "Gene"), drop = FALSE])
      d$gene_id[is.na(d$gene_id)] <- d$symbol[is.na(d$gene_id)]
      return(d)
    }
    as_names(d)
  }
  show_tbl <- function(d) {                                   # p-values in scientific notation for the screen (the CSV keeps the numbers)
    for (k in intersect(c("pvalue", "padj", "P.Value", "adj.P.Val"), names(d))) d[[k]] <- ifelse(is.na(d[[k]]), "NA", formatC(d[[k]], format = "e", digits = 2))
    d
  }

  volcano_plot <- function(i) {
    r <- de_res(); req(r, input$vol_y, i <= length(r$tops), names(r$tops)[i] %in% r$single_names)   # F-tests have no fold change; stale slots after a new run
    volcano_from_top(r$tops[[i]], title = names(r$tops)[i],
                     filter_choice = "adj.P.Val", y_axis_choice = input$vol_y,
                     l2FC_thresh = r$lfc %||% log2(1.2), p_thresh = r$p_value %||% 0.05,   # the thresholds of the DE run
                     genes = vol_picker$selected(),            # the bar genes are THE labels: boxed, coloured by side
                     grid_lines = isTRUE(input$vol_grid), label_size = input$vol_label_size,
                     sig_calls = { cl <- dt_matrix(r$dt)[, names(r$tops)[i]]; names(cl) <- rownames(r$dt); cl })   # colours = the calls of the analysis
  }

  ma_plot_i <- function(i) {
    r <- de_res(); req(r, i <= length(r$tops)); cn <- names(r$tops)[i]; req(cn %in% r$single_names)
    calls <- dt_matrix(r$dt)[, cn]; names(calls) <- rownames(r$dt)
    plot_ma(r$tops[[i]], calls, if (identical(r$test, "treat")) 0 else (r$lfc %||% 0), cn,
            genes = vol_picker$selected(), label_size = input$vol_label_size %||% 2.5, grid_lines = isTRUE(input$vol_grid))
  }

  observeEvent(de_res(), {
    for (i in seq_along(de_res()$tops)) local({
      ii <- i
      output[[paste0("ma_plot_", ii)]] <- renderPlot(ma_plot_i(ii), res = 100)
      output[[paste0("ma_tbl_", ii)]] <- renderTable({ r <- de_res(); show_tbl(head(result_tbl(r, names(r$tops)[ii]), 300)) }, digits = 4)
      output[[paste0("ma_dl_", ii)]] <- downloadHandler(
        filename = function() paste0("MA_", names(de_res()$tops)[ii], ".png"),
        content = function(file) ggplot2::ggsave(file, ma_plot_i(ii), width = 6.5, height = 5.8, dpi = 300))
      observeEvent(input[[paste0("ma_tog_", ii)]], {
        updateActionButton(session, paste0("ma_tog_", ii),
                           label = if (input[[paste0("ma_tog_", ii)]] %% 2 == 1) "Hide data" else "Show data")
      }, ignoreInit = TRUE)
      output[[paste0("vol_plot_", ii)]] <- renderPlot(volcano_plot(ii), res = 100)
      output[[paste0("vol_tbl_", ii)]] <- renderTable({ r <- de_res(); show_tbl(head(result_tbl(r, names(r$tops)[ii]), 300)) }, digits = 4)
      output[[paste0("vol_dl_", ii)]] <- downloadHandler(
        filename = function() paste0("Volcano_", names(de_res()$tops)[ii], ".png"),
        content = function(file) ggplot2::ggsave(file, volcano_plot(ii), width = 6.5, height = 5.8, dpi = 300))
      observeEvent(input[[paste0("vol_tog_", ii)]], {
        updateActionButton(session, paste0("vol_tog_", ii),
                           label = if (input[[paste0("vol_tog_", ii)]] %% 2 == 1) "Hide data" else "Show data")
      }, ignoreInit = TRUE)
    })
  })

  observeEvent(input$aw_tog, {
    updateActionButton(session, "aw_tog", label = if (input$aw_tog %% 2 == 1) "Hide weights" else "Show weights")
  }, ignoreInit = TRUE)

  bar_dt <- reactive({
    r <- de_res(); req(r)
    sel <- intersect(input$bar_contrasts %||% r$single_names, r$single_names)      # F-tests are never plotted here
    validate(need(length(sel) > 0, "Select at least one comparison."))
    dt_matrix(r$dt)[, sel, drop = FALSE]
  })
  output$deg_bar <- renderPlot({
    diverging_bar_plot(deg_summary_from_dt(bar_dt()), isTRUE(input$bar_labels), input$bar_num_size %||% 12)
  }, res = 100)
  output$dl_bar <- downloadHandler("DEP_summary_diverging_bar.png", function(file) {
    n <- ncol(bar_dt())
    ggplot2::ggsave(file, diverging_bar_plot(deg_summary_from_dt(bar_dt()), isTRUE(input$bar_labels), input$bar_num_size %||% 12),
                    width = if (isTRUE(input$bar_labels)) 7.5 else 5.5, height = max(3, 0.9 * n + 1.5), dpi = 300)
  })

  output$dl_de_all <- downloadHandler(
    filename = function() "DE_all_contrasts.csv",
    content = function(file) {
      dt <- de_res()$dt
      wide <- setNames(data.frame(rownames(dt), check.names = FALSE), id_label())
      for (cn in names(de_res()$tops)) {
        tt <- de_res()$tops[[cn]]; idx <- match(rownames(dt), tt$Gene)
        if ("F" %in% colnames(tt)) wide[[paste0(cn, "_F")]] <- tt$F[idx]
        wide[[paste0(cn, "_logFC")]]     <- tt$logFC[idx]
        wide[[paste0(cn, "_adj.P.Val")]] <- tt$adj.P.Val[idx]
        wide[[paste0(cn, "_status")]]    <- dt[, cn]
      }
      write.csv(wide, file, row.names = FALSE)
    })

  # ======================= 3. SUBSETS =======================
  dtm <- reactive({
    validate(need(!is.null(de_res()), "Run the differential analysis first (tab 2)."))
    dt_matrix(de_res()$dt)
  })

  pre_subsets <- reactiveVal(list())
  custom_subsets <- reactiveVal(list())
  make_pre_subsets <- function(methods, min_genes) {
    unlist(lapply(methods, function(mt)
      get_all_subsets_from_decideTests(de_res()$dt, method = mt, min_genes = min_genes)),
      recursive = FALSE)
  }
  # all subsets (per-contrast AND venn) are generated automatically when the DE analysis finishes
  observeEvent(de_res(), {
    custom_subsets(list())
    pre_subsets(make_pre_subsets(c("contrast", "venn"), input$min_prot %||% 5) %||% list())
  })
  observeEvent(input$gen_pre, {
    s <- make_pre_subsets(input$pre_method %||% c("contrast", "venn"), input$min_prot %||% 5)
    if (!length(s)) showNotification("No subset reached the minimum size.", type = "warning")
    pre_subsets(s %||% list())
  })

  output$rules_ui <- renderUI({
    cols <- colnames(dtm())
    lapply(seq_along(cols), function(i)
      selectInput(paste0("rule_", i), cols[i],
                  c("Ignore" = "Ignore", "Up" = "Up", "Down" = "Down",
                    "Any significant" = "Any"), width = "100%"))
  })

  rule_hits <- reactive({
    m <- dtm(); cols <- colnames(m)
    rules <- vapply(seq_along(cols), function(i) input[[paste0("rule_", i)]] %||% "Ignore", character(1))
    names(rules) <- cols
    subset_from_rules(m, rules, input$rule_mode, isTRUE(input$rule_only))
  })
  output$rule_count <- renderText(paste(length(rule_hits()), "genes match the current rules"))

  observeEvent(input$add_custom, {
    hits <- rule_hits()
    if (!length(hits)) return(showNotification("No genes match these rules.", type = "warning"))
    nm <- trimws(input$rule_name)
    if (!nzchar(nm)) nm <- paste0("custom_", length(custom_subsets()) + 1)
    cs <- custom_subsets(); cs[[nm]] <- hits; custom_subsets(cs)
    updateTextInput(session, "rule_name", value = "")
  })

  all_subsets <- reactive(c(pre_subsets(), custom_subsets()))

  output$subset_tbl <- renderUI({
    s <- all_subsets()
    validate(need(length(s) > 0, "No subsets yet. Generate predefined ones or add a custom one."))
    trs <- lapply(names(s), function(nm) tags$tr(
      tags$td(nm), tags$td(length(s[[nm]])),
      tags$td(tags$a(icon("download"), href = csv_data_uri(setNames(data.frame(s[[nm]]), id_label())),
                     download = paste0(make.names(nm), ".csv"), class = "btn btn-xs btn-default",
                     title = "Download this subset"))))
    tags$table(class = "table table-condensed table-hover",
      tags$thead(tags$tr(tags$th("Subset"), tags$th("Genes"), tags$th(""))), tags$tbody(trs))
  })

  output$dl_subsets <- downloadHandler(
    filename = function() "subsets.csv",
    content = function(file) {
      s <- all_subsets(); req(length(s) > 0)
      n <- max(lengths(s))
      write.csv(as.data.frame(lapply(s, function(x) { length(x) <- n; x }), check.names = FALSE),
                file, row.names = FALSE, na = "")
    })


  # ---- Venn of significant genes: redraws automatically when any option changes ----
  # an F-test and ordinary contrasts exclude each other in the selection
  venn_prev <- reactiveVal(character())
  observeEvent(de_res(), venn_prev(character()))
  observeEvent(input$venn_sig_contrasts, ignoreNULL = FALSE, {
    sel <- input$venn_sig_contrasts %||% character(); fn <- de_res()$ftest_names %||% character()
    new <- setdiff(sel, venn_prev()); out <- sel
    if (length(new)) {
      nf <- intersect(new, fn)
      out <- if (length(nf)) nf[length(nf)] else setdiff(sel, fn)      # newest pick wins
    } else if (sum(sel %in% fn) > 1) out <- tail(intersect(sel, fn), 1)
    venn_prev(out)
    if (!setequal(out, sel)) updateCheckboxGroupInput(session, "venn_sig_contrasts", selected = out)
  })

  # standalone contrasts: the decideTests calls of the main analysis;
  # F-test: the calls of its components from decideTests(method = "global") inside that F-test
  venn_run <- reactive({
    r <- de_res(); req(r); sel <- input$venn_sig_contrasts %||% character(); fs <- r$fsets
    f <- intersect(sel, names(fs))
    if (length(f)) {
      nm <- f[1]; tt <- r$tops[[nm]]; mem <- fs[[nm]]
      calls <- as.matrix(tt[, paste0(mem, "_call"), drop = FALSE]); colnames(calls) <- mem; rownames(calls) <- tt$Gene
      list(members = mem, dt = calls, kind = "F", name = nm)
    } else list(members = sel, dt = r$dt, kind = "t", name = NA)
  })
  venn_members <- reactive(venn_run()$members)
  output$venn_note <- renderUI({
    v <- venn_run()
    tags$p(style = "color:#555; font-size:12px;",
           if (v$kind == "F") sprintf("F-test '%s': circles are its contrasts, with the calls of decideTests(method = 'global') computed inside this F-test.", v$name)
           else sprintf("Standalone contrasts: calls of the main analysis (decideTests, method = '%s').", input$dt_method %||% "separate"))
  })
  venn_sig_obj <- reactive({
    v <- venn_run(); sel <- v$members
    validate(need(length(sel) >= 2 && length(sel) <= 7, "Select 2-7 contrasts, or one F-test."))
    na_null <- function(x) if (is.null(x) || is.na(x)) NULL else x
    titles <- vapply(seq_along(sel), function(i) input[[paste0("vst_", i)]] %||% sel[i], character(1))
    venn_sig_plot(v$dt, sel, input$venn_sig_dir %||% "either", font_scale = input$vs_font %||% 1,
                  count_size = na_null(input$vs_count), group_label_size = na_null(input$vs_label),
                  expand_limits = input$vs_ratio %||% 1.5, labels = titles)
  })
  output$vs_titles_ui <- renderUI({
    sel <- venn_members(); req(length(sel) > 0)
    fluidRow(lapply(seq_along(sel), function(i)
      column(3, textInput(paste0("vst_", i), paste("Title of circle", i), value = gsub("_", " ", sel[i])))))
  })
  output$venn_sig_plot <- renderPlot({ print(venn_sig_obj()) }, res = 100)
  output$dl_venn_sig <- downloadHandler("Venn_significant.png", function(file)
    ggplot2::ggsave(file, venn_sig_obj(), width = 8 / sqrt(input$vs_ratio), height = 7 / sqrt(input$vs_ratio),
                    dpi = 300, bg = "white"))

  # ---- smart tab switching ----
  observeEvent(input$add_c,   updateTabsetPanel(session, "de_tabs", selected = "Design & contrasts"))
  observeEvent(input$add_adv, updateTabsetPanel(session, "de_tabs", selected = "Design & contrasts"))
  observeEvent(input$add_all, updateTabsetPanel(session, "de_tabs", selected = "Design & contrasts"))
  observeEvent(input$de_covs, updateTabsetPanel(session, "de_tabs", selected = "Design & contrasts"),
               ignoreInit = TRUE, ignoreNULL = FALSE)


  # ---- dispersion / mean-variance plot of the engine that was used (right of the table of significant genes) ----
  output$disp_ui <- renderUI({
    r <- de_res(); req(r)
    if (is.null(plot_dispersion(r))) return(NULL)
    plotOutput("disp_plot", height = "300px")
  })
  output$disp_plot <- renderPlot({
    r <- de_res(); req(r)
    p <- plot_dispersion(r); req(p)
    p + ggplot2::theme(plot.title = ggplot2::element_text(size = 9))
  }, res = 100)
