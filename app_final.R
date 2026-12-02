#Install packages
#Ensure all required libraries are installed from CRAN
required_packages <- c("shiny", "dplyr", "ggplot2", "plotly", "DT")
#Identify any required packages that are not yet installed locally 
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                             logical(1), quietly = TRUE)]
#Install any missing packages automatically from CRAN and cloud mirror
if (length(missing_packages)) {
  message("Installing missing packages: ", paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}
#Load all required libraries
suppressPackageStartupMessages({
  library(shiny); library(dplyr); library(ggplot2); library(plotly); library(DT)
})
#Define regex pattern to tokenize SQL statements into quoted strings, values, and parentheses
TOKEN_PATTERN <- "'(?:[^'\\\\]++|\\\\.|'')*+'|[^,()']+|[(),]"
#Parse SQL Dump Table
read_dump_table <- function(lines, table, col_names) {
 #Filter line to only insert statements matching the target table
   prefix <- paste0("INSERT INTO `", table, "` VALUES ")
  x <- lines[startsWith(lines, prefix)]
  if (!length(x)) stop("Table '", table, "' was not found in the SQL dump.", call. = FALSE)
 #Sanitise UTF-8 encoding and strip the INSERT prefix 
  x <- iconv(x, "UTF-8", "UTF-8", sub = "")
  x <- sub(";[[:space:]]*$", "", substring(x, nchar(prefix) + 1L))
  #Tokenize values using SQL regex pattern
  tok <- unlist(regmatches(x, gregexpr(TOKEN_PATTERN, x, perl = TRUE)), use.names = FALSE)
  tok <- tok[!tok %in% c("(", ")", ",")]
  #Verify total number of extracted tokens
  n <- length(col_names)
  if (length(tok) %% n != 0)
    stop("Unexpected number of fields while reading table '", table, "'.", call. = FALSE)
  #Identify SQL NULLs
  is_null <- tok == "NULL"
  quoted  <- startsWith(tok, "'")
  #Strip outer quotes and unescape double single quotes, backslash
  tok[quoted] <- substr(tok[quoted], 2L, nchar(tok[quoted]) - 1L)
  tok[quoted] <- gsub("''", "'", tok[quoted], fixed = TRUE)
  tok[quoted] <- gsub("\\\\(.)", "\\1", tok[quoted])
  #Convert NULL strings to NA values
  tok[is_null] <- NA_character_
  #Reshape token vector into data frame
  as.data.frame(matrix(tok, ncol = n, byrow = TRUE, dimnames = list(NULL, col_names)),
                stringsAsFactors = FALSE)
}
#Extract dump file
extract_dump <- function(dump_path) {
  message("Extracting data from ", basename(dump_path),
          " (first run only - this can take a minute or two)...")
  lines <- readLines(dump_path, warn = FALSE, encoding = "UTF-8")
  analysis <- read_dump_table(lines, "analysis_data",
    c("id", "analysis_id", "gene_accession_id", "allele_id", "strain_id",
      "parameter_id", "life_stage_id", "pvalue"))
  genes  <- read_dump_table(lines, "mouse_gene",     c("gene_accession_id", "gene_symbol"))
  params <- read_dump_table(lines, "impc_parameter", c("parameter_id", "parameter_name", "description"))
  stages <- read_dump_table(lines, "life_stage",     c("life_stage_id", "stage_name"))
  rm(lines)
#Map IDs to Labels, conert p-values to numeric and drop incomplete rows
  data.frame(
    gene_symbol    = genes$gene_symbol[match(analysis$gene_accession_id, genes$gene_accession_id)],
    parameter_id   = analysis$parameter_id,
    parameter_name = params$parameter_name[match(analysis$parameter_id, params$parameter_id)],
    stage_name     = stages$stage_name[match(analysis$life_stage_id, stages$life_stage_id)],
    pvalue         = suppressWarnings(as.numeric(analysis$pvalue)),
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(pvalue), !is.na(gene_symbol), !is.na(parameter_name))
}
#Data caching and CSV export
data_dir <- "data"
data_csv <- file.path(data_dir, "analysis_data.csv")
dumps <- list.files(c(data_dir, "."), pattern = "\\.sql$", full.names = TRUE, ignore.case = TRUE)

if (length(dumps)) {
  dump_path <- dumps[which.max(file.mtime(dumps))]
  if (!file.exists(data_csv) || file.mtime(dump_path) > file.mtime(data_csv)) {
    extracted <- tryCatch(extract_dump(dump_path), error = function(e) {
      warning("Could not read the SQL dump: ", conditionMessage(e), call. = FALSE)
      NULL
    })
    if (!is.null(extracted)) {
      dir.create(data_dir, showWarnings = FALSE)
      write.csv(extracted, data_csv, row.names = FALSE)
      message("Saved ", nrow(extracted), " results to ", data_csv)
    }
  }
}

#Load and validate Cached Dataset
if (!file.exists(data_csv)) {
  stop("No data found in ", getwd(), ".\n",
       "Put the SQL dump (.sql) in the 'data' folder (or next to app.R), or put ",
       "analysis_data.csv in the 'data' folder, then run the app with ",
       "shiny::runApp(<folder containing app.R>).", call. = FALSE)
}
raw <- read.csv(data_csv, stringsAsFactors = FALSE)

#Verify all expected schema columns exist in the csv
needed <- c("gene_symbol", "parameter_id", "parameter_name", "stage_name", "pvalue")
if (!all(needed %in% names(raw))) {
  stop("The data file is missing columns: ",
       paste(setdiff(needed, names(raw)), collapse = ", "), call. = FALSE)
}

#Data Cleaning and UI Filter preparation
raw <- raw %>%
  mutate(
    gene_symbol    = trimws(as.character(gene_symbol)),
    parameter_id   = trimws(as.character(parameter_id)),
    parameter_name = trimws(as.character(parameter_name)),
    stage_name     = ifelse(is.na(stage_name) | stage_name == "",
                            "Unknown / not recorded", as.character(stage_name)),
    pvalue         = suppressWarnings(as.numeric(pvalue))
  ) %>%
  filter(!is.na(gene_symbol), gene_symbol != "",
         !is.na(parameter_id), parameter_id != "",
         is.finite(pvalue), pvalue >= 0, pvalue <= 1) %>%

  mutate(parameter_label = paste0(parameter_name, " [", parameter_id, "]"))


if (!nrow(raw)) stop("The data file contains no usable records.", call. = FALSE)

#Life-stage options for UI selector
stage_choices <- c("All life stages", sort(unique(raw$stage_name)))

#User interface
#UI Definition
ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { padding-bottom: 25px; }
    .plot-placeholder { min-height: 55px; padding: 12px; color: #666; }
    .small-note { color: #666; font-size: 12px; }
  "))),
  titlePanel("IMPC knockout mouse phenotype explorer"),
  #Global Filter Controls
  fluidRow(
    column(4, selectInput("stage_filter", "Life stage", choices = stage_choices,
                          selected = "All life stages", width = "100%")),
    column(4, sliderInput("alpha", "Significance threshold (p-value)",
                          min = 0.001, max = 0.1, value = 0.05, step = 0.001, width = "100%")),
    column(4, sliderInput("max_show", "Max items shown in plots",
                          min = 20, max = 500, value = 100, step = 10, width = "100%"))
  ),
  #Main Navigation Tabs
  tabsetPanel(
    tabPanel("1. Gene \u2192 phenotypes",
      br(),
      selectizeInput("gene1", "Knockout gene", choices = character(0), width = "350px",
                     options = list(placeholder = "Type a gene symbol", maxOptions = 100)),
      uiOutput("gene_plot_ui"),
      h4("Significant phenotypes"),
      DTOutput("tbl_gene")
    ),
    tabPanel("2. Phenotype \u2192 genes",
      br(),
      selectizeInput("param2", "Phenotype", choices = character(0), width = "600px",
                     options = list(placeholder = "Type a phenotype name", maxOptions = 100)),
      uiOutput("param_plot_ui"),
      h4("Significant knockouts"),
      DTOutput("tbl_param")
    ),
    tabPanel("3. Gene clusters",
      br(),
      sidebarLayout(
        sidebarPanel(width = 3,
          sliderInput("min_gene_cov", "Minimum gene testing coverage (%)",
                      min = 0.1, max = 10, value = 0.5, step = 0.1),
          sliderInput("min_param_cov", "Minimum phenotype testing coverage (%)",
                      min = 0.1, max = 5, value = 0.5, step = 0.1),
          sliderInput("k", "Number of clusters", min = 2, max = 15, value = 6, step = 1),
          sliderInput("cap", "Maximum displayed -log10(p) score", min = 2, max = 20, value = 6, step = 1),
          helpText("Missing gene-phenotype pairs are median-imputed for clustering only. ",
                   "The matrix is capped at 500 genes x 50 phenotypes (highest variance) for responsiveness."),
          actionButton("build_clusters", "Build / refresh clusters"), br(), br(),
          downloadButton("dl_clusters", "Download cluster membership")
        ),
        #Main Panel
        mainPanel(width = 9,
          textOutput("cluster_info"),
          plotlyOutput("heatmap", height = "900px"),
          h4("Cluster membership"),
          DTOutput("tbl_clusters")
        )
      )
    )
  ),
  br(),
  p(class = "small-note",
    "Interpretation: where a gene has several results for the same phenotype (e.g. different life stages), ",
    "the smallest p-value is kept. This is an exploratory strongest-result summary, not a meta-analysis or ",
    "a multiple-testing-adjusted result. Untested gene-phenotype pairs are not negative results.")
)

#Server connection
server <- function(input, output, session) {

  #Filter data by selecitng life stage
  stage_data <- reactive({
    if (is.null(input$stage_filter) || identical(input$stage_filter, "All life stages")) raw
    else dplyr::filter(raw, stage_name == input$stage_filter)
  })
  #Aggregate strongest result per gene-phenotype pair
  analysis_data <- reactive({
    stage_data() %>%
      group_by(gene_symbol, parameter_id, parameter_label) %>%
      summarise(pvalue = min(pvalue),
                stage_name = paste(sort(unique(stage_name)), collapse = "; "),
                n_observations = dplyr::n(), .groups = "drop") %>%
      mutate(score = -log10(pmax(pvalue, 1e-300)),
             significant = pvalue <= input$alpha)
  })
#Dropdown lists
  observeEvent(input$stage_filter, {
    d <- stage_data()
    genes  <- sort(unique(d$gene_symbol))
    params <- d %>% distinct(parameter_id, parameter_label) %>% arrange(parameter_label)
    param_choices <- stats::setNames(params$parameter_id, params$parameter_label)
    sel_gene  <- if (!is.null(input$gene1)  && input$gene1  %in% genes)  input$gene1  else character(0)
    sel_param <- if (!is.null(input$param2) && input$param2 %in% params$parameter_id) input$param2 else character(0)
    updateSelectizeInput(session, "gene1",  choices = genes,         selected = sel_gene,  server = TRUE)
    updateSelectizeInput(session, "param2", choices = param_choices, selected = sel_param, server = TRUE)
  }, ignoreInit = FALSE)
#Conditional Plot containers 
  output$gene_plot_ui <- renderUI({
    if (is.null(input$gene1) || !nzchar(input$gene1))
      return(div(class = "plot-placeholder", "Choose a gene above to display its phenotype scores."))
    plotlyOutput("plot_gene", height = "480px")
  })
  output$param_plot_ui <- renderUI({
    if (is.null(input$param2) || !nzchar(input$param2))
      return(div(class = "plot-placeholder", "Choose a phenotype above to display the knockout genes."))
    plotlyOutput("plot_param", height = "480px")
  })
#Tab 1 - Knockout genes to pehnotypes score corelation
  #Subset aggregated results for the selected gene, ordered by highest score
  gene_data <- reactive({
    req(input$gene1)
    analysis_data() %>% filter(gene_symbol == input$gene1) %>% arrange(desc(score))
  })

  #Render interactive plot
  output$plot_gene <- renderPlotly({
    all_d <- gene_data()
    validate(need(nrow(all_d) > 0, "No phenotype records for this gene and life stage."))
    d <- all_d %>% slice_head(n = input$max_show)
    d$plot_label <- factor(d$parameter_label, levels = rev(d$parameter_label))
    p <- ggplot(d, aes(x = plot_label, y = score, colour = significant,
                       text = paste0(parameter_label,
                                     "<br>p-value: ", signif(pvalue, 5),
                                     "<br>-log10(p): ", round(score, 3),
                                     "<br>Life stage: ", stage_name))) +
      geom_point(size = 2.2) +
      geom_hline(yintercept = -log10(input$alpha), linetype = "dashed") +
      scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey60"),
                          breaks = c("TRUE", "FALSE"),
                          labels = c("Significant", "Not significant"),
                          name = NULL, drop = FALSE) +
      coord_flip() +
      labs(x = NULL, y = "-log10(p)",
           title = sprintf("%s knockout: top %d of %d phenotypes tested",
                           input$gene1, nrow(d), nrow(all_d))) +
      theme_minimal() +
      theme(axis.text.y = element_text(size = 7))
    ggplotly(p, tooltip = "text")
  })

  output$tbl_gene <- renderDT({
    d <- gene_data() %>% filter(pvalue <= input$alpha) %>%
      transmute(Phenotype = parameter_label, `Life stage` = stage_name,
                `p-value` = signif(pvalue, 5), `-log10(p)` = round(score, 3))
    datatable(d, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })

#Tab 2 - Selected phenotype to statistical score of all genes
  phenotype_data <- reactive({
    req(input$param2)
    analysis_data() %>% filter(parameter_id == input$param2) %>% arrange(desc(score))
  })

  output$plot_param <- renderPlotly({
    all_d <- phenotype_data()
    validate(need(nrow(all_d) > 0, "No knockout records for this phenotype and life stage."))
    d <- all_d %>% slice_head(n = input$max_show)
    d$plot_label <- factor(d$gene_symbol, levels = rev(d$gene_symbol))
    p <- ggplot(d, aes(x = plot_label, y = score, colour = significant,
                       text = paste0("Gene: ", gene_symbol,
                                     "<br>p-value: ", signif(pvalue, 5),
                                     "<br>-log10(p): ", round(score, 3),
                                     "<br>Life stage: ", stage_name))) +
      geom_point(size = 2.2) +
      geom_hline(yintercept = -log10(input$alpha), linetype = "dashed") +
      scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey60"),
                          breaks = c("TRUE", "FALSE"),
                          labels = c("Significant", "Not significant"),
                          name = NULL, drop = FALSE) +
      coord_flip() +
      labs(x = NULL, y = "-log10(p)",
           title = sprintf("%s: top %d of %d knockout genes",
                           all_d$parameter_label[1], nrow(d), nrow(all_d))) +
      theme_minimal() +
      theme(axis.text.y = element_text(size = 7))
    ggplotly(p, tooltip = "text")
  })

  output$tbl_param <- renderDT({
    d <- phenotype_data() %>% filter(pvalue <= input$alpha) %>%
      transmute(Gene = gene_symbol, `Life stage` = stage_name,
                `p-value` = signif(pvalue, 5), `-log10(p)` = round(score, 3))
    datatable(d, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })

#Tab 3 - Gene clusters 
  #Build gene-by-phenotype matrix for clustering
  
  cluster_data <- eventReactive(input$build_clusters, {
    #Retrieve reactive data
    d <- stage_data()
    validate(need(nrow(d) > 0, "No records exist for this life stage."))
  #Calculate max -log10 (p-value) per gene-genotype pair
      pairs <- d %>% group_by(gene_symbol, parameter_label) %>%
      summarise(score = max(-log10(pmax(pvalue, 1e-300))), .groups = "drop")
      #Extract sorted unique genes and phenotypes
    genes  <- sort(unique(pairs$gene_symbol))
    params <- sort(unique(pairs$parameter_label))
    validate(need(length(genes) > input$k, "Not enough genes for the selected cluster count."))
    validate(need(length(params) >= 2, "At least two phenotypes are required."))
#Initialise an empty gene x phenotype matrix
    mat <- matrix(NA_real_, nrow = length(genes), ncol = length(params),
                  dimnames = list(genes, params))
    mat[cbind(match(pairs$gene_symbol, genes), match(pairs$parameter_label, params))] <- pairs$score
#Filter out phenotypes (columns) below the minimum non-missing coverage threshold
    mat <- mat[, colMeans(!is.na(mat)) >= input$min_param_cov / 100, drop = FALSE]
    validate(need(ncol(mat) >= 2, "Fewer than two phenotypes pass the coverage threshold. Lower it."))
#Filter out genes (rows) below the minimum non-missing coverage threshold 
    mat <- mat[rowMeans(!is.na(mat)) >= input$min_gene_cov / 100, , drop = FALSE]
    validate(need(nrow(mat) > input$k, "Too few genes pass the coverage threshold. Lower it or reduce the cluster count."))

    mat[mat > input$cap] <- input$cap
    for (j in seq_len(ncol(mat))) {
      miss <- is.na(mat[, j])
      if (any(miss)) mat[miss, j] <- median(mat[!miss, j])
    }
    mat <- mat[, apply(mat, 2, function(x) length(unique(x)) > 1), drop = FALSE]
    validate(need(ncol(mat) >= 2, "Fewer than two variable phenotypes remain."))
    mat <- mat[apply(mat, 1, function(x) length(unique(x)) > 1), , drop = FALSE]
    validate(need(nrow(mat) > input$k, "Too few variable genes remain. Reduce the number of clusters."))

    if (ncol(mat) > 50) {
      v <- apply(mat, 2, var)
      mat <- mat[, names(sort(v, decreasing = TRUE))[seq_len(50)], drop = FALSE]
    }
    if (nrow(mat) > 500) {
      v <- apply(mat, 1, var)
      mat <- mat[names(sort(v, decreasing = TRUE))[seq_len(500)], , drop = FALSE]
    }
    hc <- hclust(dist(mat), method = "ward.D2")
    list(scores = mat, tree = hc, clusters = cutree(hc, k = as.integer(input$k)))
  }, ignoreInit = TRUE)

  output$cluster_info <- renderText({
    req(input$build_clusters > 0)
    z <- cluster_data()
    sprintf("%s genes x %s phenotypes clustered (Euclidean distance, Ward.D2 linkage).",
            format(nrow(z$scores), big.mark = ","), format(ncol(z$scores), big.mark = ","))
  })

  output$heatmap <- renderPlotly({
    z <- cluster_data()
    m <- z$scores
    genes <- rownames(m)[z$tree$order]
    phen  <- colnames(m)[hclust(dist(t(m)), method = "ward.D2")$order]
    cl    <- as.integer(z$clusters[genes])
    k     <- max(cl)

    pal <- grDevices::hcl.colors(k, "Dark 3")
    cl_scale <- do.call(c, lapply(seq_len(k), function(i)
      list(list((i - 1) / k, pal[i]), list(i / k, pal[i]))))

    strip <- plot_ly(x = "Cluster", y = genes, z = matrix(cl, ncol = 1),
                     type = "heatmap", colorscale = cl_scale,
                     zmin = 0.5, zmax = k + 0.5, showscale = FALSE,
                     text = matrix(paste0(genes, " (cluster ", cl, ")"), ncol = 1),
                     hoverinfo = "text")

    main <- plot_ly(x = phen, y = genes, z = m[genes, phen, drop = FALSE],
                    type = "heatmap",
                    colorscale = list(list(0, "white"), list(0.5, "gold"), list(1, "firebrick")),
                    zmin = 0, zmax = input$cap,
                    colorbar = list(title = "-log10(p)"),
                    hovertemplate = "%{y}<br>%{x}<br>score: %{z:.2f}<extra></extra>")

    subplot(strip, main, nrows = 1, widths = c(0.03, 0.97), shareY = TRUE, margin = 0.002) %>%
      layout(
        title = list(text = paste("Gene-phenotype scores by cluster:", input$stage_filter), x = 0),
        yaxis  = list(type = "category", autorange = "reversed",
                      showticklabels = length(genes) <= 80, tickfont = list(size = 8)),
        xaxis  = list(type = "category", tickangle = -90, tickfont = list(size = 8)),
        xaxis2 = list(type = "category", tickangle = -90, tickfont = list(size = 8)),
        margin = list(l = 90, b = 280, t = 50)
      )
  })

  cluster_table <- reactive({
    req(input$build_clusters > 0)
    z <- cluster_data()
    data.frame(Gene = names(z$clusters), Cluster = as.integer(unname(z$clusters)),
               stringsAsFactors = FALSE) %>% arrange(Cluster, Gene)
  })

  output$tbl_clusters <- renderDT({
    datatable(cluster_table(), rownames = FALSE, filter = "top",
              options = list(pageLength = 10, scrollX = TRUE))
  })

  output$dl_clusters <- downloadHandler(
    filename = function() paste0("gene_clusters_", gsub("[^A-Za-z0-9]+", "_", input$stage_filter), ".csv"),
    content  = function(file) write.csv(cluster_table(), file, row.names = FALSE)
  )
}
#Launch App by combining the user interface and server
shinyApp(ui = ui, server = server)
