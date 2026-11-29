library(shiny)
library(readxl)

ui <- fluidPage(
  titlePanel("Peptide Profile Explorer"),
  
  sidebarLayout(
    sidebarPanel(
      fileInput(
        "file",
        "Upload a peptide Excel file:",
        accept = ".xlsx"
      ),
      helpText(
        "Use a Peptide column and sample columns named",
        "like Intensity LB_1 and Intensity LB_2."
      ),
      selectInput(
        "metric", "Choose a measurement:",
        choices = c(
          "Peptide count" = "peptide_count",
          "Mean peptide length" = "mean_length"
        )
      ),
      checkboxGroupInput(
        "groups", "Choose groups for the graph:",
        choices = NULL
      )
    ),
    
    mainPanel(
      textOutput("data_source"),
      
      h3("Sample comparison"),
      plotOutput("comparison"),
      tableOutput("sample_table"),
      h3("Exploratory statistical comparisons"),
      helpText(
        "Kruskal–Wallis tests assume independent samples.",
        "Results with small groups should be interpreted cautiously."
      ),
      tableOutput("statistics_table"),
      h3("Peptide intensity profiles"),
      plotOutput("pca_plot"),
      h3("Peptide overlap"),
      helpText(
        "A peptide is measured in a group if its intensity is",
        "greater than zero in at least one sample in that group.",
        "Overlap uses all groups in the dataset."
      ),
      tableOutput("overlap_table"),
      
      h4("Peptide sequences"),
      helpText("Showing the first 100 sequences. Download the full table below."),
      downloadButton("download_overlap", "Download all sequences"),
      tableOutput("overlap_detail"),  
      h3("Published peptide evidence"), 
      helpText(   
        "Exact sequence matches to a small reference list.",   
        "A match does not prove biological activity in this sample." 
        ), 
      tableOutput("evidence_table")
    )
  )
)

server <- function(input, output, session) {
  output$pca_plot <- renderPlot({
    input_data <- peptide_data()
    peptides <- input_data$peptides
    cols <- input_data$intensity_cols
    groups <- input_data$group_names
    
    validate(need(
      length(cols) >= 3,
      "PCA needs at least three samples."
    ))
    
    intensities <- as.matrix(peptides[, cols, drop = FALSE])
    
    # Keep peptides measured in at least two samples
    # within at least one group
    keep <- rep(FALSE, nrow(intensities))
    
    for (group in unique(groups)) {
      group_cols <- which(groups == group)
      keep <- keep |
        rowSums(intensities[, group_cols, drop = FALSE] > 0) >= 2
    }
    
    intensities <- intensities[keep, , drop = FALSE]
    
    validate(need(
      nrow(intensities) >= 2,
      "Not enough measured peptides are available for PCA."
    ))
    
    totals <- colSums(intensities)
    
    validate(need(
      all(totals > 0),
      "At least one sample has no measured intensity after filtering."
    ))
    
    relative <- sweep(intensities, 2, totals, "/") * 1000000
    pca_input <- t(log2(relative + 1))
    
    pca <- prcomp(pca_input, center = TRUE, scale. = FALSE)
    total_variance <- sum(pca$sdev^2)
    
    validate(need(
      total_variance > 0 && length(pca$sdev) >= 2,
      "There is not enough variation to display PCA."
    ))
    
    variance <- 100 * pca$sdev^2 / total_variance
    
    group_levels <- sort(unique(groups))
    group_colors <- setNames(
      rainbow(length(group_levels)),
      group_levels
    )
    
    plot(
      pca$x[, 1], pca$x[, 2],
      col = group_colors[groups],
      pch = 19,
      xlab = paste0("PC1 (", round(variance[1], 1), "%)"),
      ylab = paste0("PC2 (", round(variance[2], 1), "%)"),
      main = "Peptide intensity profiles"
    )
    
    legend(
      "top",
      legend = group_levels,
      col = group_colors,
      pch = 19,
      horiz = TRUE,
      bty = "n"
    )
  })
  # Read and check the example or uploaded data
  peptide_data <- reactive({
    if (is.null(input$file)) {
      data <- read.csv(
        "data/processed/peptides.csv",
        check.names = FALSE
      )
    } else {
      data <- read_excel(input$file$datapath)
      
      if (!"Peptide" %in% names(data)) {
        data <- read_excel(input$file$datapath, skip = 1)
      }
    }
    
    validate(need(
      "Peptide" %in% names(data),
      "Could not find a Peptide column in the first two rows."
    ))
    
    intensity_cols <- grep(
      "^Intensity .+_[^_]+$",
      names(data),
      value = TRUE
    )
    
    validate(need(
      length(intensity_cols) > 0,
      "No sample columns found. Use names like Intensity LB_1."
    ))
    
    validate(need(
      nrow(data) > 0 &&
        !any(is.na(data$Peptide)) &&
        all(nzchar(trimws(as.character(data$Peptide)))),
      "The file is empty or contains missing peptide sequences."
    ))
    
    data$Peptide <- trimws(as.character(data$Peptide))
    
    for (col in intensity_cols) {
      values <- suppressWarnings(as.numeric(data[[col]]))
      
      validate(need(
        !any(is.na(values)) &&
          all(is.finite(values)) &&
          all(values >= 0),
        paste("Check for missing or invalid values in", col)
      ))
      
      data[[col]] <- values
    }
    
    # Combine rows with the same peptide sequence
    peptides <- aggregate(
      data[intensity_cols],
      by = list(Peptide = data$Peptide),
      FUN = sum
    )
    peptides$length <- nchar(peptides$Peptide)
    
    sample_names <- sub("^Intensity ", "", intensity_cols)
    group_names <- sub("_[^_]+$", "", sample_names)
    
    list(
      peptides = peptides,
      intensity_cols = intensity_cols,
      sample_names = sample_names,
      group_names = group_names
    )
  })
  
  # Calculate the count and mean length for each sample
  sample_summary <- reactive({
    input_data <- peptide_data()
    
    rows <- lapply(seq_along(input_data$intensity_cols), function(i) {
      col <- input_data$intensity_cols[i]
      detected <- input_data$peptides[
        input_data$peptides[[col]] > 0, 
      ]
      
      data.frame(
        sample = input_data$sample_names[i],
        group = input_data$group_names[i],
        peptide_count = nrow(detected),
        mean_length = if (nrow(detected) > 0) {
          mean(detected$length)
        } else {
          NA_real_
        }
      )
    })
    
    do.call(rbind, rows)
  })
  
  # Calculate groups where each sequence was measured
  overlap_details <- reactive({
    input_data <- peptide_data()
    peptides <- input_data$peptides
    groups <- sort(unique(input_data$group_names))
    
    presence <- sapply(groups, function(group) {
      cols <- input_data$intensity_cols[
        input_data$group_names == group
      ]
      rowSums(peptides[, cols, drop = FALSE]) > 0
    })
    
    # Keep the same shape even if there is only one group
    presence <- matrix(
      presence,
      nrow = nrow(peptides),
      ncol = length(groups),
      dimnames = list(NULL, groups)
    )
    
    labels <- apply(presence, 1, function(row) {
      found <- names(row)[row]
      if (length(found) == 0) {
        "Not measured"
      } else {
        paste(found, collapse = " + ")
      }
    })
    
    data.frame(
      Peptide = peptides$Peptide,
      groups_measured = labels
    )
  })
  
  # Update group choices after a file is uploaded
  observeEvent(sample_summary(), {
    groups <- sort(unique(sample_summary()$group))
    updateCheckboxGroupInput(
      session, "groups",
      choices = groups,
      selected = groups
    )
  })
  
  selected_data <- reactive({
    data <- sample_summary()
    data[data$group %in% input$groups, ]
  })
  
  output$data_source <- renderText({
    if (is.null(input$file)) {
      "Showing the example dataset"
    } else {
      paste("Showing uploaded file:", input$file$name)
    }
  })
  
  output$comparison <- renderPlot({
    data <- selected_data()
    data <- data[!is.na(data[[input$metric]]), ]
    
    validate(need(
      nrow(data) > 0,
      "Select a group with available values."
    ))
    
    label <- if (input$metric == "peptide_count") {
      "Number of measured peptides"
    } else {
      "Mean peptide length (amino acids)"
    }
    
    boxplot(data[[input$metric]] ~ data$group,
            xlab = "Group", ylab = label)
    stripchart(data[[input$metric]] ~ data$group,
               vertical = TRUE, method = "jitter",
               add = TRUE, pch = 19, col = "blue")
  })
  
  output$sample_table <- renderTable({
    selected_data()
  })
  
    output$evidence_table <- renderTable({
      # Read the published peptide reference list
      evidence <- read.csv(
        "references/peptide_evidence.csv",
        stringsAsFactors = FALSE
      )
      
      # Use only peptides measured in at least one group
      measured <- overlap_details()
      measured <- measured[measured$groups_measured != "Not measured", ]
      
      # Compare whole sequences, ignoring letter case
      measured$Peptide <- toupper(trimws(measured$Peptide))
      evidence$peptide <- toupper(trimws(evidence$peptide))
      
      matches <- merge(
        measured, evidence,
        by.x = "Peptide", by.y = "peptide"
      )
      
      validate(need(
        nrow(matches) > 0,
        "No measured exact matches found in the current reference list."
      ))
      
      matches
    })
    output$statistics_table <- renderTable({
      data <- sample_summary()
      
      validate(need(
        length(unique(data$group)) >= 2 &&
          all(table(data$group) >= 3),
        "Statistics need at least two groups with three samples each."
      ))
      
      # Return NA if a test cannot be calculated
      get_p_value <- function(column) {
        values <- data[[column]]
        
        if (any(is.na(values)) || length(unique(values)) < 2) {
          return(NA_real_)
        }
        
        kruskal.test(values ~ data$group)$p.value
      }
      
      results <- data.frame(
        measurement = c("Peptide count", "Mean peptide length"),
        p_value = c(
          get_p_value("peptide_count"),
          get_p_value("mean_length")
        )
      )
      
      results$adjusted_p <- p.adjust(results$p_value, method = "BH")
      results
    })
    output$overlap_table <- renderTable({
    result <- as.data.frame(table(overlap_details()$groups_measured))
    names(result) <- c("groups_measured", "peptide_count")
    result
  })
  
  output$overlap_detail <- renderTable({
    head(overlap_details(), 100)
  })
  
  output$download_overlap <- downloadHandler(
    filename = function() {
      "peptide_overlap_details.csv"
    },
    content = function(file) {
      write.csv(overlap_details(), file, row.names = FALSE)
    }
  )
}

shinyApp(ui = ui, server = server)
# ChatGPT helped draft and explain this app; I tested its features and outputs.