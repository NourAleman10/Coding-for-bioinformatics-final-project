library(shiny)

# Read the summary created by the analysis script
sample_summary <- read.csv("results/tables/sample_summary.csv")

ui <- fluidPage(
  titlePanel("Camel Milk Peptide Explorer"),
  
  sidebarLayout(
    sidebarPanel(
      selectInput(
        "metric", "Choose a measurement:",
        choices = c(
          "Peptide count" = "peptide_count",
          "Mean peptide length" = "mean_length"
        )
      ),
      checkboxGroupInput(
        "groups", "Choose bacterial groups:",
        choices = c("LB", "LH", "ST"),
        selected = c("LB", "LH", "ST")
      )
    ),
    
    mainPanel(
      plotOutput("comparison"),
      tableOutput("sample_table")
    )
  )
)

server <- function(input, output) {
  selected_data <- reactive({
    sample_summary[sample_summary$group %in% input$groups, ]
  })
  
  output$comparison <- renderPlot({
    data <- selected_data()
    req(nrow(data) > 0)
    
    label <- if (input$metric == "peptide_count") {
      "Number of measured peptides"
    } else {
      "Mean peptide length (amino acids)"
    }
    
    boxplot(data[[input$metric]] ~ data$group,
            xlab = "Bacterial group", ylab = label)
    stripchart(data[[input$metric]] ~ data$group,
               vertical = TRUE, method = "jitter",
               add = TRUE, pch = 19, col = "blue")
  })
  
  output$sample_table <- renderTable({
    selected_data()
  })
}

shinyApp(ui = ui, server = server)