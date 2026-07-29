#
# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above.
#
# Find out more about building applications with Shiny here:
#
#    https://shiny.posit.co/
#

library(shiny)
library(bslib)
library(tidyverse)
library(DT)

#theme of the application
my_theme <- bs_theme(
  bootswatch = "minty", # Alcune opzioni valide: "minty", "flatly", "pulse", "zephyr"
  primary = "#2c3e50"
)

#=======================
# UI of the application
#=======================

ui <- navbarPage(
    # Application title
    titlePanel(tagList(icon("magnifying-glass"), "Proteomic analysis Pipeline ")),
    theme = my_theme,
    
    #now i create the differents tabpanel
    
    #=================
    # Data Upload Panel
    #=================
    tabPanel(
      tagList(icon("upload"), "Data Upload"),
      sidebarLayout(
        #input command of the Data filtering Tab
        sidebarPanel(
            tags$div(
              style = "border: 1px solid #0d6efd; border-radius: 5px; padding: 12px; margin-bottom: 15px; background-color: #f8f9fa;",
              h5("⚠️ Important Note", style = "color: #0d6efd; font-weight: bold;"),
              p("Ensure the selected platform matches your input dataset to guarantee correct column mapping.", style = "font-size: 0.9em; margin: 0;")
            ),
          selectInput(
            inputId = "data_type",
            label = strong("Data Source / Platform"),
            choices = c(
              "MaxQuant: ProteinGroups" = "maxquant_pg",
              "MaxQuant: Peptides (Work in progress)" = "maxquant_pep",
              "FragPipe (Work in progress)" = "fragpipe",
              "DIA-NN (Work in progress)" = "diann",
              "PEAKS (Work in progress)" = "peaks")
          ),
          fileInput(
            inputId = "dataset_upload",
            label = "Upload dataset",
            accept = c(".csv", ".tsv", ".txt")
            ),
          p("Format accepted: .csv; .txt; .tsv", style = "font-size: 0.85em; color: #6c757d;"),
        ),
        
        mainPanel(
           h4("Raw Data Preview 📋"),
           tableOutput("preview_raw_data")
        )
      )
    ),
    #================================
    # Data cleaning and filtering panel
    #================================
    tabPanel(
      tagList(icon("broom"), "Data cleaning and filtering"),
      sidebarLayout(
        #input command of the data cleaning layout
        sidebarPanel(
          textInput(
            inputId = "project_title",
            label = strong("Project title")
          ),
          p(strong("Note"), "Use underscores to separate words (e.g., IMCD3_lysate)."),
          h3(strong("FILTERING OPTIONS")),
          checkboxGroupInput(
            inputId = "Filter",
            label = "Exclude Protein Categories",
            choices = c(
              "Reverse / Decoy" = "reverse",
              "Potential Contaminants" = "contaminant",
              "Only Identified by Site" = "site_only")
          ),
          sliderInput(
            inputId = "unique_peptides",
            label = "Minimum Unique Peptides",
            min = 0,
            max = 3,
            value = 2,
            step = 1
          ),
          radioButtons(
            inputId = "protein_choice",
            label = "Protein Group Resolution Strategy",
            choices = c(
              "Leader protein only (First accession)" = "first",
              "Retain all group proteins" = "all",
              "Gene-based resolution*" = "gene_aware")
          ),
          p("*If the protein group maps to a single gene (isoforms), the leader protein is selected. 
            If multiple genes are present, all proteins are retained.",
            style = "font-size: 0.8em; color: #6c757d;"
          ),
          radioButtons(
            inputId = "table_mode",
            label = "Table Format:",
            choices = c(
              "Light Table (Recommended)" = "light",
              "Full Table (Keep all columns)" = "full"
            ),
            selected = "light"
          ),
          hr(),
          actionButton(
            inputId = "apply_cleaning",
            label = "Apply Filtering & Cleaning 🚀",
            class = "btn-primary w-100"
          )
          ),
        mainPanel(
          div(
            style = "display: flex; justify-content: space-between; align-items: center; margin-bottom: 15px;",
            h4("Filtered and Cleaned Table", style = "margin: 0;"),
            downloadButton("download_cleaned_data", "Download Cleaned CSV 📥", class = "btn-success"),
          DT::DTOutput("cleaned_table")
          )
        )
      )
      )
)

#==========================================
# SERVER: defining the code behind the UI
#===========================================
server <- function(input, output, session) {
  
  #==========================
  #Data Upload
  #==========================
  raw_data <- reactive({
    req(input$dataset_upload) # with req() it will read the table only when i will upload the file
    
    ext <- tools::file_ext(input$dataset_upload$name)
    
    # based on the extension, it will use the correct function
    df <- switch(ext,
                 "csv" = readr::read_csv(input$dataset_upload$datapath),
                 "tsv" = readr::read_tsv(input$dataset_upload$datapath),
                 "txt" = readr::read_tsv(input$dataset_upload$datapath), # for maxquant the .txt file are tab separated
                 readr::read_delim(input$dataset_upload$datapath, delim = "\t") # Default
    )
    
    # name cleaning of the column
    df <- janitor::clean_names(df)
    
    return(df)
  })
  # Command for the raw data preview
  output$preview_raw_data <- renderTable({
    head(raw_data(), 5)
  })
  
  #=============================
  #Data Filtering
  #=============================
  
  #protein exclusion and unique peptide
  protein_filter <- eventReactive(input$apply_cleaning, {
    
    df <- raw_data()
    if("reverse" %in% input$Filter) {
      df <- df |> dplyr::filter(is.na(reverse) | reverse != "+")
    } 
    if("contaminant" %in% input$Filter) {
      df <- df |>  dplyr::filter(is.na(potential_contaminant) | potential_contaminant != "+")
    }
    if("site_only" %in% input$Filter) {
      df <- df |> dplyr::filter(is.na(only_identified_by_site) | only_identified_by_site != "+")
    }
    #unique peptide handling
    df <- df |> dplyr::filter(unique_peptides >= input$unique_peptides)
    
    return(df)
  })
  
  #Protein Resolution strategy
  protein_resolution <- reactive({
    req(protein_filter())
    df <- protein_filter()
    
    if (input$protein_choice == "first") {
      df <- df |> 
        dplyr::mutate(
          protein_id = sub(";.*", "", majority_protein_i_ds),
          .before = 1 
        )
    } 
    if (input$protein_choice == "all") {
      df <- df |> 
        dplyr::mutate(
          protein_id = majority_protein_i_ds,
          .before = 1
        )
    }
    if (input$protein_choice == "gene_aware") {
      df <- df |> 
        dplyr::mutate(
          gene_count = purrr::map_int(
            stringr::str_split(gene_names, ";"),
            ~ length(unique(.x[!is.na(.x) & .x != ""]))
          ),
          protein_id = dplyr::if_else(
            gene_count <= 1,
            sub(";.*", "", majority_protein_i_ds),
            majority_protein_i_ds
          ),
          .before = 1
        ) 
    }
    return(df) 
  })
  #blocco per input tra light/full table
  final_data <- reactive({
    req(protein_resolution())
    df <- protein_resolution() 
    
    if(input$table_mode == "light") {
      df <- df |> 
      dplyr::select(
        protein_id,
        gene_names,
        unique_peptides,
        dplyr::starts_with("lfq_intensity_")
      ) |> 
      dplyr::rename_with(~ sub("lfq_intensity_", "", .x), dplyr::starts_with("lfq_intensity_"))
    } else {
      df
    }
    return(df)
  })
  #visualization of the cleaned table
  output$cleaned_table <- DT::renderDT({
    
    req(final_data())
    
    DT::datatable(
      final_data(),
      options = list(pageLength = 10, scrollX = TRUE),
      rownames = FALSE
    )
  })
  #=============================
  # Download Handler
  #=============================
  output$download_cleaned_data <- downloadHandler(
    filename = function() {
     #name of the project
      proj_title <- if (nzchar(input$sample_type)) {
        gsub("[^A-Za-z0-9_]", "_", input$sample_type)
      } else {
        "project"
      }
      
      # adding a fixed string for each type of table
      paste0(proj_title, "_filtered_table_", Sys.Date(), ".csv")
    },
    content = function(file) {
      readr::write_csv(final_data(), file)
    }
  )
  
}


# Run the application 
shinyApp(ui = ui, server = server)
