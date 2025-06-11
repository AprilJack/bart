#
# This is the user-interface definition of a Shiny web application. You can
# run the application by clicking 'Run App' above.
#
# Find out more about building applications with Shiny here:
# 
#    http://shiny.rstudio.com/
#

if(!require("shiny")) {
  install.packages('shiny')
  library(shiny)
}
if(!require("rhandsontable")) {
  #biocLite("rhandsontable")
  BiocManager::install("rhandsontable")  
  suppressPackageStartupMessages(library(rhandsontable))
}
if(!require("plotly")) {
  install.packages('plotly')
  library(plotly)
}
options(shiny.maxRequestSize = 100*1024^2)
shinyUI(fluidPage(
  # Application title
  options(shiny.maxRequestSize = 100*1024^2),
  titlePanel(div("BART - Bioinformatics Array Research Tool", img(src="bart.jpg", height = 100, width = 80)), windowTitle = "BART - Bioinformatics Array R Tool"),
  
  sidebarLayout(
    sidebarPanel(
      textInput("geoID","Enter GEO accession number","GSE20986"),
      actionButton("goButton", "Go"),
      fileInput('file1', 'Or choose file to upload',multiple = TRUE,
                accept = c(
                  'text/csv',
                  '.txt',
                  '.csv',
                  '.gz',
                  '.zip'
                )
      ),
      
     uiOutput("annotation"),
     uiOutput("annSubmit"),
     uiOutput("choosePlatform"),
     uiOutput("groups"),
     uiOutput("useCEL"),
     uiOutput("groupsSubmit"),
     uiOutput("comparison")
     
    ),
    
    mainPanel(
      #textOutput("text1"),
      tableOutput("contents"),
      tabsetPanel(
        tabPanel('Description',
                # h3("BART (Bioinformatics Array R Tool) is a tool developed by the Bioinformatics Core at the Salk Institute."),
                # h4("BART automates the download and analysis process across diverse microarray platforms. To begin, enter a GSE accession ID or upload an expression table."),
                # h5("BART automatically parses any experimental data available on GEO and suggests groupings to use for differential expression testing."),
                # h5("RMA normalization is performed using the Affy (Gautier et al., 2004) or Oligo (Carvalho et al., 2010) package if CEL files are available. When an expression table is used, a log 2 transformation is automatically applied if a skew is detected."),
                # h5("For visualization, Hierarchical Clustering is performed using the hclust R function with the 1000 most highly expressed genes. BART also generates a Principle Component Analysis (PCA) plot using the top two principal components, which show the most sample variance."),
                # h5("The limma package (Ritchie et al., 2015) is leveraged for differential expression testing. BART annotates the results with gene names and symbols and displays the full differentially expressed gene lists for each pairwise comparison of the groups specified. Volcano Plots are available to visualize the results."),
                 h3("BART is an R shiny web application for microarray analysis"),
                downloadButton("downloadTestFile","Download a test input file for analysis"),
                downloadButton("downloadTutorial","Download a tutorial for BART"),
		helpText(   a("Click here to visit the BART repository.",     href="https://bitbucket.org/Luisa_amaral/bart", target="_blank")),
                 helpText(   a("Click here to read the BART paper.",     href="https://doi.org/10.1186/s12859-018-2308-x", target="_blank")),
                 h4(   a("Please cite BART if you use it in your publication:",     href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6083570/#", target="_blank")),
                 h4("To use BART with automatic download from GEO:"),
                 h5("1. Enter a GSE Accession ID for a microarray experiment from GEO and press 'Go'"),
                 h5("2. Wait for BART to download the files to begin analysis. When download is done, you will be prompted to visit the 'Sample Grouping' tab."),
                 h5("3. Choose the platform you wish to use if there is more than one available."),
                 h5("4. Browse the phenodata BART has found in the 'Sample Grouping' tab. You can choose to use manual entry if your desired grouping is not displayed by BART. Check which grouping you would like to use for differential expression testing and press 'Submit'." ),
                 h5("5. Wait for BART to perform normalization (if necessary) and differential expression testing."),
                 h5("6. When analysis is complete, you can navigate to any tab to see your results. Some data may take a few seconds to load."),
                 #h4("6. Use the drop-down menu entitled 'View differential expression results' to see the different comparisons"),

                 h3(""),
                 h4("To use BART with your own expression table:"),
                 h5("1. Click the 'Browse' button and select the expression table you wish to use. This table should have a column for IDs and columns with expression values for each sample. A sample expression table is available for download below."),
                 h5("2. Once the table is loaded, you will be prompted to navigate to the 'Sample Grouping' tab and enter a grouping for differential expression via manual entry. Once you have entered a grouping, press 'Submit'."),
                 h5("3. Wait for BART to perform a log2 transformation (if necessary) and differential expression testing."),
                 h5("4. You can now go to any tab and view your results."),
                
                # downloadButton("downloadTestFile","Download a test input file for analysis"),
                # downloadButton("downloadTutorial","Download a tutorial for BART"),
                
                 helpText("Please refresh BART in between analyses (v1.4)")
                
                
        ),
        tabPanel(
          'Sample grouping',
          helpText("Please enter a grouping for differential expression testing and click 'Submit'"),
           rHandsontableOutput("hot"),
           uiOutput("fileGroupsSubmit")
        ),
        tabPanel('Normalized Expression',
                 h4("Click on a row to see a bar graph of the data"),
                 DT::dataTableOutput("exprs"),
                 uiOutput("logmes"),
                 plotlyOutput('x2'),
                 DT::dataTableOutput("file"),
                 helpText("It may take a few seconds to load table"),
                 downloadButton('downloadExprs', 'Download Table')),
        tabPanel('Clustering',
                 uiOutput("heatmap"),
                 downloadButton('downloadHM', 'Download Heatmap')),
        tabPanel('PCA',
                plotly::plotlyOutput("plotPCA", width = "150%", height = "600px")),
        tabPanel('Differential Expression',
                 uiOutput("diffTitle"),
                 textInput("pcutoff", "Enter an adj. P value cutoff", "0.05"),
                 
                 DT::dataTableOutput("diffExprs"),
                 helpText("It may take a few seconds to load table"),
                 downloadButton('downloadDiffExprs', 'Download Table')),
        tabPanel('Volcano Plot',
                #uiOutput("volcano"),
                plotlyOutput("volcano")),
                #downloadButton('downloadVolcano', 'Download Volcano Plot')),
        tabPanel('Pathway Analysis (GAGE)',
                 #uiOutput("diffTitle"),
                 uiOutput("species"),
                 h4("Up regulated KEGG pathways:"),
                 DT::dataTableOutput("KEGGpathwaysUp"),
                 downloadButton('downloadkegg_greater', 'Download Full Results'),
                 h4("Down regulated KEGG pathways:"),
                 DT::dataTableOutput("KEGGpathwaysDown"),
                 downloadButton('downloadkegg_less', 'Download Full Results'))#,
       # tabPanel("Pathway Analysis (WebGestalt)",
      #           uiOutput("species2"),
      #           h4("Significantly Over-Represented KEGG Pathways"),
      #           DT::dataTableOutput("enrich_results"), 
      #           uiOutput("GOSlim"),
      #           downloadButton('downloadWebgestalt', 'Download Full Analysis')
      #  )
      
      )
  )
)))
