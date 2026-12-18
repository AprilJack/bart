#
# Install every package BART needs, for R 4.6.x and its Bioconductor release.
#
# Run once, as a user who can write to the R library:
#
#   Rscript install.R
#
# BiocManager picks the Bioconductor release that matches your R version
# (3.23 or 3.24 for R 4.6; tested with R 4.6.0 and Bioconductor 3.24).
#

if (getRversion() < "4.6.0") {
  stop("BART is set up for R 4.6.0 or later; this is R ", getRversion(), ".")
}

options(repos = c(CRAN = "https://cloud.r-project.org"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

cran_packages <- c(
  "shiny",
  "DT",
  "rhandsontable",
  "gplots",
  "ggplot2",
  "plotly",
  "htmlwidgets",
  "R.utils"
)

bioc_packages <- c(
  "GEOquery",
  "oligo",
  "affy",
  "limma",
  "gage",
  "gageData",
  "AnnotationDbi",
  # gene symbol -> Entrez ID mapping for GAGE pathway analysis
  "org.Hs.eg.db",
  "org.Mm.eg.db",
  "org.Rn.eg.db",
  "org.Sc.sgd.db"
)

BiocManager::install(c(cran_packages, bioc_packages),
                     update = FALSE, ask = FALSE)

# Optional: WebGestalt pathway analysis (its tab is currently switched off
# in ui.R). Not required for the app to start.
if (!requireNamespace("WebGestaltR", quietly = TRUE)) {
  tryCatch(install.packages("WebGestaltR"),
           error = function(e) message("WebGestaltR not installed: ",
                                       conditionMessage(e)))
}

# Array design packages (e.g. pd.hugene.1.0.st.v1 for oligo, hgu133plus2cdf
# for affy) depend on the GEO series being analysed. oligo tries to install
# a missing pd.* package itself, which only works if the app's R process can
# write to the library; otherwise install the ones you need here, e.g.
# BiocManager::install(c("pd.hugene.1.0.st.v1", "hgu133plus2cdf"))

BiocManager::valid()
