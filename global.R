#
# BART - Bioinformatics Array Research Tool
#
# global.R is run once when the app starts, before ui.R and server.R.
# It loads every package the app needs and sets app-wide options.
#
# Packages are NOT installed here. Run install.R once (as a user who can
# write to the R library) before starting the app:
#
#   Rscript install.R
#
# Targets R >= 4.6.0 with the matching Bioconductor release (3.23 or 3.24).
#

if (getRversion() < "4.6.0") {
  warning("BART is set up for R 4.6.0 or later; you are running R ",
          getRversion(), ".", call. = FALSE)
}

# Packages attached with library(). Order matters: later packages mask
# earlier ones (DT's renderDataTable over shiny's, plotly's layout over
# graphics::layout).
bart_packages <- c(
  "shiny",
  "DT",
  "GEOquery",      # also attaches Biobase (pData, exprs, sampleNames, ...)
  "oligo",
  "limma",
  "rhandsontable",
  "gplots",        # heatmap.2
  "ggplot2",
  "plotly",
  "gage",
  "gageData"
)

# Packages used only through pkg::fun(), so they are checked but not attached.
bart_namespaces <- c(
  "affy",          # ReadAffy / rma for 3' IVT arrays (replaces simpleaffy)
  "AnnotationDbi", # mapIds
  "oligoClasses",  # list.celfiles (installed with oligo)
  "htmlwidgets",   # saveWidget
  "R.utils"        # gunzip
)

missing_packages <- c(bart_packages, bart_namespaces)[
  !vapply(c(bart_packages, bart_namespaces), requireNamespace,
          logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("BART is missing these R packages: ",
       paste(missing_packages, collapse = ", "),
       ". Run install.R to install them.", call. = FALSE)
}

for (pkg in bart_packages) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}
rm(pkg, missing_packages)

# WebGestaltR is optional: the WebGestalt tab is switched off in ui.R and
# the package may not be available for every R release.
has_webgestalt <- requireNamespace("WebGestaltR", quietly = TRUE)

# Allow uploads of up to 100 MB (expression tables, CEL archives).
options(shiny.maxRequestSize = 100 * 1024^2)
