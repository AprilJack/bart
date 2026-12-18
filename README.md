# BART – Bioinformatics Array Research Tool

BART is an R Shiny web application for analysing microarray experiments.
Give it a GEO series accession (GSE) or your own expression table, and it will:

- download the series from GEO and suggest sample groupings from the GEO sample annotations
- normalize the raw CEL files with RMA, using `affy` for 3' arrays and `oligo` for gene/exon ST arrays,
  or use the expression table published on GEO
- show clustering (heatmap) and PCA plots, so you can check how well replicates group together
- run differential expression for every pair of groups with `limma`, with optional batch correction
- draw interactive volcano plots
- run KEGG pathway analysis with GAGE (human, mouse, rat and yeast)

All tables and plots can be downloaded.

Paper: <https://doi.org/10.1186/s12859-018-2308-x> – please cite BART if you use it in a publication.

## Installation

BART needs **R 4.6.0 or later**. It has been tested with R 4.6.0 and Bioconductor 3.24.

Install the R packages once, as a user who can write to the R library:

```bash
Rscript install.R
```

`install.R` installs the CRAN and Bioconductor packages BART uses. These include `org.*.eg.db` for gene ID
mapping and, optionally, `WebGestaltR`. At the end it runs `BiocManager::valid()` to check the installation.

**Array design packages.** Each array platform needs its own design package, for example
`pd.hugene.1.0.st.v1` for `oligo` or `hgu133plus2cdf` for `affy`. `oligo` tries to download a missing one
the first time it sees that platform, but only if the app's R process can reach Bioconductor and write to
the R library. On a locked-down server, install the ones you need in advance:

```r
BiocManager::install(c("pd.hugene.1.0.st.v1", "hgu133plus2cdf"))
```

## Running BART

From the repository folder:

```bash
Rscript -e 'shiny::runApp(".", launch.browser = TRUE)'
```

On Shiny Server, copy the repository folder into the site directory.

Each browser session works in its own temporary folder, so several people can use the same server at once.
The folder is deleted when the session ends. Refresh the page between analyses.

## Walkthrough: analysing a GEO series

This example uses the GEO series **GSE20986** (endothelial cells from iris, retina, choroid and umbilical vein).

1. **Download.** Type the accession (`GSE20986`) in the side panel and press **Go**. Downloading and parsing
   can take a few minutes. When it's done, a notification asks you to open the **Sample grouping** tab.
2. **Platform.** If the series covers more than one array platform, choose one in the **Platform** menu.
3. **Grouping.** The **Sample grouping** tab shows the characteristics BART found for each sample. In the side
   panel, under **Group based on**, tick the column (or columns) that define your groups. If none of them
   fits, type your own grouping into the **manual entry** column and tick *manual entry*.
   For differential expression you need **at least two groups**, each with **at least two replicates**.
   BART rejects a grouping that doesn't meet this and asks for another.
4. **Starting material.** Choose **CEL files (if available)** or **Expression table**.
   - With CEL files, BART downloads the raw data and normalizes it with RMA.
   - If the CEL files are missing or can't be read, BART says so and uses GEO's expression table instead.
   - When it uses an expression table, BART applies a log2 transformation if the values don't look
     log-transformed already.
5. Press **Submit**. A grey notification appears when the analysis is finished.

### Batch effect correction

Only use batch correction if you know which samples belong to which batch. A good approach is to run
the analysis once without it, look at the PCA plot and heatmap, and rerun with correction if you see a batch
effect.

To correct for batches:

- type each sample's batch into the **batch effect** column;
- tick *batch effect* under **Group based on**, together with your grouping column(s).

The batches must differ from the groups being compared, and there must be more than one batch. If you don't
want batch correction, leave the column alone and leave its box unticked.

## Viewing the results

When the analysis is finished you can open any tab.

| Tab | What it shows |
| --- | --- |
| **Normalized Expression** | The normalized expression table. Search for a gene or probe ID and click a row to see a bar chart of that gene in every sample. |
| **Clustering** | Hierarchical clustering heatmap of the 1,000 most highly expressed genes (row-scaled, correlation distance, Ward linkage). |
| **PCA** | The first two principal components of the 1,000 most highly expressed genes, coloured by group. |
| **Differential Expression** | The limma results for the selected comparison, filtered by the adjusted p-value cutoff you enter (default 0.05). |
| **Volcano Plot** | Interactive volcano plot for the selected comparison. Genes with adjusted p < 0.05 and abs(log fold change) > 1 are shown in red. |
| **Pathway Analysis (GAGE)** | KEGG pathways enriched among up- and down-regulated genes, based on the fold changes of all genes. |

BART tests every pair of groups. Use **View differential expression results** in the side panel to switch
comparison; the **Differential Expression**, **Volcano Plot** and **Pathway Analysis** tabs follow that choice.

## Using your own expression table

Instead of a GEO accession, you can upload a **tab-separated** table:

- the first row holds the sample names;
- the first column holds gene names or probe IDs, and every value in it must be unique;
- every other cell holds an expression value for that gene in that sample (normalized or not).

To see the expected format, use **Download a test input file** on the Description tab (the same file as
`normalized_expression.txt` in this repository).

After uploading:

1. Open the **Sample grouping** tab.
2. Type each sample's group in **Enter grouping**, and its batch in **Batches** if you need batch correction.
3. Press **Submit**.

BART log2-transforms the data if needed, then runs the same analysis as for GEO data.
Pathway analysis is not available for uploaded tables.

## Test data

| File | Use |
| --- | --- |
| `normalized_expression.txt` | Normalized expression table for GSE20986 (12 samples). Upload it and group the samples as *vascular* and *HUVEC*, as in their column names, to try the upload path end to end. |
| `GSM6912657/` | A single Clariom D human CEL file, with the `.chp` file from Affymetrix's own processing. The app can't analyse it on its own: CEL files only come in through a GEO download, and one sample isn't enough for differential expression. It's useful for checking that `oligo` RMA normalization works on your installation (this needs the `pd.clariom.d.human` package). |
| `BART_Tutorial.pdf` | The original illustrated tutorial, which can also be downloaded from inside the app. Some screenshots show an older version (for example, the WebGestalt tab). |

## Notes

- **WebGestalt.** WebGestalt over-representation analysis is still in the code, but its tab is turned off in
  `ui.R`. If `WebGestaltR` isn't installed, BART runs without it.
- **Files.** `global.R` loads packages and sets options, `ui.R` defines the interface, `server.R` holds the
  analysis logic, and `install.R` installs the dependencies.
