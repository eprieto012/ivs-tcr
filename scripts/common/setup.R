# --- Python ---
library(reticulate)
# Python with magic-impute: the conda environment of resources/env-lock/ (see README, section 1).
use_python(Sys.getenv("MAGIC_PYTHON", file.path(project_dir, "envs", "magic_env", "bin", "python")), required = TRUE)
py_config()
stopifnot(py_module_available("magic"))
# --- Libraries ---
library(data.table)
library(djvdj)
library(dplyr)
library(ggalluvial)
library(ggplot2)
library(grid)
library(gridExtra)
library(ggridges)
library(patchwork)
library(pdfCluster)
library(ProjecTILs)
library(purrr)
library(RColorBrewer)
library(scGate)
reticulate::import("magic")
library(Rmagic)
library(readr)
library(scDblFinder)
library(Seurat)
library(SoupX)
library(stringr)
library(tibble)
library(tidyr)
library(viridis)
# Shared setup: libraries, Python for MAGIC, seeds, plotting style and functions.
# The values specific to the dataset live in scripts/<round>/params.R.

# --- Parallelisation: sctransform/scGate/ProjecTILs ship the count matrix to the workers, which exceeds
# the 500 MB default of future and aborts the run on these objects. ---
options(future.globals.maxSize = 16 * 1024^3)

# --- Set seed for R and python ---
set.seed(123)
py_run_string("
import numpy as np
import random
np.random.seed(123)
random.seed(123)
")
# --- Plotting style ---
# --- Palettes ---
phenotype_colors <- c(
  "CD8.NaiveLike" = "gray70", "CD4.NaiveLike" = "gray90", "CD8.MAIT" = "#ADFF2F", "CD8.CM" = "#f4c40f",
  "CD8.EM" = "#FF69B4", "CD8.TEMRA" = "#8A2BE2", "CD8.TEX" = "black", "CD8.TPEX" = "#fe9b60",
  "CD4.CTL_EOMES" = "#32CD32", "CD4.CTL_Exh" = "#4A4999", "CD4.CTL_GNLY" = "#7FFFD4", "CD4.Tfh" = "#1E90FF",
  "CD4.Th17" = "#556B2F", "CD4.Treg" = "#d8443c", "NA" = "white"
)

theme_ic <- theme_bw(base_size = 11) +
  theme(
    aspect.ratio = 0.5,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "plain"),
    plot.title = element_text(hjust = 0),
    axis.title = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    legend.title = element_text(color = "black"),
    legend.text = element_text(color = "black")
  )
# --- Functions ---
# Same as Trex::quietTCRgenes() for a gene vector (Trex 0.99.11): drops TCR V/D/J genes. Trex is not attached
# because loading it needs keras/tensorflow in Python, which is not installed.
quietTCRgenes <- function(genes) genes[!grepl("^TR[ABDG][VDJ]", genes)]
quietRibogenes <- function(genes) {
  intersect(genes, na.omit(scGate::genes.blacklist.default$Hs$Ribo))
}