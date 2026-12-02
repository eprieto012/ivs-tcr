# Parameters of round 1 (R1) for the shared scripts in scripts/common/.
# Sourced by every module: the code is generic, only these values are specific to the dataset.

round_id <- "R1"

# --- data layout (data/R1/) ---
gex_folder    <- "VHIO"          # Cell Ranger multi with gene expression
vdj_subdir    <- ""              # filtered_contig_annotations.csv sits in the sample folder
sample_dirs   <- c("Sample1", "Sample2", "Sample3", "Sample4")
sample_tags   <- c("Sample1", "Sample2", "Sample3", "Sample4")

# --- objects written to results/R1/seurat/ ---
object_main   <- "SCT_vhio_mixcr.rds"             # data-load.Rmd output
object_dext   <- "SCT_vhio_mixcr_dextramer.rds"   # dextramer module output

# --- TCR chains (data-load.Rmd, "corrected TCR") ---
vdj_contigs <- "vdj/all_contig_annotations.csv"   # data/R1/: copy of outs/multi/vdj_t/all_contig_annotations.csv
cr_min_umi  <- 3      # Cell Ranger is used for a chain type when its main chain has >= 3 UMIs (else MiXCR)
chain_frac  <- 0.25   # a 2nd chain (other V gene) is kept with >= 25% of the UMIs of the main one; 2 TRB = doublet

# --- analysis ---
ndim          <- 10     # PCs used for tSNE/UMAP/clustering (elbow plot)
cluster_res   <- 1.2    # FindClusters resolution
pdf_markers   <- c("CD4_mag", "CD8A_mag")   # markers thresholded with pdfCluster
celltype_rule <- "consensus"   # "consensus": pdfCluster and scGate must agree
                               # "magic_first": MAGIC decides, scGate resolves the unknowns
low_quality   <- quote(logreads < 8 & percent.rpa < 20 & percent.mt > 15)   # cells excluded from the CD4/CD8 call

# --- dextramers ---
dextramer_labels <- list(
  "KRAS-G12V"     = c("Sample1", "Sample2"),
  "PIK3CA-E545K"  = c("Sample3", "Sample4")
)

# --- summary figure (final-pies-and-tables.Rmd -> results/R1/plots/summary/) ---
# Title of each dextramer-positive pie: sample, dextramer peptide and HLA restriction. The panels follow
# this order and the names are the sample tags: in the figure our Sample2 (9mer; IDs 434/435/371/887) is
# shown first as "Sample #1" and our Sample1 (10mer; IDs 574/1110/...) second as "Sample #2".
# validated TCRs not pointed at in the summary figure (their line and ID are left out; they stay in the tables)
summary_hide_ids <- c("371", "887", "1343")
# clonotypes left out of the summary figure altogether (their cells are removed from its pies; they stay in the tables).
# 653 (TRA of 574 + TRB of 669) is an artefact: cells of clone 669 whose TRA is a PCR chimera with the TRA of
# 574 (same TRAV19); see README section 7 / METHODS.md.
summary_exclude_ids <- c("653")
summary_titles <- c(
  Sample2 = "Sample #1\nKRASp.G12V_9mer\nHLA-A*11:01",
  Sample1 = "Sample #2\nKRASp.G12V_10mer\nHLA-A*11:01",
  Sample3 = "Sample #3\nPIK3CAp.E545K_11mer\nHLA-A*11:01",
  Sample4 = "Sample #4\nPIK3CAp.E545K_11mer\nHLA-A*11:01"
)

# --- Dextramer module: Cell Ranger runs to process (IVS_CSP_RUN picks one; "main" by default) --------
csp_runs <- list(
  main   = list(folder = "VHIO",        plots = "dextramers", suffix = "",        umap = TRUE,  save_object = TRUE,  gex = TRUE),
  no_gex = list(folder = "VHIO_no_gex", plots = "dextramers", suffix = "_no_gex", umap = FALSE, save_object = FALSE, gex = FALSE, manual_thresholds = FALSE)
)

# Feature (Antibody Capture) of each dextramer in the Cell Ranger matrices. Every sample was stained with
# both, so dextramers.Rmd also calls each dextramer on the samples that are not its own (dext_<name>).
dextramer_features <- c("KRAS-G12V" = "KRAS_G12V", "PIK3CA-E545K" = "PIK3CA_E545K")

# Method that proposes the threshold from the data ("pdfcluster" | "density_valley").
dextramer_method <- "pdfcluster"

# --- Dextramer thresholds on log10(CSP counts), one per sample -------------------------------------
# Recovered from the labels stored in the original object (a one-off script, not kept): the value sits
# between the highest negative and the lowest positive cell, so the midpoint reproduces that call.
# In samples 1 and 3 every cell was positive (no negative cell to bracket the value), so 0 reproduces that
# call; set them to NA to use the threshold proposed from the data instead.
dextramer_thresholds <- c(Sample1 = 0, Sample2 = 2.3942, Sample3 = 0, Sample4 = 2.0969)

# --- TCRs selected for reconstruction with stitchr -------------------------------------------------
# Each TCR is its ORIGINAL clonotype_id (resources/tcr-ids/R1/tcr_ids.tsv, the ids of the first analysis;
# final-pies-and-tables.Rmd gives every clonotype that id). The stitchr name carries the same number
# (Sample02_ID0434 = clonotype 434). group: sample it was selected from (S01 = Sample1; lines of the summary figure). stitchr_name: entry in
# data/R1/stitchr/input_stitchr_AGZ_suballeles.tsv (NA = selected but never reconstructed).
# The order within a sample breaks ties in the summary figure (equal number of dextramer+ cells).
selected_tcrs <- read.delim(text = '
group	clonotype_id	stitchr_name
S01	574	Sample01_ID0574
S01	1110	Sample01_ID1110
S01	512	Sample01_ID0512A; Sample01_ID0512B
S01	482	Sample01_ID0482
S01	596	Sample01_ID0596_and_03_04_ID0653
S02	434	Sample02_ID0434
S02	435	Sample02_ID0435
S02	371	Sample02_ID0371
S02	887	Sample02_ID0887
S03	669	Sample03_04_ID0669
S03	653	Sample01_ID0596_and_03_04_ID0653
S03	526	NA
S03	530	NA
S03	761	Sample03_ID0761
S04	1343	Sample04_ID1343
S04	1065	Sample04_ID1065
S04	1075	NA
', sep = "\t", colClasses = "character", na.strings = "NA", check.names = FALSE)

# Clonotype definition of every selected TCR, from the original ids.
tcr_ids <- read.delim(file.path(project_dir, "resources", "tcr-ids", round_id, "tcr_ids.tsv"),
                      colClasses = "character", check.names = FALSE)
selected_tcrs <- cbind(selected_tcrs,
                       tcr_ids[match(selected_tcrs$clonotype_id, tcr_ids$clonotype_id), -1])
stopifnot(!anyNA(selected_tcrs$cdr3_combi))
