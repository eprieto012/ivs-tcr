# Dextramer-guided identification of neoantigen-specific TCRs from in vitro-stimulated T cells

This repository provides a computational workflow for identifying and reconstructing candidate neoantigen-specific T cell receptors (TCRs) from T cells expanded in vitro and stained with peptide–MHC dextramers. The analysis integrates single-cell gene expression, TCR sequences and dextramer counts to infer antigen specificity. Selected TCRs are reconstructed as full-length sequences using stitchr for synthesis and experimental validation.

## Experimental design

The first analysis round (`R1`) comprises four samples from two donors. All samples were stained with both dextramers; the table indicates the neoantigen assigned to each sample.

| Sample | Donor | Neoantigen   |
| ------ | ----- | ------------ |
| S1     | HD11  | KRAS-G12V    |
| S2     | HD11  | KRAS-G12V    |
| S3     | HD05  | PIK3CA-E545K |
| S4     | HD05  | PIK3CA-E545K |

`scripts/common/` contains the analysis pipeline, while `scripts/R1/params.R` contains the dataset-specific parameters. The analysis round is defined by the environment variable `IVS_ROUND` (default: `R1`).

## Contents

- [Workflow](#workflow)
- [Repository layout](#repository-layout)
- [1. Recreate the environment](#1-recreate-the-environment)
- [2. Input data](#2-input-data)
- [3. Running the R Markdown scripts](#3-running-the-r-markdown-scripts)
- [4. Processing, quality control and cell annotation](#4-processing-quality-control-and-cell-annotation)
- [5. Dextramer calling](#5-dextramer-calling)
- [6. Clonotype IDs, tables and figures](#6-clonotype-ids-tables-and-figures)
- [7. TCR assignment and filtering](#7-tcr-assignment-and-filtering)
- [8. Full-length TCR reconstruction (stitchr)](#8-full-length-tcr-reconstruction-stitchr)
- [Results](#results)
- [Reproducibility notes](#reproducibility-notes)
- [Citation](#citation) · [Contact](#contact) · [License](#license)

## Workflow

The analysis is divided into five steps:

1. **Data processing and TCR identification** (Section 2). Cell Ranger processes the sequencing reads to obtain gene expression, dextramer counts and TCR sequences for each cell. TCR sequences are also reconstructed independently using MiXCR. Cell Ranger calls are prioritised, and MiXCR is used to recover missing chains.
2. **QC and cell annotation** (Section 4, `data-load.Rmd`). Ambient RNA is assessed, low-quality cells and doublets are removed, and gene expression is normalised. Cells are classified as CD4 or CD8 T cells and assigned a phenotype using ProjecTILs reference atlases. TCR sequences are filtered to remove potential artefacts following the rules described in Section 7.
3. **Identification of dextramer-positive cells** (Section 5). A sample-specific threshold is applied to classify cells as dextramer-positive or negative.
4. **Clonotype identification and visualisation** (Section 6). Each clonotype is assigned an ID, and its frequency is calculated within each sample and dextramer category. Summary tables and figures are generated.
5. **Full-length TCR reconstruction** (Section 8). Selected TCRs are reconstructed as full-length sequences using stitchr and exported to a synthesis order table. Fourteen TCRs were originally selected for reconstruction in R1; their subsequent review is documented in [Section 7](#7-tcr-assignment-and-filtering).

The computational environment is pinned as follows:

| Layer                                                      | Pinned by                                                                                                                    |
| ---------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------- |
| 350 R packages (CRAN, Bioconductor 3.20, 6 GitHub commits) | `renv-ivs-tcr/renv.lock` (renv 1.3.1, R 4.4.0)                                                                             |
| R 4.4.0 + system libraries                                 | `resources/env-lock/conda_renv.explicit.txt`, the conda environment given by `ENV_REPRO`                                 |
| Python 3.11 for MAGIC (`magic-impute` 3.0.0)             | `resources/env-lock/conda_magic_env.explicit.txt` + `magic_env.pip.txt`, the conda environment given by `MAGIC_PYTHON` |
| scGate marker models                                       | `get_scGateDB(version = "v0.17")`, pinned in `data-load.Rmd`                                                             |
| Cell Ranger 9.0.0, MiXCR 4.7.0-235-develop                 | the image tags and reference packages written in `scripts/R1/cellranger/` and `scripts/R1/mixcr/`                        |

The Conda environment specifications and R package lockfile are included in `resources/env-lock/` and `renv-ivs-tcr/renv.lock`, respectively (Section 1). External software and reference data are described in Sections 2 and 8.

## Repository layout

```
ivs-tcr/
├── scripts/
│   ├── run-rmd.sh                      # SLURM launcher for R analysis (Section 3)
│   ├── interactive-R.sh                # starts R in the project environment (Section 1)
│   ├── common/                         # the pipeline
│   │   ├── setup.R                     # libraries, Python for MAGIC, seeds, palettes, shared functions
│   │   ├── data-load.Rmd               # QC, normalisation, MiXCR merge, TCR rules, CD4/CD8, ProjecTILs (Sections 4, 7)
│   │   ├── dextramers.Rmd              # dextramer thresholds, labels and UMAP (Section 5)
│   │   └── final-pies-and-tables.Rmd   # clonotype IDs, pies, TCR tables and summary figure (Section 6)
│   └── R1/
│       ├── params.R                    # every value specific to this dataset
│       ├── cellranger/                 # 2 cellranger multi runs: with and without gene expression (Section 2)
│       ├── mixcr/                      # MiXCR: clone calling and per-donor IMGT genotyping (Section 2)
│       └── stitchr/                    # full-length TCR reconstruction for synthesis (Section 8)
├── resources/
│   ├── projectils/                     # ProjecTILs reference maps (not tracked, see Section 2)
│   ├── env-lock/                       # conda specifications for the two environments (Section 1)
│   ├── reconstructed-tcrs.md           # review of originally reconstructed TCRs (Section 7)
│   ├── stitchr-constants/              # constant regions and furin-P2A used by stitchr (tracked, Section 8)
│   └── tcr-ids/R1/                     # clonotype IDs (tracked, Section 6)
├── METHODS.md                          # scientific methods (Section 7)
├── renv-ivs-tcr/                       # renv project: renv.lock, .Rprofile, renv/activate.R, renv/settings.json
├── data/                               # Cell Ranger, MiXCR and stitchr inputs (not tracked, see Section 2)
├── results/                            # outputs (created by run-rmd.sh; only R1/plots/ is tracked)
└── logs/                               # SLURM logs (not tracked; created by run-rmd.sh)
```

## 1. Recreate the environment

<details>
<summary>Conda, renv and how to start R (click to expand)</summary>

**System requirements:** Linux x86_64 with SLURM, [miniforge/conda](https://github.com/conda-forge/miniforge), Git, and Docker or Singularity for Cell Ranger and MiXCR (Section 2). The most memory-intensive step (`data-load.Rmd`) used 16 GB of RAM. By default, `run-rmd.sh` requests 100 GB, which exceeded the memory requirements of the R1 analysis.

**Environment setup:** Create the two conda environments using the specification files in `resources/env-lock/` and set `ENV_REPRO` and `MAGIC_PYTHON` to the corresponding paths. The accompanying `.yml` files can be used to recreate the environments on platforms other than `linux-64`.

```bash
cd /path/to/ivs-tcr

# R 4.4.0 and system libraries, and the Python environment for MAGIC
conda create -p ./envs/renv_ivs_tcr --file resources/env-lock/conda_renv.explicit.txt
conda create -p ./envs/magic_env    --file resources/env-lock/conda_magic_env.explicit.txt
./envs/magic_env/bin/pip install -r resources/env-lock/magic_env.pip.txt

export ENV_REPRO="$PWD/envs/renv_ivs_tcr"
export MAGIC_PYTHON="$PWD/envs/magic_env/bin/python"

# Start R inside the renv project and install the exact package versions
./scripts/interactive-R.sh
```

```r
renv::restore()   # installs the 350 packages recorded in renv.lock
renv::status()    # should report: "No issues found"
```

Always start R using `interactive-R.sh`. This script configures the conda R environment, clears existing R library paths, sets the system locale and starts R from `renv-ivs-tcr/`. The `.Rprofile` automatically activates `renv`. All scripts automatically locate the project root, allowing them to be run from any directory.

On the cluster, always request a compute node before running the analysis. Never run these analyses on the login node:

```bash
srun --partition=highmem --nodes=1 --ntasks=1 --cpus-per-task=25 --mem=100G \
     --time=0-8:00:00 --pty /bin/bash -i
scripts/interactive-R.sh
```

</details>

## 2. Input data

| Data                                           | Where                        | Access          |
| ---------------------------------------------- | ---------------------------- | --------------- |
| Single-cell GEX + CSP + VDJ sequencing (FASTQ) | EGA, accession **TBD** | controlled      |
| ProjecTILs human reference maps                | `resources/projectils/`    | public download |

`CD4T_human_ref_v1.rds` and `CD8T_human_ref_v1.rds` must be placed in `resources/projectils/` before running `data-load.Rmd`. They are not downloaded automatically. Get them from the [ProjecTILs reference atlases](https://github.com/carmonalab/ProjecTILs#reference-atlases).

### From FASTQ files to `data/`

Cell Ranger and the two MiXCR stages generate the sequencing-derived inputs in `data/`. These steps must be run separately, as they are not part of `run-rmd.sh`.

**Cell Ranger 9.0.0:** Sequencing reads are processed using `cellranger multi` with the Singularity image `cellranger9.0.0.sif` and the following configuration:

* Gene expression reference: `refdata-gex-GRCh38-2024-A`.
* V(D)J reference: `refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0`.
* OCM barcodes: `OB1`...`OB4`, corresponding to `sample1`...`sample4`.

| Script folder                               | Libraries          | `create-bam` | Destination              |
| ------------------------------------------- | ------------------ | -------------- | ------------------------ |
| `scripts/R1/cellranger/dextramer/`        | GEX + CSP + VDJ    | false          | `data/R1/VHIO/`        |
| `scripts/R1/cellranger/dextramer_no_gex/` | CSP + VDJ (no GEX) | false          | `data/R1/VHIO_no_gex/` |

Each folder contains the launcher (`crsing_multi_9.0.0.sh`), the Cell Ranger configuration (`multiconfig.csv`) and the dextramer reference file (`FeatureRef_Pool1.csv`), which defines the dextramer barcodes. Submit the launcher using `sbatch` from a working directory outside the repository containing `cellranger9.0.0.sif`. The configuration files are read from the repository (defined by `IVS_TCR_DIR`, which defaults to our cluster path), and the results are saved in `./dextramer/` or `./dextramer_no_gex/` within the working directory.

**MiXCR 4.7.0-235-develop** (`ghcr.io/milaboratory/mixcr/mixcr:4.7.0-235-develop`, run through Docker). The licence is read from the environment and is never written in the scripts:

```bash
export MI_LICENSE='...'
```

MiXCR is run in two stages:

**Stage 1 – TCR identification:** `script_mixcr_gex.sh` runs `mixcr analyze 10x-sc-xcr-vdj-gemx-v3` using MiXCR's built-in human reference library. Before running the script, copy the barcode sample sheet generated by `data-load.Rmd` (`results/R1/mixcr/10x-sample-sheet.tsv`) to the MiXCR working directory, next to the `samples/` output folder. Copy the resulting `sample_result.Sample{1,2,3,4}.clones.tsv` files to `data/R1/mixcr/`. These are the only MiXCR clonotype tables used by the analysis pipeline.

**Stage 2 – Donor-specific allele identification:** `script_mixcr_imgt_per_donor.sh` builds a custom IMGT reference library (updated every run), re-aligns the sequences generated in Stage 1 (`samples/sample_result.consensus.4.mic`) and identifies donor-specific TCR alleles (`mixcr findAlleles`) for full-length TCR reconstruction with stitchr (Section 8).

Each donor is genotyped separately:

* HD11: Samples 1-2.
* HD05: Samples 3-4.

Copy the resulting `dominant_alleles_summary.tsv` files to `data/R1/stitchr/<donor>_dominant_alleles_summary.tsv`. These files provide the donor-specific allele information used by stitchr. The clonotype tables generated in this second stage are not used for single-cell clonotype assignment. This stage provides the allele information for stitchr reconstruction (Section 8).

### Input data layout

```
data/R1/
├── VHIO/Sample{1..4}/                 # Cell Ranger run WITH gene expression
│   ├── sample_filtered_feature_bc_matrix/   (barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz)
│   ├── sample_raw_feature_bc_matrix/
│   └── filtered_contig_annotations.csv      # VDJ, in the sample folder (vdj_subdir = "")
├── VHIO_no_gex/Sample{1..4}/sample_raw_feature_bc_matrix/   # CSP-only run; features = the 2 dextramers
├── mixcr/sample_result.Sample{1..4}.clones.tsv              # MiXCR clone tables
├── vdj/all_contig_annotations.csv       # every Cell Ranger contig (Section 7)
└── stitchr/
    ├── input_stitchr_AGZ_suballeles.tsv     # thimble input (28 entries: 14 TCRs, with and without suballeles)
    ├── candidates.txt                       # names kept for the synthesis order
    └── HD11_dominant_alleles_summary.tsv, HD05_dominant_alleles_summary.tsv
```

### Clonotype identifier files

```
resources/tcr-ids/R1/
├── tcr_ids.tsv             # ids of the first analysis (clonotype_id + v/j genes, CDR3s, chains)
└── tcr_ids_corrected.tsv   # frozen ids of the definitions that did not exist then (appended, never renumbered)
```

## 3. Running the R Markdown scripts

Run each `.Rmd` file from the project root using `run-rmd.sh`, with `IVS_ROUND=R1`. The script submits the job to SLURM. Any options specified before the `.Rmd` filename are passed directly to `sbatch`:

```bash
cd /path/to/ivs-tcr
IVS_ROUND=R1 scripts/run-rmd.sh -J r1-load scripts/common/data-load.Rmd
IVS_ROUND=R1 scripts/run-rmd.sh -J r1-dext --mem=50gb scripts/common/dextramers.Rmd
```

Results are saved in `results/R1/` and SLURM job logs in `logs/<name>_<jobid>.log`. Avoid modifying scripts while their jobs are queued or running. To use a different output directory, set `IVS_RESULTS=<folder>`.

### First run from sequencing data

1. Run Cell Ranger and place its outputs in the directories specified in Section 2.
2. Generate `results/R1/mixcr/10x-sample-sheet.tsv` using the relevant steps of `data-load.Rmd`.
3. Run MiXCR Stage 1 and copy the clonotype tables to `data/R1/mixcr/` (Section 2).
4. Run the R analysis below once all required inputs are available. MiXCR Stage 2 is required for donor-specific allele information used in TCR reconstruction (Section 8).

### Full R analysis, in order

The main R analysis requires each preceding step to complete successfully. Use `--dependency=afterok:<jobid>` to submit dependent jobs. The optional CSP-only run generates a separate threshold figure and does not update the main Seurat object.

```bash
# 1. Processing, QC, TCR rules, cell typing                         ~35 min
IVS_ROUND=R1 scripts/run-rmd.sh -J r1-load scripts/common/data-load.Rmd

# 2. Dextramers                                                     ~3 min
IVS_ROUND=R1 scripts/run-rmd.sh -J r1-dext scripts/common/dextramers.Rmd
IVS_ROUND=R1 IVS_CSP_RUN=no_gex scripts/run-rmd.sh -J r1-dext2 scripts/common/dextramers.Rmd   # ~1 min

# 3. Clonotype ids, pies, tables and summary figure (Section 6)     ~1.5 min
IVS_ROUND=R1 scripts/run-rmd.sh -J r1-final scripts/common/final-pies-and-tables.Rmd
```

## 4. Processing, quality control and cell annotation

`scripts/common/data-load.Rmd` processes the Cell Ranger and MiXCR outputs to generate a normalised and annotated Seurat object. The main steps are: *data loading → QC → doublet removal → MiXCR integration → TCR correction → cell filtering → SCTransform normalisation → MAGIC imputation → pdfCluster thresholding → cell annotations → object saving*.

```bash
IVS_ROUND=R1 scripts/run-rmd.sh -J r1-load scripts/common/data-load.Rmd
```

- **Ambient RNA:** Contamination is estimated for each sample using SoupX (`autoEstCont`) and reported (`IC01`), but no correction is applied. The SoupX objects are saved to `seurat/soupX.rds`.
- **TCR identification:** TCR sequences from Cell Ranger (`djvdj::import_vdj`) and MiXCR are combined for each cell, prioritising Cell Ranger calls and using MiXCR to recover missing chains. TCR chains are filtered according to the criteria described in Section 7. In this analysis, all MiXCR cell barcodes were found in the Seurat object (100%).
- **Filtering:** Doublets, cells with more than 20% mitochondrial reads (`percent.mt`), cells without a TCR and cells failing the TCR filters (Section 7) are removed. TCR V/D/J genes, ribosomal genes and genes detected in fewer than five cells are also removed.
- **CD4/CD8 annotation:** Cells are classified using MAGIC-imputed `CD4` and `CD8A` expression, with thresholds defined by pdfCluster. These assignments are combined with scGate predictions according to `celltype_rule`. The imputed matrix is saved to `seurat/magic.rds`.
- **Phenotype annotation:** Cells are mapped onto the ProjecTILs human CD4 and CD8 reference atlases. The assigned phenotype is stored in `functional.cluster`.

**Inputs:** Cell Ranger matrices, V(D)J contigs and MiXCR clonotype tables (`data/R1/`) and ProjecTILs reference atlases (`resources/projectils/`).

**Outputs** (`results/R1/`):

* Seurat and intermediate objects: `seurat/{soupX,magic,<object_main>}.rds`
* Quality control figures: `plots/qc/IC01…IC11` (13 PDFs)
* MiXCR barcode sample sheet: `mixcr/10x-sample-sheet.tsv`. Follow the sequence described in [Section 3](#3-running-the-r-markdown-scripts) to generate the MiXCR barcode sample sheet before running the complete analysis.

## 5. Dextramer calling

`scripts/common/dextramers.Rmd` identifies dextramer-positive and dextramer-negative cells.

```bash
IVS_ROUND=R1 scripts/run-rmd.sh -J r1-dext scripts/common/dextramers.Rmd
IVS_ROUND=R1 IVS_CSP_RUN=no_gex scripts/run-rmd.sh -J r1-dext2 scripts/common/dextramers.Rmd
```

Dextramer counts (CSP) are normalised following [dsb](https://cran.r-project.org/package=dsb). For each sample, two thresholds are defined: a cell threshold on `log10(n.gene)` and a dextramer threshold on `log10(CSP counts)`. Thresholds are automatically estimated using `dextramer_method`, but manual values in `dextramer_thresholds` take priority when provided.

* **Sample-specific dextramer:** cells are classified as positive or negative (`dextramer_label`) using the sum of their dextramer counts.
* **Individual dextramers:** since all samples were stained with both dextramers, binding to each dextramer is also assessed separately (`dext_<name>`). For samples not assigned to that dextramer, the highest threshold of its own samples is used (KRAS-G12V: 2.3942; PIK3CA-E545K: 2.0969).
* **Run without gene expression** (`IVS_CSP_RUN=no_gex`): only automatically estimated dextramer thresholds are used. This run generates a threshold figure and does not modify the Seurat object.

**Inputs:** CSP matrices (`data/R1/<folder>/`) and the annotated Seurat object (`results/R1/seurat/<object_main>`).

**Outputs** (`results/R1/`): threshold and UMAP figures in `plots/dextramers/` (`cell_dextramer_limits.pdf`, `cell_dextramer_limits_no_gex.pdf` and `umap_dextramer.pdf`) and the labelled Seurat object `seurat/<object_dext>`, written by the main run only.

## 6. Clonotype IDs, tables and figures

```bash
IVS_ROUND=R1 scripts/run-rmd.sh -J r1-final scripts/common/final-pies-and-tables.Rmd
```

Clonotypes are defined by their complete TCR chain combination (`v_gene_combi`, `j_gene_combi`, `cdr3_combi`, `chains_combi`). Original clonotype IDs are preserved using `resources/tcr-ids/R1/tcr_ids.tsv`, ensuring consistency with existing stitchr names in previous implementation (e.g., `Sample02_ID0434` = clonotype 434). Newly identified clonotypes during the final analysis received permanent IDs stored in `resources/tcr-ids/R1/tcr_ids_corrected.tsv`. IDs remain unchanged across runs, although the cells assigned to each clonotype may change after TCR correction. Selected TCRs that no longer exist are reported in the log. Clonotypes found exclusively in cells with unknown dextramer status receive no ID.

**Outputs** (`results/R1/`):

- **`frequencies/tcrs_all_samples.tsv`:** Complete clonotype table, including TCR sequences, cell counts, frequencies and ranks, dextramer binding, mean dextramer UMIs, CD4/CD8 lineage, ProjecTILs phenotype, potential cross-sample contamination, removed chains and stitchr reconstruction status. Lineage and phenotype assignments use a 90% consensus criterion.
- **`plots/pies/pies_global_negative_positive_SampleN.pdf`:** Three pie charts per sample showing clonotype frequencies among all, dextramer-negative and dextramer-positive cells. The top 10 clonotypes of each population are highlighted, maintaining consistent numbering and colours across the three pies. Remaining clonotypes are grouped as others.
- **`plots/summary/dextramer_positive_pies_by_rank.pdf`** and `.tsv`: Summary figure and corresponding data table showing the top 10 clonotypes across all cells (top row) and dextramer-positive cells (bottom row, ≥5%). Clonotype colours are consistent between rows, and selected TCRs are labelled with their IDs. An asterisk (*) indicates suspected cross-sample contamination.x

![Summary figure: top clonotypes of each sample among all cells (top row) and among dextramer-positive cells (bottom row)](results/R1/plots/summary/dextramer_positive_pies_by_rank.png)

*Summary figure (`results/R1/plots/summary/dextramer_positive_pies_by_rank.png`). Top row: the 10 most frequent clonotypes of each sample among all cells. Bottom row: the same for the dextramer-positive cells, labelled with the ID of the TCRs selected for reconstruction.*

## 7. TCR assignment and filtering

TCR sequences are reconstructed and filtered in `data-load.Rmd` (sections "mixcr" and "corrected TCR"). The scientific methodology is described in [METHODS.md](METHODS.md). The main computational rules are summarised below.

1. **MiXCR import:** All rows are imported without quotation or comment parsing (`quote = ""`, `comment.char = ""`). Only productive chains from the main MiXCR cell group are retained, excluding `undefined` and `contamination` assignments.
2. **Cell Ranger prioritisation:** TRA and TRB are selected independently. Cell Ranger calls are prioritised when the dominant chain has ≥3 UMIs (`cr_min_umi`); otherwise, MiXCR calls are used.
3. **PCR chimeras:** Additional chains sharing the same V gene but a different CDR3 are considered potential PCR chimeras and removed.
4. **Ambient RNA:** Additional chains with a different V gene are retained only if they have ≥25% of the UMIs of the dominant chain of the same type (`chain_frac`).
5. **Cell filtering:** Cells with multiple TRB chains (potential doublets) or without a paired TRA/TRB are removed. Dual-TRA cells are retained. Clonotype frequencies are therefore calculated among cells with a paired TCR.
6. **Clonotype definition:** Chains are ordered consistently (TRA before TRB, then by V gene, CDR3 and J gene), ensuring that identical chain combinations receive the same clonotype ID.
7. **Cross-sample contamination:** Each chain is assigned a potential sample of origin based on its highest relative frequency across samples. Clonotypes containing chains with different sample origins are flagged with an asterisk, but not automatically removed.

### Review of originally reconstructed TCRs

The clonotypes labelled in the summary figure are 434, 574, 1110, 669 and 1065. Clonotypes 371, 887 and 1343 are retained but are not labelled because of their minimal dextramer binding (<5%). Cells assigned to clonotype 512 were removed as doublets. Clonotypes 482, 596, 435, 526, 530 and 761 were classified as artefacts or potential chimeras and no longer exist as independent clonotypes; their cells were reassigned to 574, 434, 669 or 653.

Clonotype 653 was classified as a technical artefact and excluded from the summary figure (`summary_exclude_ids` in `scripts/R1/params.R`). Its 148 remaining cells are retained in the global clonotype table, flagged `*`. The review of individual TCRs and their corrected assignments is documented in [resources/reconstructed-tcrs.md](resources/reconstructed-tcrs.md).

## 8. Full-length TCR reconstruction (stitchr)

`scripts/R1/stitchr/extract_full_tcr.Rmd` reconstructs the full-length amino acid sequences of selected TCRs for synthesis. This step runs separately from the main SLURM pipeline. The two `bash` chunks must be run manually, and `STITCHR_DIR` must point to a local copy of the [stitchr](https://github.com/JamieHeather/stitchr) repository.

**Inputs** (`data/R1/stitchr/`):

- `input_stitchr_AGZ_suballeles.tsv`: V/J genes and CDR3 sequences of selected TCRs (`selected_tcrs` in `params.R`), provided both with and without donor-specific alleles (e.g., `TRAV19` and `TRAV19*01`).
- `<donor>_dominant_alleles_summary.tsv`: donor-specific alleles identified using `scripts/R1/mixcr/script_mixcr_imgt_per_donor.sh` (Section 2).
- `candidates.txt`: names of the TCRs selected for synthesis.

**Reconstruction steps:**

1. `IMGTgeneDL` downloads the latest version of IMGT reference sequences.
2. `thimble.py` reconstructs the TCR variable regions.
3. The R chunks assemble the final construct using the constant and linker sequences stored in `resources/stitchr-constants/`:
   Vβ + mouse β constant + furin-P2A + Vα + mouse α constant.

**Outputs** (`results/R1/stitchr/`):

- `output_stitchr_suballeles.tsv`: stitchr reconstruction results.
- `full_TCR_sequences_suballeles.tsv`: final Twist synthesis order table.

## Results

Of the generated results, only the figures in `results/R1/plots/` are tracked in Git. The remaining outputs, including the `.tsv` file associated with the summary figure, can be regenerated using the workflows described above once the required inputs are available.

```
results/R1/
├── seurat/               # soupX.rds, magic.rds, <object_main>, <object_dext>
├── mixcr/                # 10x-sample-sheet.tsv (the input of the MiXCR step, Section 2)
├── frequencies/          # tcrs_all_samples.tsv, the global table (Section 6)
├── plots/                # qc/ (Section 4), dextramers/ (Section 5),
│                         # pies/ and summary/ (Section 6)
└── stitchr/              # thimble output and the synthesis order table (Section 8)
```

## Reproducibility notes

* **Random seeds:** R and Python seeds are fixed to `123` in `scripts/common/setup.R` and at each analysis step involving randomness.
* **MAGIC:** Results are not exactly reproducible, even with fixed seeds. Minor differences in clustering and UMAP coordinates may occur between runs. However, dextramer labels and TCR assignments were identical for shared cells in our last full rerun.
* **Parameters:** All dataset-specific settings are documented in `scripts/R1/params.R`. The original values of `ndim`, `cluster_res`, `pdf_markers` and `celltype_rule` are preserved.
* **Dextramer thresholds:** Thresholds were recovered from the original cell annotations. Samples 1 and 3 have a threshold of `0` to reproduce the original classification, in which all cells were positive.
* 
* **scGate:** Reference models are fixed to version `v0.17` directly in the code.
* **IMGT and stitchr:** The IMGT library used for donor genotyping is updated at each run, and stitchr uses a local repository copy. Exact reconstruction across runs requires retaining the corresponding reference versions and stitchr revision.
* **Computational environment:** BLAS and OpenMP thread counts are not restricted. Minor numerical differences may occur across hardware.
* **Licences and API keys:** The MiXCR licence (`MI_LICENSE`) and API keys are read from environment variables and are not stored in the repository.

## Citation

If you use this code, please cite: **TBD** (manuscript in preparation).

## Contact

Questions about the code: Endika Prieto-Fernández (endikaprieto@vhio.net). Data access is requested through EGA (see Section 2).

## License

The code is released under the [MIT License](LICENSE). Data are not covered by it: see Section 2 for their sources.
