#!/bin/bash
#SBATCH -p short
#SBATCH --job-name=ivs-tcr_rmd
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=endikaprieto@vhio.net
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=25
#SBATCH --mem=100gb
#SBATCH --time=10:00:00
#SBATCH --output=logs/%x_%j.log

# Runs all chunks of an .Rmd (except eval=FALSE ones; bash chunks are not run) in the project environment.
# Usage (from the project root, ivs-tcr/). Run it directly: it creates logs/ and results/ and submits itself
# with sbatch (any option before the .Rmd is passed to sbatch).
#
# The scripts of scripts/common/ are shared: the round is chosen with IVS_ROUND (R1 here) and every value
# specific to the dataset comes from scripts/<round>/params.R.
#
# Results in results/<round>/ (seurat/, mixcr/, plots/, frequencies/). In order:
# IVS_ROUND=R1 scripts/run-rmd.sh -J r1-load  scripts/common/data-load.Rmd
# IVS_ROUND=R1 scripts/run-rmd.sh -J r1-dext  scripts/common/dextramers.Rmd
# IVS_ROUND=R1 IVS_CSP_RUN=no_gex scripts/run-rmd.sh -J r1-dext2 scripts/common/dextramers.Rmd
# IVS_ROUND=R1 scripts/run-rmd.sh -J r1-final scripts/common/final-pies-and-tables.Rmd
#
# Results go to results/; IVS_RESULTS=<folder> writes them elsewhere (<folder>/<round>/).
# (sbatch -J <name> scripts/run-rmd.sh <file>.Rmd also works, but only if logs/ already exists)

set -euo pipefail

REPO="${SLURM_SUBMIT_DIR:-$PWD}"
if [[ ! -x "$REPO/scripts/interactive-R.sh" ]]; then
  echo "Submit from the project root (ivs-tcr/): $REPO" >&2
  exit 1
fi

# Submission mode (outside a Slurm job): Slurm opens --output before the job starts and
# does not create its directory, so logs/ must exist before calling sbatch
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
  if [[ $# -lt 1 || ! -f "${!#}" ]]; then
    echo "Usage: scripts/run-rmd.sh [-J <name>] scripts/<analysis>/<file>.Rmd" >&2
    exit 1
  fi
  mkdir -p "$REPO/logs" "$REPO/${IVS_RESULTS:-results}"
  exec sbatch --export=ALL "${@:1:$#-1}" "$0" "${!#}"
fi

if [[ $# -ne 1 || ! -f "$1" ]]; then
  echo "Usage: scripts/run-rmd.sh [-J <name>] scripts/<analysis>/<file>.Rmd" >&2
  exit 1
fi
mkdir -p "$REPO/${IVS_RESULTS:-results}"
RMD="$(realpath "$1")"

exec "$REPO/scripts/interactive-R.sh" --no-save --no-restore -s -e "
  code <- tempfile(fileext = '.R')
  invisible(knitr::purl('$RMD', output = code, quiet = TRUE, documentation = 0))
  options(device = function(...) grDevices::pdf(file = NULL, width = 24, height = 12), warn = 1)
  source(code, echo = TRUE, max.deparse.length = Inf)
"