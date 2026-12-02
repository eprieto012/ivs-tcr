#!/usr/bin/env bash
# Start R with the project environment: conda R + renv library (renv-ivs-tcr/).
# Usage (not on the front end; get a compute node first):
#   srun --partition=highmem --nodes=1 --ntasks=1 --cpus-per-task=25 --mem=100G \
#        --time=0-8:00:00 --pty /bin/bash -i
#   scripts/interactive-R.sh
# R starts in renv-ivs-tcr/, so project paths are "../setup", "../results", ...

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)" || exit 1
# conda environment with R and the system libraries (see README, section 1)
ENV_REPRO="${ENV_REPRO:-$REPO/envs/renv_ivs_tcr}"
PROJECT="$REPO/renv-ivs-tcr"

export PATH="$ENV_REPRO/bin:$PATH"
export PKG_CONFIG_LIBDIR="$ENV_REPRO/lib/pkgconfig:$ENV_REPRO/share/pkgconfig"
export PKG_CONFIG_PATH="$PKG_CONFIG_LIBDIR"
# en_US.UTF-8 is not installed on the nodes; R already fell back to "C"
export LC_ALL=C.UTF-8

# renv-ivs-tcr/.Rprofile activates renv; R_LIBS* unset so only the renv library is used.
cd "$PROJECT"
exec env -u R_LIBS -u R_LIBS_SITE -u R_LIBS_USER "$ENV_REPRO/bin/R" "$@"