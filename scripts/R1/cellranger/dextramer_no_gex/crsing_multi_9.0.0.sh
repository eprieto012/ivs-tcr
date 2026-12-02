#!/bin/bash

#SBATCH -p highmem
#SBATCH --job-name=dextramer_no_gex	     # Job name
#SBATCH --mail-type=END,FAIL          	     # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=endikaprieto@vhio.net    # Where to send mail
#SBATCH --ntasks=1  				     # Run on a single CPU
#SBATCH --cpus-per-task=16
#SBATCH --mem=450gb                    	     # Job memory request
#SBATCH --time=24:00:00               		# Time limit hrs:min:sec
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.err
#SBATCH --no-requeue

## command variables

# Run from a working folder OUTSIDE the repository that holds cellranger9.0.0.sif; the output goes to
# ./dextramer_no_gex/ there, and outs/per_sample_outs/ is then copied into data/R1/ (see README, section 2).
# FeatureRef_Pool1.csv and multiconfig.csv are read from this script's folder in the repository.
id="dextramer_no_gex"
projdir="${IVS_TCR_DIR:-/mnt/bioinfnas/immuno/eprieto/analyses/ivs-tcr}/scripts/R1/cellranger/dextramer_no_gex"

singdir="/agrosmulti/"
referencedir="/mnt/petasan_general_bioinformatics_R/refs/sc10xgen/"
refsing="/refsing/"
transcriptome="refdata-gex-GRCh38-2024-A"
vdjref="refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0"
wdir="/currentdir/"
config="/agrosmulti/multiconfig.csv"           # projdir is mounted as /agrosmulti

## main command

cmd="singularity run -H $PWD:$wdir -B $referencedir:$refsing -B $projdir/:$singdir -B /mnt/petasan_immuno/raw_data/itag/scSeq/Novogene/10x_Novogene_6/X204SC25054403-Z01-F001:/rawdata cellranger9.0.0.sif \
     cellranger multi --id=$id \
     --csv=$config"
$cmd