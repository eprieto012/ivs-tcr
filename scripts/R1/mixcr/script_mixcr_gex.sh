#!/bin/bash

#SBATCH -p highmem
#SBATCH --job-name=mixcr			              # Job name
#SBATCH --mail-type=END,FAIL          		  # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=endikaprieto@vhio.net   # Where to send mail
#SBATCH --ntasks=1  				                # Run on a single CPU
#SBATCH --cpus-per-task=2
#SBATCH --mem=100gb                    		  # Job memory request
#SBATCH --time=24:00:00               		  # Time limit hrs:min:sec
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.err

# MiXCR license: export MI_LICENSE before sbatch (never write it in the script)
: "${MI_LICENSE:?export MI_LICENSE before sbatch}"

docker run --rm \
  -e MI_LICENSE \
  -v /mnt/petasan_immuno/raw_data/itag/scSeq/Novogene/10x_Novogene_6/X204SC25054403-Z01-F001/01.RawData/ITAG_50_VDJ/:/raw:ro \
  -v /mnt/bioinfnas/immuno/eprieto/tools/mixcr/:/work \
  ghcr.io/milaboratory/mixcr/mixcr:4.7.0-235-develop \
  mixcr analyze 10x-sc-xcr-vdj-gemx-v3 \
    --species hsa \
    --sample-sheet /work/ivs-tcr/R1/AGZ_GEX/10x-sample-sheet.tsv \
    /raw/ITAG_50_VDJ-SCI7T001-SCI5T001_22VV7VLT4_S1_L006_R1_001.fastq.gz \
    /raw/ITAG_50_VDJ-SCI7T001-SCI5T001_22VV7VLT4_S1_L006_R2_001.fastq.gz \
    /work/ivs-tcr/R1/AGZ_GEX/samples/sample_result