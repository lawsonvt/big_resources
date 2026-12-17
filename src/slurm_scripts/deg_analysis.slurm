#!/bin/bash

#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -o deg_analysis.out
#SBATCH -e deg_analysis.err
#SBATCH -p standard
#SBATCH -A lukenslab
#SBATCH --mem=100GB

module load gcc/11.4.0
module load openmpi/4.1.4
module load R/4.5.0

Rscript src/collaborations/gaultierlab/shreyas_gujar/deg_analysis.marker_cells.no_mt.R
