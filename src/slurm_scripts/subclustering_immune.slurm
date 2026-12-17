#!/bin/bash

#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -o subclustering_immune.out
#SBATCH -e subclustering_immune.err
#SBATCH -p standard
#SBATCH -A lukenslab
#SBATCH --mem=100GB

module load gcc/11.4.0
module load openmpi/4.1.4
module load R/4.5.0

Rscript src/collaborations/lukenslab/ruonan_duan_scrna/immune_cell_split/immune_cell_subclustering.R
