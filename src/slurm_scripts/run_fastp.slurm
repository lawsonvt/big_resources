#!/bin/bash

#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -o run_fastp.out
#SBATCH -e run_fastp.err
#SBATCH -p standard
#SBATCH -A sheybani-lab
#SBATCH --mem=100GB

module load gcc/11.4.0
module load openmpi/4.1.4
module load R/4.5.0

Rscript src/collaborations/sheybani_lab/stef_maslova_bulkrna/run_fastp.R
