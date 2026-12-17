#!/bin/bash

#SBATCH --time=16:00:00
#SBATCH --partition=cpu
#SBATCH --qos=normal
#SBATCH --job-name=simulation
#SBATCH --mem=40000




Rscript 1_try_IMRP_IMRP_updated.R
