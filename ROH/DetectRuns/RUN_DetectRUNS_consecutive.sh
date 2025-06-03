#!/bin/bash
#SBATCH --account EcoGenetics
#SBATCH --partition normal
#SBATCH --mem-per-cpu 32G
#SBATCH --cpus-per-task 10
#SBATCH --time 10:00:00


#### Define variables in the Bash script 
####These will be exported to the DetectrRUNS_script

#Sample variables:
#Directory:  

# #ThLi
# export DIR="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH/Thymelicus_lineola_2022"

# export genotypeFilePath="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH/Thymelicus_lineola_2022/ROH_ready_Thymelicus_lineola_2022.ped"

# export mapFilePath="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH/Thymelicus_lineola_2022/ROH_ready_Thymelicus_lineola_2022.map"

# export OUTPUT_PATH="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH_final_estimates"

#Pieris_napi

export DIR="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH/Pieris_napi_2022"

export genotypeFilePath="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH/Pieris_napi_2022/ROH_ready_Pieris_napi_2022.ped"

export mapFilePath="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH/Pieris_napi_2022/ROH_ready_Pieris_napi_2022.map"

export OUTPUT_PATH="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH_final_estimates"

# Call the R script
Rscript DetectRUNS_consecutive_script.R