#!/bin/bash
#SBATCH --account EcoGenetics
#SBATCH --partition normal
#SBATCH --mem-per-cpu 32G
#SBATCH --cpus-per-task 10
#SBATCH --time 10:00:00

#bgzip -c /faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/Thymelicus_lineola_2022/filtered_Thymelicus_lineola_2022.recode.vcf > /faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/Thymelicus_lineola_2022/filtered_Thymelicus_lineola_2022.recode.vcf.gz

#bcftools  index /faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/Thymelicus_lineola_2022/filtered_Thymelicus_lineola_2022.recode.vcf.gz  --threads 10
# bcftools index -f /faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/Thymelicus_lineola_2022/filtered_Thymelicus_lineola_2022.recode.vcf.gz
# tabix -p vcf /faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/Thymelicus_lineola_2022/filtered_Thymelicus_lineola_2022.recode.vcf.gz

bcftools roh -G 30 --rec-rate 7.37 --estimate-AF /faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/Thymelicus_lineola_2022/filtered_Thymelicus_lineola_2022.recode.vcf -o ThLi_ROH_trial_bcftools

bcftools roh -G 30 --rec-rate 7.37 --estimate-AF /faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/Thymelicus_lineola_2022/filtered_Thymelicus_lineola_2022.recode.vcf.gz -o ThLi_ROH_trial_bcftools