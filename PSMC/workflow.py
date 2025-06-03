from gwf import Workflow, AnonymousTarget
import os
import subprocess
from template import *


gwf = Workflow(defaults={'account': 'EcoGenetics'})


#############################
##### set general variables#
#############################

############
#p parameter 

#p='4+25*2+4+6' #defult 
#p='2+2+25*2+4+6' #, but split the first time window into two windows
p='1+1+1+1+25*2+4+6' # the first time window split into four 

#######################
#species information 

species = 'Gonepteryx_rhamni'
spp_abbreviation = 'GoRh'

# species = 'Pieris_napi'  
# spp_abbreviation = 'PiNa'

year = '2022'

#ThLi reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/call_vcf_scripts/Callling_v2/v2_EG_ThyLin_01052024_genomic.fna'
#LyVi Lycaena_virgaureae
#GoRh Gonepteryx_rhamni/EG_GonRha_22032024_genomic.fna'
#AgUr Aglais_urticae
#MaJu /Maniola_jurtina
#PiNa Pieris_napi

#Reference genome REPLACE PR SPP !!!!! 
#GoRh 
reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/EG_GonRha_22032024_genomic.fna'
#AgUr reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/GCA_905147175.2_ilAglUrti1.2_genomic.fna'
#MaJu reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/GCF_905333055.1_ilManJurt1.1_genomic.fna'
#PiNa reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/GCF_905475465.1_ilPieNapi1.2_genomic.fna'
#ThLi reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/EG_ThyLin_01052024_genomic.fna'

#LyVi reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/EG_LycVir_01052024_genomic_haplotype1.fna'


#############################
##### Create general variables#
#############################

bam_path = '/faststorage/project/EcoGenetics/general_workflow_outputs/museomics/alignments/{spp}/{y}'.format(spp=species, y=year)



# ######Create a list with bam_paths          ------- OBS the nameing! some are called _filtered some are called .filtered
# # Initialize an empty list to store the paths to all bam files  
bam_list = []

# Iterate over the directory tree
for root, dirs, files in os.walk(bam_path):
    # Check each file in the current directory
    for file in files:
        # Check if the file ends with *_2022.filtered.bam
        if file.endswith('_2022.filtered.bam'):
            # Append the absolute path of the file to the list
            bam_list.append(os.path.join(root, file))


# #Stort the bam list by the ID

sorted_bam_list =  sorted(bam_list, key=lambda x: x[-22:])

###################
####Directories !! 
####################

#Results dir
Results_PATH='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/PSMC/{spp}/50_binsize_{p}/'.format(spp=species, y=year,p=p[0])
# Check if the directory exists, and create it if not
os.makedirs(Results_PATH, exist_ok=True)
print(f"Directory '{Results_PATH}' created or already exists.")

#Temp dir
TEMP_PATH='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/PSMC/TEMPS/{spp}/{y}/'.format(spp=species, y=year)
# Check if the directory exists, and create it if not
os.makedirs(TEMP_PATH, exist_ok=True)
print(f"Directory '{TEMP_PATH}' created or already exists.")



####################################################################################################################################
#Running PSMC on all sampels
####################################################################################################################################


#OnLy one job ! 
for bam in sorted_bam_list: 
    job1 = gwf.target_from_template(
        name='PSMC' + os.path.basename(os.path.dirname(bam)),
        template=Run_PSMC(
            TEMP_PATH=TEMP_PATH, 
            samplename=os.path.basename(os.path.dirname(bam)),
            ref_genome_fasta=reference_genome, 
            bam=bam, 
            Results_PATH=Results_PATH,
            p=p

            )
        )