from gwf import Workflow, AnonymousTarget
import os
import subprocess
from templates import *


gwf = Workflow(defaults={'account': 'EcoGenetics'})


#############################
##### set general variables#
#############################

species = 'Maniola_jurtina'

# species = 'Thymelicus_lineola'

# species = 'Gonepteryx_rhamni'

# species = 'Pieris_napi'

# species = 'Aglais_urticae'     

# species = 'Coenonympha_tullia'

# species = 'Lycaena_virgaureae'


########################################
##Create variables baded on species name#
##########################################

DIR='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/3part/final_peds_maps/ROH/{spp}_2022'.format(spp=species)

genotypeFilePath='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/3part/final_peds_maps/ROH/{spp}_2022/ROH_ready_{spp}_2022.ped'.format(spp=species)


mapFilePath='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/3part/final_peds_maps/ROH/{spp}_2022/ROH_ready_{spp}_2022.map'.format(spp=species)

OUTPUT_PATH='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/3part/ROH_final_estimates/{spp}_2022/'.format(spp=species)

maxGap_list = [10000, 50000, 100000] 
maxOppRun_list = [2, 3, 5] 
minLengthBps_list = [10000, 50000, 100000]

#MAkE OUTPUT_PATH, output 
# Check if the directory exists, and create it if not
os.makedirs(OUTPUT_PATH, exist_ok=True)
print(f"Directory '{OUTPUT_PATH}' created or already exists.")


#___________________________________________________
# Thw worksflow jobs for Dectect runs. 
# Iterate over all combinations
for maxGap in maxGap_list:
    for maxOppRun in maxOppRun_list: 
        for minLengthBps in minLengthBps_list:
            job_name = f'Run_detect_{species}_maxGap{maxGap}_maxOppRun{maxOppRun}_minLength{minLengthBps}'
            job1 = gwf.target_from_template(
                name=job_name,
                template=Run_detectRuns_sliding(
                    species=species,
                    DIR=DIR,
                    genotypeFilePath=genotypeFilePath,
                    mapFilePath=mapFilePath,
                    OUTPUT_PATH=OUTPUT_PATH,
                    maxGap=maxGap, 
                    maxOppRun=maxOppRun,
                    minLengthBps=minLengthBps
                )
            )