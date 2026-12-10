from gwf import Workflow, AnonymousTarget
import os
from templates import *
import glob

gwf = Workflow(defaults={'account': 'EcoGenetics'})

# General variables  ----  Change pr. run (Species & sample year) 
species = 'Maniola_jurtina'
species_abbreviation = 'MaJu'

#species = 'Thymelicus_lineola'
#species_abbreviation = 'ThLi'

# species = 'Gonepteryx_rhamni'
# species_abbreviation = 'GoRh'

# species = 'Pieris_napi'
# species_abbreviation = 'PiNa'

# species = 'Aglais_urticae'
# species_abbreviation = 'AgUr'

# species = 'Coenonympha_tullia'
# species_abbreviation = 'CoTu'

# species = 'Lycaena_virgaureae'
# species_abbreviation = 'LyVi'


#OTHERS 
year = '2022'
species_year = '{}_{}'.format(species, year)
pops=['J','S']

#The cM/Mb (recombination rate / density) that should be implemented in the run

CMMBs=['5.53','6.1', '7.37']

#'7.37' #- Torres et al. 2023 cd 
#'5.53' #- Jiggins et al. 2004  
#'6.1'  #- Tobler et al. 2004
 
#Max valoue of recombinationrate to be analysed. 0.05 is recomended for empical data.
#OBS recent migrants may lead to biased estimates. a lower hc (GONE2 =U) is recommended! 0.01 has been proposed  ---  Novo et al. 2023 

U='0.05'


# #### #### ### directories

#################### OBS this pulls on the set seed (sampling the sample SNPs for comparrison!!) 
# - If this is not wanted. Just use the BACKUP_script_GONE.sh

#Path to where the resulting files should be placed
results_folder='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/4part/Gone2_Current_Ne/{}/'.format(species)
# Check if the directory exists, and create it if not
os.makedirs(results_folder, exist_ok=True)
#All outputs from GONE2 and CurrentNe2 are stored in the results folder.

#Path to where analyses is run + temps ? 
#Creating temp and QC directories
QC_path='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/temps/Version2_runs/{}/QC/'.format(species)
# Check if the directory exists, and create it if not
os.makedirs(QC_path, exist_ok=True)

Temp_path='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/temps/Version2_runs/{}/VCF/'.format(species)
# Check if the directory exists, and create it if not
os.makedirs(Temp_path, exist_ok=True)
#Obs files in here are deleted after run. QC files are kept.
#All outputs from GONE2 and CurrentNe2 are stored in the results folder above.

#Path to where the VCF files are located.
VCF_path='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/'

##Change if naming change lol.:)

VCFJutlandic = '{VCF_path}{species_year}/filtered_Norepeats_{species}_J_{year}.vcf'.format(VCF_path=VCF_path,species_year=species_year, species=species,year=year)
VCFSealandic = '{VCF_path}{species_year}/filtered_Norepeats_{species}_S_{year}.vcf'.format(VCF_path=VCF_path, species_year=species_year, species=species,year=year)
VCFSpp = '{VCF_path}{species_year}/Norepeats_filtered_{species_year}.vcf'.format(VCF_path=VCF_path, species_year=species_year)


##This WORK FLOW HAS NO SUMMARY FUNCTION !!! 
# THIS IS DONE THROUGH BASH SCRIPTS IN THE RESULTS FOLDER AFTER ALL RUNS ARE DONE. 
# THE SCRIPTS ARE FOUND IN THE SCRIPTS FOLDER (GONE-feral):  get_DATA.sh 



#____________________________________________WORKFLOW JOBS__________________________________________________________

## First part is Filtering for optimizing the number of SNPs for GONE2 and currentNe2 input.
## This creates filtered VCF files for the species wide, Jutlandic and Sealand

#Second part is running GONE2 and currentNe2 on the filtered VCF files. 
#The is a run Per Cm/mB. 
#Estimating Ne for the full data set and per region (Jutland & Sealand) and pr chromosome.
#and under both panmixia and metapopulation models.

#Setting up the run. moving, filtering, and renaming files.

job1 = gwf.target_from_template(
        name='Filter_vcf' + species_abbreviation,
        template=Prep_VCFS(
        VCFJutlandic = VCFJutlandic, 
        VCFSealandic = VCFSealandic, 
        VCFSpp = VCFSpp, 
        name = species_year,
        Temp_dir = Temp_path,
        QC_Dir=QC_path,
        )
        # Only add input if previous job exists
    )


for CMMB in CMMBs:
    #path to where the resulting files should be placed
    
    results_path = os.path.join(results_folder, CMMB)
        # Check if the directory exists, and create it if not
    os.makedirs(results_path, exist_ok=True)

     #     #Run GONE2 On species wide data set. 
     #Pamxia model
    job2 = gwf.target_from_template(
            name='GONE2_panmixa' + species_abbreviation + CMMB,
            template=Run_GONE2_panmixa(
            VCF = job1.outputs['Filtered_VCF'], 
            name = species_year + '_all_ID', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job3 = gwf.target_from_template(
            name='GONE2_meta' + species_abbreviation+ CMMB,
            template=Run_GONE2_Metapop(
            CMMB=CMMB,    
            VCF = job1.outputs['Filtered_VCF'], 
            name = species_year + '_all_ID',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )

    #and on Chromosome partitions
    #Panxia model
    # job4 = gwf.target_from_template(
    #         name='GONE2_panmixa' + species_abbreviation + '_chr'+ CMMB,
    #         template=Run_GONE2_panmixa_chr(
    #         VCF = job1.outputs['Filtered_VCF'], 
    #         name = species_year + '_all_ID', 
    #         Output_Dir=results_path,
    #         CMMB=CMMB
    #         )
        
    #     )
    #Pamxia model - and jack-knife
    job4 = gwf.target_from_template(
            name='GONE2_panmixa' + species_abbreviation + 'Jack'+ CMMB,
            template=Run_GONE2_panmixa_Jack(
            VCF = job1.outputs['Filtered_VCF'], 
            name = species_year + '_all_ID', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )
    
    #  #Metapopualtion model
    #Jack-knife
    job5 = gwf.target_from_template(
            name='GONE2_meta' + species_abbreviation + 'Jack'+ CMMB,
            template=Run_GONE2_Metapop_Jack(
            CMMB=CMMB,    
            VCF = job1.outputs['Filtered_VCF'], 
            name = species_year + '_all_ID',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )

    # ## ---------- Jylland 

    job6 = gwf.target_from_template(
            name='GONE2_panmixa' + species_abbreviation + '_J'+ CMMB,
            template=Run_GONE2_panmixa(
            VCF = job1.outputs['Jutlandic_filtered_VCF'],  
            name = species_year + '_Jutland', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job7 = gwf.target_from_template(
            name='GONE2_meta' + species_abbreviation + '_J'+ CMMB,
            template=Run_GONE2_Metapop(
            CMMB=CMMB,    
            VCF = job1.outputs['Jutlandic_filtered_VCF'], 
            name = species_year + '_Jutland',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )


         #and on Chromosome partitions       !!!!
         #Pamxia model
    job8 = gwf.target_from_template(
            name='GONE2_panmixa' + species_abbreviation + '_J'+ 'Jack'+ CMMB,
            template=Run_GONE2_panmixa_Jack(
            VCF = job1.outputs['Jutlandic_filtered_VCF'], 
            name = species_year + '_Jutland', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

    #  #Metapopualtion model - JACK knife
    job9 = gwf.target_from_template(
            name='GONE2_meta' + species_abbreviation + '_J'+ 'Jack'+ CMMB,
            template=Run_GONE2_Metapop_Jack(
            CMMB=CMMB,    
            VCF = job1.outputs['Jutlandic_filtered_VCF'], 
            name = species_year + '_Jutland',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )

   # ## ---------- Sealand

    job10 = gwf.target_from_template(
            name='GONE2_panmixa' + species_abbreviation + '_S'+ CMMB,
            template=Run_GONE2_panmixa(
            VCF = job1.outputs['Sealandic_filtered_VCF'], 
            name = species_year + '_Sealand', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job11 = gwf.target_from_template(
            name='GONE2_meta' + species_abbreviation + '_S'+ CMMB,
            template=Run_GONE2_Metapop(
            CMMB=CMMB,    
            VCF = job1.outputs['Sealandic_filtered_VCF'], 
            name = species_year + '_Sealand',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )


         #and on Chromosome partitions       !!!!
         #Pamxia model
    job12 = gwf.target_from_template(
            name='GONE2_panmixa' + species_abbreviation + '_S'+ 'Jack'+ CMMB,
            template=Run_GONE2_panmixa_Jack(
            VCF = job1.outputs['Sealandic_filtered_VCF'],  
            Output_Dir=results_path,
            name = species_year + '_Sealand',
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job13 = gwf.target_from_template(
            name='GONE2_meta' + species_abbreviation + '_S'+ 'Jack'+ CMMB,
            template=Run_GONE2_Metapop_Jack(
            CMMB=CMMB,    
            VCF = job1.outputs['Sealandic_filtered_VCF'], 
            name = species_year + '_Sealand',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )

     #     #Run CurrentNE2 On species wide data set. 
     #Pamxia model
    job14 = gwf.target_from_template(
            name='CurrentNE2_panmixa' + species_abbreviation + CMMB,
            template=Run_CurrentNE2_panmixa(
            VCF = job1.outputs['Filtered_VCF'],
            name = species_year + '_all_ID', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job15 = gwf.target_from_template(
            name='CurrentNE2_meta' + species_abbreviation + CMMB,
            template=Run_CurrentNE2_Metapop(
            CMMB=CMMB,    
            VCF = job1.outputs['Filtered_VCF'],
            name = species_year + '_all_ID',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )

    # 
    #      #Pamxia model
    job16 = gwf.target_from_template(
            name='CurrentNE2_panmixa' + species_abbreviation + 'Jack' + CMMB,
            template=Run_CurrentNE2_panmixa_Jack(
            VCF = job1.outputs['Filtered_VCF'],
            name = species_year + '_all_ID', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

    #  #Metapopualtion model
    job17 = gwf.target_from_template(
            name='CurrentNE2_meta' + species_abbreviation+ 'Jack' + CMMB,
            template=Run_CurrentNE2_Metapop_Jack(
            CMMB=CMMB,    
            VCF = job1.outputs['Filtered_VCF'], 
            name = species_year + '_all_ID',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )

    # ## ---------- Jylland 

    job18 = gwf.target_from_template(
            name='CurrentNE2_panmixa' + species_abbreviation + '_J' + CMMB,
            template=Run_CurrentNE2_panmixa(
            VCF = job1.outputs['Jutlandic_filtered_VCF'], 
            name = species_year + '_Jutland', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job19 = gwf.target_from_template(
            name='CurrentNE2_meta' + species_abbreviation + '_J'+ CMMB,
            template=Run_CurrentNE2_Metapop(
            CMMB=CMMB,    
            VCF = job1.outputs['Jutlandic_filtered_VCF'],
            name = species_year + '_Jutland',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )



         #Pamxia model
    job20 = gwf.target_from_template(
            name='CurrentNE2_panmixa' + species_abbreviation + '_J'+ 'Jack'+ CMMB,
            template=Run_CurrentNE2_panmixa_Jack(
            VCF = job1.outputs['Jutlandic_filtered_VCF'], 
            name = species_year + '_Jutland', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job21 = gwf.target_from_template(
            name='CurrentNE2_meta' + species_abbreviation + '_J'+ 'Jack'+ CMMB,
            template=Run_CurrentNE2_Metapop_Jack(
            CMMB=CMMB,    
            VCF = job1.outputs['Jutlandic_filtered_VCF'],
            name = species_year + '_Jutland',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )

   # ## ---------- Sealand

    job22 = gwf.target_from_template(
            name='CurrentNE2_panmixa' + species_abbreviation + '_S'+ CMMB,
            template=Run_CurrentNE2_panmixa(
            VCF = job1.outputs['Sealandic_filtered_VCF'],
            name = species_year + '_Sealand', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job23 = gwf.target_from_template(
            name='CurrentNE2_meta' + species_abbreviation + '_S'+ CMMB,
            template=Run_CurrentNE2_Metapop(
            CMMB=CMMB,    
            VCF = job1.outputs['Sealandic_filtered_VCF'],
            name = species_year + '_Sealand',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )


         #and JACK-knife 
         #Pamxia model
    job24 = gwf.target_from_template(
            name='CurrentNE2_panmixa' + species_abbreviation + '_S'+ 'Jack'+ CMMB,
            template=Run_CurrentNE2_panmixa_Jack(
            VCF = job1.outputs['Sealandic_filtered_VCF'],
            name = species_year + '_Sealand', 
            Output_Dir=results_path,
            CMMB=CMMB
            )
            # Only add input if previous job exists
        )

     #Metapopualtion model
    job25 = gwf.target_from_template(
            name='CurrentNE2_meta' + species_abbreviation + '_S'+ 'Jack'+ CMMB,
            template=Run_CurrentNE2_Metapop_Jack(
            CMMB=CMMB,    
            VCF = job1.outputs['Sealandic_filtered_VCF'],
            name = species_year + '_Sealand',
            Output_Dir=results_path
            )
            # Only add input if previous job exists
        )