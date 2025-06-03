from gwf import Workflow, AnonymousTarget
import os
from templates import *

gwf = Workflow(defaults={'account': 'EcoGenetics'})

# General variables  ----  Change pr. run (Species & sample year) 

species = 'Maniola_jurtina'
species_abbreviation = 'MaJu'

# species = 'Thymelicus_lineola'
# species_abbreviation = 'ThLi'

# species = 'Gonepteryx_rhamni'
# species_abbreviation = 'GoRh'

# species = 'Pieris_napi'
# species_abbreviation = 'PiNa'

# species = 'Aglais_urticae'       #### Change template 1. function !!!
# species_abbreviation = 'AgUr'

# species = 'Coenonympha_tullia'
# species_abbreviation = 'CoTu'

# species = 'Lycaena_virgaureae'
# species_abbreviation = 'LyVi'



year = '2022'
pops = ['S', 'J']
species_year = '{}_{}'.format(species, year)

#If created through the previous pipeline - no need to change. 
#A VCF containing repeats and singletons

filtered_vcf='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/{name}/filtered_{name}.recode.vcf'.format(name=species_year)


#OUTPUT directories: *change for new USER

#Check if present - if not create: Temporary folder (and spp year folder) + Results folders(),    

####### CHANGE BEFORE RUNNING OTHER THAN THLI!! ???

#INPUT PATH: VCF path 
temp_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/3part/plink_files/{}_{}/'.format(species,year)
# Check if the directory exists, and create it if not
os.makedirs(temp_path, exist_ok=True)
print(f"Directory '{temp_path}' created or already exists.")

#Results dir
results_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/3part/final_peds_maps/ROH/{}_{}/'.format(species,year)
# Check if the directory exists, and create it if not
os.makedirs(results_path, exist_ok=True)
print(f"Directory '{results_path}' created or already exists.")


#_________________JOB Pre DectectRUNS  

#gwf job 9 Prep plink_files for part3 (ROH)  
job1 = gwf.target_from_template(
    name='create_plink_files' + species_abbreviation,
    template=create_plink_files(
        VCF=filtered_vcf,
        species_year=species_year, 
        out_path=temp_path
        )
    )


#gwf 1 job: Order the samples    Look at the creatred ped file. IS IT NEEDED ???
#job2 = gwf.target_from_template(
#    name='Prep_ped',
#    template=Prep_ped(
#        ped=job1.outputs['ped'],
#        species_year=species_year, 
#        input_path=temp_path 
#        )
#    )

#gwf 2 job: asssing group 
job2 = gwf.target_from_template(
    name='Prep_ped_with_pop' + species_abbreviation,
    template=Prep_ped_pop(
        ped=job1.outputs['ped'],
        species_year=species_year,  
        output_path=results_path
        )
    )

#gwf 3 job: Creating a mapping file, Chr- C1 #num- C2    
job3 = gwf.target_from_template(
    name='mapping_file' + species_abbreviation,
    template=Create_mapping_file(
        map=job1.outputs['map'],
        species_year=species_year, 
        output_path=results_path 
        )
    )


#gwf 4 job: Prep map file chr -> num (1-no. of chr) 
job4 = gwf.target_from_template(
    name='Prep_map_chr' + species_abbreviation,
    template=Prep_map_chr(
        map=job1.outputs['map'],
        mapping_txt=job3.outputs['mapping_txt'],
        species_year='{}_{}'.format(species, year),  
        output_path=results_path 
        )
    )