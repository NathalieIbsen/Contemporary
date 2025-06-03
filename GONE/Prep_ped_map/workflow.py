from gwf import Workflow, AnonymousTarget
import os
from templates import *

gwf = Workflow(defaults={'account': 'EcoGenetics'})

# General variables  ----  Change pr. run (Species & sample year) 
# species = 'Maniola_jurtina'
# species_abbreviation = 'MaJu'

#            GORH
species = 'Gonepteryx_rhamni'
species_abbreviation = 'GoRh'


# species = 'Thymelicus_lineola'
# species_abbreviation = 'ThLi'



#Created / set variables

year = '2022'
species_year = '{}_{}'.format(species, year)



#A vcf with no repeats, If created through the previous pipeline - no need to change. 
filtered_vcf='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/{name}/Norepeats_filtered_{name}.vcf'.format(name=species_year)

#OUTPUT directories: *change for new USER

#Check if present - if not create: Temporary folder (and spp year folder) + Results folders(),    


#Resulting_files dir (Where GONe is to be run)
results_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/LinuxV1/stored_peds_and_maps/'
# Check if the directory exists, and create it if not
os.makedirs(results_path, exist_ok=True)
print(f"Directory '{results_path}' created or already exists.")

temp_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/LinuxV1/stored_peds_and_maps/temps/'
# Check if the directory exists, and create it if not
os.makedirs(temp_path, exist_ok=True)
print(f"Directory '{temp_path}' created or already exists.")


#_________________JOBs Pre GONe

#gwf job 2 Prep plink_files for part4 (GONE)  
job1 = gwf.target_from_template(
    name='filter_vcf' + species_abbreviation,
    template=filter_vcf_pre_plink(
        VCF=filtered_vcf,
        species_year=species_year, 
        out_path=temp_path
        )
    )

#gwf job 2 Prep plink_files for part4 (GONE)  
job2 = gwf.target_from_template(
    name='create_plink_files' + species_abbreviation,
    template=create_plink_files(
        VCF=job1.outputs['biallelic_vcf'],
        species_year=species_year, 
        out_path=temp_path
        )
    )

#gwf 3 job: In order for GONe to run, it needs a 1 in the first coll 
job3 = gwf.target_from_template(
    name='Input_1_in_1C' + species_abbreviation,
    template=Input_1_1C(
        ped=job2.outputs['ped'], 
        out_path=temp_path,
        species_year='{}_{}'.format(species, year) 
        )
    )

#gwf 4 job: Splitting the ped file into two population peds.  ##OBS correct order?????
job4 = gwf.target_from_template(
    name='split_ped_to_pops' + species_abbreviation,
    template=Split_ped(
        ped=job3.outputs['ped_in_dir'], 
        out_path=results_path,
        species_year='{}_{}'.format(species, year) 
        )
    )


#gwf 5 job: Creating a mapping file, Chr- C1 #num- C2    
job5 = gwf.target_from_template(
    name='mapping_file' + species_abbreviation,
    template=Create_mapping_file(
        map=job2.outputs['map'],
        species_year=species_year, 
        output_path=temp_path 
        )
    )


#gwf 6 job: Prep map file chr -> num (1-no. of chr) 
job6 = gwf.target_from_template(
    name='Prep_map_chr' + species_abbreviation,
    template=Prep_map_chr(
        map=job2.outputs['map'],
        mapping_txt=job5.outputs['mapping_txt'],
        species_year='{}_{}'.format(species, year),  
        output_path=temp_path 
        )
    )


#gwf 7 job: input snp names, it will be snp#
# =num valoue of its line placement in the map file.  
job7 = gwf.target_from_template(
    name='Prep_map_with_snp' + species_abbreviation,
    template=Input_snp_in_map(
        map=job6.outputs['E1_map'],
        species_year='{}_{}'.format(species, year),  
        out_path=results_path
        )
    )

#gwf 8 job: devide the map file to population files.  
job8 = gwf.target_from_template(
    name='devide_map' + species_abbreviation,
    template=double_and_devide_map(
        map=job7.outputs['new_map'],
        species_year='{}_{}'.format(species, year),  
        out_path=results_path
        )
    )