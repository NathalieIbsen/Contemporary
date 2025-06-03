from gwf import Workflow, AnonymousTarget
import os
from templates import *
import glob

gwf = Workflow(defaults={'account': 'EcoGenetics'})

# General variables  ----  Change pr. run (Species & sample year) 

#           MAJU 
#species = 'Maniola_jurtina'
#species_abbreviation = 'MaJu'

#           AGUR
# species = 'Aglais_urticae'
# species_abbreviation = 'AgUr'

#           PiNa
# species = 'Pieris_napi'
# species_abbreviation = 'PiNa'

#            GoRh
species = 'Gonepteryx_rhamni'
species_abbreviation = 'GoRh'

#OTHERS 
year = '2022'
species_year = '{}_{}'.format(species, year)
pops=['J','S']

#The cM/Mb (recombination rate / density) that should be implemented in the run
CMMB='7.37'

#'7.37' #- Torres et al. 2023 
#'5.53' #- Jiggins et al. 2004  
#'6.1'  #- Tobler et al. 2004

#Max valoue of recombinationrate to be analysed. 0.05 is recomended for empical data.
#OBS recent migrants may lead to biased estimates. a lower hc is recommended! 0.01 has been proposed  ---  Novo et al. 2023 
HC='0.05'

# #### #### ### directories

#Path to the storedpeds and maps
stored_path='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/LinuxV1/stored_peds_and_maps/'


#################### OBS this pulls on the set seed (sampling the sample SNPs for comparrison!!) 
# - If this is not wanted. Just use the BACKUP_script_GONE.sh

#Path to where GONe is run 
linux_path='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/LinuxV1/'


#path to where the resulting files should be placed
results_path='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/4part/FINAL_JK/bin_size200/{}/'.format(species)
# Check if the directory exists, and create it if not
os.makedirs(results_path, exist_ok=True)
print(f"Directory '{results_path}' created or already exists.")

# The ped and map files created previously. Two pr. population (S/J) -If created by previous workflow - do not change!
 
maps=['{path}J_snp_maf_{name}.map'.format(path=stored_path, name=species_year), '{path}S_snp_maf_{name}.map'.format(path=stored_path, name=species_year)]


#_______________________WORKFLOW JOBS

#Setting up the run. moveing & renmaning files.
#

#gwf job 1 Write the parametersfile with the set parameters(CMMB & HC) above^^^ 
job1 = gwf.target_from_template(
    name='write_parameters_file' + species_abbreviation,
    template=write_parameters_file(
        maps=maps, 
        CMMB=CMMB, 
        HC=HC, 
        linux_path=linux_path
        )
    )

 #gwf 2 job: move and rename ped and maps run en a loop (for the specified popualtions)
for i, pop in enumerate(pops):
    #gwf move and rename ped and maps  
    job2 = gwf.target_from_template(
        name='move_ped_and_map' + species_abbreviation + pop,
        template=move_full_ped_and_map(
            map= '{path}{pop}_snp_maf_{name}.map'.format(path=stored_path, name=species_year, pop=pop),
            ped='{path}{pop}_snp_maf_{name}.ped'.format(path=stored_path, name=species_year, pop=pop),
            CMMB=CMMB, 
            HC=HC, 
            linux_path=linux_path, 
            pop=pop, 
            species_year=species_year
            )
        )


## ---------- Jylland 

#gwf job 3 Run GONE !! ### This is for population J - Running GONE on S (Job 3) depends on this job being completed - as all resulting files & the TEMP folder must removed pre a rerun of GONE  
job3 = gwf.target_from_template(
        name='RUN_GONE' + species_abbreviation + 'J',
        template=run_GONE(
            map=job2.outputs['placed_map'],
            ped=job2.outputs['placed_map'],
            CMMB=CMMB, 
            HC=HC, 
            linux_path=linux_path, 
            pop='J', 
            species_year=species_year, 
            results_path=results_path, 
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

## ---------- Sjælland

#gwf job 4 Run GONE !! ### This is for population S - Running GONE on S depends on the above job (job4) being compleded  - as all resulting files & the TEMP folder must removed pre a rerun of GONE 
#pps. if the J_ped and J_map is correctly placed in the linux folder - so will the S_ped and S_map  
job4 = gwf.target_from_template(
        name='RUN_GONE' + species_abbreviation + 'S',
        template=run_GONE(
            map=job3.outputs['Output_Ne'],
            ped=job3.outputs['Output_d2'],
            CMMB=CMMB, 
            HC=HC, 
            linux_path=linux_path, 
            pop='S', 
            species_year=species_year, 
            results_path=results_path, 
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


####__________________________________________________ Implementing the jack-knife!!! 



#GONE be run on the ped file excluding one individual each time - for a total of = no.populations*no.samples (2*10=20 times) TIMES
#Each run depends on the complesion of the previous run. 
#e.g the first Jack_knife depend on the complesion of the full run on populatin=S/J run (job4). 
#The second jack-knife(job5) the depends on the complesion of the first and so on. 

## ---------- Jylland all 10 jack-knifes

#gwf job 5 
job5 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_1',
        template=run_Jack_knife_GONE(
            Ne=job4.outputs['Output_Ne'],
            d2=job4.outputs['Output_d2'],
            excluded_individual=1,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 6 
job6 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_2',
        template=run_Jack_knife_GONE(
            Ne=job5.outputs['Output_Ne'],
            d2=job5.outputs['Output_d2'],
            excluded_individual=2,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 7
job7 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_3',
        template=run_Jack_knife_GONE(
            Ne=job6.outputs['Output_Ne'],
            d2=job6.outputs['Output_d2'],
            excluded_individual=3,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 8
job8 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_4',
        template=run_Jack_knife_GONE(
            Ne=job7.outputs['Output_Ne'],
            d2=job7.outputs['Output_d2'],
            excluded_individual=4,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 9
job9 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_5',
        template=run_Jack_knife_GONE(
            Ne=job8.outputs['Output_Ne'],
            d2=job8.outputs['Output_d2'],
            excluded_individual=5,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 10
job10 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_6',
        template=run_Jack_knife_GONE(
            Ne=job9.outputs['Output_Ne'],
            d2=job9.outputs['Output_d2'],
            excluded_individual=6,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 11
job11 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_7',
        template=run_Jack_knife_GONE(
            Ne=job10.outputs['Output_Ne'],
            d2=job10.outputs['Output_d2'],
            excluded_individual=7,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 12
job12 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_8',
        template=run_Jack_knife_GONE(
            Ne=job11.outputs['Output_Ne'],
            d2=job11.outputs['Output_d2'],
            excluded_individual=8,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 13
job13 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_9',
        template=run_Jack_knife_GONE(
            Ne=job12.outputs['Output_Ne'],
            d2=job12.outputs['Output_d2'],
            excluded_individual=9,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 14
job14 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'J_10',
        template=run_Jack_knife_GONE(
            Ne=job13.outputs['Output_Ne'],
            d2=job13.outputs['Output_d2'],
            excluded_individual=10,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='J',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )





## ----------  Sjælland all 10 jack knifes

#gwf job 3 Run GONE !! ### This is for population S - Running GONE on S depends on the above job (job4) being compleded  - as all resulting files & the TEMP folder must removed pre a rerun of GONE 
#pps. if the J_ped and J_map is correctly placed in the linux folder - so will the S_ped and S_map  



#gwf job 15
job15 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_1',
        template=run_Jack_knife_GONE(
            Ne=job14.outputs['Output_Ne'],
            d2=job14.outputs['Output_d2'],
            excluded_individual=1,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 16
job16 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_2',
        template=run_Jack_knife_GONE(
            Ne=job15.outputs['Output_Ne'],
            d2=job15.outputs['Output_d2'],
            excluded_individual=2,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 17
job17 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_3',
        template=run_Jack_knife_GONE(
            Ne=job16.outputs['Output_Ne'],
            d2=job16.outputs['Output_d2'],
            excluded_individual=3,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 18
job18 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_4',
        template=run_Jack_knife_GONE(
            Ne=job17.outputs['Output_Ne'],
            d2=job17.outputs['Output_d2'],
            excluded_individual=4,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 19
job19 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_5',
        template=run_Jack_knife_GONE(
            Ne=job18.outputs['Output_Ne'],
            d2=job18.outputs['Output_d2'],
            excluded_individual=5,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 20
job20 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_6',
        template=run_Jack_knife_GONE(
            Ne=job19.outputs['Output_Ne'],
            d2=job19.outputs['Output_d2'],
            excluded_individual=6,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 21
job21 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_7',
        template=run_Jack_knife_GONE(
            Ne=job20.outputs['Output_Ne'],
            d2=job20.outputs['Output_d2'],
            excluded_individual=7,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 22
job22 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_8',
        template=run_Jack_knife_GONE(
            Ne=job21.outputs['Output_Ne'],
            d2=job21.outputs['Output_d2'],
            excluded_individual=8,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#gwf job 23
job23 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_9',
        template=run_Jack_knife_GONE(
            Ne=job22.outputs['Output_Ne'],
            d2=job22.outputs['Output_d2'],
            excluded_individual=9,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )


#gwf job 14
job24 = gwf.target_from_template(
        name='run_Jack_knife_GONE' + species_abbreviation + 'S_10',
        template=run_Jack_knife_GONE(
            Ne=job23.outputs['Output_Ne'],
            d2=job23.outputs['Output_d2'],
            excluded_individual=10,
            CMMB=CMMB,
            HC=HC,
            linux_path=linux_path,
            pop='S',
            species_year=species_year,
            results_path=results_path,
            TEMP=linux_path+'TEMPORARY_FILES'
            )
        )

#____________________________________________________________________________________________
#GONE has run 22 times (2*fullrun + 20*jack_knife)  - THIS job will remove all map and ped files. 

#gwf job 14
job24 = gwf.target_from_template(
        name='Remove_all_temp_files' + species_abbreviation + 'S_10',
        template=remove_all_files_of_type(
            Prerequisite=job24.outputs['Output_Ne'],
            file_ending='*.ped',
            file_ending2='*.map',
            path=linux_path,
            run_info=species_year + '_HC=_' + HC +'_CMMB=_' + CMMB +'_=_22RUNS', 
            results_path=results_path
            )
        )