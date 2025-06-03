from gwf import Workflow, AnonymousTarget
import os
from templates import *

gwf = Workflow(defaults={'account': 'EcoGenetics'})

# General variables  ----  Change pr. run (Species & sample year) 
### Species info 

species = 'Aglais_urticae'
species_abbreviation = 'AgUr'

###Population info 
year = '2022'
pops = ['S', 'J']

#DEFINE the LD pruning threshold
LD_thresholds = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]

#input dir
input_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/{}_{}/'.format(species,year)

# Boundaries for admixture sepecifed in the Job (job6). currently 1..5

#OUTPUT directories: *change for new USER

#Check if present - if not create: Temporary folder (and spp year folder) + Results folders(),    
#out dir
out_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/2part/temps/{}_{}/'.format(species,year)
# Check if the directory exists, and create it if not
os.makedirs(out_path, exist_ok=True)
print(f"Directory '{out_path}' created or already exists.")

#Results dir
results_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/2part/pca_admix/{}_{}/'.format(species,year)
# Check if the directory exists, and create it if not
os.makedirs(results_path, exist_ok=True)
print(f"Directory '{results_path}' created or already exists.")

# ADMIX dir (there the files are stored, acmix is run, and resulting files outputtet)
admix_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/2part/pca_admix/{}_{}/admix/'.format(species,year)
# Check if the directory exists, and create it if not
os.makedirs(admix_path, exist_ok=True)
print(f"Directory '{admix_path}' created or already exists.")

#Part 3 paths 
part3_plink_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/3part/plink_files/{}_{}/'.format(species,year)
# Check if the directory exists, and create it if not
os.makedirs(part3_plink_path, exist_ok=True)
print(f"Directory '{part3_plink_path}' created or already exists.")

part3_temp = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/3part/temps/'
# Check if the directory exists, and create it if not
os.makedirs(part3_temp, exist_ok=True)
print(f"Directory '{part3_temp}' created or already exists.")

#___________________JOBS for PCA. 


#gwf 1 job: calling singletons 
job1 = gwf.target_from_template(
    name='singletons' + species_abbreviation,
    template=call_singletons(
        VCF=input_path + 'Norepeats_filtered_{}_{}.vcf'.format(species, year),
        species_year='{}_{}'.format(species, year), 
        out_path=input_path
        )
    )

#gwf 2 job: remove singletons 
job2 = gwf.target_from_template(
    name='Remove_singletons' + species_abbreviation,
    template=remove_singletons(
        VCF=input_path + 'Norepeats_filtered_{}_{}.vcf'.format(species, year),
        singletons=job1.outputs['singletons'],
        species_year='{}_{}'.format(species, year), 
        out_path=input_path
        )
    )

### RUNNING ALL subsequent jobs in a loop - Trying different LD thresholds! conda activate pcsa
for i, LD_threshold in enumerate(LD_thresholds):

    #gwf 3 job - LD prunning via plink 
    job3 = gwf.target_from_template(
        name='LD_prunning' + species_abbreviation + str(LD_threshold),
        template=LD_prun(
            VCF=job2.outputs['population_vcf_noSingletons'],
            species_year='{}_{}'.format(species, year), 
            out_path=out_path, 
            LD_threshold=LD_threshold
            )
        )

    #gwf 4 job - PCA + make plink files for admixture
    job4 = gwf.target_from_template(
        name='PCA' + species_abbreviation + str(LD_threshold),
        template=PCA_prunned_snps(
            VCF=job2.outputs['population_vcf_noSingletons'],
            species_year='{}_{}'.format(species, year), 
            out_path=results_path,
            prune_in=job3.outputs['prune.in'], 
            LD_threshold=LD_threshold
            )
        )

    #___________________JOBS for ADMIXTURE.

    #gwf 5 job: ADMIXTURE does not accept chromosome(CHR) names that are not human. This preps the file by inputting 0 as CHR name for all CHR
    job5 = gwf.target_from_template(
        name='prep_admix_input' + species_abbreviation + str(LD_threshold),
        template=prep_admix_input(
            bim=job4.outputs['bim'],
            bed=job4.outputs['bed'],
            fam=job4.outputs['fam'],
            species_year='{}_{}'.format(species, year), 
            path=admix_path, 
            LD_threshold=LD_threshold
            )
        )

    #gwf 6 job: RUN ADMIXTURE 
    job6 = gwf.target_from_template(
        name='run_admix' + species_abbreviation + str(LD_threshold),
        template=run_ADMIXTURE_in_loop(
            bed=job5.outputs['out_bed'],
            species_year='{}_{}'.format(species, year), 
            path=admix_path,
            upper=5,
            lower=1, 
            LD_threshold=LD_threshold
            )
        )

    #gwf 7 job: Extract CV errors 
    job6 = gwf.target_from_template(
        name='CV_Errors' + species_abbreviation + str(LD_threshold),
        template=Extract_cv_ADMIXTURE(
            out=job6.outputs['out'],
            species_year='{}_{}'.format(species, year), 
            path=admix_path, 
            LD_threshold=LD_threshold
            )
        )

#_____________________________________________________________________________________