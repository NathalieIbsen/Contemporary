from gwf import Workflow, AnonymousTarget
import os
import subprocess
from templates import *


gwf = Workflow(defaults={'account': 'EcoGenetics'})

          ####################################################################
           # General variables  ----  Change pr. run (Species & sample year) 
          ####################################################################

#####################
##### Species info ##
#####################

# species = 'Thymelicus_lineola'    #### Change template 2. function!!! (Make_bed)
# species_abbreviation = 'ThLi'


species = 'Maniola_jurtina'
species_abbreviation = 'MaJu'

# species = 'Pieris_napi'
# species_abbreviation = 'PiNa'

# species = 'Aglais_urticae'       #### Change template 1. function !!!
# species_abbreviation = 'AgUr'

# species = 'Gonepteryx_rhamni'
# species_abbreviation = 'GoRh'


##################
# PoPulation info# 
##################

year = '2022'
pops = ['S','J']

#######################################
##### GFF / GTF + Reference_genome  #####
#######################################

########
#MAJU!!#
########
#MAJU!! 
GFF= '/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Maniola_jurtina/annotation/GCF_905333055.1_ilManJurt1.1_genomic.gff'
#MAJU!! 
reference_genome = '/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Maniola_jurtina/GCF_905333055.1_ilManJurt1.1_genomic.fna'

#OBS !!!!! NEEDS a work around_IMPLEMENTED IN THE TEMPLATE (THERE ARE scaffolds that are not really there)  OBS sed -i '1,2d' {path}{spp}_sorted_chr_size.bed                   #OBS AgUr !! 

########
#AGUR!!# 
########
#GFF = '/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Aglais_urticae/annotation/Nymphalis_urticae-GCA_905147175.2-2022_03-genes.gff3'  
# something is wrong! i will try with the GTF (below)  # modified -> had the chr names input
#AGUR !!
# GFF = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/data/Modified_Nymphalis_urticae-GCA_905147175.2-2022_03-genes.gtf'
# reference_genome = '/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Aglais_urticae/GCA_905147175.2_ilAglUrti1.2_genomic.fna'


########
#PINA!!#
########
# GFF = '/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Pieris_napi/annotation/GCF_905475465.1_ilPieNapi1.2_genomic.gff'
#PINA!! reference_genome = '/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Pieris_napi/GCF_905475465.1_ilPieNapi1.2_genomic.fna'


########
#THLI!!#
########
#ThLi!! GFF = '/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Thymelicus_lineola/annotation/EG_ThyLin_01052024_genomic.gtf'

#ThLi!! reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/call_vcf_scripts/Callling_v2/v2_EG_ThyLin_01052024_genomic.fna'
### OBS running this need EEDS a work around_IMPLEMENTED IN THE TEMPLATE

########
#GOHR!#
########
# #GoRh!! 
# GFF = '/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Gonepteryx_rhamni/annotation/EG_GonRha_22032024_genomic.gtf'
# #GoRh!! 
# reference_genome='/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Gonepteryx_rhamni/EG_GonRha_22032024_genomic.fna'



###Set up to my prefered structure! 
#Only change if to use a different structure. 


##################################
#####Path, dir and softlink-info# 
##################################
#Where filtered populations VCF is located 
input_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/{}/'.format(species + '_' + year)

#Where the results should be placed 
out_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/results/1part/{}/'.format(species + '_' + year)
# Check if the directory exists, and create it if not
os.makedirs(out_path, exist_ok=True)
print(f"Directory '{out_path}' created or already exists.")

#Where bed file should be placed 
step_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/data/lists_and_info/'
# Check if the directory exists, and create it if not
os.makedirs(step_path, exist_ok=True)
print(f"Directory '{step_path}' created or already exists.")

### Softlink parameteres
softlink_name = f'{os.path.basename(reference_genome)}'

softlink_dir = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes'


#___________________JOBS for estimation genetic div. 
#Create a bed file over the intergenic regions - used in all subsequent jobs.

job1 = gwf.target_from_template(
    name='make_softlinks_' + species_abbreviation,
    template=Ref_softlink(
        reference_genome = reference_genome,
        softlink_path=softlink_dir, 
        softlink_name=softlink_name
    )
)


job2 = gwf.target_from_template(
    name='make_bed_' + species_abbreviation,
    template=intergenic_bed(
        GFF=GFF,
        reference_genome = job1.outputs['softlink'], 
        step_path = step_path, 
        species = species
    )
)


#gwf 2 job: Het_estimator
for i, pop in enumerate(pops):
    job3 = gwf.target_from_template(
        name='Het_estimates_' + pop + species_abbreviation,
        template=het_estimator(
            file=input_path + 'filtered_Norepeats_{}_{}_{}.vcf'.format(species, pop, year),
            species_pop_year='{}_{}_{}'.format(species_abbreviation, pop, year), 
            out_path=out_path,
            identifier='full_genome' 
        )
    )


#gwf 2 job: Het_estimator
for i, pop in enumerate(pops):
    job4 = gwf.target_from_template(
        name='Het_regions_' + pop + species_abbreviation,
        template=het_regions(
            file=input_path + 'filtered_Norepeats_{}_{}_{}.vcf'.format(species, pop, year),
            species_pop_year='{}_{}_{}'.format(species_abbreviation, pop, year), 
            out_path=out_path,
            bed=job2.outputs['intergenic_bed'],
            identifier='intergenic' 
        )
    )

#gwf 2 job: Het_estimator
for i, pop in enumerate(pops):
    job5 = gwf.target_from_template(
        name='Het_regions_' + pop + species_abbreviation +'_CDS',
        template=het_regions(
            file=input_path + 'filtered_Norepeats_{}_{}_{}.vcf'.format(species, pop, year),
            species_pop_year='{}_{}_{}'.format(species_abbreviation, pop, year), 
            out_path=out_path,
            bed=job2.outputs['CDS_bed'],
            identifier='CDS' 
        )
    )


#gwf 2 job: pi_window_estimator
for i, pop in enumerate(pops):
    job6 = gwf.target_from_template(
        name='Pi_estimates_' + pop + species_abbreviation + 'intergen',
        template=pi_window_estimator(
            file=input_path + 'filtered_Norepeats_{}_{}_{}.vcf'.format(species, pop, year),
            species_pop_year='{}_{}_{}'.format(species_abbreviation, pop, year), 
            out_path=out_path, 
            bed=job2.outputs['intergenic_bed'],
            identifier='intergenic'
        )
    )


#gwf 2 job: pi_window_estimator
for i, pop in enumerate(pops):
    job7 = gwf.target_from_template(
        name='Pi_estimates_' + pop + species_abbreviation + 'CDS',
        template=pi_window_estimator(
            file=input_path + 'filtered_Norepeats_{}_{}_{}.vcf'.format(species, pop, year),
            species_pop_year='{}_{}_{}'.format(species_abbreviation, pop, year), 
            out_path=out_path, 
            bed=job2.outputs['CDS_bed'], 
            identifier='CDS'
        )
    )

#gwf 3 job: relatedness_estimator
for i, pop in enumerate(pops):
    job8 = gwf.target_from_template(
        name='relatedness_estimates_' + pop + species_abbreviation,
        template=relatedness_estimator(
            file=input_path + 'filtered_Norepeats_{}_{}_{}.vcf'.format(species, pop, year),
            species_pop_year='{}_{}_{}'.format(species_abbreviation, pop, year), 
            out_path=out_path
        )
    )




#gwf 4 job: freq_estimator
for i, pop in enumerate(pops):
    job9 = gwf.target_from_template(
        name='freq_estimates_' + pop + species_abbreviation,
        template=freq_estimator(
            file=input_path + 'filtered_Norepeats_{}_{}_{}.vcf'.format(species, pop, year),
            species_pop_year='{}_{}_{}'.format(species_abbreviation, pop, year), 
            out_path=out_path
        )
    )

    #gwf 5 job: hwe_estimator
for i, pop in enumerate(pops):
    job10 = gwf.target_from_template(
        name='hwe_estimates_' + pop + species_abbreviation,
        template=hwe_estimator(
            file=input_path + 'filtered_Norepeats_{}_{}_{}.vcf'.format(species, pop, year),
            species_pop_year='{}_{}_{}'.format(species_abbreviation, pop, year), 
            out_path=out_path
        )
    )