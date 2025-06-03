from gwf import Workflow, AnonymousTarget
import glob
from templates import *
import os
import pysam #Important to have the package installed manually!!! 
#^moduels needed

#Accunt details
gwf = Workflow(defaults={'account': 'EcoGenetics'})

#______GENERAL VARIABLES___CHANGE-ABLE! ___#___ OBS STORTING JOB MOVED TO FILER_WORKFLOW

#Change pr spp.
#Species (spp) information
species = 'Coenonympha_tullia'  
spp_abbreviation = 'CoTy'
year = '2022'

###########################################
#Reference genome REPLACE PR SPP !!!!! 
###########################################

#CoTy Coenonympha_tullia
#ThLi reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/call_vcf_scripts/Callling_v2/v2_EG_ThyLin_01052024_genomic.fna'
#LyVi Lycaena_virgaureae
#GoRh Gonepteryx_rhamni/EG_GonRha_22032024_genomic.fna'
#AgUr Aglais_urticae
#MaJu /Maniola_jurtina
#PiNa Pieris_napi

#GoRh reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/EG_GonRha_22032024_genomic.fna'
#AgUr reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/GCA_905147175.2_ilAglUrti1.2_genomic.fna'
#MaJu reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/GCF_905333055.1_ilManJurt1.1_genomic.fna'
#PiNa reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/GCF_905475465.1_ilPieNapi1.2_genomic.fna'
#ThLi reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/EG_ThyLin_01052024_genomic.fna'
#LyVi reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/EG_LycVir_01052024_genomic_haplotype1.fna'
#CoTu 
reference_genome='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/EG_CoeTul_15102024_genomic.fna'


####
# !!! OBS 
# Check the naming of BAMs some will have a . where most have a _ But the loop below will deal with this ! 
####


# Bam: Patten to be searched, Bam -> VCF
bam_path = '/faststorage/project/EcoGenetics/general_workflow_outputs/museomics/alignments/{spp}/{y}'.format(spp=species, y=year)
bam ='{spp}_*_{year}_filtered.bam'.format(spp=spp_abbreviation, year=year)

#OUTPUT directories: *change for new USER
#Check if present - if not create: Temporary folder (and spp year folder) + Results folders(),    

###### dir structure !  -- Should not be changed if one wishes to use the filterVCF workflow :D
#Temporary dir
temps ='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/call_vcf/temps/{}_{}/'.format(species, year)
chr_vcf_path = temps
# Check if the directory exists, and create it if not
os.makedirs(chr_vcf_path, exist_ok=True)
print(f"Directory '{chr_vcf_path}' created or already exists.")

#Results dir
results ='/faststorage/project/EcoGenetics/general_workflow_outputs/museomics/vcf/{spp}/{y}/'.format(spp=species, y=year)
# Check if the directory exists, and create it if not
os.makedirs(results, exist_ok=True)
print(f"Directory '{results}' created or already exists.")

#out dir
out_folder ='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/call_vcf/VCFs/out/'
# Check if the directory exists, and create it if not
os.makedirs(out_folder, exist_ok=True)
print(f"Directory '{out_folder}' created or already exists.")

#out dir
stats_path ='/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/call_vcf/VCFs/{}_{}/stats/'.format(species, year)
# Check if the directory exists, and create it if not
os.makedirs(stats_path, exist_ok=True)
print(f"Directory '{stats_path}' created or already exists.")


#____CREATED VAIABLES__DO NOT CHANGE!!  --- UNLESS structure changes!!! ____# 

# Bam: Use glob to find matching files - Create a bam list path and file. 
# Search all subdirectories in the given directory for matching bams 
# search_pattern = os.path.join(bam_path, '**', bam)
# bam_list = glob.glob(search_pattern, recursive=True)
 
#Above is the prior way of creating the list. 
#This does not work in all cases, therefore I have made the below loop - if the structure changes this should change aswell. 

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



# Full path for the bam.list file 
path_bam_list = os.path.join(out_folder, '{}_{}_bam.list'.format(species, year))


bam_files=sorted_bam_list


####   #writing the above bam list to a file - deletes any previously deleted file
####   OBS If parts needs to be run again (e.g last two jobs) ! this needs to be masked out 
####   - for a full run it dosent matter!!  

# # Check if the BAM file exists
# if os.path.exists(bam_files):
#     print("bamlist found. Deleting...")
#     os.remove(bam_files)  # Delete the file if it exists

# # Write each element on a separate line
# with open(bam_files, 'w') as file:
#     for i, element in enumerate(sorted_bam_list):
#         file.write(element)
#         if i < len(sorted_bam_list) - 1:
#             file.write('\n')

# print("New bamlist file created.")


# getting samle names. 
samples = [path.split('/')[-2] for path in sorted_bam_list]

# Create lists for J and S samples
j_samples = [sample for sample in samples if len(sample) >= 9 and sample[8] == 'J']
s_samples = [sample for sample in samples if len(sample) >= 9 and sample[8] == 'S']

# Writing J samples to the file
with open('{}{spp}_J_{y}.list'.format(out_folder, spp=species, y=year), 'w') as file:
    for part in j_samples:
        file.write(part + '\n')

# Writing S samples to the file
with open('{}{spp}_S_{y}.list'.format(out_folder, spp=species, y=year), 'w') as file:
    for part in s_samples:
        file.write(part + '\n')


# Example BAM file path
bam_file_path = sorted_bam_list[0]

#Get the CHR names from the header of the reference genome


with open(reference_genome, 'r') as file:
    chromosomes = [line[1:].strip() for line in file if line.startswith('>')]



# Writing the called CHR to SPP_CHR.list
with open('{}{spp}_CHR.list'.format(out_folder, spp=species), 'w') as file:
        file.write('\n'.join(chromosomes))



#####################################################################################################
#___________________________________________________________________________________________________#

#-----------------------------4 jobs from bam  to the VCF -------------------------------------------

#___________________________________________________________________________________________________#
#####################################################################################################



#gwf 1 job: Call CHR VCFs from bam files.
all_vcfs = []
for i, chr in enumerate(chromosomes):
    target_name = 'call_vcf_' + spp_abbreviation + chr # Construct the unique target name
    this_vcf = species + '_' + year + '_' + chr + '.vcf'
    full_path_vcf = os.path.join(temps, this_vcf)
    all_vcfs.append(full_path_vcf)
    job1 = gwf.target_from_template(
    name=target_name,
    template=freebayes_CHR_vcf(
        files=bam_files,
        temp_path=temps,
        output_name=this_vcf,
        chromosome=chr,
        reference_genome=reference_genome
        )
    )


#DEBUG HERE !! 
# Add this print statement to check the files in the list before the second job 
# removed because annoying :D 
#print(f"All VCFs: {all_vcfs}")

#gwf 2 job: concat CHR vcf -> genome vcf 
job2 = gwf.target_from_template(
    name='concat_CHR_vcf' + spp_abbreviation,
    template=concat_CHR_vcf(
        files=all_vcfs,
        species_name_year=species + '_' + year,
        path=results
        )
    )

# gwf 3 job: sort file by samle list, and chr_pos sorting
job3 = gwf.target_from_template(
    name='sort_vcf' + spp_abbreviation,
    template=Sort_vcf(
        vcf=job2.outputs['genome_vcf'],
        species_name_year=species + '_' + year,
        samples=samples, 
        path=results
        )
    )

# gwf 4 job: zip vcf
job4 = gwf.target_from_template(
    name='zip_vcf' + spp_abbreviation,
    template=zip_file(
        file=job3.outputs['sorted_genome_vcf'],
        species_name_year=species + '_' + year,  
        )
    )


# gwf 5 job: Raw vcf stats pr sample
all_stats = []
for i, sample in enumerate(samples):
    this_stat='{path}{sample}.stats'.format( \
            path=stats_path, sample=sample)
    all_stats.append(this_stat)
    target_name = 'vcf_stats_' + sample  # Construct the unique target name
    job5 = gwf.target_from_template(
        name=target_name,
        template=vcf_stats(
            file=job4.outputs['vcf_gz'],
            stats_path=stats_path,
            sample=sample, 
            this_stat=this_stat  # Use the sample from list   
        )
    )



#gwf 6 job: Multiqc genome_stats, individual stats 

job6 = gwf.target_from_template(
    name='multiqc' + species,
    template=multiqc_vcf_stats(
        files=all_stats,
        species_year=species + '_' + year, 
        result_path=results
    )
)
