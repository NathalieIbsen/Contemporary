from gwf import Workflow, AnonymousTarget
import glob
from templates import *

gwf = Workflow(defaults={'account': 'EcoGenetics'})


#################################################### 
#Script for filtering butterfly VCFS post calling
####################################################

# README.txt in the script folder for the over all process

#Run notes -- For ThLi there is no repeat masked gff - therefore I will mask out these jobs This means that only part 3 - analysis can be run 


####################################################
# General variables  ----  
#Change pr. run (Species & sample year) Repeat_path + non-autosomal chromosome names
####################################################

#species = 'Maniola_jurtina'
#species = 'Thymelicus_lineola'
#species = 'Lycaena_virgaureae'
#species = 'Gonepteryx_rhamni'
species = 'Coenonympha_tullia'

year = '2022'
species_year = '{}_{}'.format(species, year)
pops = ['J', 'S']

###########################################
# Directory path + file Repeat_masked gff 

#ThLi: repeat_path_bed = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/reference_genomes/ThyLin_modified_repeat.bed'
#GoRh:  repeat_path_bed='/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Gonepteryx_rhamni/annotation/EG_GonRha_22032024_genomic.repeats.bed'
#LyVi repeat_path_bed='/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Lycaena_virgaureae/annotation/EG_LycVir_01052024_genomic_haplotype1.repeats.bed'
#CoTu 
repeat_path_bed='/faststorage/project/EcoGenetics/BACKUP/museomics/reference_genomes/Coenonympha_tullia/annotation/CoeTul_repeat_masked.bed'
### OBS when running ^^ The bed file can be used directly as is, there for the job for creating a bed file is void. 

#PINA:  repeat_path_file ='/faststorage/project/EcoGenetics/people/Jeppe_Bayer/steps/05_repeatmm/Pieris_napi/RepeatMasker/GCF_905475465.1_ilPieNapi1.2_genomic.repeats.gff'
#AgUr  repeat_path_file ='/faststorage/project/EcoGenetics/people/Jeppe_Bayer/steps/05_repeatmm/Aglais_urticae/RepeatMasker/GCA_905147175.2_ilAglUrti1.2_genomic.repeats.gff'
#MaJu  repeat_path_file ='/faststorage/project/EcoGenetics/people/Jeppe_Bayer/steps/05_repeatmm/Maniola_jurtina/RepeatMasker/GCF_905333055.1_ilManJurt1.1_genomic.repeats.gff'

#######################################
#input non-autosomal chromosome names 
# AND any chromosomes / scaffolds to be excluded from the analysis
## Evt. inyóuu ^ as first vhr in str, this will remove the Chromosomes from ananlysis. 


#Non autosomale chr pr spp.   W, Z, (MT), shaffold/s
#MaJu: keep_chr ='^NC_060057.1,NC_060058.1,NW_025720993.1'
#AgUr: keep_chr ='^LR989996.1,LR989982.1,LR990014.2,CAJHUP020000001.1,CAJHUP020000002.1'
#PiNa: keep_chr ='^NC_062258.1,NC_062259.1,NW_025920860.1,NW_025920861.1,NW_025920862.1,NW_025920863.1,NW_025920864.1,NW_025920865.1,NW_025920866.1,NW_025920867.1,NW_025920868.1,NW_025920869.1,NW_025920870.1,NW_025920871.1,NW_025920872.1,NW_025920873.1,NW_025920874.1,NW_025920875.1'
#GoRh: keep_chr = '^HiC_scaffold_1,HiC_scaffold_31'
#ThLi: keep_chr = 'OZ010681.1,OZ010682.1,OZ010683.1,OZ010684.1,OZ010685.1,OZ010686.1,OZ010687.1,OZ010688.1,OZ010689.1,OZ010690.1,OZ010691.1,OZ010692.1,OZ010693.1,OZ010694.1,OZ010695.1,OZ010696.1,OZ010697.1,OZ010698.1,OZ010699.1,OZ010700.1,OZ010701.1,OZ010702.1,OZ010703.1,OZ010704.1,OZ010705.1,OZ010707.1,OZ010708.1,OZ010709.1'
#LyVi: keep_chr ='HiC_scaffold_1,HiC_scaffold_2,HiC_scaffold_3,HiC_scaffold_4,HiC_scaffold_6,HiC_scaffold_7,HiC_scaffold_8,HiC_scaffold_9,HiC_scaffold_10,HiC_scaffold_11,HiC_scaffold_10,HiC_scaffold_11,HiC_scaffold_12,HiC_scaffold_13,HiC_scaffold_14,HiC_scaffold_15,HiC_scaffold_16,HiC_scaffold_17,HiC_scaffold_18,HiC_scaffold_19,HiC_scaffold_20,HiC_scaffold_21,HiC_scaffold_22,HiC_scaffold_23,HiC_scaffold_24'
#CoTu: 
keep_chr = 'HiC_scaffold_1,HiC_scaffold_2,HiC_scaffold_3,HiC_scaffold_4,HiC_scaffold_6,HiC_scaffold_7,HiC_scaffold_8,HiC_scaffold_9,HiC_scaffold_10,HiC_scaffold_11,HiC_scaffold_10,HiC_scaffold_11,HiC_scaffold_12,HiC_scaffold_13,HiC_scaffold_14,HiC_scaffold_16,HiC_scaffold_17,HiC_scaffold_18,HiC_scaffold_19,HiC_scaffold_20,HiC_scaffold_21,HiC_scaffold_22,HiC_scaffold_23,HiC_scaffold_24,HiC_scaffold_25,HiC_scaffold_26,HiC_scaffold_27,HiC_scaffold_28,HiC_scaffold_29'

#############################################################
######### IF ID needs to be removed ! You need to change job2 (to also filter these ID's out) and job9 (to split in the corrrect no. of individuals)
###############################################################

#exclude_ID='ThLi_04_J_2022'




















#########################################################
# CREATED Variables ---- If structure changes - change!! ## 
#########################################################

#sample_lists = ['/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/call_vcf/VCFs/out/{}_J_2022.list'.format(species), '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/call_vcf/VCFs/out/{}_S_2022.list'.format(species)] #created during call_vcf
# Directory path where the GENOME files are located
directory_path = '/faststorage/project/EcoGenetics/general_workflow_outputs/museomics/vcf/{}/{}/'.format(species, year)


##Will be created

#Temporary directory
temp_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/temps/'
# Check if the directory exists, and create it if not
os.makedirs(temp_path, exist_ok=True)
print(f"Directory '{temp_path}' created or already exists.")

#Output Directory for all filtered vcfs
filtered_path = '/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/filter_vcf/filtered_vcfs/{}/'.format(species_year)
# Check if the directory exists, and create it if not
os.makedirs(filtered_path, exist_ok=True)
print(f"Directory '{filtered_path}' created or already exists.")



####
#!!#
####

# Genome VCF file -> if sorted exsist - use this 
genome_file = 'sorted_{}.vcf.gz'.format(species_year)


# Reading the contents of the bam list file
with open('/faststorage/project/EcoGenetics/people/Nathalie/1_Project/steps/call_vcf/VCFs/out/{spp}_{y}_bam.list'.format(spp=species, y=year), 'r') as file:
    bam_files_content = file.read()


#########################################################
# CREATED Variables ---- Not to be changed!! ## --------
#########################################################


# Extracting the sample_name from each file path
samples = [line.split('/')[-2] for line in bam_files_content.split('\n') if line]


###############################################################################################

#----------------------------------------JOBS IN FILERING WORK-FLOW----------------------------

###############################################################################################


# ##gwf job: sort file by samle list, and chr_pos sorting Not needed if called by previous call script
# job1 = gwf.target_from_template(
#     name='sort_vcf' + species,
#     template=Sort_vcf(
#         vcf=directory_path+genome_file,
#         species_name_year=species + '_' + year,
#         samples=samples, 
#         path=directory_path
#         )
#     )



#gwf first FILTERING  2 job: IF ID needs to be removed!!!! 
job2 = gwf.target_from_template(
    name='F1_snp_indel_auto' + species_year,
    template=filter_snps_5bp_indels(
        file=directory_path+genome_file, 
        species_name_year=species_year, 
        path=temp_path,
        keep_chr=keep_chr
        )
    )

#gwf 2 job: #F2 - Filtering allelic balence -> Filtered_genome.vcf 
job3 = gwf.target_from_template(
    name='F2_AB' + species_year,
    template=filter_AB(
        file=job2.outputs['F1_genome_vcf'],
        species_name_year=species_year, 
        path=temp_path
        )
    )

#gwf 3 job: #F3 - indels, min/max dp, minGQ
job4 = gwf.target_from_template(
    name='F3_indels_min_max_dp_minGQ' + species_year,
    template=filter_indels_min_max_dp_minGQ(
        file=job3.outputs['F2_genome_vcf'],
        species_name_year=species_year, 
        path=temp_path
        )
    )


#gwf 4 job: #F4 no missing data -> Filtered_genome.vcf (containing repeats)
job5 = gwf.target_from_template(
    name='F4_Fully_filtered' + species_year,
    template=filter_no_missing_data(
        file=job4.outputs['F3_genome_vcf'],
        species_name_year=species_year, 
        path=temp_path,
        output_path=filtered_path
        )
    )


# #gwf 5 job: Extract repetitative regions from repeats.gff -> repeats.bed
# #OOOBS !!! WHEN a repeats bed is not present!  
# job6 = gwf.target_from_template(
#     name='Create_repeats_bed' + species_year,
#     template=repeats_bed(
#         file=repeat_path_file,
#         species_name_year=species_year, 
#         path=temp_path
#         )
#     )


# #gwf 6 job: Extract repetitative regions Filtered_genome.vcf -> Norepeats_Filtered_genome.vcf
# #OOOBS !!! WHEN a repeats bed is not present!  
# job7 = gwf.target_from_template(
#     name='Create_no_repeat_vcf'+ species_year,
#     template=filter_repeats(
#         file=job5.outputs['filtered_genome_vcf'],
#         species_name_year=species_year, 
#         path=filtered_path, 
#         bed=job6.outputs['repeats.bed']
#         )
#     )

#gwf 6 job:  OOOBS !!! WHEN a repeats bed is already made. 
#Extract repetitative regions Filtered_genome.vcf -> Norepeats_Filtered_genome.vcf
job7 = gwf.target_from_template(
    name='Create_no_repeat_vcf'+ species_year,
    template=filter_repeats(
        file=job5.outputs['filtered_genome_vcf'],
        species_name_year=species_year, 
        path=filtered_path, 
        bed=repeat_path_bed
        )
    )

# #####################################
# #-------- Postfilering. 
# #####################################

#gwf 7 job: Output filtering stats 
job8 = gwf.target_from_template(
    name='Output_filtering_stats' + species_year,
    template=filtering_stats(
        genome_vcf=directory_path+genome_file, \
        F1_genome_vcf=job2.outputs['F1_genome_vcf'], \
        F2_genome_vcf=job3.outputs['F2_genome_vcf'], \
        F3_genome_vcf=job4.outputs['F3_genome_vcf'], \
        filtered_genome_vcf=job5.outputs['filtered_genome_vcf'], \
        Norepeats_filtered_genome=job7.outputs['Norepeats_filtered_genome'], \
        species_name_year=species_year, 
        path=filtered_path, 
        )
    )


#gwf 9 job: split genome vcf -> population files

target_name = 'split_genome_vcf_J' + species_year   # Construct the unique target name
job9 = gwf.target_from_template(
        name=target_name,
        template=spilt_genome_vcf(
            file=job7.outputs['Norepeats_filtered_genome'],
            out_prefix='filtered_Norepeats_{}_J_{}'.format(species, year),
            sample_lists=[sample for sample in samples if '_J_' in sample] # Use the samples containing _J_
        )
    )

target_name = 'split_genome_vcf_S' + species_year   # Construct the unique target name
job10 = gwf.target_from_template(
        name=target_name,
        template=spilt_genome_vcf(
            file=job7.outputs['Norepeats_filtered_genome'],
            out_prefix='filtered_Norepeats_{}_S_{}'.format(species, year),
            sample_lists=[sample for sample in samples if '_S_' in sample]  # Use the corresponding sample list
        )
    )