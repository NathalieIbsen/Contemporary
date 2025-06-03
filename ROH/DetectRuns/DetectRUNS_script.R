#Rscript for running detectRUNS

#First go at running detectRUNS
#input files af plink created .map and .ped
#

# Access variables set in the bash script (RUN_GONE.sh) as  environment variables
DIR <- Sys.getenv("DIR")
genotypeFilePath <- Sys.getenv("genotypeFilePath")
mapFilePath <- Sys.getenv("mapFilePath")
OUTPUT_PATH <- Sys.getenv("OUTPUT_PATH")
Species <- Sys.getenv("species")

maxGap <- Sys.getenv("maxGap")
maxOppRun <- Sys.getenv("maxOppRun")
minLengthBps <- Sys.getenv("minLengthBps")


### Step prior to running DetectRUNS

setwd(DIR)

library(detectRUNS)
library(BiocManager)


#Check that the paths lead to actual files.
# Check if map file exists
if (!file.exists(mapFilePath)) {
  print("No map file found. Please check that the path leads to an actual file.")
} else {
  # Process the map file
}

# Check if genotype file exists
if (!file.exists(genotypeFilePath)) {
  print("No genotype file found. Please check that the path leads to an actual file.")
} else {
  # Process the genotype file
}


###################################################################################################
#             ###### A run using similar threshold as used in the whitla et al. 2023 articel. 
###################################################################################################
#See notes below


slidingRuns_Whitla_minlength <- slidingRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath, 
  windowSize = 100, 
  threshold = 0.05,                        #the threshold of overlapping windows of the same state (homozygous/heterozygous) to call a SNP in a RUN (default = 0.05)
  minSNP = 25, 
  ROHet = FALSE, 
  maxOppWindow = 2,
  maxMissWindow = 10,
  maxGap = as.numeric(maxGap),                           # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = as.numeric(minLengthBps),
  minDensity = 1/10^3,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = as.numeric(maxOppRun),                         # 
  maxMissRun = NULL                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)

#Print resulting table to a file

output_file_name <- paste0(Species,"_slidingRuns_minlength", minLengthBps, "_maxOppRun", maxOppRun, "_maxGap", maxGap,".txt")
write.table(slidingRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, output_file_name), sep = "\t", row.names = FALSE, col.names = TRUE)



#Plink manual: https://zzz.bwh.harvard.edu/plink/ibdibs.shtml#homo

#Whitla, Rebecca, Korneel Hens, Casper Breuker, Timothy G. Shreeve, and Saad Arif. 
#“The Last Days of Aporia Crataegi (L.) in Britain: Evaluating Genomic Erosion in an Extirpated Butterfly.”
#bioRxiv, December 20, 2023. https://doi.org/10.1101/2023.12.19.572305.

#### The thresholds used !!! 

#We used a sliding window size of 100 SNPs (homozyg-window-snp 100).                              # windowSize = 100 (the size of sliding window (number of SNP loci))
#The maximum number of heterozygotes per window was 2 (homozyg-window-het 2).                     # maxOppWindow = 2
#Minimum SNP count for each RoH was 25 (homozyg-snp 25)                                           # minSNP = 25  
#and the minimum size was set to 50kb (homozyg-kb 50).                                            # minLengthBps = 50000 
#We allowed 10 missing sites per window (intermediate filtering - homozyg-window-missing 10).     # maxMissWindow = 10   !!!!          
#For the maximum number of heterozygote sites within a RoH, we allowed 3 (homozyg-het3).          # maxOppRun = 3


#### when estimating FROH
#FROH was estimated for RoH > 100 Kilobases (Kb), 
#RoH > 500 Kb or RoH > 1 Megabase (Mb) for samples with average coverage 5X. 
#R0H > 100 Kb and less than 1 Mb result from background inbreeding due to drift 
#whereas R0H > 1 Mb result from recent 295 consanguineous mating (Ceballos et al., 2018).


#OBS checking the plink defaults, - I assume if it is not stated - the default settings/thresholds have been used ! #### OBS! 

#SlidingRuns calcutation 





###I have marked out all other runs As I try to run muliple at one time, and not max out memory allocated.  

# #SlidingRuns calcutation 

# slidingRuns_Whitla_minlength <- slidingRUNS.run(
#   genotypeFile = genotypeFilePath, 
#   mapFile = mapFilePath, 
#   windowSize = 100, 
#   threshold = 0.05,                        #the threshold of overlapping windows of the same state (homozygous/heterozygous) to call a SNP in a RUN (default = 0.05)
#   minSNP = 25, 
#   ROHet = FALSE, 
#   maxOppWindow = 2,
#   maxMissWindow = 10,
#   maxGap = 10000,                           # OBS the default in plink is 1000 There fo I run this         
#   minLengthBps = 10000, 
#   minDensity = 1/10^3,                   # SNP/kbps isnt this the same at the gap threshold??? -- (At least accunts for the same ish)  
#   maxOppRun = 5,                         # 
#   maxMissRun = NULL                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
# )

# #Print resulting table to a file

# output_file_name <- paste0(Species, "_slidingRuns_minlength10000_max5opp_10000gap.txt")
# write.table(slidingRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, output_file_name), sep = "\t", row.names = FALSE, col.names = TRUE)


# #Calculate FROH

# # FROH_sliding_whitla_minlength <- Froh_inbreeding(slidingRuns_Whitla_minlength, mapFile = mapFilePath, genome_wide = TRUE)
# # write.table(FROH_sliding_whitla_minlength, file = paste0(OUTPUT_PATH, "/FROH_SLIDING_whitla_minlength10000_max5opp_100000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)


# #SlidingRuns calcutation 

# Species_slidingRuns_Whitla_minlength <- slidingRUNS.run(
#   genotypeFile = genotypeFilePath, 
#   mapFile = mapFilePath, 
#   windowSize = 100, 
#   threshold = 0.05,                        #the threshold of overlapping windows of the same state (homozygous/heterozygous) to call a SNP in a RUN (default = 0.05)
#   minSNP = 100, 
#   ROHet = FALSE, 
#   maxOppWindow = 2,
#   maxMissWindow = 10,
#   maxGap = 100000,                           # OBS the default in plink is 1000 There fo I run this         
#   minLengthBps = 10000, 
#   minDensity = 1/10^3,                   # SNP/kbps isnt this the same at the gap threshold??? 
#   maxOppRun = 5,                         # 
#   maxMissRun = NULL                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
# )

# #Print resulting table to a file

# output_file_name <- paste0(Species, "_slidingRuns_minlength10000_max5opp_100000gap.txt")
# write.table(slidingRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, output_file_name), sep = "\t", row.names = FALSE, col.names = TRUE)



# #SlidingRuns calcutation 

# slidingRuns_Whitla_minlength <- slidingRUNS.run(
#   genotypeFile = genotypeFilePath, 
#   mapFile = mapFilePath, 
#   windowSize = 100, 
#   threshold = 0.05,                        #the threshold of overlapping windows of the same state (homozygous/heterozygous) to call a SNP in a RUN (default = 0.05)
#   minSNP = 100, 
#   ROHet = FALSE, 
#   maxOppWindow = 2,
#   maxMissWindow = 10,
#   maxGap = 100000,                           # OBS the default in plink is 1000 There fo I run this         
#   minLengthBps = 10000, 
#   minDensity = 1/10^3,                   # SNP/kbps isnt this the same at the gap threshold??? 
#   maxOppRun = 3,                         # 
#   maxMissRun = NULL                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
# )


# #Print resulting table to a file

# output_file_name <- paste0(Species, "_slidingRuns_minlength10000_max3opp_100000gap.txt")
# write.table(slidingRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, output_file_name), sep = "\t", row.names = FALSE, col.names = TRUE)



# Species_slidingRuns_Whitla_minlength <- slidingRUNS.run(
#   genotypeFile = genotypeFilePath, 
#   mapFile = mapFilePath, 
#   windowSize = 100, 
#   threshold = 0.05,                        #the threshold of overlapping windows of the same state (homozygous/heterozygous) to call a SNP in a RUN (default = 0.05)
#   minSNP = 100, 
#   ROHet = FALSE, 
#   maxOppWindow = 2,
#   maxMissWindow = 10,
#   maxGap = 100000,                           # OBS the default in plink is 1000 There fo I run this         
#   minLengthBps = 10000, 
#   minDensity = 1/10^3,                   # SNP/kbps isnt this the same at the gap threshold??? 
#   maxOppRun = 10,                         # 
#   maxMissRun = NULL                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
# )


# #Print resulting table to a file

# output_file_name <- paste0(Species, "_slidingRuns_minlength10000_max3opp_100000gap.txt")
# write.table(slidingRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, output_file_name), sep = "\t", row.names = FALSE, col.names = TRUE)
