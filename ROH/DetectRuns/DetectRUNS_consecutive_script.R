#Rscript for running detectRUNS

#First go at running detectRUNS
#input files af plink created .map and .ped
#

# Access variables set in the bash script (RUN_GONE.sh) as  environment variables
DIR <- Sys.getenv("DIR")
genotypeFilePath <- Sys.getenv("genotypeFilePath")
mapFilePath <- Sys.getenv("mapFilePath")
OUTPUT_PATH <- Sys.getenv("OUTPUT_PATH")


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



consecutiveRuns_Whitla_minlength <- consecutiveRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath,  
  ROHet = FALSE,
  maxGap = 10000,                        # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = 100000,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = 3,                         # 
  maxMissRun = NULL,
  minSNP = 25                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)


#Print resulting table to a
write.table(consecutiveRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, "/consecutiveRuns_minlength100000_max3opp_10000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)


consecutiveRuns_Whitla_minlength <- consecutiveRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath,  
  ROHet = FALSE,
  maxGap = 10000,                        # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = 10000,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = 3,                         # 
  maxMissRun = NULL,
  minSNP = 25                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)


#Print resulting table to a
write.table(consecutiveRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, "/consecutiveRuns_minlength10000_max3opp_10000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)


consecutiveRuns_Whitla_minlength <- consecutiveRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath,  
  ROHet = FALSE,
  maxGap = 100000,                        # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = 10000,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = 3,                         # 
  maxMissRun = NULL,
  minSNP = 25                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)


#Print resulting table to a
write.table(consecutiveRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, "/consecutiveRuns_minlength10000_max3opp_100000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)


consecutiveRuns_Whitla_minlength <- consecutiveRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath,  
  ROHet = FALSE,
  maxGap = 100000,                        # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = 100000,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = 3,                         # 
  maxMissRun = NULL,
  minSNP = 25                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)


#Print resulting table to a
write.table(consecutiveRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, "/consecutiveRuns_minlength100000_max3opp_100000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)




consecutiveRuns_Whitla_minlength <- consecutiveRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath,  
  ROHet = FALSE,
  maxGap = 10000,                        # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = 100000,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = 5,                         # 
  maxMissRun = NULL,
  minSNP = 25                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)


#Print resulting table to a
write.table(consecutiveRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, "/consecutiveRuns_minlength100000_max5opp_10000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)



consecutiveRuns_Whitla_minlength <- consecutiveRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath,  
  ROHet = FALSE,
  maxGap = 10000,                        # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = 10000,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = 5,                         # 
  maxMissRun = NULL,
  minSNP = 25                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)


#Print resulting table to a
write.table(consecutiveRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, "/consecutiveRuns_minlength10000_max3opp_10000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)



consecutiveRuns_Whitla_minlength <- consecutiveRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath,  
  ROHet = FALSE,
  maxGap = 100000,                        # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = 10000,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = 5,                         # 
  maxMissRun = NULL,
  minSNP = 25                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)


#Print resulting table to a
write.table(consecutiveRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, "/consecutiveRuns_minlength10000_max5opp_100000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)


consecutiveRuns_Whitla_minlength <- consecutiveRUNS.run(
  genotypeFile = genotypeFilePath, 
  mapFile = mapFilePath,  
  ROHet = FALSE,
  maxGap = 100000,                        # OBS the default in plink is 1000 There fo I run this         
  minLengthBps = 100000,                   # SNP/kbps isnt this the same at the gap threshold??? 
  maxOppRun = 5,                         # 
  maxMissRun = NULL,
  minSNP = 25                      # I put NULL as to avoid this filter - This is because it is not a threshold used by Whitla !! 
)


#Print resulting table to a
write.table(consecutiveRuns_Whitla_minlength, file = paste0(OUTPUT_PATH, "/consecutiveRuns_minlength100000_max5opp_100000gap.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)