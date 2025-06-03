#!/bin/bash
#SBATCH --account EcoGenetics
#SBATCH --partition normal
#SBATCH --mem-per-cpu 12G
#SBATCH --cpus-per-task 2

#cd /faststorage/project/EcoGenetics/BACKUP/museomics/Thymelicus_lineola || exit

cd /faststorage/project/EcoGenetics/general_workflow_outputs/museomics/alignments/Thymelicus_lineola/ || exit

find . -type f -name "*filtered.bam" -exec samtools index {} \;


# find /faststorage/project/EcoGenetics/general_workflow_outputs/museomics/alignments/Thymelicus_lineola/ -type f -name "*.bam" | while read bamfile; do
#   baifile="${bamfile}.bai"
#   if [ ! -f "$baifile" ] || [ "$bamfile" -nt "$baifile" ]; then
#     echo "Indexing $bamfile"
#     samtools index "$bamfile"
#   else
#     echo "Index file for $bamfile is up-to-date."
#   end
# done