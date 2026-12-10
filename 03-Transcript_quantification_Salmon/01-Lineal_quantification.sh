#!/bin/bash
#SBATCH --ntasks=5               # Number of task
#SBATCH --cpus-per-task=10                # Number of cpus
#SBATCH -t 1-00:00:00       # Runtime in minutes.
#SBATCH --qos short         # The QoS to submit the job.
#SBATCH --mem=25G           # Memory per cpu in G (see also --mem-per-cpu)
#SBATCH -o salmon_lineal_%j.log  # Standard output goes to this file

################################################################################
#
#               01-Salmon_index.sh
#   This program create a Salmon index using the Melon genome v4 of Cucurbit 
#   genomic web v2.0
#
#   Author: Marta Núñez Salvador
#   Date: 02/10/2024
#   Version: 1.1 
#
################################################################################

# MODULES
module load anaconda
source activate group_sRNA

# PATHs
path_in="/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Libraries/02.CleanData"
path_out="/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Results/02-Transcripts_quantification"
path_genome=/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Additional_info/Genome_cucumber
path_isalmon=$path_genome/Index_salmon

# # Create output fields
# if [ ! -d "$path_out" ]; then
#     echo "The output field does not exist. Creating..."
#     mkdir -p "$path_out"
#     mkdir -p "$path_out/01-Salmon"
#     echo "Successfully created field."
# else
#     echo "Output field already exist."
# fi

# if [ ! -d "$path_isalmon" ]; then

#     mkdir -p $path_isalmon
#     # Use the entire genome as decoy sequence
#     grep "^>" "$path_genome/Cucumber_refseq_genome.fna" | cut -d " " -f 1 | sed 's/>//g' > "$path_isalmon/decoys.txt"

#     # Along with the list of decoys salmon also needs the concatenated transcriptome and 
#     # genome reference file for index
#     cat "$path_genome/Cucumber_refseq_mRNA.fna" "$path_genome/Cucumber_refseq_genome.fna" > "$path_isalmon/gentrome.fa"

#     # Create the salmon index
#     srun -N 1 -n 1 -c$SLURM_CPUS_PER_TASK -Q --exclusive salmon index -t "$path_isalmon/gentrome.fa" -i "$path_isalmon/Index" -d "$path_isalmon/decoys.txt"
# fi

# samples_list=$(ls $path_in)


# for sample in $samples_list; do
# 	echo -e "Processing sample ${sample}\n"
# 	srun -N 1 -n 1 -c $SLURM_CPUS_PER_TASK -Q --exclusive salmon quant -i $path_isalmon/Index -l A \
#          -1 ${path_in}/${sample}/${sample}_1.fq.gz \
#          -2 ${path_in}/${sample}/${sample}_2.fq.gz \
#          -p 8 --validateMappings -o ${path_out}/01-Salmon/${sample} &
# done
# wait

# echo "Salmon quantification finished. Running tximport..."

# Run tximport and generate count matrix
srun -N 1 -n 1 -c $SLURM_CPUS_PER_TASK -Q --exclusive Rscript Salmon_tximport.R \
    $path_out
    
    
