#!/bin/bash
#SBATCH --ntasks=10               # Number of task
#SBATCH --cpus-per-task=6               # Number of cpus
#SBATCH -t 1-00:00:00       # Runtime in minutes.
#SBATCH --qos short         # The QoS to submit the job.
#SBATCH --mem-per-cpu=5G           # Memory per cpu in G (see also --mem-per-cpu)
#SBATCH -o bbmerge_%j.log # Standard output goes to this file

################################################################################
#                       02-BBMerge.sh
#
#   This script execute bbmerge script were paired end reads are collapsed
#
################################################################################
module load anaconda
source activate group_sRNA

path_in='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Results/01-Viroid_alignment/01-PE_BW2/02-Aligned_sequences'
path_out='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Results/01-Viroid_alignment/02-BBmerge'

# # Create output fields
# if [ ! -d "$path_out" ]; then
#     echo "The output field does not exist. Creating..."
#     mkdir -p "$path_out"
#     echo "Successfully created field."
# else
#     echo "Output field already exist."
# fi

# mkdir -p $path_out/01-Unidas
# mkdir -p $path_out/02-No_Unidas

# samples=$(ls $path_in | awk -F'_' '{print $1}' | sort | uniq )

# for sample in $samples
# do
# 	# Execute bbmerge
# 	srun -N1 -n1 -c$SLURM_CPUS_PER_TASK --quiet --exclusive bbmerge.sh in1=$path_in/${sample}_1.fastq in2=$path_in/${sample}_2.fastq out=$path_out/01-Unidas/${sample}.fastq outu1=$path_out/02-No_Unidas/${sample}_1.fastq outu2=$path_out/02-No_Unidas/${sample}_2.fastq &
# done
# wait

# ################################################################################
# #                           SUMMARY TABLE
# #
# #   For each merged FASTQ in 01-Unidas:
# #     - Count total merged sequences (reads)
# #     - Count sequences with length > 250 bp and no Ns
# #     - Count sequences containing at least one N
# #
# #   Output: $path_out/bbmerge_summary.tsv  (tab-separated)
# ################################################################################

# summary_file="$path_out/bbmerge_summary.tsv"
# echo -e "Sample\tMerged_reads\tLen>250_noN\tReads_with_Ns" > "$summary_file"

# for sample in $samples
# do
#     merged_fastq="$path_out/01-Unidas/${sample}.fastq"

#     if [ ! -f "$merged_fastq" ]; then
#         echo "WARNING: Merged FASTQ not found for sample ${sample}, skipping..."
#         continue
#     fi

#     awk -v s="$sample" '
#         # In FASTQ, every 4th line starting at 2 is the sequence
#         BEGIN {
#             total = 0;
#             n_reads = 0;
#             long_noN = 0;
#         }
#         NR % 4 == 2 {
#             seq = $0
#             total++

#             # Count reads with Ns (upper or lower case)
#             if (seq ~ /N/) {
#                 n_reads++
#             }

#             # Count reads > 250 bp and without Ns
#             len = length(seq)
#             if (len > 250 && seq !~ /N/) {
#                 long_noN++
#             }
#         }
#         END {
#             printf "%s\t%d\t%d\t%d\n", s, total, long_noN, n_reads;
#         }
#     ' "$merged_fastq" >> "$summary_file"

# done

# echo "Summary table written to: $summary_file"

################################################################################
#
#   Execute a R script to generate barplots with the distribution of length
#
################################################################################
srun -N1 -n1 -c$SLURM_CPUS_PER_TASK --quiet --exclusive Rscript Length_plots.R \
  --input_dir "$path_out/01-Unidas" \
  --output_png "$path_out/Length_BBmerge"
  
exit 0

