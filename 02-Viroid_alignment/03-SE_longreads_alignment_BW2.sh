#!/bin/bash
#SBATCH --ntasks=9               # Number of task
#SBATCH --cpus-per-task=6               # Number of cpus
#SBATCH -t 1-00:00:00       # Runtime in minutes.
#SBATCH --qos short         # The QoS to submit the job.
#SBATCH --mem-per-cpu=5G           # Memory per cpu in G (see also --mem-per-cpu)
#SBATCH -o SE_BW2_long_%j.log # Standard output goes to this file

################################################################################
#                       04-alignment_longreads
#
#   This script execute an alignment with bowtie endtoend with the bbmerge sequences
#
################################################################################
# Check if INDEX directory exist

path_in='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Results/01-Viroid_alignment/02-BBmerge/01-Unidas'
ref_dir='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Additional_info'
path_out='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2'

# Create output fields
if [ ! -d "$path_out" ]; then
    echo "The output field does not exist. Creating..."
    mkdir "$path_out"
    echo "Successfully created field."
else
    echo "Output field already exist."
fi

if [ ! -d "$ref_dir/Genome_viroid/Index_bw2" ]
then
        mkdir -p $ref_dir/Genome_viroid/Index_bw2
        srun -N1 -n1 -c$SLURM_CPUS_PER_TASK --quiet --exclusive bowtie2-build  --threads 6 $ref_dir/Genome_viroid/HSVd_reference_forward_dimero.fasta $ref_dir/Genome_viroid/Index_bw2/reference
fi

# Create output directories
mkdir -p $path_out/01-Sam_files
mkdir -p $path_out/02-Aligned_sequences
mkdir -p $path_out/03-Unaligned_sequences


# List species directories
sample_list=$( ls ${path_in} )

# Iterate files list
for sample in $sample_list
do
    echo "Aligning $sample"
	srun -N1 -n1 -c$SLURM_CPUS_PER_TASK --quiet --exclusive bowtie2 -x $ref_dir/Genome_viroid/Index_bw2/reference \
        -U ${path_in}/${sample} \
        -S $path_out/01-Sam_files/${sample%.fastq}.sam\
        --al $path_out/02-Aligned_sequences/${sample} \
        --un $path_out/03-Unaligned_sequences/${sample} \
        --no-unal \
        -p 6 \
        --score-min L,0,-0.6 &
done
wait

################################################################################
#                         SUMMARY TABLE (SAM-BASED)
#
#   For each sample:
#     - Count number of aligned reads (non-unmapped records)
#     - Count how many are forward vs reverse (FLAG bit 0x10)
#     - Compute % forward and % reverse among aligned reads
#   Output: TSV file at:
#     $path_out/bowtie2_alignment_long_summary.tsv
################################################################################

summary_file="$path_out/bowtie2_alignment_long_summary.tsv"
echo -e "Sample\tAligned_reads\tForward_reads\tReverse_reads\tForward_pct\tReverse_pct" > "$summary_file"

for sample in $sample_list
do
    sam_file="$path_out/01-Sam_files/${sample%.fastq}.sam"

    if [ ! -f "$sam_file" ]; then
        echo "WARNING: SAM file not found for sample ${sample%.fastq}, skipping..."
        continue
    fi

    awk -v s="$sample" '
        BEGIN {
            total = 0;
            fwd = 0;
            rev = 0;
        }
        # Skip header lines
        /^@/ { next }

        {
            flag = $2;

            # Skip unmapped reads (FLAG 0x4)
            if (and(flag, 4)) {
                next;
            }

            total++;

            # FLAG 0x10: read is mapped to reverse strand
            if (and(flag, 16)) {
                rev++;
            } else {
                fwd++;
            }
        }
        END {
            fpct = (total > 0) ? (100.0 * fwd / total) : 0;
            rpct = (total > 0) ? (100.0 * rev / total) : 0;
            printf "%s\t%d\t%d\t%d\t%.2f\t%.2f\n", s, total, fwd, rev, fpct, rpct;
        }
    ' "$sam_file" >> "$summary_file"

done

echo "Summary table written to: $summary_file"

exit 0
