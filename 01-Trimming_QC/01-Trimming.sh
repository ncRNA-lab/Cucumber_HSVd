#!/bin/bash
#SBATCH --ntasks=10               # Number of task
#SBATCH --cpus-per-task=20               # Number of cpus
#SBATCH -t 1-00:00:00       # Runtime in minutes.
#SBATCH --qos short         # The QoS to submit the job.
#SBATCH --mem-per-cpu=5G           # Memory per cpu in G (see also --mem-per-cpu)
#SBATCH -o Trimming_%j.log # Standard output goes to this file


################################################################################
#
#               01-Trimming.sh
#   This program trims the sequences from a
#   specific library using the fastp program.
#   Arguments:
#       Fastq.gz file path
#       Output directory path
#       Path to the file with Illumina adapters.
#
################################################################################
module load biotools

# PATHs
path_in='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Libraries/01.RawData'
path_raw='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Libraries/01.RawData_join'
path_out='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Libraries/02.CleanData'
report_dir='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Libraries/Report_fastp'
path_adapters='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Additional_info/all_adapters.fa'

# Create output fields
if [ ! -d "$path_out" ]; then
    echo "The output field does not exist. Creating..."
    mkdir -p "$path_out"
    echo "Successfully created field."
else
    echo "Output field already exist."
fi

# Create output fields
if [ ! -d "$path_raw" ]; then
    echo "The raw field does not exist. Creating..."
    mkdir -p "$path_raw"
    echo "Successfully created field."
else
    echo "raw field already exist."
fi

# Create output fields
if [ ! -d "$report_dir" ]; then
    echo "The raw field does not exist. Creating..."
    mkdir -p "$report_dir"
    echo "Successfully created field."
else
    echo "raw field already exist."
fi


# List species directories
#sample_list=$( ls ${path_in}/ )
sample_list="HED4 HEE2 HEF2"

# Iterate files list
for sample in $sample_list
do
        # Check if directory already exists
    if [ ! -d "${path_raw}/${sample}" ]; then
        
        echo "Directory ${path_raw}/${sample} does NOT exist. Creating and processing files..."
        mkdir -p ${path_raw}/${sample}

        # Check if there are multiple files ending with 1.fq.gz
        files_1=(${path_in}/${sample}/*1.fq.gz)
        if [ ${#files_1[@]} -gt 1 ]; then

            echo "There is more than one file ending with 1.fq.gz in $sample sample, merging files..."
            cat ${path_in}/${sample}/*1.fq.gz > ${path_raw}/${sample}/${sample}_1.fq.gz
        else
            echo "There is not more than one file ending with 1.fq.gz in $sample sample"
            cp ${path_in}/${sample}/*1.fq.gz ${path_raw}/${sample}/${sample}_1.fq.gz
        fi

        # Check if there are multiple files ending with 2.fq.gz
        files_2=(${path_in}/${sample}/*2.fq.gz)
        if [ ${#files_2[@]} -gt 1 ]; then
            echo "There is more than one file ending with 2.fq.gz in $sample sample, merging files..."
            cat ${path_in}/${sample}/*2.fq.gz > ${path_raw}/${sample}/${sample}_2.fq.gz
        else
            echo "There is not more than one file ending with 2.fq.gz in $sample sample"
            cp ${path_in}/${sample}/*2.fq.gz ${path_raw}/${sample}/${sample}_2.fq.gz
        fi

        # Trimming
        srun -N1 -n1 -c$SLURM_CPUS_PER_TASK --quiet --exclusive fastp --adapter_fasta $path_adapters \
            -i ${path_raw}/${sample}/${sample}_1.fq.gz -I ${path_raw}/${sample}/${sample}_2.fq.gz \
        -o ${path_out}/${sample}_1.fq.gz -O ${path_out}/${sample}_2.fq.gz \
        --length_required 110 --thread 20 \
        --cut_front --cut_front_window_size 1 --cut_front_mean_quality 3 \
        --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 \
        --trim_poly_x --poly_x_min_len 10 \
        --n_base_limit 0 \
        -j "${report_dir}/${sample}.fastp.json" \
        -h "${report_dir}/${sample}.fastp.html" \
        -R "fastp report — ${sample}" &
    
    else
        echo "Directory ${path_raw}/${sample} already exists. Skipping file merging/copying."
    fi

done
wait

# Create directories to each pair of samples
cd $path_out

for sample in $sample_list;
do
	mkdir ${sample}
	mv ${sample}* ${sample}/

done

exit 0
