#!/bin/bash
#SBATCH --ntasks=9               # Number of task
#SBATCH --cpus-per-task=9               # Number of cpus
#SBATCH -t 0-12:00:00       # Runtime in minutes.
#SBATCH --qos short         # The QoS to submit the job.
#SBATCH --mem=10G           # Memory per cpu in G (see also --mem-per-cpu)
#SBATCH -o pre-fastqc_%j.log # Standard output goes to this file

################################################################################
#                       00-PreFastQC.sh
#
#   This script execute fastqc to do a preliminar quality control with
#   Raw data
#
################################################################################
#MODULE
module load biotools

#PATHs
path_in='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Libraries/01.RawData'
path_out='/storage/ncRNA/home_members/nuezsal/Cucumber_HSVd/Results/00-QC/01-PreFastQC'

# Create output fields
if [ ! -d "$path_out" ]; then
    echo "The output field does not exist. Creating..."
    mkdir -p "$path_out"
    echo "Successfully created field."
else
    echo "Output field already exist."
fi

# Execute
srun -n 1 -c$SLURM_CPUS_PER_TASK -Q --exclusive fastqc ${path_in}/*/*fq.gz -t 9 -o ${path_out} &
wait