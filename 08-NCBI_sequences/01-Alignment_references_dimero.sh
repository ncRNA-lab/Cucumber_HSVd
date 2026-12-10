#!/usr/bin/env bash
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pysam

# ==============================================================================
# PATHS
# ==============================================================================

REF="/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/Genome_viroid/"  # prefijo índice bowtie2
FASTA_DIR="/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/NCBI_seq"
NCBI_path="/home/marnuesa/Documentos/Cucumber_HSVd/Results/08-NCBI_align"
ALIGN_DIR="${NCBI_path}/01-Alignment_dim"
REF_FASTA="/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/Genome_viroid/HSVd_reference_forward_dimero.fasta"
PYTHON_SCRIPT="/home/marnuesa/Documentos/Cucumber_HSVd/Scripts/08-NCBI_sequences/Coverage_mm.py"

THREADS=6

# ==============================================================================
# ALIGN AND CREATE BAM FILES
# ==============================================================================

mkdir -p "$ALIGN_DIR" 

if [[ ! -f "${REF_FASTA}.fai" ]]; then
  echo "[INFO] Indexando referencia FASTA para samtools faidx..."
  samtools faidx "$REF_FASTA"
fi

fasta_to_fastq() {
  local in_fa="$1"
  local out_fq="$2"

  awk '
    BEGIN{RS=">"; ORS=""; FS="\n"}
    NR>1{
      header=$1; sub(/\r$/,"",header)
      seq=""
      for(i=2;i<=NF;i++){ gsub(/\r/,"",$i); seq=seq $i }
      if(seq=="") next
      gsub(/[ \t].*$/,"",header)
      qual=""
      for(j=1;j<=length(seq);j++) qual=qual "I"
      print "@" header "\n" seq "\n+\n" qual "\n"
    }
  ' "$in_fa" > "$out_fq"
}

echo "[INFO] FASTA -> FASTQ -> bowtie2 -> BAM..."

if [ ! -d "$REF/Index_bw2" ]
then
  mkdir -p "$REF/Index_bw2"
  bowtie2-build --threads 6 "$REF_FASTA" "$REF/Index_bw2/reference"
fi

mkdir -p "$ALIGN_DIR"/{00-Fastq_dummy,01-Sam_files,02-Aligned_seq,04-Bam_files,logs}

for in_fasta in "$FASTA_DIR"/*; do
    ft="$(basename "$in_fasta" .fasta)"
    [[ -f "$in_fasta" ]] || { echo "[WARN] No existe: $in_fasta (se omite)"; continue; }

    fastq_dummy="$ALIGN_DIR/00-Fastq_dummy/${ft}.fastq"
    sam_out="$ALIGN_DIR/01-Sam_files/${ft}.sam"
    fastq_out="$ALIGN_DIR/02-Aligned_seq/${ft}.fastq"
    bam_out="$ALIGN_DIR/04-Bam_files/${ft}.sorted.bam"
    log_out="$ALIGN_DIR/logs/${ft}.bowtie2.log"

    echo "[INFO] $ft : creando FASTQ dummy"
    fasta_to_fastq "$in_fasta" "$fastq_dummy"

    echo "[INFO] $ft : bowtie2"
    bowtie2 -x "$REF/Index_bw2/reference" \
      -U "$fastq_dummy" \
      -S "$sam_out" \
      --al "$fastq_out" \
      --no-unal \
      -p "$THREADS" \
      --score-min L,0,-0.6 \
      2> "$log_out"

    samtools view -b "$sam_out" | samtools sort -o "$bam_out" -
    samtools index "$bam_out"
  done

# ==============================================================================
# RUN PYTHON SCRIPT
# ==============================================================================

echo "[INFO] Starting haplotypes table analysis..."

python3 "${PYTHON_SCRIPT}" \
    "${ALIGN_DIR}/04-Bam_files/" \
    "${NCBI_path}/02-Coverage_mm" \
    297

echo "[INFO] Analysis completed successfully."