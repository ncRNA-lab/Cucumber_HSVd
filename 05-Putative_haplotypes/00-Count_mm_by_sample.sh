#!/usr/bin/env bash
set -euo pipefail

# ==== INPUT AND OUTPUT PATHS ====
PATH_IN="/home/marnuesa/Documentos/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2/01-Sam_files"
PATH_OUT="/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes"
R_SCRIPT="/home/marnuesa/Documentos/Cucumber_HSVd/Scripts/05-Putative_haplotypes/Count_mm_plots.R"


mkdir -p "${PATH_OUT}/00-Number_mm"

for sample in "${PATH_IN}"/*.sam; do

  name=$(basename "$sample" .sam)

  echo "[INFO] Processing ${name}..."

  awk '
  BEGIN { OFS="\t" }

  # saltar cabeceras SAM
  $1 ~ /^@/ { next }

  {
    seq = $10
    is_reverse = ($2 % 32 >= 16)

    # extraer NM tag (mismatches)
    if (match($0, /NM:i:([0-9]+)/, a)) {
      mm = a[1]

      counts[mm]++

      if (is_reverse)
        counts_r[mm]++
      else
        counts_f[mm]++

      if (seq ~ /N|n/)
        counts_N[mm]++

      if (length(seq) < 110) 
        count_short_seq[mm]++
    }
  }

  END {
    # cabecera de la tabla
    print "Mismatches", "Count", "Count_F", "Count_R", "count_wN", "count_less_110nt"

    for (mm in counts) {
      c  = (mm in counts   ? counts[mm]   : 0)
      cf = (mm in counts_f ? counts_f[mm] : 0)
      cr = (mm in counts_r ? counts_r[mm] : 0)
      cN = (mm in counts_N ? counts_N[mm] : 0)
      cL = (mm in count_short_seq ? count_short_seq[mm] : 0)
      print mm, c, cf, cr, cN, cL
    }
  }
' "$sample" > "${PATH_OUT}/00-Number_mm/${name}_mm_counts.txt"

done


# ==== GENERATE PLOTS ====

echo "[INFO] Generating mismatch plots..."

Rscript "${R_SCRIPT}" "${PATH_OUT}"

echo "[INFO] Analysis completed successfully."