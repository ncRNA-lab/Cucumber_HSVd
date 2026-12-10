#!/bin/bash

FASTA_FILE="/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/02-Reframe_fasta/Reframed_sequences.fasta"
OUTPATH="/home/marnuesa/Documentos/Cucumber_HSVd/Results/09-Secundary_structure/03-Free_energy"

       
mkdir -p "$OUTPATH"
OUTFILE="$OUTPATH/Quasispecies_free_energy.txt"

echo -e "ID\tMFE\tENSEMBLE\tDIVERSITY\tFREQ_MFE\tCENTROID_E\tCENTROID_D\tMEA_E\tMEA_ACC" > "$OUTFILE"

(
cd "$OUTPATH" || exit 1
RNAfold --MEA -p --circ < "$FASTA_FILE"
) | awk '
BEGIN {
    id=""; mfe=""; ensemble=""; diversity=""; freq="";
    centroid_e=""; centroid_d="";
    mea_e=""; mea_acc="";
    got_mfe=0;
}

# Cabecera FASTA: >ID
/^>/ {
    id = $1;
    sub(/^>/, "", id);   # quita el >
    # reinicia valores para esta secuencia
    mfe=""; ensemble=""; diversity=""; freq="";
    centroid_e=""; centroid_d="";
    mea_e=""; mea_acc="";
    got_mfe=0;
}

# Primera línea de estructura con energía entre paréntesis: MFE
/\(-?[0-9.]+\)[[:space:]]*$/ && !got_mfe {
    if (match($0, /\((-?[0-9.]+)\)[[:space:]]*$/, m)) {
        mfe = m[1];
        got_mfe = 1;
    }
}

# Línea de estructura con energía de ensemble entre corchetes
/\[-?[0-9.]+\][[:space:]]*$/ {
    if (match($0, /\[(-?[0-9.]+)\][[:space:]]*$/, m)) {
        ensemble = m[1];
    }
}

# Línea del centróide: {... d=...}
/d=/ {
    if (match($0, /\{(-?[0-9.]+) d=([0-9.]+)\}/, m)) {
        centroid_e = m[1];
        centroid_d = m[2];
    }
}

# Línea MEA: {... MEA=...}
/MEA=/ {
    if (match($0, /\{(-?[0-9.]+) MEA=([0-9.]+)\}/, m)) {
        mea_e   = m[1];
        mea_acc = m[2];
    }
}

# Línea final: frequency of mfe structure in ensemble X; ensemble diversity Y
/frequency of mfe structure in ensemble/ {
    freq = $7;             # 0.00027567;
    gsub(/;/, "", freq);   # quita el ;
    diversity = $10;       # 72.26

    if (id != "") {
        print id "\t" mfe "\t" ensemble "\t" diversity "\t" freq \
            "\t" centroid_e "\t" centroid_d "\t" mea_e "\t" mea_acc;
    }
}
' >> "$OUTFILE"
