#!/usr/bin/env bash
set -euo pipefail

# Verifica che sia stato passato il file CSV come primo argomento
if [[ $# -lt 1 ]]; then
    echo "Errore: devi specificare il file CSV in input." >&2
    echo "Uso: $0 <file_dati.csv> [file_output.png]" >&2
    exit 1
fi

INPUT_FILE="$1"
OUTPUT_FILE="${2:-${INPUT_FILE%.*}.png}"
FILE_NAME="$(basename "$INPUT_FILE")"

# Verifica che il file dati esista
if [[ ! -f "$INPUT_FILE" ]]; then
    echo "Errore: file '$INPUT_FILE' non trovato." >&2
    exit 1
fi

# Funzione helper per estrarre eventuali metadati '#   Chiave : Valore'
extract_meta() {
    local key="$1"
    awk -F':' -v k="$key" '
        /^#/ && $1 ~ k {
            val = $2
            sub(/^[ \t]+/, "", val)
            sub(/[ \t(].*$/, "", val)
            print val
            exit
        }
    ' "$INPUT_FILE"
}

GENS="$(extract_meta "Generations")"
POP="$(extract_meta "Population Size")"
SAMPLES="$(extract_meta "Num Samples")"
FITNESS="$(extract_meta "Best Fitness")"
RMSE="$(extract_meta "Final RMSE")"

# Se non ci sono metadati '#', ricava statistiche rapide dall'ultima riga valida del CSV
if [[ -z "$GENS$POP$SAMPLES$FITNESS$RMSE" ]]; then
    LAST_STATS="$(awk -F',' '
        NR > 1 && NF >= 5 && $1 != "" && $2 != "" && $3 != "" && $4 != "" && $5 != "" {
            gen = $1; maxv = $2; minv = $3; meanv = $4; stdv = $5
        }
        END {
            if (gen != "") printf "%s|%.4f|%.4f|%.4f", gen, maxv, meanv, stdv
        }
    ' "$INPUT_FILE")"

    IFS='|' read -r LAST_GEN LAST_MAX LAST_MEAN LAST_STD <<< "$LAST_STATS"
    if [[ -n "${LAST_GEN:-}" ]]; then
        SUBTITLE="\\n{/*0.85 (${FILE_NAME}) | Gen: ${LAST_GEN} | Last Max: ${LAST_MAX} | Last Mean: ${LAST_MEAN} | Last Std Dev: ${LAST_STD}}"
    else
        SUBTITLE="\\n{/*0.85 (${FILE_NAME})}"
    fi
else
    SUBTITLE="\\n{/*0.85 Gen: ${GENS:-N/A} | Pop: ${POP:-N/A} | Samples: ${SAMPLES:-N/A} | Fitness: ${FITNESS:-N/A} | RMSE: ${RMSE:-N/A}}"
fi

# Genera il grafico con gnuplot
gnuplot <<EOF
set terminal pngcairo size 1100,750 enhanced font 'Sans,11'
set output '${OUTPUT_FILE}'
set datafile separator ","
set datafile missing "NaN"

set multiplot layout 2,1 title "Evolution by Generation${SUBTITLE}"

set grid
set key bottom right box opaque
set ylabel 'Value'
plot '${INPUT_FILE}' skip 1 using 1:(\$4-\$5):(\$4+\$5) with filledcurves lc rgb '#a6bddb' fs transparent solid 0.35 title 'Mean ± Std Dev', \
     '${INPUT_FILE}' skip 1 using 1:4 with lines lw 2 lc rgb '#1f78b4' title 'Mean', \
     '${INPUT_FILE}' skip 1 using 1:2 with lines lw 1.5 dt 2 lc rgb '#2ca02c' title 'Max', \
     '${INPUT_FILE}' skip 1 using 1:3 with lines lw 1.5 dt 3 lc rgb '#d62728' title 'Min'

unset key
set xlabel 'Generation'
set ylabel 'Std Dev'
plot '${INPUT_FILE}' skip 1 using 1:5 with filledcurves y1=0 lc rgb '#ff7f0e' fs transparent solid 0.7 title 'Std Dev'

unset multiplot
EOF

echo "Grafico salvato in: ${OUTPUT_FILE}"