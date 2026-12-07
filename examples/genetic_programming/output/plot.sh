#!/usr/bin/env bash
set -euo pipefail

# Verifica che sia stato passato il file .dat come primo argomento
if [[ $# -lt 1 ]]; then
    echo "Errore: devi specificare il file .dat in input." >&2
    echo "Uso: $0 <file_dati.dat> [file_output.png]" >&2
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

# Funzione helper per estrarre valori dai metadati '#   Chiave : Valore'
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

# Costruisce il sottotitolo dinamico se i metadati sono presenti
SUBTITLE=""
if [[ -n "$GENS" || -n "$POP" || -n "$RMSE" || -n "$FITNESS" ]]; then
    SUBTITLE="\\n{/*0.85 Gen: ${GENS:-N/A} | Pop: ${POP:-N/A} | Samples: ${SAMPLES:-N/A} | Fitness: ${FITNESS:-N/A} | RMSE: ${RMSE:-N/A}}"
else
    SUBTITLE="\\n{/*0.85 (${FILE_NAME})}"
fi

# Genera il grafico con gnuplot
gnuplot <<EOF
set terminal pngcairo size 1100,750 enhanced font 'Sans,11'
set output '${OUTPUT_FILE}'
set multiplot layout 2,1 title "Linear Genetic Programming - Symbolic Regression${SUBTITLE}"

set grid
set ylabel 'f(x)'
plot '${INPUT_FILE}' using 1:2 with lines lw 2 lc rgb '#1f77b4' title 'Target', \
     '${INPUT_FILE}' using 1:3 with linespoints pt 7 ps 0.6 lc rgb '#d62728' title 'GP Evolved'

set xlabel 'x'
set ylabel '|Target - GP|'
plot '${INPUT_FILE}' using 1:4 with filledcurves y1=0 lc rgb '#ff7f0e' title 'Absolute Error'

unset multiplot
EOF

echo "Grafico salvato in: ${OUTPUT_FILE}"