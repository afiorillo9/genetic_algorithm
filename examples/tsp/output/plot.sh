#!/usr/bin/env bash
set -euo pipefail

# Verifica che graphviz (dot) sia installato
if ! command -v dot >/dev/null 2>&1; then
    echo "Errore: 'dot' (Graphviz) non è installato." >&2
    echo "Installalo con: sudo apt update && sudo apt install graphviz" >&2
    exit 1
fi

# Verifica che sia stato passato almeno un file .dot o una directory
if [[ $# -lt 1 ]]; then
    echo "Errore: specifica uno o più file .dot (oppure una directory)." >&2
    echo "Uso: $0 <file1.dot> [file2.dot ...] | <directory>" >&2
    exit 1
fi

# Espande eventuali directory passate come argomento in tutti i .dot contenuti
FILES=()
for arg in "$@"; do
    if [[ -d "$arg" ]]; then
        while IFS= read -r -d '' f; do
            FILES+=("$f")
        done < <(find "$arg" -maxdepth 1 -name "*.dot" -print0 | sort -z)
    elif [[ -f "$arg" ]]; then
        FILES+=("$arg")
    else
        echo "Attenzione: '$arg' non trovato, ignorato." >&2
    fi
done

if [[ ${#FILES[@]} -eq 0 ]]; then
    echo "Nessun file .dot trovato." >&2
    exit 1
fi

GENERATED=()
for dot_file in "${FILES[@]}"; do
    out_png="${dot_file%.*}.png"
    dot -Tpng -Gdpi=200 "$dot_file" -o "$out_png"
    echo "Renderizzato: $dot_file -> $out_png"
    GENERATED+=("$out_png")
done

# Apre le immagini generate (con fix GSETTINGS_SCHEMA_DIR per GNOME/eog)
if command -v xdg-open >/dev/null 2>&1; then
    for img in "${GENERATED[@]}"; do
        env -u GSETTINGS_SCHEMA_DIR xdg-open "$img" >/dev/null 2>&1 &
    done
fi