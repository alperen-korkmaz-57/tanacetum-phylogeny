#!/usr/bin/env bash
# 02_tree.sh
# ITS ve trnH-psbA hizalamalarından ayrı ayrı maksimum olabilirlik ağaçları kurar.
# Model: ModelFinder ile seçiliyor (-m MFP)
# Destek: 1000 ultrafast bootstrap (-B) + 1000 SH-aLRT (-alrt)
# Girdi:  results/alignments/{ITS,trnH-psbA}.aln.fasta
# Çıktı:  results/trees/{ITS,trnH-psbA}.*
set -euo pipefail

OUT=results/trees
OUTGROUP=Tanacetopsis_eriobasis,Sclerorhachis_platyrhachis
SEED=12345
mkdir -p "$OUT"

for marker in ITS trnH-psbA; do
    echo "Ağaç kuruluyor: $marker"
    iqtree2 -s "results/alignments/${marker}.aln.fasta" \
        -m MFP \
        -B 1000 \
        -alrt 1000 \
        -o "$OUTGROUP" \
        -seed "$SEED" \
        -T AUTO \
        --prefix "$OUT/${marker}"
    echo "  -> $OUT/${marker}.treefile"
done
