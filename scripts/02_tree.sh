#!/usr/bin/env bash
# 02_tree.sh
# Infers separate maximum-likelihood trees from the ITS and trnH-psbA alignments.
# Model: chosen by ModelFinder (-m MFP)
# Support: 1000 ultrafast bootstrap (-B) + 1000 SH-aLRT (-alrt)
# Input:  results/alignments/{ITS,trnH-psbA}.aln.fasta
# Output: results/trees/{ITS,trnH-psbA}.*
set -euo pipefail

OUT=results/trees
OUTGROUP=Tanacetopsis_eriobasis,Sclerorhachis_platyrhachis
SEED=12345
mkdir -p "$OUT"

for marker in ITS trnH-psbA; do
    echo "Building tree: $marker"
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
