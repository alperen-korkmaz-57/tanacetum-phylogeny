#!/usr/bin/env bash
# 01_align.sh
# Aligns ITS and trnH-psbA sequences with MAFFT L-INS-i.
# Input:  data/ITS.fasta, data/trnH-psbA.fasta
# Output: results/alignments/ITS.aln.fasta, results/alignments/trnH-psbA.aln.fasta
set -euo pipefail

OUT=results/alignments
mkdir -p "$OUT"

for marker in ITS trnH-psbA; do
    echo "Aligning: $marker"
    mafft --localpair --maxiterate 1000 --thread 4 \
        "data/${marker}.fasta" > "$OUT/${marker}.aln.fasta" 2> "$OUT/${marker}.mafft.log"
    echo "  -> $OUT/${marker}.aln.fasta"
done
