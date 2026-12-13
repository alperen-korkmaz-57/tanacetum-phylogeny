"""
04_find_its2_deletion.py
Searches the ITS alignment for consecutive columns that are gaps in almost
all Tanacetum samples but bases in the control group (outgroups +
T. tatsienense). Sonboli et al. (2012, p. 437) report a 19-bp deletion
in this region.
Input:  results/alignments/ITS.aln.fasta, data/sonboli2012_accessions.tsv
Output: report on screen
"""
from pathlib import Path

import pandas as pd
from Bio import AlignIO

ALIGNMENT = Path("results/alignments/ITS.aln.fasta")
TABLE = Path("data/sonboli2012_accessions.tsv")

# Samples expected NOT to carry the deletion (paper, pp. 432 and 437)
NO_DELETION = ["Tanacetopsis_eriobasis", "Sclerorhachis_platyrhachis", "T_tatsienense"]
MIN_GAP_FRACTION = 0.9   # at least 90% of Tanacetum samples have a gap in the column
MIN_RUN = 5              # at least 5 consecutive columns


def gap_fraction(alignment, names, col):
    """Fraction of the given samples that have a gap in one column."""
    column = [str(rec.seq[col]) for rec in alignment if rec.id in names]
    return column.count("-") / len(column)


def find_runs(flags, min_run):
    """Finds runs of consecutive True values at least min_run long."""
    runs = []
    start = None
    for i, flag in enumerate(flags):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            if i - start >= min_run:
                runs.append((start, i - 1))
            start = None
    if start is not None and len(flags) - start >= min_run:
        runs.append((start, len(flags) - 1))
    return runs


def main():
    alignment = AlignIO.read(ALIGNMENT, "fasta")
    df = pd.read_csv(TABLE, sep="\t")
    ingroup = df.loc[df["role"] == "ingroup", "sample_id"].tolist()
    print(f"{len(alignment)} sequences, {alignment.get_alignment_length()} columns")
    print(f"Tanacetum (ingroup): {len(ingroup)} samples, controls: {NO_DELETION}")

    flags = []
    for col in range(alignment.get_alignment_length()):
        in_gap = gap_fraction(alignment, ingroup, col)
        ctrl_gap = gap_fraction(alignment, NO_DELETION, col)
        flags.append(in_gap >= MIN_GAP_FRACTION and ctrl_gap == 0)

    runs = find_runs(flags, MIN_RUN)
    if not runs:
        print("No block matching the pattern was found.")
        return

    for start, end in runs:
        print(f"\nBlock: columns {start + 1}-{end + 1} ({end - start + 1} columns)")
        show = NO_DELETION + ["T_microphyllum", "T_vulgare", "T_parthenium_S2010"]
        for rec in alignment:
            if rec.id in show:
                window = rec.seq[max(0, start - 5):end + 6]
                print(f"  {rec.id:28s} {window}")


if __name__ == "__main__":
    main()
