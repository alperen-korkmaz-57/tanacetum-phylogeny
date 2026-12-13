"""
04_find_its2_deletion.py
ITS hizalamasında, Tanacetum örneklerinin neredeyse hepsinde boşluk olan
ama kontrol grubunda (dış gruplar + T. tatsienense) baz bulunan ardışık
sütunları arar. Sonboli ve ark. (2012, s. 437) bu bölgede 19 bp'lik bir
delesyon bildiriyor.
Girdi:  results/alignments/ITS.aln.fasta, data/sonboli2012_accessions.tsv
Çıktı:  ekrana rapor
"""
from pathlib import Path

import pandas as pd
from Bio import AlignIO

ALIGNMENT = Path("results/alignments/ITS.aln.fasta")
TABLE = Path("data/sonboli2012_accessions.tsv")

# Delesyonu TAŞIMAMASI beklenen örnekler (makale s. 432 ve s. 437)
NO_DELETION = ["Tanacetopsis_eriobasis", "Sclerorhachis_platyrhachis", "T_tatsienense"]
MIN_GAP_FRACTION = 0.9   # bir sütunda Tanacetum'ların en az %90'ı boşluksa
MIN_RUN = 5              # en az 5 ardışık sütun


def gap_fraction(alignment, names, col):
    """Verilen örneklerde, bir sütundaki boşluk oranını hesaplar."""
    column = [str(rec.seq[col]) for rec in alignment if rec.id in names]
    return column.count("-") / len(column)


def find_runs(flags, min_run):
    """True/False listesinde, en az min_run uzunlukta ardışık True bloklarını bulur."""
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
    print(f"{len(alignment)} dizi, {alignment.get_alignment_length()} sütun")
    print(f"Tanacetum (ingroup): {len(ingroup)} örnek, kontrol: {NO_DELETION}")

    flags = []
    for col in range(alignment.get_alignment_length()):
        in_gap = gap_fraction(alignment, ingroup, col)
        ctrl_gap = gap_fraction(alignment, NO_DELETION, col)
        flags.append(in_gap >= MIN_GAP_FRACTION and ctrl_gap == 0)

    runs = find_runs(flags, MIN_RUN)
    if not runs:
        print("Aranan desene uyan bir blok bulunamadı.")
        return

    for start, end in runs:
        print(f"\nBlok: sütun {start + 1}-{end + 1} ({end - start + 1} sütun)")
        show = NO_DELETION + ["T_microphyllum", "T_vulgare", "T_parthenium_S2010"]
        for rec in alignment:
            if rec.id in show:
                window = rec.seq[max(0, start - 5):end + 6]
                print(f"  {rec.id:28s} {window}")


if __name__ == "__main__":
    main()