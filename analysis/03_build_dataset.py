"""
03_build_dataset.py
Sonboli ve ark. (2012) ekinden hazırlanan erişim tablosunu okur,
dizileri NCBI'dan indirir, ITS dizilerinden 5.8S genini çıkarır
ve iki FASTA dosyası yazar.
Girdi:  data/sonboli2012_accessions.tsv
Çıktı:  data/raw/sonboli2012.gb, data/ITS.fasta, data/trnH-psbA.fasta,
        results/sequence_lengths.tsv
"""

import time
from pathlib import Path

import pandas as pd
from Bio import Entrez, SeqIO

Entrez.email = "alperen57korkmaz@gmail.com"

TABLE = Path("data/sonboli2012_accessions.tsv")
RAW_GB = Path("data/raw/sonboli2012.gb")
OUT_DIR = Path("data")
RESULTS_DIR = Path("results")

# 5.8S geninin korunmuş başı ve sonu.
# Kaynak: dış grup AM774427'nin GenBank kaydında 5.8S sınırları işaretli (254-418).
START_MOTIF = "GACTCTCGGCAACGG"   # 5.8S'nin 6. bazından başlıyor
START_OFFSET = 5                  # bu yüzden 5.8S, motiften 5 baz önce başlıyor
END_MOTIF = "CCTGGGCGTCACGC"      # 5.8S'nin son 14 bazı

def collect_accessions(df):
    accessions = []
    for col in ["its_a", "its_b", "trnH_psbA"]:
        accessions.extend(df[col].dropna().tolist())
    return accessions

def download(accessions, out_path, batch_size=100):
    """Kayıtları GenBank formatında indirir. Dosya varsa indirmez."""
    if out_path.exists():
        print(f"{out_path} zaten var, indirme atlandı")
        return
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as out:
        for start in range(0, len(accessions), batch_size):
            batch = accessions[start:start + batch_size]
            handle = Entrez.efetch(db="nucleotide", id=",".join(batch),
                                   rettype="gb", retmode="text")
            out.write(handle.read())
            handle.close()
            print(f"  {start + len(batch)}/{len(accessions)} kayıt indirildi")
            time.sleep(0.4)

def load_records(gb_path):
    """GenBank dosyasını okur, {erişim numarası: dizi} sözlüğü döndürür."""
    records = {}
    for record in SeqIO.parse(gb_path, "genbank"):
        accession = record.id.split(".")[0]       # "AB683260.1" -> "AB683260"
        records[accession] = str(record.seq).upper()
    return records


def remove_5_8S(seq):
    """Tam ITS dizisini ITS1 ve ITS2 olarak ikiye böler, 5.8S'yi atar."""
    start = seq.find(START_MOTIF)
    end = seq.find(END_MOTIF)
    if start == -1 or end == -1:
        raise ValueError("5.8S sınırları bulunamadı")
    its1 = seq[:start - START_OFFSET]
    its2 = seq[end + len(END_MOTIF):]
    return its1, its2


def build_its(row, records):
    """Bir örnek için (ITS1, ITS2) döndürür."""
    if pd.isna(row["its_b"]):                       # tek kayıt: 5.8S'yi çıkar
        return remove_5_8S(records[row["its_a"]])
    return records[row["its_a"]], records[row["its_b"]]   # iki kayıt: doğrudan al


def write_fasta(entries, path):
    """(isim, dizi) çiftlerini FASTA dosyasına yazar."""
    with open(path, "w") as out:
        for name, seq in entries:
            out.write(f">{name}\n{seq}\n")


def main():
    df = pd.read_csv(TABLE, sep="\t")
    print(f"{len(df)} örnek okundu")

    accessions = collect_accessions(df)
    print(f"{len(accessions)} erişim numarası")
    download(accessions, RAW_GB)

    records = load_records(RAW_GB)
    missing = [acc for acc in accessions if acc not in records]
    if missing:
        raise SystemExit(f"Dosyada olmayan kayıtlar: {missing}")

    its_entries = []
    trnh_entries = []
    lengths = []
    for _, row in df.iterrows():
        its1, its2 = build_its(row, records)
        trnh = records[row["trnH_psbA"]]
        its_entries.append((row["sample_id"], its1 + its2))
        trnh_entries.append((row["sample_id"], trnh))
        lengths.append({
            "sample_id": row["sample_id"],
            "its_source": "tek kayıt" if pd.isna(row["its_b"]) else "iki kayıt",
            "ITS1": len(its1),
            "ITS2": len(its2),
            "trnH_psbA": len(trnh),
        })

    write_fasta(its_entries, OUT_DIR / "ITS.fasta")
    write_fasta(trnh_entries, OUT_DIR / "trnH-psbA.fasta")

    lengths_df = pd.DataFrame(lengths)
    RESULTS_DIR.mkdir(exist_ok=True)
    lengths_df.to_csv(RESULTS_DIR / "sequence_lengths.tsv", sep="\t", index=False)

    print("\nUzunluk özeti (baz):")
    print(lengths_df[["ITS1", "ITS2", "trnH_psbA"]].describe().round(1))
    print("\nITS2'si en uzun 5 örnek:")
    print(lengths_df.sort_values("ITS2", ascending=False).head(5))


if __name__ == "__main__":
    main()