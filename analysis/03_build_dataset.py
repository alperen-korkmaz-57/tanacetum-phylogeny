"""
03_build_dataset.py
Reads the accession table built from the appendix of Sonboli et al. (2012),
downloads the sequences from NCBI, removes the 5.8S gene from the ITS
sequences and writes two FASTA files.
Input:  data/sonboli2012_accessions.tsv
Output: data/raw/sonboli2012.gb, data/ITS.fasta, data/trnH-psbA.fasta,
        results/sequence_lengths.tsv
"""
import os
import time
from pathlib import Path

import pandas as pd
from Bio import Entrez, SeqIO

Entrez.email = os.environ["NCBI_EMAIL"]   # set in ~/.bashrc, kept out of the code

TABLE = Path("data/sonboli2012_accessions.tsv")
RAW_GB = Path("data/raw/sonboli2012.gb")
OUT_DIR = Path("data")
RESULTS_DIR = Path("results")

# Conserved start and end of the 5.8S gene.
# Source: the GenBank record of outgroup AM774427 annotates the 5.8S (254-418).
START_MOTIF = "GACTCTCGGCAACGG"   # starts at base 6 of the 5.8S
START_OFFSET = 5                  # so the 5.8S starts 5 bases before the motif
END_MOTIF = "CCTGGGCGTCACGC"      # last 14 bases of the 5.8S


def collect_accessions(df):
    """Collects every accession number in the table into one list."""
    accessions = []
    for col in ["its_a", "its_b", "trnH_psbA"]:
        accessions.extend(df[col].dropna().tolist())
    return accessions


def download(accessions, out_path, batch_size=100):
    """Downloads the records in GenBank format, unless the file exists."""
    if out_path.exists():
        print(f"{out_path} already exists, download skipped")
        return
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as out:
        for start in range(0, len(accessions), batch_size):
            batch = accessions[start:start + batch_size]
            handle = Entrez.efetch(db="nucleotide", id=",".join(batch),
                                   rettype="gb", retmode="text")
            out.write(handle.read())
            handle.close()
            print(f"  {start + len(batch)}/{len(accessions)} records downloaded")
            time.sleep(0.4)


def load_records(gb_path):
    """Reads a GenBank file; returns a {accession: sequence} dictionary."""
    records = {}
    for record in SeqIO.parse(gb_path, "genbank"):
        accession = record.id.split(".")[0]       # "AB683260.1" -> "AB683260"
        records[accession] = str(record.seq).upper()
    return records


def remove_5_8S(seq):
    """Splits a full ITS sequence into ITS1 and ITS2, dropping the 5.8S."""
    start = seq.find(START_MOTIF)
    end = seq.find(END_MOTIF)
    if start == -1 or end == -1:
        raise ValueError("5.8S boundaries not found")
    its1 = seq[:start - START_OFFSET]
    its2 = seq[end + len(END_MOTIF):]
    return its1, its2


def build_its(row, records):
    """Returns (ITS1, ITS2) for one sample."""
    if pd.isna(row["its_b"]):                       # one record: remove the 5.8S
        return remove_5_8S(records[row["its_a"]])
    return records[row["its_a"]], records[row["its_b"]]   # two records: use them as they are


def write_fasta(entries, path):
    """Writes (name, sequence) pairs to a FASTA file."""
    with open(path, "w") as out:
        for name, seq in entries:
            out.write(f">{name}\n{seq}\n")


def main():
    df = pd.read_csv(TABLE, sep="\t")
    print(f"{len(df)} samples read")

    accessions = collect_accessions(df)
    print(f"{len(accessions)} accession numbers")
    download(accessions, RAW_GB)

    records = load_records(RAW_GB)
    missing = [acc for acc in accessions if acc not in records]
    if missing:
        raise SystemExit(f"Records missing from the file: {missing}")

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
            "its_source": "one record" if pd.isna(row["its_b"]) else "two records",
            "ITS1": len(its1),
            "ITS2": len(its2),
            "trnH_psbA": len(trnh),
        })

    write_fasta(its_entries, OUT_DIR / "ITS.fasta")
    write_fasta(trnh_entries, OUT_DIR / "trnH-psbA.fasta")

    lengths_df = pd.DataFrame(lengths)
    RESULTS_DIR.mkdir(exist_ok=True)
    lengths_df.to_csv(RESULTS_DIR / "sequence_lengths.tsv", sep="\t", index=False)

    print("\nLength summary (bases):")
    print(lengths_df[["ITS1", "ITS2", "trnH_psbA"]].describe().round(1))
    print("\nFive samples with the longest ITS2:")
    print(lengths_df.sort_values("ITS2", ascending=False).head(5))


if __name__ == "__main__":
    main()
