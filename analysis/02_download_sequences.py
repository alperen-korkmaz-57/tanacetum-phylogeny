"""
02_download_sequences.py
Downloads ITS and trnH-psbA records from NCBI in GenBank format and writes
one row per record (species, length, linked publication) to a table.
Output: data/raw/ITS.gb, data/raw/trnH-psbA.gb, results/records.tsv
"""
import os
import time
from pathlib import Path

import pandas as pd
from Bio import Entrez, SeqIO

Entrez.email = os.environ["NCBI_EMAIL"]   # set in ~/.bashrc, kept out of the code

GENUS = "Tanacetum"
LENGTH_FILTER = "300:3000[SLEN]"

MARKERS = {
    "ITS": "(internal transcribed spacer[Title] OR ITS1[Title] OR ITS2[Title])",
    "trnH-psbA": "(psbA-trnH[Title] OR trnH-psbA[Title])",
}

RAW_DIR = Path("data/raw")
RESULTS_DIR = Path("results")


def search_ids(marker_query):
    """Returns the NCBI record IDs for one marker query."""
    query = f'"{GENUS}"[Organism] AND {marker_query} AND {LENGTH_FILTER}'
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=10000)
    record = Entrez.read(handle)
    handle.close()
    return record["IdList"]


def download_genbank(ids, out_path, batch_size=100):
    """Downloads the IDs in GenBank format into a single file."""
    with open(out_path, "w") as out:
        for start in range(0, len(ids), batch_size):
            batch = ids[start:start + batch_size]
            handle = Entrez.efetch(db="nucleotide", id=",".join(batch),
                                   rettype="gb", retmode="text")
            out.write(handle.read())
            handle.close()
            print(f"  {start + len(batch)}/{len(ids)} records downloaded")
            time.sleep(0.4)


def is_usable(record):
    """Can the record be used in a tree? Returns (True/False, reason)."""
    organism = record.annotations["organism"]
    if "UNVERIFIED" in record.description:
        return False, "UNVERIFIED"
    if " sp." in organism:
        return False, "species not identified (sp.)"
    return True, ""


def first_reference(record):
    """Returns the title of the first publication linked to the record."""
    refs = record.annotations.get("references", [])
    if not refs:
        return ""
    return refs[0].title


def parse_records(gb_path, marker):
    """Turns every record in a GenBank file into a dictionary; returns a list."""
    rows = []
    for record in SeqIO.parse(gb_path, "genbank"):
        usable, reason = is_usable(record)
        rows.append({
            "marker": marker,
            "accession": record.id,
            "organism": record.annotations["organism"],
            "length": len(record.seq),
            "usable": usable,
            "reason": reason,
            "reference": first_reference(record),
            "description": record.description,
        })
    return rows


def main():
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(exist_ok=True)

    all_rows = []
    for marker, marker_query in MARKERS.items():
        gb_path = RAW_DIR / f"{marker}.gb"
        if gb_path.exists():
            print(f"{marker}: {gb_path} already exists, download skipped")
        else:
            ids = search_ids(marker_query)
            print(f"{marker}: downloading {len(ids)} records")
            download_genbank(ids, gb_path)
        all_rows.extend(parse_records(gb_path, marker))

    df = pd.DataFrame(all_rows)
    df.to_csv(RESULTS_DIR / "records.tsv", sep="\t", index=False)

    pd.set_option("display.max_colwidth", 120)
    pd.set_option("display.width", 200)

    print("\nUsable (True) / excluded (False) records:")
    print(df.groupby(["marker", "usable"]).size())

    print("\nExcluded records:")
    print(df.loc[~df["usable"], ["marker", "accession", "organism", "reason"]])

    print("\nTop 10 publications by number of records:")
    print(df["reference"].value_counts().head(10))


if __name__ == "__main__":
    main()
