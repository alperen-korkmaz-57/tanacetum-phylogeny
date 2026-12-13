"""
01_count_sequences.py
Counts, for each Tanacetum species, how many NCBI records exist per marker.
Used to choose the markers for this project.
Output: results/sequence_counts.tsv
"""
import os
import time
from collections import Counter

import pandas as pd
from Bio import Entrez

Entrez.email = os.environ["NCBI_EMAIL"]   # set in ~/.bashrc, kept out of the code

GENUS = "Tanacetum"
LENGTH_FILTER = "300:3000[SLEN]"           # drop whole genomes and short fragments

MARKERS = {
    "ITS": "(internal transcribed spacer[Title] OR ITS1[Title] OR ITS2[Title])",
    "trnH-psbA": "(psbA-trnH[Title] OR trnH-psbA[Title])",
    "matK": "matK[Title]",
    "rbcL": "rbcL[Title]",
}


def search_ids(marker_query):
    """Returns the NCBI record IDs for one marker query."""
    query = f'"{GENUS}"[Organism] AND {marker_query} AND {LENGTH_FILTER}'
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=10000)
    record = Entrez.read(handle)
    handle.close()
    return record["IdList"]


def species_from_ids(ids, batch_size=200):
    """Reads the species name from each record title and counts records per species."""
    counts = Counter()
    for start in range(0, len(ids), batch_size):
        batch = ids[start:start + batch_size]
        handle = Entrez.esummary(db="nucleotide", id=",".join(batch))
        summaries = Entrez.read(handle)
        handle.close()
        for s in summaries:
            words = s["Title"].split()
            species = " ".join(words[:2])     # "Tanacetum vulgare isolate ..." -> "Tanacetum vulgare"
            counts[species] += 1
        time.sleep(0.4)                       # NCBI: at most 3 requests per second
    return counts


def main():
    table = {}
    for marker, marker_query in MARKERS.items():
        ids = search_ids(marker_query)
        print(f"{marker}: {len(ids)} records found")
        table[marker] = species_from_ids(ids)
        time.sleep(0.4)

    df = pd.DataFrame(table).fillna(0).astype(int)
    df["total"] = df.sum(axis=1)
    df = df.sort_values("total", ascending=False)
    df.to_csv("results/sequence_counts.tsv", sep="\t")

    print(df.head(30))
    print(f"\nDistinct species names read from titles: {len(df)}")


if __name__ == "__main__":
    main()
