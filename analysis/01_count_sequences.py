"""
dockstring
01_count_sequences.py
NCBI da Tanacetum türleri için markerdan kaç dizi olduğunu sayar
result/sequeces_counts.tsv
"""
#library import

import time
from collections import Counter

import pandas as pd
from Bio import Entrez

#settings

Entrez.email = "alperen57korkmaz@gmail.com"

#variables

GENUS = "Tanacetum"
LENGTH_FILTER = "300:3000[SLEN]"

#sözlük(dictionary)

MARKERS = {
     "ITS": "(internal transcribed spacer[Title] OR ITS1[Title] OR ITS2[Title])",
    "trnH-psbA": "(psbA-trnH[Title] OR trnH-psbA[Title])",
    "matK": "matK[Title]",
    "rbcL": "rbcL[Title]",
}

#functions

def search_ids(marker_query):
    """Bir marker sorgusu için NCBI kayıt ID'lerini döndürür."""
    query = f'"{GENUS}"[Organism] AND {marker_query} AND {LENGTH_FILTER}'
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=10000)
    record = Entrez.read(handle)
    handle.close()
    return record["IdList"]


def species_from_ids(ids, batch_size=200):
    """ID'lerin başlığından tür adını okur, her türden kaç dizi olduğunu sayar."""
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
        time.sleep(0.4)                       # NCBI: saniyede en fazla 3 istek
    return counts


def main():
    table = {}
    for marker, marker_query in MARKERS.items():
        ids = search_ids(marker_query)
        print(f"{marker}: {len(ids)} dizi bulundu")
        table[marker] = species_from_ids(ids)
        time.sleep(0.4)

    df = pd.DataFrame(table).fillna(0).astype(int)
    df["toplam"] = df.sum(axis=1)
    df = df.sort_values("toplam", ascending=False)
    df.to_csv("results/sequence_counts.tsv", sep="\t")

    print(df.head(30))
    print(f"\nBaşlıktan okunan farklı tür adı: {len(df)}")


if __name__ == "__main__":
    main()
       