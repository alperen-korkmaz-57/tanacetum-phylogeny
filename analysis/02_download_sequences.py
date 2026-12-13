"""
02_download_sequences.py
ITS ve trnH-psbA kayıtlarını NCBI'dan GenBank formatında indirir,
her kaydın tür adını, uzunluğunu ve bağlı yayınını bir tabloya yazar.
Çıktılar: data/raw/ITS.gb, data/raw/trnH-psbA.gb, results/records.tsv
"""
import time
from pathlib import Path

import pandas as pd
from Bio import Entrez, SeqIO

Entrez.email = "alperen57korkmaz@gmail.com"

GENUS = "Tanacetum"
LENGTH_FILTER = "300:3000[SLEN]"

MARKERS = {
    "ITS": "(internal transcribed spacer[Title] OR ITS1[Title] OR ITS2[Title])",
    "trnH-psbA": "(psbA-trnH[Title] OR trnH-psbA[Title])",
}

RAW_DIR = Path("data/raw")
RESULTS_DIR = Path("results")


def search_ids(marker_query):
    """Bir marker sorgusu için NCBI kayıt ID'lerini döndürür."""
    query = f'"{GENUS}"[Organism] AND {marker_query} AND {LENGTH_FILTER}'
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=10000)
    record = Entrez.read(handle)
    handle.close()
    return record["IdList"]

def download_genbank(ids, out_path, batch_size=100):
    """ID'leri GenBank formatında indirip tek bir dosyaya yazar."""
    with open(out_path, "w") as out:
        for start in range(0, len(ids), batch_size):
            batch = ids[start:start + batch_size]
            handle = Entrez.efetch(db="nucleotide", id=",".join(batch),
                                   rettype="gb", retmode="text")
            out.write(handle.read())
            handle.close()
            print(f"  {start + len(batch)}/{len(ids)} kayıt indirildi")
            time.sleep(0.4)

def is_usable(record):
    """Kayıt filogenetik ağaçta kullanılabilirmi?"""
    organism = record.annotations["organism"]
    if "UNVERIFIED" in record.description:
        return False, "UNVERIFIED"
    if " sp." in organism:
        return False, "tür belirsiz (sp.)"
    return True, ""

def first_reference(record):
    """Kaydın bağlı olduğu yayının başlığını alır"""
    refs = record.annotations.get("references", [])
    if not refs:
        return ""
    return refs[0].title

def parse_records(gb_path, marker):
    """GenBank dosyasındaki her kaydı bi sözlüğe çevirip listeye çevirir"""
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
            print(f"{marker}: {gb_path} zaten var, indirme atlandı")
        else:
            ids = search_ids(marker_query)
            print(f"{marker}: {len(ids)} kayıt indiriliyor")
            download_genbank(ids, gb_path)
        all_rows.extend(parse_records(gb_path,marker))

    df = pd.DataFrame(all_rows)
    df.to_csv(RESULTS_DIR / "records.tsv", sep="\t", index=False)

    pd.set_option("display.max_colwidth", 120)
    pd.set_option("display.width", 200)

    print("\nKullanılabilir (True) / elenen (False) kayıt sayıları:")
    print(df.groupby(["marker", "usable"]).size())

    print("\nElenen kayıtlar:")
    print(df.loc[~df["usable"], ["marker", "accession", "organism", "reason"]])

    print("\nEn çok kayda bağlı 10 yayın:")
    print(df["reference"].value_counts().head(10))

if __name__ == "__main__":
    main()
