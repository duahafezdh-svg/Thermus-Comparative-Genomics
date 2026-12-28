from pathlib import Path
from Bio import SeqIO
from collections import Counter
import pandas as pd
import hashlib

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data/raw"
OUT = BASE / "results/tables"
OUT.mkdir(parents=True, exist_ok=True)

datasets = {
    "download_1": "HB8",
    "download_2": "HB27"
}

proteins = {}
statistics = []

for folder, strain in datasets.items():

    files = list((RAW / folder).rglob("GCF_*/protein.faa"))

    if len(files) != 1:
        raise SystemExit(f"ERROR: Expected one RefSeq protein file for {strain}")

    records = list(SeqIO.parse(files[0], "fasta"))

    if not records:
        raise SystemExit(f"ERROR: No proteins found for {strain}")

    sequences = {}

    for record in records:
        seq = str(record.seq).upper().rstrip("*")

        if not seq or any(x not in "ACDEFGHIKLMNPQRSTVWY" for x in seq):
            continue

        digest = hashlib.sha256(seq.encode()).hexdigest()
        sequences[digest] = len(seq)

    proteins[strain] = sequences

    lengths = list(sequences.values())

    statistics.append({
        "strain": strain,
        "assembly": files[0].parent.name,
        "protein_records": len(records),
        "valid_unique_sequences": len(sequences),
        "mean_length_aa": round(sum(lengths)/len(lengths), 2),
        "median_length_aa": round(pd.Series(lengths).median(), 2),
        "min_length_aa": min(lengths),
        "max_length_aa": max(lengths)
    })

df = pd.DataFrame(statistics)
df.to_csv(OUT / "protein_statistics.csv", index=False)

hb8 = set(proteins["HB8"])
hb27 = set(proteins["HB27"])

comparison = pd.DataFrame([{
    "HB8_unique_sequences": len(hb8),
    "HB27_unique_sequences": len(hb27),
    "identical_sequences_shared": len(hb8 & hb27),
    "HB8_only_sequences": len(hb8 - hb27),
    "HB27_only_sequences": len(hb27 - hb8),
    "shared_percent_of_HB8": round(100*len(hb8 & hb27)/len(hb8), 2),
    "shared_percent_of_HB27": round(100*len(hb8 & hb27)/len(hb27), 2)
}])

comparison.to_csv(OUT / "protein_comparison.csv", index=False)

print("\nPROTEIN STATISTICS")
print(df.to_string(index=False))

print("\nPROTEIN COMPARISON")
print(comparison.to_string(index=False))

print("\nProtein analysis completed.")
