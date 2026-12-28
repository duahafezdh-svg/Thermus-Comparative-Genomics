from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
OUT = BASE / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

datasets = {"download_1": "HB8", "download_2": "HB27"}
results = []

for folder, strain in datasets.items():
    files = list((RAW / folder).rglob("GCF_*/genomic.gff"))

    if len(files) != 1:
        raise SystemExit(f"Expected one GCF GFF for {strain}")

    counts = {}

    with open(files[0], encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 9:
                feature = fields[2]
                counts[feature] = counts.get(feature, 0) + 1

    results.append({
        "strain": strain,
        "assembly": files[0].parent.name,
        "total_features": sum(counts.values()),
        "genes": counts.get("gene", 0),
        "CDS": counts.get("CDS", 0),
        "tRNA": counts.get("tRNA", 0),
        "rRNA": counts.get("rRNA", 0)
    })

df = pd.DataFrame(results)
df.to_csv(OUT / "annotation_statistics.csv", index=False)
print(df.to_string(index=False))
