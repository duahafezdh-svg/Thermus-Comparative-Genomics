from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
RAW = BASE / "data" / "raw"
OUT = BASE / "results" / "tables"

OUT.mkdir(parents=True, exist_ok=True)

results = []

for gff in RAW.rglob("*.gff"):
    pass

gff_files = list(RAW.rglob("*.gff")) + list(RAW.rglob("*.gff3"))

for file in sorted(set(gff_files)):
    feature_counts = {}
    gene_names = []

    with open(file, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue

            fields = line.rstrip().split("\t")

            if len(fields) != 9:
                continue

            feature = fields[2]
            feature_counts[feature] = feature_counts.get(feature, 0) + 1

            if feature in ("gene", "CDS"):
                attributes = fields[8]

                for item in attributes.split(";"):
                    if item.startswith(("Name=", "gene=")):
                        gene_names.append(item.split("=", 1)[1])

    results.append({
        "file": str(file.relative_to(BASE)),
        "total_features": sum(feature_counts.values()),
        "genes": feature_counts.get("gene", 0),
        "CDS": feature_counts.get("CDS", 0),
        "tRNA": feature_counts.get("tRNA", 0),
        "rRNA": feature_counts.get("rRNA", 0)
    })

if results:
    df = pd.DataFrame(results)
    df.to_csv(OUT / "annotation_statistics.csv", index=False)
    print(df.to_string(index=False))
    print("\nAnnotation analysis completed.")
else:
    print("No GFF or GFF3 files found.")
