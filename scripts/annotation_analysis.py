from pathlib import Path
import pandas as pd
from collections import Counter

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data/raw"
OUT = BASE / "results/tables"
OUT.mkdir(parents=True, exist_ok=True)

datasets = {
    "download_1": "HB8",
    "download_2": "HB27"
}

rows = []

for folder, strain in datasets.items():
    files = list((RAW / folder).rglob("GCF_*/genomic.gff"))

    if len(files) != 1:
        raise SystemExit(f"Expected one RefSeq GFF for {strain}")

    counts = Counter()

    with open(files[0], encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip().split("\t")
            if len(fields) == 9:
                counts[fields[2]] += 1

    rows.append({
        "strain": strain,
        "assembly": files[0].parent.name,
        "total_features": sum(counts.values()),
        "genes": counts["gene"],
        "CDS": counts["CDS"],
        "pseudogenes": counts["pseudogene"],
        "exons": counts["exon"],
        "tRNA": counts["tRNA"],
        "rRNA": counts["rRNA"],
        "riboswitch": counts["riboswitch"],
        "direct_repeat": counts["direct_repeat"],
        "tmRNA": counts["tmRNA"],
        "RNase_P_RNA": counts["RNase_P_RNA"],
        "SRP_RNA": counts["SRP_RNA"]
    })

df = pd.DataFrame(rows)
df.to_csv(OUT / "annotation_statistics.csv", index=False)

print("\nUPDATED ANNOTATION COMPARISON")
print(df.to_string(index=False))
print("\nAnnotation analysis completed.")
