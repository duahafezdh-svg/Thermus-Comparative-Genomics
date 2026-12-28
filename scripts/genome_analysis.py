from pathlib import Path
import pandas as pd
from Bio import SeqIO

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
OUT = BASE / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

datasets = {"download_1": "HB8", "download_2": "HB27"}
results = []

for folder, strain in datasets.items():
    files = [
        f for f in (RAW / folder).rglob("*_genomic.fna")
        if "GCF_" in str(f)
    ]

    if len(files) != 1:
        raise SystemExit(f"Expected one RefSeq genome for {strain}")

    records = list(SeqIO.parse(files[0], "fasta"))
    sequence = "".join(str(r.seq) for r in records).upper()
    valid = [b for b in sequence if b in "ATGC"]

    gc = 100 * sum(b in "GC" for b in valid) / len(valid)

    results.append({
        "strain": strain,
        "assembly_accession": files[0].parent.name,
        "file": files[0].name,
        "contigs": len(records),
        "genome_length_bp": len(sequence),
        "GC_content_percent": round(gc, 3)
    })

pd.DataFrame(results).to_csv(OUT / "genome_statistics.csv", index=False)
print(pd.DataFrame(results).to_string(index=False))
