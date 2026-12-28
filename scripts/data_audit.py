from pathlib import Path
from Bio import SeqIO
import pandas as pd
import hashlib

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
OUT = BASE / "results" / "audit"

OUT.mkdir(parents=True, exist_ok=True)

files_report = []
sequence_report = []
annotation_report = []

print("\n========== THERMUS DATA QUALITY AUDIT ==========\n")

if not RAW.exists():
    raise SystemExit("ERROR: Raw data directory is missing.")

for folder in ["download_1", "download_2"]:
    path = RAW / folder

    if not path.exists():
        print("WARNING: Missing folder:", folder)
        continue

    print(f"\nChecking {folder}")

    for f in sorted(path.rglob("*")):
        if not f.is_file():
            continue

        size = f.stat().st_size
        suffix = f.suffix.lower()

        files_report.append({
            "folder": folder,
            "file": str(f.relative_to(BASE)),
            "size_bytes": size,
            "extension": suffix,
            "empty": size == 0
        })

        if size == 0:
            print("WARNING: Empty file:", f.name)

        if suffix in [".fna", ".faa"]:
            try:
                records = list(SeqIO.parse(f, "fasta"))

                if not records:
                    print("WARNING: No FASTA records:", f.name)
                    continue

                total = sum(len(r.seq) for r in records)
                sequence = "".join(str(r.seq) for r in records).upper()

                gc = (
                    100 * sum(b in "GC" for b in sequence if b in "ATGC")
                    / sum(b in "ATGC" for b in sequence)
                    if any(b in "ATGC" for b in sequence) else 0
                )

                digest = hashlib.md5(sequence.encode()).hexdigest()

                sequence_report.append({
                    "folder": folder,
                    "file": str(f.relative_to(BASE)),
                    "type": "genome" if f.name.endswith("_genomic.fna")
                            else "CDS" if "cds_from_genomic" in f.name
                            else "protein" if suffix == ".faa"
                            else "other",
                    "records": len(records),
                    "total_length": total,
                    "GC_percent": round(gc, 3),
                    "sequence_hash": digest
                })

            except Exception as e:
                print("ERROR reading FASTA:", f.name, e)

        if suffix in [".gff", ".gff3"]:
            counts = {}

            try:
                with open(f, encoding="utf-8") as handle:
                    for line in handle:
                        if line.startswith("#") or not line.strip():
                            continue

                        fields = line.rstrip().split("\t")

                        if len(fields) == 9:
                            feature = fields[2]
                            counts[feature] = counts.get(feature, 0) + 1

                annotation_report.append({
                    "folder": folder,
                    "file": str(f.relative_to(BASE)),
                    "total_features": sum(counts.values()),
                    "genes": counts.get("gene", 0),
                    "CDS": counts.get("CDS", 0),
                    "tRNA": counts.get("tRNA", 0),
                    "rRNA": counts.get("rRNA", 0)
                })

            except Exception as e:
                print("ERROR reading GFF:", f.name, e)

pd.DataFrame(files_report).to_csv(
    OUT / "all_files_inventory.csv", index=False
)

pd.DataFrame(sequence_report).to_csv(
    OUT / "sequence_quality_report.csv", index=False
)

pd.DataFrame(annotation_report).to_csv(
    OUT / "annotation_quality_report.csv", index=False
)

print("\n========== ASSEMBLY CHECK ==========")

for folder in ["download_1", "download_2"]:
    subset = [
        x for x in sequence_report
        if x["folder"] == folder and x["type"] == "genome"
        and "GCF_" in x["file"]
    ]

    for item in subset:
        print(
            folder,
            item["file"],
            "Records:", item["records"],
            "Length:", item["total_length"],
            "GC:", item["GC_percent"]
        )

print("\n========== POSSIBLE DUPLICATES ==========")

hashes = {}

for item in sequence_report:
    if item["type"] != "genome":
        continue

    digest = item["sequence_hash"]
    hashes.setdefault(digest, []).append(item["file"])

for digest, names in hashes.items():
    if len(names) > 1:
        print("Identical sequences:")
        for name in names:
            print(" ", name)

print("\n========== SUMMARY ==========")
print("Total files:", len(files_report))
print("FASTA records:", len(sequence_report))
print("Annotation files:", len(annotation_report))
print("Empty files:", sum(x["empty"] for x in files_report))

print("\nAUDIT REPORTS SAVED IN:")
print(OUT)
print("\nAudit completed. Original data was not modified.")
