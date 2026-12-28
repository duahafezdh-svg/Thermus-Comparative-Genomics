from pathlib import Path
import pandas as pd
from Bio import SeqIO

BASE = Path(__file__).resolve().parent.parent
RAW = BASE / "data" / "raw"
OUT = BASE / "results" / "tables"

OUT.mkdir(parents=True, exist_ok=True)

genome_results = []
protein_results = []
inventory = []

def calculate_gc(sequence):
    sequence = str(sequence).upper()
    valid = [x for x in sequence if x in "ATGC"]

    if not valid:
        return 0.0

    return 100 * (valid.count("G") + valid.count("C")) / len(valid)


def inspect_fasta(file_path, file_type):
    try:
        records = list(SeqIO.parse(file_path, "fasta"))

        if not records:
            print(f"WARNING: No FASTA records in {file_path}")
            return

        total_length = sum(len(record.seq) for record in records)

        inventory.append({
            "file": str(file_path.relative_to(BASE)),
            "type": file_type,
            "records": len(records),
            "total_length": total_length
        })

        if file_type == "genome":
            sequence = "".join(str(r.seq) for r in records)

            genome_results.append({
                "dataset_folder": file_path.parent,
                "file": file_path.name,
                "contigs": len(records),
                "genome_length_bp": total_length,
                "GC_content_percent": round(calculate_gc(sequence), 3)
            })

        elif file_type == "protein":
            protein_results.append({
                "dataset_folder": file_path.parent,
                "file": file_path.name,
                "protein_count": len(records),
                "total_amino_acids": total_length
            })

        print(f"Analyzed: {file_path.name}")

    except Exception as error:
        print(f"ERROR reading {file_path}: {error}")


for file_path in sorted(RAW.rglob("*")):
    if not file_path.is_file():
        continue

    suffix = file_path.suffix.lower()

    if suffix == ".fna":
        inspect_fasta(file_path, "genome")

    elif suffix == ".faa":
        inspect_fasta(file_path, "protein")


if genome_results:
    pd.DataFrame(genome_results).to_csv(
        OUT / "genome_statistics.csv", index=False
    )

if protein_results:
    pd.DataFrame(protein_results).to_csv(
        OUT / "protein_statistics.csv", index=False
    )

if inventory:
    pd.DataFrame(inventory).to_csv(
        OUT / "file_inventory.csv", index=False
    )

print("\n===== ANALYSIS SUMMARY =====")
print("Genome FASTA files:", len(genome_results))
print("Protein FASTA files:", len(protein_results))
print("Inventory records:", len(inventory))

print("\nResults saved in:", OUT)
