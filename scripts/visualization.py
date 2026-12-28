from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent.parent
TABLES = BASE / "results" / "tables"
FIGURES = BASE / "results" / "figures"

FIGURES.mkdir(parents=True, exist_ok=True)

file = TABLES / "genome_statistics.csv"

if not file.exists():
    raise SystemExit("Run genome_analysis.py first.")

df = pd.read_csv(file)

if df.empty:
    raise SystemExit("No genome results available.")

labels = [
    Path(str(x)).name for x in df["dataset_folder"]
]

plt.figure(figsize=(9, 5))
plt.bar(labels, df["genome_length_bp"])
plt.ylabel("Genome length (bp)")
plt.xlabel("Dataset")
plt.title("Genome Size Comparison")
plt.tight_layout()
plt.savefig(FIGURES / "genome_size_comparison.png", dpi=300)
plt.close()

plt.figure(figsize=(9, 5))
plt.bar(labels, df["GC_content_percent"])
plt.ylabel("GC Content (%)")
plt.xlabel("Dataset")
plt.title("GC Content Comparison")
plt.tight_layout()
plt.savefig(FIGURES / "gc_content_comparison.png", dpi=300)
plt.close()

print("Visualization completed.")
print("Figures saved in:", FIGURES)
