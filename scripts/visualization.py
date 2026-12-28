from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
FIGURES.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(TABLES / "genome_statistics.csv")

required = {"strain", "genome_length_bp", "GC_content_percent"}
missing = required - set(df.columns)
if missing:
    raise ValueError(f"Missing columns in genome_statistics.csv: {missing}")

if len(df) != 2:
    raise ValueError(f"Expected 2 reference genomes (HB8 and HB27), found {len(df)}")

df = df.sort_values("strain")

plots = [
    ("genome_length_bp", "Genome size (bp)", "Genome Size Comparison", "genome_size_comparison.png"),
    ("GC_content_percent", "GC content (%)", "GC Content Comparison", "gc_content_comparison.png"),
]

for column, ylabel, title, filename in plots:
    plt.figure(figsize=(8, 5))
    plt.bar(df["strain"], df[column])
    plt.ylabel(ylabel)
    plt.title(title)
    plt.tight_layout()
    plt.savefig(FIGURES / filename, dpi=300)
    plt.close()

print("Figures successfully generated.")
