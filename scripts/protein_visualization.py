from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[1]
TABLES = BASE / "results/tables"
FIGURES = BASE / "results/figures"
FIGURES.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(TABLES / "protein_statistics.csv")

if len(df) != 2:
    raise SystemExit("Expected HB8 and HB27 protein data.")

plt.figure(figsize=(8,5))
plt.bar(df["strain"], df["protein_records"])
plt.ylabel("Protein records")
plt.title("Protein Count Comparison")
plt.tight_layout()
plt.savefig(FIGURES / "protein_count_comparison.png", dpi=300)
plt.close()

plt.figure(figsize=(8,5))
plt.bar(df["strain"], df["mean_length_aa"])
plt.ylabel("Mean protein length (amino acids)")
plt.title("Mean Protein Length Comparison")
plt.tight_layout()
plt.savefig(FIGURES / "protein_length_comparison.png", dpi=300)
plt.close()

print("Protein figures generated successfully.")
