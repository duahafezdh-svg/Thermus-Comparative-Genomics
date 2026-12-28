from pathlib import Path
from Bio import SeqIO, AlignIO, Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from collections import defaultdict
import subprocess
import csv
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
OUT = ROOT / "results/molecular_analysis"
OUT.mkdir(parents=True, exist_ok=True)

TOOLS = ["mafft", "fasttree", "makeblastdb", "blastp"]
for tool in TOOLS:
    if shutil.which(tool) is None:
        sys.exit(f"ERROR: {tool} is not installed or not in PATH.")

assemblies = {
    "HB8": RAW / "download_1/ncbi_dataset/data/GCF_000091545.1/protein.faa",
    "HB27": RAW / "download_2/ncbi_dataset/data/GCF_000008125.1/protein.faa"
}

proteins = {}

# 3. Validate and prepare RefSeq protein sequences
for strain, path in assemblies.items():
    if not path.exists():
        sys.exit(f"Missing protein file: {path}")

    records = []
    for i, record in enumerate(SeqIO.parse(path, "fasta")):
        sequence = str(record.seq).upper().rstrip("*")
        if sequence and all(
            aa in "ACDEFGHIKLMNPQRSTVWY" for aa in sequence
        ):
            records.append(
                SeqRecord(
                    Seq(sequence),
                    id=f"{strain}_{i}",
                    description=""
                )
            )

    if not records:
        sys.exit(f"No valid proteins found for {strain}")

    proteins[strain] = records
    SeqIO.write(records, OUT / f"{strain}.faa", "fasta")
    print(strain, "valid proteins:", len(records))

# 4. Build BLAST databases
for strain in ["HB8", "HB27"]:
    subprocess.run([
        "makeblastdb",
        "-in", str(OUT / f"{strain}.faa"),
        "-dbtype", "prot",
        "-out", str(OUT / f"{strain}_db")
    ], check=True, stdout=subprocess.DEVNULL)

# 5. Reciprocal BLASTP searches
def run_blast(query, database, output):
    subprocess.run([
        "blastp",
        "-query", str(query),
        "-db", str(database),
        "-evalue", "1e-5",
        "-max_target_seqs", "5",
        "-outfmt", "6 qseqid sseqid bitscore evalue pident qcovs",
        "-out", str(output)
    ], check=True)

run_blast(
    OUT / "HB8.faa",
    OUT / "HB27_db",
    OUT / "HB8_vs_HB27.tsv"
)
run_blast(
    OUT / "HB27.faa",
    OUT / "HB8_db",
    OUT / "HB27_vs_HB8.tsv"
)

def best_hits(path):
    hits = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip().split("\t")
            query, subject = fields[0], fields[1]
            score = float(fields[2])
            evalue = float(fields[3])
            identity = float(fields[4])
            coverage = float(fields[5])

            if query not in hits:
                hits[query] = (
                    subject, score, evalue, identity, coverage
                )
    return hits

forward = best_hits(OUT / "HB8_vs_HB27.tsv")
reverse = best_hits(OUT / "HB27_vs_HB8.tsv")

# 6. Identify reciprocal best-hit pairs
pairs = []

for hb8_id, hit in forward.items():
    hb27_id = hit[0]
    if hb27_id in reverse and reverse[hb27_id][0] == hb8_id:
        pairs.append({
            "HB8_protein": hb8_id,
            "HB27_protein": hb27_id,
            "bitscore": hit[1],
            "evalue": hit[2],
            "percent_identity": hit[3],
            "query_coverage": hit[4]
        })

pairs.sort(key=lambda x: x["bitscore"], reverse=True)

if len(pairs) < 2:
    sys.exit("ERROR: Too few reciprocal protein matches.")

# Keep the 50 highest-scoring pairs for a manageable,
# reproducible concatenated protein alignment.
selected = pairs[:50]

with open(OUT / "reciprocal_best_hits.tsv", "w") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(pairs[0].keys()),
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(pairs)

print("Total reciprocal best-hit pairs:", len(pairs))
print("Selected pairs for alignment:", len(selected))

# 7. Prepare original sequence lookup
lookup = {}
for strain in ["HB8", "HB27"]:
    for record in proteins[strain]:
        lookup[record.id] = str(record.seq)

# 8. Align each orthologous protein pair with MAFFT
aligned_hb8 = []
aligned_hb27 = []
alignment_records = []

for number, pair in enumerate(selected, start=1):
    input_file = OUT / f"pair_{number}.faa"
    output_file = OUT / f"pair_{number}_aligned.faa"

    records = [
        SeqRecord(
            Seq(lookup[pair["HB8_protein"]]),
            id="HB8",
            description=""
        ),
        SeqRecord(
            Seq(lookup[pair["HB27_protein"]]),
            id="HB27",
            description=""
        )
    ]

    SeqIO.write(records, input_file, "fasta")

    with open(output_file, "w") as output:
        subprocess.run(
            ["mafft", "--auto", "--quiet", str(input_file)],
            stdout=output,
            check=True
        )

    alignment = AlignIO.read(output_file, "fasta")
    aligned_hb8.append(str(alignment[0].seq))
    aligned_hb27.append(str(alignment[1].seq))

    alignment_records.extend(list(alignment))

# 9. Concatenate aligned orthologs into a supermatrix
supermatrix = [
    SeqRecord(
        Seq("".join(aligned_hb8)),
        id="HB8",
        description="Concatenated orthologous proteins"
    ),
    SeqRecord(
        Seq("".join(aligned_hb27)),
        id="HB27",
        description="Concatenated orthologous proteins"
    )
]

alignment_path = OUT / "ortholog_supermatrix_aligned.faa"
SeqIO.write(supermatrix, alignment_path, "fasta")

# 10. Alignment summary
length = len(supermatrix[0].seq)
identical = sum(
    a == b and a != "-"
    for a, b in zip(aligned_hb8, aligned_hb27)
)
comparable = sum(
    a != "-" and b != "-"
    for a, b in zip(aligned_hb8, aligned_hb27)
)

identity = 100 * identical / comparable if comparable else 0

with open(OUT / "alignment_statistics.txt", "w") as f:
    f.write(f"Selected ortholog pairs: {len(selected)}\n")
    f.write(f"Alignment length: {length}\n")
    f.write(f"Identical aligned positions: {identical}\n")
    f.write(f"Comparable positions: {comparable}\n")
    f.write(f"Identity percentage: {identity:.3f}\n")

# 11. Construct a two-taxon protein phylogenetic tree
tree_path = OUT / "thermus_HB8_HB27_tree.nwk"

with open(tree_path, "w") as output:
    subprocess.run(
        ["fasttree", "-lg", str(alignment_path)],
        stdout=output,
        stderr=subprocess.PIPE,
        text=True,
        check=True
    )

tree = Phylo.read(tree_path, "newick")

# 12. Export tree visualization
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig = plt.figure(figsize=(9, 5))
Phylo.draw(tree, do_show=False)
plt.title("HB8 and HB27 Concatenated Protein Tree")
plt.tight_layout()
plt.savefig(OUT / "thermus_HB8_HB27_tree.png", dpi=300)
plt.close()

# 13. Final molecular analysis report
report = f"""# Molecular Comparative Analysis

Organisms: Thermus thermophilus HB8 and HB27

Reference assemblies:
- HB8: GCF_000091545.1
- HB27: GCF_000008125.1

Methodology:
- RefSeq protein FASTA datasets
- BLASTP reciprocal best-hit identification
- MAFFT protein multiple sequence alignment
- Concatenated alignment of the 50 highest-scoring reciprocal pairs
- FastTree LG amino-acid substitution model

Results:
- HB8 valid proteins: {len(proteins['HB8'])}
- HB27 valid proteins: {len(proteins['HB27'])}
- Reciprocal best-hit pairs: {len(pairs)}
- Selected ortholog pairs: {len(selected)}
- Alignment length: {length}
- Comparable positions: {comparable}
- Identical positions: {identical}
- Alignment identity: {identity:.3f}%

Tree:
thermus_HB8_HB27_tree.nwk

Important limitation:
This tree contains only two taxa and is a preliminary
pairwise protein-based comparison. It cannot establish
a broad evolutionary relationship or resolve the
phylogenetic placement of these strains among other
Thermus species.
"""

(OUT / "molecular_analysis_report.md").write_text(report)

print("\n========== MOLECULAR ANALYSIS COMPLETE ==========")
print(report)
print("Output directory:", OUT)
