# Comparative Genomics of Thermus thermophilus HB8 and HB27

## Project Overview

This project investigates genomic and protein-level differences
between two Thermus thermophilus strains, HB8 and HB27.

## Objectives

- Compare genome size.
- Calculate GC content.
- Analyze genome annotations.
- Investigate heat-shock response genes.
- Investigate DNA repair genes.
- Compare selected nucleotide and protein sequences.

## Data Sources

NCBI Genome Database.

## Tools

- Python
- Biopython
- Pandas
- Matplotlib
- MAFFT

## Project Structure

- data/: Raw and processed datasets.
- scripts/: Python analysis scripts.
- results/: Tables, figures and alignments.
- docs/: Scientific methodology and references.

## Reproducibility

Install dependencies using:

pip install -r requirements.txt

Run the analysis scripts in the documented order.

## Scientific Limitations

Sequence similarity alone does not establish differences
in experimental heat tolerance.

## Molecular comparative analysis

The project includes a RefSeq-based molecular comparison of
Thermus thermophilus HB8 and HB27.

Methods include reciprocal BLASTP best-hit identification,
MAFFT protein alignment, concatenated ortholog alignment,
and a preliminary FastTree protein tree.

Results are available in `results/molecular_analysis/`.

The tree contains two taxa only and should not be interpreted
as a broad phylogenetic reconstruction.
