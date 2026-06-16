# 🧬 Automated NCBI Sequence Retrieval - Biopython Pipeline

<p align="left">
  <img src="https://img.shields.io/badge/Python-3.9+-3776AB?style=flat-square&logo=python&logoColor=white"/>
  <img src="https://img.shields.io/badge/Biopython-1.80+-ff6600?style=flat-square"/>
  <img src="https://img.shields.io/badge/NCBI-Entrez%20API-336699?style=flat-square"/>
  <img src="https://img.shields.io/badge/Status-Portfolio%20Project-brightgreen?style=flat-square"/>
</p>

> **Portfolio Project 5** · Bioinformatics Data Engineering · Python

A production-ready Python pipeline that **automatically downloads 100 mRNA sequences** from NCBI GenBank using Biopython's Entrez API, replacing repetitive click-by-click downloading with a single command.

---

## 🎯 What This Demonstrates

| Skill | Implementation |
|-------|---------------|
| **Biopython Entrez API** | `esearch` + `efetch` for programmatic NCBI database access |
| **Batch HTTP requests** | Chunked downloads with configurable batch size |
| **NCBI rate limiting** | Compliant delays (3 req/sec without key, 10 with API key) |
| **Retry / resilience** | Exponential back-off on transient network failures |
| **FASTA I/O** | `SeqIO.parse` / `SeqIO.write` for sequence file handling |
| **Metadata extraction** | GC content, organism name, accession from FASTA headers |
| **Data visualisation** | Matplotlib: length distribution, GC%, scatter, organism bar chart |
| **CLI design** | `argparse` with defaults, help strings, and usage examples |
| **Logging** | Timestamped file + console logging throughout the pipeline |
| **Demo mode** | Synthetic data generator — runs the full pipeline without NCBI |

---

## 🚀 Quick Start

```bash
# 1. Clone the repo
git clone https://github.com/your-username/ncbi-sequence-retrieval
cd ncbi-sequence-retrieval

# 2. Install dependencies
pip install -r requirements.txt

# 3a. Full pipeline - demo mode (no NCBI account needed)
python pipeline.py --demo

# 3b. Full pipeline - live NCBI download
python pipeline.py --email your.real@email.com

# 4. Or run individual steps:
python fetch_sequences.py --demo
python analyze_sequences.py
```

---

## 📁 Project Structure

```
ncbi-sequence-retrieval/
│
├── fetch_sequences.py      ← Core: Entrez search + batch download + FASTA output
├── analyze_sequences.py    ← Sequence statistics + publication-quality figures
├── pipeline.py             ← One-command end-to-end runner
│
├── notebooks/
│   └── NCBI_Sequence_Retrieval.ipynb   ← Narrative walkthrough
│
├── data/
│   ├── raw/                ← FASTA files (output; not tracked by git)
│   └── processed/          ← Metadata CSVs (output; not tracked by git)
│
├── results/
│   └── figures/            ← PNG figures (output; not tracked by git)
│
├── requirements.txt
├── .gitignore
└── README.md
```

---

## ⚙️ Configuration Options

### `fetch_sequences.py`

| Flag | Default | Description |
|------|---------|-------------|
| `--gene` | `TP53` | Gene symbol to search (e.g. BRCA1, EGFR, MYC) |
| `--db` | `nucleotide` | NCBI database (`nucleotide` or `protein`) |
| `--n` | `100` | Max sequences to download |
| `--email` | *(placeholder)* | Your email — **required by NCBI policy** |
| `--apikey` | `None` | NCBI API key (10× faster, free at ncbi.nlm.nih.gov/account) |
| `--batch` | `20` | Sequences per API call |
| `--outdir` | `data/` | Root output directory |
| `--demo` | off | Generate synthetic data without NCBI access |

### Example Commands

```bash
# 100 TP53 mRNA sequences (default)
python fetch_sequences.py --email me@uni.nl

# 50 BRCA1 sequences
python fetch_sequences.py --gene BRCA1 --n 50 --email me@uni.nl

# TP53 protein sequences
python fetch_sequences.py --gene TP53 --db protein --n 100 --email me@uni.nl

# Fast download with API key
python fetch_sequences.py --gene EGFR --apikey YOUR_KEY --email me@uni.nl

# Different gene, full pipeline in demo mode
python pipeline.py --gene BRCA1 --demo
```

---

## 📊 Output Files

| File | Description |
|------|-------------|
| `data/raw/TP53_sequences.fasta` | 100 sequences in FASTA format |
| `data/processed/TP53_metadata.csv` | Accession, organism, length (bp), GC% |
| `results/figures/TP53_summary_dashboard.png` | 4-panel overview dashboard |
| `results/figures/TP53_length_distribution.png` | Sequence length histogram |
| `results/figures/TP53_gc_distribution.png` | GC content histogram |
| `results/figures/TP53_length_vs_gc.png` | Length × GC scatter + Pearson r |
| `results/figures/TP53_top_organisms.png` | Species frequency bar chart |
| `results/figures/TP53_nucleotide_composition.png` | A/T/G/C base composition |
| `retrieval.log` | Full timestamped execution log |

---

## 📈 Sample Output

The 4-panel summary dashboard generated after running the pipeline:

> *(Run `python pipeline.py --demo` to reproduce these figures)*

**A. Length Distribution** — TP53 mRNA sequences range from ~1,000 to ~6,000 bp, centred around the canonical 2,600 bp isoform.

**B. GC Content** — GC% clusters around 48%, consistent with vertebrate mRNA.

**C. Length vs GC Scatter** — Pearson r reveals whether longer transcripts tend to be more GC-rich (GC-biased codon usage in some species).

**D. Top Organisms** — Human and mouse dominate NCBI's TP53 entries, with broader vertebrate representation (frog, zebrafish, chicken).

---

## 🔬 Biology Background

**TP53** encodes the tumour suppressor protein p53 — often called the *"guardian of the genome."* It is mutated in more than half of all human cancers, making it the most studied gene in oncology.

Retrieving TP53 mRNA sequences across vertebrate species enables:

- **Evolutionary conservation** — which domains are invariant across 500 million years of evolution?
- **Isoform cataloguing** — NCBI holds multiple splice variants per organism
- **Multiple Sequence Alignment** — downstream input for CLUSTAL / MUSCLE
- **Phylogenetic tree building** — input for MEGA or Bio.Phylo

This pipeline is the **data acquisition step** of such a comparative genomics workflow, and can be pointed at any NCBI gene by changing a single argument.

---

## 🛠️ Technical Notes

### Why Batch Fetching?

NCBI's own guidelines recommend fetching more than 20 records in batches using `efetch` with a comma-separated ID list — not looping over individual IDs. Batch fetching:

- Reduces the number of HTTP round-trips (1 call per 20 seqs vs 1 per seq)
- Stays comfortably within NCBI's rate limits
- Is more resilient — one retry recovers a whole batch

### Rate Limiting

NCBI enforces limits on the Entrez API to prevent server overload. This pipeline respects those limits automatically:

| Configuration | Allowed Rate | Delay Used |
|--------------|-------------|-----------|
| No API key | 3 requests/sec | 0.34 s |
| With API key | 10 requests/sec | 0.11 s |

Get a **free** NCBI API key at [ncbi.nlm.nih.gov/account](https://www.ncbi.nlm.nih.gov/account/).

### Retry Logic

Failed batch downloads are retried up to 3 times with **exponential back-off**:

```
Attempt 1: wait  0.34 s × 2¹ =  0.68 s
Attempt 2: wait  0.34 s × 2² =  1.36 s
Attempt 3: wait  0.34 s × 2³ =  2.72 s
```

This handles transient NCBI errors (HTTP 429, 503) without crashing the pipeline.

### The Entrez Query Syntax

```
"TP53"[Gene Name]             ← matches the official HGNC gene symbol
AND "mRNA"[Feature Key]       ← excludes genomic DNA, WGS contigs, etc.
AND 500:10000[Sequence Length] ← avoids tiny fragments & giant scaffolds
```

---

## 📦 Requirements

```
biopython>=1.80
pandas>=1.5
matplotlib>=3.5
numpy>=1.23
tqdm>=4.64
```

Install everything with:

```bash
pip install -r requirements.txt
```

Python 3.9 or higher is recommended.

---

## 📓 Jupyter Notebook

Open `notebooks/NCBI_Sequence_Retrieval.ipynb` for an interactive walkthrough:

```bash
jupyter notebook notebooks/NCBI_Sequence_Retrieval.ipynb
```

The notebook covers:
- NCBI Entrez API concepts (esearch, efetch, WebEnv)
- Live step-by-step code execution
- Inline visualisations
- Exercises for extending the pipeline

---

## 🔗 Extend This Project

- **Multiple sequence alignment** — pipe the FASTA into MUSCLE or CLUSTAL via `Bio.Align.Applications`
- **Phylogenetic tree** — align → distance matrix → `Bio.Phylo` tree
- **Protein sequences** — change `--db protein` to switch to the protein database
- **Cross-reference UniProt** — `Bio.ExPASy` + `Bio.SwissProt` for functional annotation
- **Taxonomy filtering** — add `Homo sapiens[Organism]` to the Entrez query
- **Large-scale download** — use `usehistory="y"` with WebEnv for millions of records

---

## 📚 References

1. Cock, P.J.A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11):1422–1423.
2. NCBI Entrez Programming Utilities (E-utilities) Documentation: https://www.ncbi.nlm.nih.gov/books/NBK25499/
3. NCBI Acceptable Use Policy: https://www.ncbi.nlm.nih.gov/home/about/policies/

---

## 👩‍💻 Author

**Szonja Lippert** — Bioinformatics Portfolio

*This project is part of a series demonstrating practical bioinformatics skills using real computational tools and publicly available data.*

---

*Portfolio Project 5 of 6 · Applied Python Sequence Retrieval · Biopython · NCBI GenBank*
