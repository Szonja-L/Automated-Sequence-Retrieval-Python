#!/usr/bin/env python3
"""
fetch_sequences.py
==================
Automated NCBI Sequence Retrieval Pipeline — Biopython Entrez API

Downloads up to N mRNA sequences from NCBI GenBank for a given gene symbol,
saves them as a FASTA file, and extracts a metadata CSV.

Key concepts demonstrated
--------------------------
  • Biopython Entrez: esearch + efetch (the standard NCBI programmatic API)
  • Batch downloading: chunked requests to respect NCBI rate limits
  • Retry logic: exponential back-off on transient network failures
  • FASTA I/O: SeqIO.parse / SeqIO.write for sequence file handling
  • Metadata parsing: organism name, GC content, accession from FASTA headers
  • CLI design: argparse with sensible defaults for every parameter

Usage
-----
    # Live NCBI download (requires email):
    python fetch_sequences.py --email you@example.com

    # Different gene:
    python fetch_sequences.py --gene BRCA1 --n 50 --email you@example.com

    # Demo mode — no NCBI account needed (great for testing / reviewers):
    python fetch_sequences.py --demo

    # With NCBI API key (10× faster):
    python fetch_sequences.py --email you@example.com --apikey YOUR_KEY

Author : Szonja Weigl
Date   : 2025
Dataset: NCBI GenBank (nucleotide / protein databases)
"""

# ─────────────────────────────────────────────────────────────────────────────
# Imports
# ─────────────────────────────────────────────────────────────────────────────
import os
import sys
import time
import logging
import argparse
import csv
import random
from pathlib import Path
from typing import List, Dict, Optional, Tuple

try:
    from Bio import Entrez, SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
except ImportError:
    sys.exit("❌  Biopython not installed.  Run:  pip install biopython")

try:
    from tqdm import tqdm
    _TQDM = True
except ImportError:
    _TQDM = False

# ─────────────────────────────────────────────────────────────────────────────
# Logging
# ─────────────────────────────────────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  [%(levelname)-7s]  %(message)s",
    datefmt="%H:%M:%S",
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler("retrieval.log", mode="w"),
    ],
)
logger = logging.getLogger(__name__)


# ─────────────────────────────────────────────────────────────────────────────
# Constants
# ─────────────────────────────────────────────────────────────────────────────
DEFAULT_EMAIL = "your.email@example.com"   # ← replace with your email
DEFAULT_GENE  = "TP53"
DEFAULT_DB    = "nucleotide"
DEFAULT_N     = 100
BATCH_SIZE    = 20           # sequences per Entrez efetch call
DELAY_NO_KEY  = 0.34         # 3 requests / sec without API key
DELAY_API_KEY = 0.11         # 10 requests / sec with API key
MAX_RETRIES   = 3

# Vertebrate species used in demo mode — biologically realistic names
DEMO_ORGANISMS = [
    "Homo sapiens", "Mus musculus", "Rattus norvegicus",
    "Pan troglodytes", "Bos taurus", "Sus scrofa",
    "Gallus gallus", "Danio rerio", "Xenopus laevis",
    "Canis lupus familiaris", "Equus caballus", "Macaca mulatta",
    "Ovis aries", "Felis catus", "Oryctolagus cuniculus",
    "Gorilla gorilla", "Pongo pygmaeus", "Monodelphis domestica",
    "Ornithorhynchus anatinus", "Taeniopygia guttata",
]
# Rough sequence weights: humans & mice are heavily represented in NCBI
DEMO_WEIGHTS = [25, 20, 10, 5, 5, 4, 4, 4, 3, 3, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1]


# ─────────────────────────────────────────────────────────────────────────────
# Entrez Configuration
# ─────────────────────────────────────────────────────────────────────────────

def configure_entrez(email: str, api_key: Optional[str] = None) -> float:
    """
    Configure Biopython's Entrez module with your credentials.

    NCBI requires an email address so they can contact you if your script
    sends too many requests. An optional API key raises the allowed rate
    from 3 to 10 requests per second — useful for large downloads.

    Args:
        email:   Your email address (required by NCBI policy).
        api_key: NCBI API key (optional). Get one free at:
                 https://www.ncbi.nlm.nih.gov/account/

    Returns:
        The delay (seconds) to use between requests.
    """
    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key
        delay = DELAY_API_KEY
        logger.info("Entrez configured with API key  →  rate limit: 10 req/sec")
    else:
        delay = DELAY_NO_KEY
        logger.info("Entrez configured (no API key)  →  rate limit:  3 req/sec")
    return delay


# ─────────────────────────────────────────────────────────────────────────────
# Step 1 — SEARCH: find matching sequence IDs with esearch
# ─────────────────────────────────────────────────────────────────────────────

def search_ncbi(
    gene: str,
    db: str,
    n: int,
    extra_filters: str = "",
) -> Tuple[List[str], str, str]:
    """
    Search NCBI for sequence IDs matching the gene query.

    Uses Entrez esearch, which returns a list of GI / accession IDs without
    transferring the sequences themselves — efficient for filtering first.

    Entrez query field tags used:
        [Gene Name]      — filters by official HGNC gene symbol
        [Feature Key]    — filters by GenBank annotation type (e.g. 'mRNA')
        [Sequence Length] — avoids very short fragments & genomic scaffolds

    Args:
        gene:          Gene symbol (e.g. "TP53", "BRCA1", "EGFR").
        db:            NCBI database to search ("nucleotide" or "protein").
        n:             Maximum number of IDs to retrieve.
        extra_filters: Additional Entrez field filters (e.g. 'Homo sapiens[Organism]').

    Returns:
        Tuple of (id_list, WebEnv, QueryKey) — the latter two enable
        server-side history for very large result sets.
    """
    # Build a clean, reproducible Entrez query string
    query = (
        f'"{gene}"[Gene Name] '
        f'AND "mRNA"[Feature Key] '
        f'AND 500:10000[Sequence Length]'
    )
    if extra_filters:
        query += f" AND {extra_filters}"

    logger.info(f"Searching NCBI [{db}]  query: {query}")

    # esearch: returns only IDs — no sequence data yet
    handle = Entrez.esearch(db=db, term=query, retmax=n, usehistory="y")
    record = Entrez.read(handle)
    handle.close()

    total    = int(record["Count"])
    ids      = record["IdList"]
    web_env  = record.get("WebEnv", "")
    qkey     = record.get("QueryKey", "")

    logger.info(f"Total records in NCBI: {total:,}  |  Retrieving: {len(ids)}")
    if total == 0:
        raise ValueError(
            f"No records found for '{gene}' in NCBI [{db}]. "
            f"Check the gene symbol spelling."
        )
    return ids, web_env, qkey


# ─────────────────────────────────────────────────────────────────────────────
# Step 2 — FETCH: download sequences with efetch (in batches)
# ─────────────────────────────────────────────────────────────────────────────

def _fetch_one_batch(ids: List[str], db: str, delay: float) -> List[SeqRecord]:
    """
    Fetch a single batch of sequences from NCBI in FASTA format.

    Passing a comma-separated ID list to efetch downloads all records in
    one HTTP call — far more efficient than looping over individual IDs.

    Args:
        ids:   List of NCBI GI / accession IDs for this batch.
        db:    NCBI database name.
        delay: Seconds to sleep after the call (rate-limit compliance).

    Returns:
        List of Biopython SeqRecord objects.
    """
    id_string = ",".join(ids)
    handle    = Entrez.efetch(db=db, id=id_string, rettype="fasta", retmode="text")
    records   = list(SeqIO.parse(handle, "fasta"))
    handle.close()
    time.sleep(delay)   # ← respect NCBI rate limits
    return records


def fetch_with_retry(
    ids: List[str],
    db: str,
    delay: float,
    max_retries: int = MAX_RETRIES,
) -> List[SeqRecord]:
    """
    Fetch one batch with exponential back-off retry on failure.

    Network hiccups and NCBI server errors (HTTP 5xx) are common during
    large downloads. This wrapper retries with increasing wait times so the
    pipeline recovers without crashing.

    Back-off schedule: delay × 2^attempt  (e.g. 0.34s → 0.68s → 1.36s)

    Args:
        ids:         NCBI IDs for this batch.
        db:          NCBI database.
        delay:       Base inter-request delay.
        max_retries: Maximum retry attempts before giving up.

    Returns:
        List of SeqRecord objects (empty if all retries exhausted).
    """
    for attempt in range(1, max_retries + 1):
        try:
            return _fetch_one_batch(ids, db, delay)
        except Exception as err:
            wait = delay * (2 ** attempt)
            logger.warning(
                f"Batch fetch failed (attempt {attempt}/{max_retries}): {err}  "
                f"— retrying in {wait:.1f}s"
            )
            time.sleep(wait)

    logger.error(f"All {max_retries} retries exhausted for batch of {len(ids)} IDs.")
    return []   # Return empty list; pipeline continues with remaining batches


def download_sequences(
    ids: List[str],
    db: str,
    delay: float,
    batch_size: int = BATCH_SIZE,
) -> List[SeqRecord]:
    """
    Download all sequences in batches with a progress bar.

    NCBI recommends fetching > 20 records in batches (not one-by-one) to
    reduce server load and stay within rate limits. This function splits the
    full ID list into chunks and fetches each chunk via fetch_with_retry.

    Args:
        ids:        Full list of NCBI IDs to download.
        db:         NCBI database.
        delay:      Seconds to pause between batch requests.
        batch_size: Sequences per efetch call (NCBI suggests ≤ 500).

    Returns:
        Combined list of all downloaded SeqRecord objects.
    """
    # Split ID list into batches of `batch_size`
    batches = [ids[i : i + batch_size] for i in range(0, len(ids), batch_size)]

    logger.info(
        f"Downloading {len(ids)} sequences "
        f"in {len(batches)} batches of ≤ {batch_size}"
    )

    all_records: List[SeqRecord] = []

    # Wrap with tqdm progress bar if available
    iterator = (
        tqdm(batches, desc="Downloading", unit="batch", ncols=72)
        if _TQDM else batches
    )

    for batch in iterator:
        records = fetch_with_retry(batch, db, delay)
        all_records.extend(records)
        if not _TQDM:
            logger.info(f"  Progress: {len(all_records)} / {len(ids)} sequences")

    logger.info(f"Download complete — {len(all_records)} sequences retrieved")
    return all_records


# ─────────────────────────────────────────────────────────────────────────────
# Step 3 — SAVE: FASTA output + metadata CSV
# ─────────────────────────────────────────────────────────────────────────────

def save_fasta(records: List[SeqRecord], path: str) -> None:
    """
    Write a list of SeqRecord objects to a FASTA file.

    Uses Biopython SeqIO.write() which handles correct FASTA formatting
    (60-character line wrapping, proper header '>id description').

    Args:
        records: List of SeqRecord objects.
        path:    Output file path (e.g. "data/raw/TP53_sequences.fasta").
    """
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    count = SeqIO.write(records, path, "fasta")
    logger.info(f"Saved {count} sequences  →  {path!r}")


def extract_metadata(records: List[SeqRecord]) -> List[Dict]:
    """
    Parse FASTA headers to extract per-sequence metadata.

    NCBI FASTA headers follow the pattern:
        >ACCESSION.VERSION full description [Organism name]

    We extract:
        accession   — unique GenBank identifier
        description — full header text
        organism    — taxonomic name (text inside last [...] pair)
        length_bp   — sequence length in base pairs
        gc_content  — (G + C) / total × 100  (standard measure of sequence bias)

    Args:
        records: List of SeqRecord objects from SeqIO.

    Returns:
        List of dicts, one per sequence.
    """
    metadata = []
    for rec in records:
        desc     = rec.description
        organism = "Unknown"

        # Extract organism: last [...] block in the FASTA description line
        if "[" in desc and "]" in desc:
            organism = desc[desc.rfind("[") + 1 : desc.rfind("]")]

        # GC content = fraction of G and C bases × 100
        seq = str(rec.seq).upper()
        n_gc = seq.count("G") + seq.count("C")
        gc   = round(n_gc / len(seq) * 100, 2) if seq else 0.0

        metadata.append({
            "accession"  : rec.id,
            "description": desc,
            "organism"   : organism,
            "length_bp"  : len(rec.seq),
            "gc_content" : gc,
        })

    return metadata


def save_metadata_csv(metadata: List[Dict], path: str) -> None:
    """
    Save sequence metadata to a CSV file.

    The CSV can be loaded directly into pandas for downstream analysis
    (plotting, filtering, export to other tools).

    Args:
        metadata: List of metadata dicts from extract_metadata().
        path:     Output CSV path.
    """
    if not metadata:
        logger.warning("No metadata to save.")
        return

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=metadata[0].keys())
        writer.writeheader()
        writer.writerows(metadata)

    logger.info(f"Metadata saved  →  {path!r}  ({len(metadata)} rows)")


# ─────────────────────────────────────────────────────────────────────────────
# Demo Mode — synthetic data for offline testing
# ─────────────────────────────────────────────────────────────────────────────

def _random_nucleotide_seq(length: int, gc_target: float) -> str:
    """
    Generate a random nucleotide sequence with approximately the given GC%.

    Used only in demo mode to create biologically plausible synthetic data.
    TP53 mRNA GC content is ~48% in humans; vertebrates cluster around 43–55%.

    Args:
        length:    Desired sequence length in base pairs.
        gc_target: Target GC fraction (0.0 – 1.0).

    Returns:
        Sequence string of A, T, G, C characters.
    """
    at_prob = (1 - gc_target) / 2   # equal split of A and T
    gc_prob = gc_target / 2          # equal split of G and C
    bases = random.choices(
        ["A", "T", "G", "C"],
        weights=[at_prob, at_prob, gc_prob, gc_prob],
        k=length,
    )
    return "".join(bases)


def generate_demo_sequences(gene: str, n: int) -> List[SeqRecord]:
    """
    Generate synthetic but biologically realistic FASTA sequences.

    This lets reviewers run the full pipeline without an NCBI account.
    Sequence properties are modelled on real TP53 mRNA data:
        • Length: log-normal around 2,600 bp (main isoform), σ = 0.35
        • GC%: normal distribution around 48%, σ = 3%
        • Organisms: weighted by NCBI representation (human > mouse > rat …)

    Args:
        gene: Gene name used in FASTA headers.
        n:    Number of synthetic sequences to generate.

    Returns:
        List of SeqRecord objects.
    """
    random.seed(42)   # reproducibility
    import math

    records = []
    for i in range(n):
        organism = random.choices(DEMO_ORGANISMS, weights=DEMO_WEIGHTS, k=1)[0]

        # Log-normal length distribution centred on ~2,600 bp
        mu_log    = math.log(2600)
        sigma_log = 0.35
        length    = max(500, min(8000, int(random.lognormvariate(mu_log, sigma_log))))

        # GC content: normal distribution, clipped to [38%, 62%]
        gc_pct = max(0.38, min(0.62, random.gauss(0.48, 0.03)))

        seq_str = _random_nucleotide_seq(length, gc_pct)
        acc     = f"DEMO_{gene}_{i+1:04d}"
        desc    = f"{acc} {gene} mRNA, partial cds [{organism}]"

        records.append(
            SeqRecord(Seq(seq_str), id=acc, name=acc, description=desc)
        )

    logger.info(f"Demo mode: generated {len(records)} synthetic {gene} sequences")
    return records


# ─────────────────────────────────────────────────────────────────────────────
# Summary
# ─────────────────────────────────────────────────────────────────────────────

def print_summary(records: List[SeqRecord], metadata: List[Dict], gene: str) -> None:
    """
    Print a human-readable retrieval summary to stdout.

    Args:
        records:  Downloaded / generated SeqRecord list.
        metadata: Parsed metadata list.
        gene:     Gene symbol (for display).
    """
    from collections import Counter

    lengths   = [m["length_bp"]   for m in metadata]
    gcs       = [m["gc_content"]  for m in metadata]
    organisms = Counter(m["organism"] for m in metadata)

    banner = "═" * 58
    print(f"\n  {banner}")
    print(f"  ║   RETRIEVAL SUMMARY   —   {gene} mRNA sequences")
    print(f"  {banner}")
    print(f"  Sequences downloaded   :  {len(records)}")
    print(f"  Unique organisms       :  {len(organisms)}")
    print(f"  Avg sequence length    :  {sum(lengths)/len(lengths):>8,.0f} bp")
    print(f"  Length range           :  {min(lengths):,} – {max(lengths):,} bp")
    print(f"  Avg GC content         :  {sum(gcs)/len(gcs):>7.1f} %")
    print(f"  GC range               :  {min(gcs):.1f}% – {max(gcs):.1f}%")
    print(f"  {banner}")
    print(f"  Top organisms:")
    for org, count in organisms.most_common(5):
        bar = "█" * count
        print(f"    {count:4d}×  {org}")
    print()


# ─────────────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Automated NCBI sequence retrieval — Biopython Entrez pipeline.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples
--------
  # Live download (100 TP53 mRNA sequences):
  python fetch_sequences.py --email you@example.com

  # Different gene, 50 sequences:
  python fetch_sequences.py --gene BRCA1 --n 50 --email you@example.com

  # Protein sequences:
  python fetch_sequences.py --gene TP53 --db protein --email you@example.com

  # Demo mode (no NCBI account required):
  python fetch_sequences.py --demo
        """,
    )
    p.add_argument("--gene",   default=DEFAULT_GENE,   help="Gene symbol (default: TP53)")
    p.add_argument("--db",     default=DEFAULT_DB,     help="NCBI database (default: nucleotide)")
    p.add_argument("--n",      default=DEFAULT_N,      type=int, help="Sequences to retrieve (default: 100)")
    p.add_argument("--email",  default=DEFAULT_EMAIL,  help="Email for NCBI (required for live mode)")
    p.add_argument("--apikey", default=None,           help="NCBI API key — 10× faster (optional)")
    p.add_argument("--outdir", default="data",         help="Root output directory (default: data/)")
    p.add_argument("--batch",  default=BATCH_SIZE,     type=int, help="Sequences per API call (default: 20)")
    p.add_argument("--demo",   action="store_true",    help="Generate synthetic data without NCBI access")
    return p.parse_args()


# ─────────────────────────────────────────────────────────────────────────────
# Main Pipeline
# ─────────────────────────────────────────────────────────────────────────────

def main() -> None:
    args = parse_args()

    logger.info("━" * 55)
    logger.info("  NCBI Automated Sequence Retrieval — Biopython")
    logger.info("━" * 55)

    # ── Branch: DEMO mode vs LIVE NCBI ──────────────────────────────────────
    if args.demo:
        logger.info("Running in DEMO mode — synthetic sequences (no NCBI needed)")
        records = generate_demo_sequences(args.gene, args.n)
    else:
        if args.email == DEFAULT_EMAIL:
            logger.warning(
                "Using placeholder email. Please supply --email your.real@email.com "
                "(required by NCBI policy). Using --demo avoids this requirement."
            )
        # Step 1: configure Entrez credentials & rate limiting
        delay = configure_entrez(args.email, args.apikey)

        # Step 2: esearch — get IDs matching the gene query
        ids, _, _ = search_ncbi(args.gene, args.db, args.n)

        # Step 3: efetch — download sequences in batches with retry
        records = download_sequences(ids, args.db, delay, args.batch)

    if not records:
        logger.error("No sequences retrieved. Exiting.")
        sys.exit(1)

    # Step 4: save FASTA
    fasta_path = os.path.join(args.outdir, "raw", f"{args.gene}_sequences.fasta")
    save_fasta(records, fasta_path)

    # Step 5: extract metadata → save CSV
    metadata   = extract_metadata(records)
    meta_path  = os.path.join(args.outdir, "processed", f"{args.gene}_metadata.csv")
    save_metadata_csv(metadata, meta_path)

    # Step 6: print human-readable summary
    print_summary(records, metadata, args.gene)

    logger.info("Pipeline complete ✓")


if __name__ == "__main__":
    main()
