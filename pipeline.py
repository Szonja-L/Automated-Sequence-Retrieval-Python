#!/usr/bin/env python3
"""
pipeline.py
===========
End-to-end NCBI Sequence Retrieval & Analysis Pipeline.

Orchestrates the full workflow in a single command:
    1. fetch_sequences.py  — download / generate sequences + metadata CSV
    2. analyze_sequences.py — statistics + all visualisation figures

Usage
-----
    # Full pipeline with live NCBI download:
    python pipeline.py --email you@example.com

    # Demo mode (no NCBI account needed):
    python pipeline.py --demo

    # Custom gene:
    python pipeline.py --gene BRCA1 --n 50 --email you@example.com

Author : Szonja Weigl
Date   : 2025
"""

import argparse
import subprocess
import sys
import time
from pathlib import Path


# ─────────────────────────────────────────────────────────────────────────────
# Pipeline Orchestrator
# ─────────────────────────────────────────────────────────────────────────────

def run_step(description: str, cmd: list) -> None:
    """
    Run a pipeline step via subprocess and stream output live.

    Args:
        description: Human-readable step label (printed as a header).
        cmd:         Command list passed to subprocess.run.

    Raises:
        SystemExit: If the subprocess exits with a non-zero return code.
    """
    bar = "─" * 55
    print(f"\n  {bar}")
    print(f"  ▶  {description}")
    print(f"  {bar}")

    result = subprocess.run(cmd, text=True)

    if result.returncode != 0:
        print(f"\n  ✗  Step failed (exit code {result.returncode}). Aborting pipeline.")
        sys.exit(result.returncode)

    print(f"  ✓  {description} — done")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Full NCBI retrieval + analysis pipeline.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples
--------
  python pipeline.py --demo
  python pipeline.py --gene BRCA1 --n 50 --email you@uni.nl
  python pipeline.py --gene TP53  --n 100 --email you@uni.nl --apikey YOUR_KEY
        """,
    )
    p.add_argument("--gene",   default="TP53",    help="Gene symbol")
    p.add_argument("--db",     default="nucleotide", help="NCBI database")
    p.add_argument("--n",      default=100, type=int, help="Sequences to retrieve")
    p.add_argument("--email",  default="your.email@example.com", help="Your email (NCBI)")
    p.add_argument("--apikey", default=None, help="NCBI API key (optional)")
    p.add_argument("--outdir", default="data",    help="Data output directory")
    p.add_argument("--figdir", default="results/figures", help="Figures directory")
    p.add_argument("--demo",   action="store_true", help="Run in demo mode (no NCBI)")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    print("\n" + "═" * 57)
    print("  NCBI Sequence Retrieval — Full Pipeline")
    print("  Gene:  ", args.gene)
    print("  Mode:  ", "DEMO (synthetic data)" if args.demo else "LIVE (NCBI)")
    print("═" * 57)

    t_start = time.time()

    # ── Step 1: Fetch / generate sequences ──────────────────────────────────
    fetch_cmd = [
        sys.executable, "fetch_sequences.py",
        "--gene",   args.gene,
        "--db",     args.db,
        "--n",      str(args.n),
        "--email",  args.email,
        "--outdir", args.outdir,
    ]
    if args.demo:
        fetch_cmd.append("--demo")
    if args.apikey:
        fetch_cmd += ["--apikey", args.apikey]

    run_step("Step 1 / 2  — Sequence Retrieval (Biopython Entrez)", fetch_cmd)

    # ── Step 2: Analyse & visualise ─────────────────────────────────────────
    meta_path  = f"{args.outdir}/processed/{args.gene}_metadata.csv"
    fasta_path = f"{args.outdir}/raw/{args.gene}_sequences.fasta"

    analyse_cmd = [
        sys.executable, "analyze_sequences.py",
        "--gene",   args.gene,
        "--meta",   meta_path,
        "--fasta",  fasta_path,
        "--outdir", args.figdir,
    ]

    run_step("Step 2 / 2  — Sequence Analysis & Visualisation", analyse_cmd)

    # ── Done ────────────────────────────────────────────────────────────────
    elapsed = time.time() - t_start
    print(f"\n  {'═' * 55}")
    print(f"  ✓  Pipeline complete in {elapsed:.1f}s")
    print(f"\n  Outputs:")
    print(f"    FASTA     →  {fasta_path}")
    print(f"    Metadata  →  {meta_path}")
    print(f"    Figures   →  {args.figdir}/")
    print(f"    Log       →  retrieval.log")
    print(f"  {'═' * 55}\n")


if __name__ == "__main__":
    main()
