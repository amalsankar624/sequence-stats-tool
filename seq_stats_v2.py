"""
Sequence Statistics Tool V2
Readsw a FASTA file and prints:
- Number of sequences 
- Min, Max, Average, Median length, and N50
- GC content per sequence (as a formatted table)
"""

import sys 
import statistics 
import argparse
from Bio import SeqIO

def calculate_gc_content(seq): 
    """Return GC content as a percentage (case-insensitive)."""
    if len(seq) == 0:
        return 0.0
    seq_upper = str(seq).upper()
    gc_count = seq_upper.count('G') + seq_upper.count('C')
    return (gc_count / len(seq)) * 100

def calculate_n50(lengths):
    """Calculate N50 from a list of sequence lengths."""
    lengths_sorted = sorted(lengths, reverse=True)
    half_total = sum(lengths_sorted) / 2
    cumulative = 0
    for l in lengths_sorted:
        cumulative += l
        if cumulative >= half_total:
            return l
    return 0

def main():
    parser = argparse.ArgumentParser(
        description="Sequence Statistics Tool - analyze a FASTA file."
    )
    parser.add_argument("fasta_file", help="Path to the input FASTA file")
    args = parser.parse_args()

    # --- Parse FASTA file ---
    try:
        records = list(SeqIO.parse(args.fasta_file, "fasta"))
    except FileNotFoundError:
        print(f"Error: File '{args.fasta_file}' not found.")
        sys.exit(1)
    except Exception as e:
        print(f"Error reading file: {e}")
        sys.exit(1)

    if not records:
        print("No sequences found in the file.")
        sys.exit(0)

    # --- Compute summary  statistics ---
    lengths = [len(record.seq) for record in records]
    min_len = min(lengths)
    max_len = max(lengths)
    avg_len = sum(lengths) / len(lengths)
    median_len = statistics.median(lengths)
    n50 = calculate_n50(lengths)

    # --- Print Summary ---
    print(f"\nFile: {args.fasta_file}")
    print(f"Number of sequences : {len(records)}")
    print(f"Minimum length      : {min_len} bp")
    print(f"Maximum length      : {max_len} bp")
    print(f"Average length      : {avg_len:.2f} bp")
    print(f"Median length       : {median_len:.2f} bp")
    print(f"N50                 : {n50} bp\n")

    # --- Build per-sequence rows ---
    rows = []
    for record in records:
        gc = calculate_gc_content(record.seq)
        rows.append({
            "id": record.id,
            "length": len(record.seq),
            "gc": gc
        })

    # --- Print formatted table ---
    col1, col2, col3 = 30, 12, 16
    header = f"{'Sequence ID':<{col1}} {'length (bp)':>{col2}} {'GC Content(%)':>{col3}}"
    print(header)
    print("-" * (col1 + col2 + col3 + 2))
    for row in rows:
        print(f"{row['id']:<{col1}} {row['length']:>{col2}} {row['gc']:>{col3}.2f}")

if __name__=="__main__":
    main()
