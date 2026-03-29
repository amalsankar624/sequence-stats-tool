"""
Sequence Statistics Tool
Reads a FASTA file and prints:
- Number of sequences 
- Min, Max, Average length
- GC content per sequence (as a table)
"""

import sys
from Bio import SeqIO

def calculate_gc_content(seq): 
    """Return GC content as a percentage."""
    if len(seq) == 0:
        return 0.0
    gc_count = seq.count('G') + seq.count('C')
    return (gc_count / len(seq)) * 100

def main(fasta_file):
    # Parse the FASTA file
    records = list(SeqIO.parse(fasta_file, "fasta"))

    if not records:
        print("No sequences found in the file.")
        return
    
    # Collect lengths
    lengths = [len(record.seq) for record in records]
    min_len = min(lengths) 
    max_len = max(lengths)
    avg_len = sum(lengths) / len(lengths)

    # Header output
    print(f"File: {fasta_file}")
    print(f"Number of sequences: {len(records)}")
    print(f"Minimum length: {min_len} bp")
    print(f"Maximum length: {max_len} bp")
    print(f"Average length: {avg_len:.2f} bp\n")

    # GC content table
    print("Sequence ID\tLength (bp)\tGC content (%)")
    print("-" * 50)
    for record in records:
        seq_id = record.id
        seq_len = len(record.seq)
        gc = calculate_gc_content(record.seq)
        print(f"{seq_id}\t{seq_len}\t\t{gc:.2f}")

if __name__ == "__main__":
    # Check command-line argument
    if len(sys.argv) != 2:
        print("Usage: python seq_stats.py <fasta_file>")
        sys.exit(1)

    fasta_file = sys.argv[1]
    main(fasta_file)