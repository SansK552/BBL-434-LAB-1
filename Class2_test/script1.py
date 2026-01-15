import sys
import matplotlib.pyplot as plt
from collections import defaultdict

# -----------------------------
# Parameters
# -----------------------------
K = 8
WINDOW_SIZE = 5000
STEP_SIZE = 500


# -----------------------------
# FASTA parser
# -----------------------------
def parse_fasta(filename):
    sequence = []
    with open(filename) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                continue
            sequence.append(line.upper())
    return "".join(sequence)


# -----------------------------
# K-mer counter
# -----------------------------
def count_kmers(seq, k):
    counts = defaultdict(int)
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i + k]
        if "N" not in kmer:
            counts[kmer] += 1
    return counts


# -----------------------------
# Sliding window ORI enrichment
# -----------------------------
def sliding_window_enrichment(sequence):
    positions = []
    enrichment = []

    for start in range(0, len(sequence) - WINDOW_SIZE + 1, STEP_SIZE):
        window_seq = sequence[start:start + WINDOW_SIZE]
        kmer_counts = count_kmers(window_seq, K)

        if not kmer_counts:
            continue

        max_kmer_freq = max(kmer_counts.values())
        midpoint = start + WINDOW_SIZE // 2

        positions.append(midpoint)
        enrichment.append(max_kmer_freq)

    return positions, enrichment


# -----------------------------
# Main
# -----------------------------
if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python script1.py genomic.fa")
        sys.exit(1)

    fasta_file = sys.argv[1]
    genome = parse_fasta(fasta_file)

    positions, enrichment = sliding_window_enrichment(genome)

    plt.figure(figsize=(12, 4))
    plt.plot(positions, enrichment, linewidth=1)
    plt.xlabel("Genome Position (bp)")
    plt.ylabel("Max 8-mer Frequency per Window")
    plt.title("ORI Signal Detection via 8-mer Enrichment")
    plt.tight_layout()
    plt.savefig("script1_plot.png", dpi=300)
    plt.close()
