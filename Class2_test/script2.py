import sys
from collections import defaultdict

def read_fasta(file_path):
    sequence = []
    try:
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('>'):
                    continue
                sequence.append(line.upper())
    except FileNotFoundError:
        print(f"Error: File {file_path} not found.")
        sys.exit(1)
    return "".join(sequence)


def get_all_clump_kmers(sequence, k, L, t):
    n = len(sequence)
    all_clump_kmers = set()

    if n < L:
        return []

    counts = defaultdict(int)

    # First window
    for j in range(L - k + 1):
        kmer = sequence[j:j + k]
        counts[kmer] += 1

    for kmer, count in counts.items():
        if count >= t:
            all_clump_kmers.add(kmer)

    # Slide window
    for i in range(1, n - L + 1):
        out_kmer = sequence[i - 1:i - 1 + k]
        counts[out_kmer] -= 1

        in_kmer = sequence[i + L - k:i + L]
        counts[in_kmer] += 1

        if counts[in_kmer] >= t:
            all_clump_kmers.add(in_kmer)

    return sorted(all_clump_kmers)


def main():
    if len(sys.argv) != 2:
        print("Usage: python script2.py genomic.fa")
        sys.exit(1)

    fasta_file = sys.argv[1]

    K, L, T = 8, 1000, 3

    genome = read_fasta(fasta_file)
    clump_kmers = get_all_clump_kmers(genome, K, L, T)

    print("Clump-forming k-mers:")
    if clump_kmers:
        for kmer in clump_kmers:
            print(kmer)
    else:
        print("None found")


if __name__ == "__main__":
    main()
