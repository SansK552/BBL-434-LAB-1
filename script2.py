import sys

def unique_kmer_count(fasta_file, k=3):
    sequence = []   # sequence as list

    with open(fasta_file, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue      # skip empty lines

            if line.startswith(">"):
                continue      # skip FASTA header

            sequence.append(line)

    sequence = "".join(sequence)   # convert list to string

    kmers = set()

    for i in range(len(sequence) - k + 1):
        kmers.add(sequence[i:i+k])

    return len(kmers)

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python unique_kmer.py <seq.fa>")
        sys.exit(1)

    fasta_file = sys.argv[1]
    count = unique_kmer_count(fasta_file)
    print(f"Unique 3-mer count: {count}")
