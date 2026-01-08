import sys

def fasta_length(fasta_file):
    sequence = ""

    with open(fasta_file, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue      # skip empty lines

            if line.startswith(">"):
                continue      # skip FASTA header

            sequence += line  # collect sequence lines

    return len(sequence)

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python fasta_len.py <seq.fa>")
        sys.exit(1)

    fasta_file = sys.argv[1]
    length = fasta_length(fasta_file)
    print(f"Sequence length: {length}")
