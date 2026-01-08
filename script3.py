import sys

def count_fasta_records(fasta_file):
    record_count = 0

    with open(fasta_file, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue      # skip empty lines

            if line.startswith(">"):
                record_count += 1

    return record_count

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python count_records.py <seq.mfa>")
        sys.exit(1)

    fasta_file = sys.argv[1]
    count = count_fasta_records(fasta_file)
    print(f"Number of FASTA records: {count}")
