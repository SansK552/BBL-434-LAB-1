import sys
import matplotlib
matplotlib.use("Agg")  # Force non-GUI backend for terminal usage
import matplotlib.pyplot as plt


def read_fasta(file_path):
    """Read FASTA file and return concatenated genome sequence."""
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


def calculate_cumulative_gc_skew(sequence, window_size, step):
    """
    Calculate cumulative GC skew using sliding windows.
    Returns genomic coordinates and cumulative skew values.
    """
    coords = []
    cumulative_skew = []
    running_total = 0.0

    for i in range(0, len(sequence) - window_size + 1, step):
        window = sequence[i:i + window_size]
        g = window.count('G')
        c = window.count('C')

        if g + c > 0:
            skew = (g - c) / (g + c)
        else:
            skew = 0.0

        running_total += skew
        cumulative_skew.append(running_total)
        coords.append(i + window_size // 2)

    return coords, cumulative_skew


def main():
    if len(sys.argv) != 2:
        print("Usage: python script3.py genomic.fa")
        sys.exit(1)

    fasta_file = sys.argv[1]
    output_plot = "script3_plot1.png"

    WINDOW = 5000
    STEP = 500

    print(f"Loading genome from: {fasta_file}")
    genome = read_fasta(fasta_file)
    genome_length = len(genome)

    print(f"Genome length: {genome_length} bp")

    if genome_length < WINDOW:
        print("Genome shorter than window size. Cannot generate GC skew plot.")
        sys.exit(0)

    print(f"Calculating cumulative GC skew (Window={WINDOW}, Step={STEP})...")
    coords, skew_values = calculate_cumulative_gc_skew(genome, WINDOW, STEP)

    if not skew_values:
        print("No GC skew values calculated.")
        sys.exit(0)

    # Identify ORI (global minimum)
    min_skew = min(skew_values)
    min_index = skew_values.index(min_skew)
    ori_position = coords[min_index]

    print("-" * 40)
    print(f"Minimum cumulative GC skew: {min_skew:.4f}")
    print(f"Predicted ORI position: {ori_position} bp")
    print("-" * 40)

    # Plot
    plt.figure(figsize=(12, 6))
    plt.plot(coords, skew_values, linewidth=1.5, label="Cumulative GC Skew")
    plt.scatter(ori_position, min_skew, color="red", zorder=5,
                label=f"Predicted ORI ({ori_position} bp)")

    plt.xlabel("Genomic Position (bp)")
    plt.ylabel("Cumulative GC Skew")
    plt.title("Cumulative GC Skew Plot")
    plt.axhline(0, linestyle="--", linewidth=0.8)
    plt.legend()
    plt.grid(alpha=0.3)

    plt.savefig(output_plot, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"GC skew plot saved as: {output_plot}")


if __name__ == "__main__":
    main()
