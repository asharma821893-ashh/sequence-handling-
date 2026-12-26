
import argparse
from collections import Counter


def read_fasta(filename):
    """Read sequences from a FASTA file."""
    sequences = {}
    current_id = None

    with open(filename, "r", encoding="utf-8") as file:
        for line in file:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                current_id = line[1:].split()[0]

                if not current_id:
                    raise ValueError("Missing sequence ID")

                if current_id in sequences:
                    raise ValueError(
                        f"Duplicate sequence ID: {current_id}"
                    )

                sequences[current_id] = ""

            else:
                if current_id is None:
                    raise ValueError(
                        "Invalid FASTA format: missing header"
                    )

                sequences[current_id] += line.upper()

    if not sequences:
        raise ValueError("No sequences found in FASTA file")

    return sequences


def analyze_sequence(sequence):
    """Calculate basic DNA sequence properties."""
    counts = Counter(sequence)

    length = len(sequence)

    a = counts["A"]
    t = counts["T"]
    g = counts["G"]
    c = counts["C"]

    valid_bases = a + t + g + c

    gc_content = (
        ((g + c) / valid_bases) * 100
        if valid_bases > 0 else 0
    )

    return length, gc_content, counts


def main():
    parser = argparse.ArgumentParser(
        description="Analyze DNA sequences from FASTA files"
    )

    parser.add_argument(
        "input",
        help="Path to input FASTA file"
    )

    parser.add_argument(
        "-o", "--output",
        default="output.txt",
        help="Output report filename"
    )

    args = parser.parse_args()

    sequences = read_fasta(args.input)

    with open(args.output, "w", encoding="utf-8") as report:

        report.write("DNA SEQUENCE ANALYSIS REPORT\n")
        report.write("=" * 40 + "\n")

        for seq_id, sequence in sequences.items():

            length, gc, counts = analyze_sequence(sequence)

            report.write(f"\nSequence ID: {seq_id}\n")
            report.write(f"Sequence: {sequence}\n")
            report.write(f"Length: {length}\n")
            report.write(f"GC Content: {gc:.2f}%\n")

            report.write("Nucleotide Composition:\n")

            for base in ["A", "T", "G", "C"]:
                report.write(
                    f"{base}: {counts[base]}\n"
                )

            report.write(
                f"Other symbols: "
                f"{length - sum(counts[b] for b in 'ATGC')}\n"
            )

            report.write("-" * 40 + "\n")

    print("Analysis completed successfully!")
    print(f"Report saved as: {args.output}")


if __name__ == "__main__":
    main()
