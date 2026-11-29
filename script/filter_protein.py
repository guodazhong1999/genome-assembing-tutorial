
#!/usr/bin/env python3

import argparse
import os
from collections import Counter


def read_fasta(filename):
    """Read multi-line FASTA records."""
    header = None
    seq = []

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq)

                header = line[1:]
                seq = []
            else:
                seq.append("".join(line.split()))

        if header is not None:
            yield header, "".join(seq)


def write_fasta(handle, header, seq):
    """Write FASTA with 60 residues per line."""
    handle.write(">" + header + "\n")

    for i in range(0, len(seq), 60):
        handle.write(seq[i:i + 60] + "\n")


def main():

    parser = argparse.ArgumentParser(
        description="Quality control of predicted protein sequences"
    )

    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input protein FASTA"
    )

    parser.add_argument(
        "-o", "--outdir",
        default="protein_QC",
        help="Output directory"
    )

    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    def out(filename):
        return os.path.join(args.outdir, filename)

    stats = Counter()

    with open(out("protein.clean.fa"), "w") as clean, \
         open(out("protein.removed.fa"), "w") as removed, \
         open(out("non_M_start.fa"), "w") as non_m_fa, \
         open(out("internal_stop.fa"), "w") as stop_fa, \
         open(out("non_M_start.ids"), "w") as non_m_ids, \
         open(out("internal_stop.ids"), "w") as stop_ids, \
         open(out("removed.ids"), "w") as removed_ids, \
         open(out("retained.ids"), "w") as retained_ids, \
         open(out("protein_QC_details.tsv"), "w") as detail:

        detail.write(
            "Protein_ID\tLength\tFirst_AA\tLast_AA\t"
            "Non_M_start\tInternal_stop\t"
            "Internal_stop_count\tInternal_stop_positions\t"
            "Status\tReason\n"
        )

        for header, seq in read_fasta(args.input):

            protein_id = header.split()[0]
            seq_upper = seq.upper()

            stats["Total"] += 1

            # Check whether protein starts with M
            non_m = not seq_upper.startswith("M")

            # Check internal stop codons.
            # A single terminal '*' is allowed.
            stop_positions = [
                i + 1
                for i, aa in enumerate(seq_upper[:-1])
                if aa == "*"
            ]

            internal_stop = bool(stop_positions)

            reasons = []

            if non_m:
                stats["Non_M_start"] += 1
                reasons.append("Non_M_start")

                non_m_ids.write(protein_id + "\n")
                write_fasta(non_m_fa, header, seq)

            if internal_stop:
                stats["Internal_stop"] += 1
                reasons.append("Internal_stop")

                stop_ids.write(protein_id + "\n")
                write_fasta(stop_fa, header, seq)

            if non_m and internal_stop:
                stats["Both_errors"] += 1

            if not seq:
                stats["Empty_sequence"] += 1
                reasons.append("Empty_sequence")

            if reasons:
                status = "Removed"
                stats["Removed"] += 1

                removed_ids.write(protein_id + "\n")
                write_fasta(removed, header, seq)

            else:
                status = "Retained"
                stats["Retained"] += 1

                retained_ids.write(protein_id + "\n")
                write_fasta(clean, header, seq)

            detail.write(
                f"{protein_id}\t"
                f"{len(seq_upper.rstrip('*'))}\t"
                f"{seq_upper[0] if seq else 'NA'}\t"
                f"{seq_upper[-1] if seq else 'NA'}\t"
                f"{int(non_m)}\t"
                f"{int(internal_stop)}\t"
                f"{len(stop_positions)}\t"
                f"{','.join(map(str, stop_positions)) or 'NA'}\t"
                f"{status}\t"
                f"{';'.join(reasons) or 'PASS'}\n"
            )

    total = stats["Total"]

    summary = [
        ("Total proteins", total),
        ("Non-M start", stats["Non_M_start"]),
        ("Internal stop", stats["Internal_stop"]),
        ("Both errors", stats["Both_errors"]),
        ("Only non-M start",
         stats["Non_M_start"] - stats["Both_errors"]),
        ("Only internal stop",
         stats["Internal_stop"] - stats["Both_errors"]),
        ("Empty sequence", stats["Empty_sequence"]),
        ("Removed proteins", stats["Removed"]),
        ("Retained proteins", stats["Retained"])
    ]

    with open(out("protein_QC_summary.tsv"), "w") as f:

        f.write("Category\tCount\tPercentage\n")

        print("\nProtein quality control summary")
        print("-" * 65)
        print(f"{'Category':<25}{'Count':>12}{'Percentage':>15}")

        for category, count in summary:

            pct = count / total * 100 if total else 0

            f.write(f"{category}\t{count}\t{pct:.4f}%\n")

            print(f"{category:<25}{count:>12}{pct:>14.4f}%")

    print("-" * 65)
    print("Output directory:", args.outdir)
    print("Protein QC completed.")


if __name__ == "__main__":
    main()
