
#!/usr/bin/env python3

import argparse
import re
import os
from collections import defaultdict, Counter


def parse_attributes(text):
    attrs = {}
    for item in text.strip().strip(";").split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key] = value
    return attrs


def chr_code(chrom):
    if chrom == "Unknown":
        return "00"

    match = re.fullmatch(r"Chr(0[1-9]|1[0-5])", chrom)

    if match:
        return match.group(1)

    raise ValueError("Unexpected chromosome: " + chrom)


def main():

    parser = argparse.ArgumentParser(
        description="Rename BRAKER3 GFF3 gene models"
    )

    parser.add_argument("-i", required=True,
                        help="Input GFF3")

    parser.add_argument("-o", required=True,
                        help="Output GFF3")

    parser.add_argument("-p", "--prefix",
                        default="LMS")

    parser.add_argument("--step", type=int,
                        default=10)

    parser.add_argument("--start", type=int,
                        default=10)

    parser.add_argument("--width", type=int,
                        default=6)

    args = parser.parse_args()

    if os.path.realpath(args.i) == os.path.realpath(args.o):
        raise ValueError("Input and output must differ")

    if min(args.step, args.start, args.width) < 1:
        raise ValueError("Invalid numbering parameters")

    genes = defaultdict(list)
    id_map = {}
    records = []
    old_ids = set()
    gene_mapping = []
    transcript_mapping = []
    stats = Counter()

    # Step 1: Read GFF3

    with open(args.i) as f:

        for line in f:

            line = line.rstrip("\n")

            if line.startswith("##FASTA"):
                raise ValueError("Embedded FASTA detected")

            if line.startswith("#") or not line.strip():

                # Preserve GFF3 directives only
                if line.startswith("##"):
                    records.append((line, None, None))

                continue

            fields = line.split("\t")

            if len(fields) != 9:
                raise ValueError("Invalid GFF3 line: " + line)

            attrs = parse_attributes(fields[8])
            feature = fields[2]
            old_id = attrs.get("ID")

            chr_code(fields[0])

            records.append((line, fields, attrs))
            stats[feature] += 1

            if old_id:

                if old_id in old_ids:
                    raise ValueError(
                        "Duplicate input ID: " + old_id
                    )

                old_ids.add(old_id)

            if feature == "gene":

                if not old_id:
                    raise ValueError("Gene without ID")

                genes[fields[0]].append(
                    (
                        int(fields[3]),
                        int(fields[4]),
                        old_id,
                        fields[6]
                    )
                )

    if not genes:
        raise ValueError("No genes detected")

    # Step 2: Rename genes by chromosome and position

    for chrom in sorted(
        genes,
        key=lambda x: (
            x == "Unknown",
            chr_code(x)
        )
    ):

        code = chr_code(chrom)

        sorted_genes = sorted(
            genes[chrom],
            key=lambda x: (x[0], x[1], x[2])
        )

        for i, (start, end, old_id, strand) in enumerate(
            sorted_genes
        ):

            number = args.start + i * args.step

            new_id = (
                f"{args.prefix}{code}g"
                f"{number:0{args.width}d}"
            )

            id_map[old_id] = new_id

            gene_mapping.append(
                (
                    old_id, new_id, chrom,
                    start, end, strand
                )
            )

    # Step 3: Rename transcripts and child features
    # Preserve original BRAKER3 suffixes

    for old_id in old_ids:

        if old_id in id_map:
            continue

        gene_id, separator, suffix = old_id.partition(".")

        if not separator or gene_id not in id_map:

            raise ValueError(
                "Cannot map feature ID: " + old_id
            )

        id_map[old_id] = (
            id_map[gene_id] + "." + suffix
        )

    # Step 4: Validate new IDs

    if len(set(id_map.values())) != len(id_map):

        raise ValueError("Duplicate new IDs detected")

    # Check Parent relationships before writing

    for _, fields, attrs in records:

        if fields is None:
            continue

        for parent in attrs.get("Parent", "").split(","):

            if parent and parent not in id_map:

                raise ValueError(
                    "Unknown Parent: " + parent
                )

    # Step 5: Write renamed GFF3

    with open(args.o, "w") as out:

        out.write("##gff-version 3\n")

        for line, fields, attrs in records:

            if fields is None:

                if not line.startswith("##gff-version"):
                    out.write(line + "\n")

                continue

            old_id = attrs.get("ID")

            if old_id:
                attrs["ID"] = id_map[old_id]

            # Update references to other features
            for key in ("Parent", "Derives_from"):

                if key in attrs:

                    attrs[key] = ",".join(
                        id_map[x]
                        for x in attrs[key].split(",")
                    )

            if fields[2] in ("mRNA", "transcript"):

                transcript_mapping.append(
                    (
                        old_id,
                        attrs["ID"],
                        fields[0],
                        fields[3],
                        fields[4],
                        fields[6]
                    )
                )

            fields[8] = ";".join(
                f"{key}={value}"
                for key, value in attrs.items()
            )

            out.write("\t".join(fields) + "\n")

    # Step 6: Gene ID mapping

    with open(args.o + ".gene_mapping.tsv", "w") as out:

        out.write(
            "Old_ID\tNew_ID\tChr\tStart\tEnd\tStrand\n"
        )

        for row in gene_mapping:
            out.write("\t".join(map(str, row)) + "\n")

    # Step 7: Transcript ID mapping

    with open(args.o + ".transcript_mapping.tsv", "w") as out:

        out.write(
            "Old_ID\tNew_ID\tChr\tStart\tEnd\tStrand\n"
        )

        for row in transcript_mapping:
            out.write("\t".join(map(str, row)) + "\n")

    # Step 8: Complete ID mapping

    with open(args.o + ".all_ID_mapping.tsv", "w") as out:

        out.write("Old_ID\tNew_ID\n")

        for old_id, new_id in sorted(id_map.items()):

            out.write(f"{old_id}\t{new_id}\n")

    # Step 9: Summary

    print("\nChromosome\tGene_count")

    for chrom in sorted(
        genes,
        key=lambda x: (
            x == "Unknown",
            chr_code(x)
        )
    ):

        print(f"{chrom}\t{len(genes[chrom])}")

    print("\nFeature\tCount")

    for feature, count in sorted(stats.items()):
        print(f"{feature}\t{count}")

    print("\nTotal genes:", len(gene_mapping))
    print("Total transcripts:", len(transcript_mapping))
    print("Total renamed IDs:", len(id_map))
    print("Duplicate new IDs: 0")
    print("Missing Parent IDs: 0")
    print("Output:", args.o)
    print("Renaming completed.")


if __name__ == "__main__":
    main()
