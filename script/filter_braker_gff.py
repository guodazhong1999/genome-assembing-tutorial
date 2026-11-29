
#!/usr/bin/env python3

import argparse
import os
from collections import defaultdict, Counter


def parse_attributes(attr_string):
    attrs = {}

    for item in attr_string.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key] = value

    return attrs


def read_gff(filename):
    records = []

    with open(filename) as f:
        for line in f:
            line = line.rstrip("\n")

            if line.startswith("##FASTA"):
                raise ValueError(
                    "Embedded FASTA detected. "
                    "Please separate FASTA from GFF3 first."
                )

            if line.startswith("#") or not line.strip():
                records.append((line, None, None))
                continue

            fields = line.split("\t")

            if len(fields) != 9:
                raise ValueError(f"Invalid GFF3 line: {line}")

            attrs = parse_attributes(fields[8])
            records.append((line, fields, attrs))

    return records


def main():

    parser = argparse.ArgumentParser(
        description="Remove abnormal transcripts from BRAKER3 GFF3"
    )

    parser.add_argument(
        "-i", "--input", required=True,
        help="Original BRAKER3 GFF3 file"
    )

    parser.add_argument(
        "-r", "--remove", required=True,
        help="Transcript IDs to remove"
    )

    parser.add_argument(
        "-o", "--output", required=True,
        help="Filtered GFF3 file"
    )

    args = parser.parse_args()

    if os.path.realpath(args.input) == os.path.realpath(args.output):
        raise ValueError("Input and output must be different files.")

    with open(args.remove) as f:
        requested_ids = {
            line.strip().split()[0].lstrip(">")
            for line in f
            if line.strip() and not line.startswith("#")
        }

    records = read_gff(args.input)

    transcript_types = {"mRNA", "transcript"}

    gene_ids = set()
    transcript_ids = set()
    gene_to_transcripts = defaultdict(set)
    feature_parents = defaultdict(set)

    before = Counter()
    after = Counter()
    removed_counts = Counter()

    # Step 1: Build gene-transcript-feature relationships

    for line, fields, attrs in records:

        if fields is None:
            continue

        feature_type = fields[2]
        feature_id = attrs.get("ID", "")
        parents = {
            p for p in attrs.get("Parent", "").split(",") if p
        }

        before[feature_type] += 1

        if feature_id:
            feature_parents[feature_id].update(parents)

        if feature_type == "gene" and feature_id:
            gene_ids.add(feature_id)

        if feature_type in transcript_types and feature_id:

            transcript_ids.add(feature_id)

            for parent in parents:
                gene_to_transcripts[parent].add(feature_id)

    # Step 2: Verify requested transcript IDs

    missing_ids = requested_ids - transcript_ids

    if missing_ids:

        with open(args.output + ".missing.ids", "w") as f:
            for item in sorted(missing_ids):
                f.write(item + "\n")

        print("ERROR: Some transcript IDs were not found.")
        print("Missing IDs:", len(missing_ids))
        print("See:", args.output + ".missing.ids")

        raise SystemExit(1)

    remove_transcripts = requested_ids & transcript_ids

    # Step 3: Identify genes without any retained transcripts

    remove_genes = set()
    partially_filtered_genes = set()

    for gene_id, transcripts in gene_to_transcripts.items():

        if gene_id not in gene_ids:
            continue

        if transcripts and transcripts.issubset(remove_transcripts):
            remove_genes.add(gene_id)

        elif transcripts & remove_transcripts:
            partially_filtered_genes.add(gene_id)

    # Step 4: Recursively identify deleted child features

    remove_features = remove_transcripts | remove_genes

    changed = True

    while changed:

        changed = False

        for feature_id, parents in feature_parents.items():

            if feature_id in remove_features:
                continue

            if parents and parents.issubset(remove_features):
                remove_features.add(feature_id)
                changed = True

    # Step 5: Write filtered GFF3

    with open(args.output, "w") as fout, \
         open(args.output + ".removed.gff3", "w") as fremoved:

        for line, fields, attrs in records:

            if fields is None:

                # Remove potentially outdated BRAKER comments
                if not line.startswith("#") or line.startswith("##"):
                    fout.write(line + "\n")

                continue

            feature_type = fields[2]
            feature_id = attrs.get("ID", "")

            parents = [
                p for p in attrs.get("Parent", "").split(",") if p
            ]

            # Remove explicitly deleted features

            if feature_id and feature_id in remove_features:

                fremoved.write(line + "\n")
                removed_counts[feature_type] += 1
                continue

            # Handle child features and shared Parent values

            if parents:

                retained_parents = [
                    p for p in parents
                    if p not in remove_features
                ]

                if not retained_parents:

                    fremoved.write(line + "\n")
                    removed_counts[feature_type] += 1
                    continue

                if retained_parents != parents:

                    attrs["Parent"] = ",".join(retained_parents)

                    fields[8] = ";".join(
                        f"{k}={v}" for k, v in attrs.items()
                    )

                    line = "\t".join(fields)

            fout.write(line + "\n")
            after[feature_type] += 1

    # Step 6: Export ID lists

    id_outputs = {
        ".removed_transcripts.ids": remove_transcripts,
        ".removed_genes.ids": remove_genes,
        ".partially_filtered_genes.ids": partially_filtered_genes,
        ".retained_transcripts.ids": transcript_ids - remove_transcripts,
        ".retained_genes.ids": gene_ids - remove_genes
    }

    for suffix, ids in id_outputs.items():

        with open(args.output + suffix, "w") as f:

            for item in sorted(ids):
                f.write(item + "\n")

    # Step 7: Generate filtering summary

    feature_types = sorted(before.keys())

    with open(args.output + ".summary.tsv", "w") as f:

        f.write("Feature_type\tBefore\tRemoved\tAfter\n")

        print("\nGFF3 filtering summary")
        print("-" * 65)

        print(
            f"{'Feature_type':<20}"
            f"{'Before':>12}"
            f"{'Removed':>12}"
            f"{'After':>12}"
        )

        for feature_type in feature_types:

            b = before[feature_type]
            r = removed_counts[feature_type]
            a = after[feature_type]

            f.write(f"{feature_type}\t{b}\t{r}\t{a}\n")

            print(
                f"{feature_type:<20}"
                f"{b:>12}"
                f"{r:>12}"
                f"{a:>12}"
            )

            assert b == r + a

    # Step 8: Validate Parent relationships

    retained_records = read_gff(args.output)

    retained_feature_ids = {
        attrs["ID"]
        for _, fields, attrs in retained_records
        if fields is not None and "ID" in attrs
    }

    orphan_parents = set()

    for _, fields, attrs in retained_records:

        if fields is None:
            continue

        for parent in attrs.get("Parent", "").split(","):

            if parent and parent not in retained_feature_ids:
                orphan_parents.add(parent)

    residual_ids = remove_transcripts & retained_feature_ids

    print("-" * 65)
    print("Requested transcripts:", len(requested_ids))
    print("Removed transcripts:", len(remove_transcripts))
    print("Completely removed genes:", len(remove_genes))
    print("Partially filtered genes:", len(partially_filtered_genes))
    print("Retained transcripts:", len(transcript_ids - remove_transcripts))
    print("Residual abnormal IDs:", len(residual_ids))
    print("Orphan Parent IDs:", len(orphan_parents))

    if residual_ids or orphan_parents:

        with open(args.output + ".validation_errors.ids", "w") as f:

            for item in sorted(residual_ids | orphan_parents):
                f.write(item + "\n")

        print("Validation FAILED. Please check the error IDs.")
        raise SystemExit(1)

    print("Validation PASSED.")
    print("Filtered GFF3:", args.output)


if __name__ == "__main__":
    main()
