#!/usr/bin/env python3
"""Validate the manifests and minimap2 dictionary of a validation reference before alignment."""

import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

from database_versions import read_mmi_dictionary
from validation_common import HUMAN_LABEL


INDEX = "validation_reference.mmi"
CONTIGS = "contig_labels.tsv"
MANIFEST = "validation_reference_manifest.tsv"
MISSING = "missing_species.tsv"
RECEIPT = "validation_reference_receipt.json"
HUMAN_ACCESSION = "GCF_009914755.1"


def rows(filename, required):
    with Path(filename).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not set(required).issubset(fields):
            raise ValueError(f"{filename}: missing or duplicate required columns")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{filename}: malformed row at line {reader.line_num}")
            yield row


def reference_identity():
    genomes = set()
    humans = []
    for row in rows(MANIFEST, ("label", "species", "taxid", "matched_by", "accession",
                               "assembly_level", "refseq_category", "md5", "url", "summary_date")):
        key = row["label"], row["accession"]
        if (not all(row[field] for field in ("accession", "species", "taxid", "url"))
                or not re.fullmatch(r"[a-fA-F0-9]{32}", row["md5"])):
            raise ValueError(f"{MANIFEST}: missing genome metadata or invalid MD5 for {key}")
        if key[0] == HUMAN_LABEL or row["taxid"] == "9606":
            humans.append((key, row["taxid"]))
        if not key[0]:
            if row.get("ani_action") != "drop_ambig":
                raise ValueError(f"{MANIFEST}: empty label without an ANI drop for {key[1]}")
            continue
        if key in genomes:
            raise ValueError(f"{MANIFEST}: duplicate genome {key}")
        genomes.add(key)
    if humans != [((HUMAN_LABEL, HUMAN_ACCESSION), "9606")]:
        raise ValueError(f"{MANIFEST}: expected one fixed human T2T record")

    labeled_genomes = set()
    labels = {}
    for row in rows(CONTIGS, ("contig", "label", "accession", "length")):
        key = row["label"], row["accession"]
        contig = row["contig"].encode("utf-8")
        if (not row["contig"].startswith("|".join(key) + "|") or contig in labels
                or not re.fullmatch(r"[1-9][0-9]*", row["length"])):
            raise ValueError(f"{CONTIGS}: invalid or duplicate contig {row['contig']!r}")
        labels[contig] = int(row["length"])
        labeled_genomes.add(key)
    if labeled_genomes != genomes:
        examples = sorted(labeled_genomes ^ genomes)[:3]
        raise ValueError(f"{CONTIGS} and {MANIFEST} list different labeled genomes (e.g. {examples})")

    for row in rows(MISSING, ("label", "species", "taxid", "reason")):
        if not all(row[field] for field in ("label", "species", "taxid", "reason")):
            raise ValueError(f"{MISSING}: incomplete species record")

    index = Path(INDEX)
    sequences, dictionary_hash, dictionary_end = read_mmi_dictionary(index)
    size = index.stat().st_size
    if size <= dictionary_end:
        raise ValueError(f"{INDEX}: missing index data after the sequence dictionary")
    if len(sequences) != len(labels) or dict(sequences) != labels:
        raise ValueError(f"{INDEX} and {CONTIGS} disagree on contig names or lengths")
    return {
        "index_bytes": size,
        "index_dictionary_sha256": dictionary_hash,
        "manifest_sha256": {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                            for name in (CONTIGS, MANIFEST, MISSING)},
    }


def verify(key, create):
    identity = reference_identity()
    receipt = Path(RECEIPT)
    if create:
        record = {"schema": 1, "reference_key": key, **identity}
        with receipt.open("x", encoding="utf-8") as handle:
            handle.write(json.dumps(record, sort_keys=True) + "\n")
    elif receipt.exists() or receipt.is_symlink():
        record = json.loads(receipt.read_text(encoding="utf-8"))
        if not isinstance(record, dict) or record.get("schema") != 1:
            raise ValueError(f"{RECEIPT}: invalid schema")
        recorded_key = record.get("reference_key")
        if not isinstance(recorded_key, str) or not re.fullmatch(r"[0-9a-f]{16}", recorded_key):
            raise ValueError(f"{RECEIPT}: invalid reference key")
        if key != "prebuilt" and recorded_key != key:
            raise ValueError(f"{RECEIPT}: recorded key {recorded_key} does not match requested key {key}")
        for field, observed in identity.items():
            if record.get(field) != observed:
                raise ValueError(f"{RECEIPT}: {field} does not match the reference files")
    elif key != "prebuilt":
        raise ValueError(f"{RECEIPT}: missing build receipt for cache key {key}")
    else:
        print("Legacy prebuilt reference: manifests and index dictionary verified; build receipt unavailable.",
              file=sys.stderr)

    # Fold the verified files into the alignment cache key, including for explicit references.
    return hashlib.sha256(json.dumps(identity, sort_keys=True).encode("utf-8")).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--key", required=True)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    try:
        print(verify(args.key, args.create))
    except (OSError, ValueError, csv.Error) as exc:
        sys.exit(f"ERROR: validation reference: {exc}\n"
                 "The reference folder is incomplete or does not match its build record. Remove that "
                 "ref-<key> folder from --validation_cache_dir (or point --validation_cache_dir at a new "
                 "folder) to rebuild it, or pass a different --validation_ref.")


if __name__ == "__main__":
    main()
