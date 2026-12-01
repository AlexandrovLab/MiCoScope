#!/usr/bin/env bash
# Original script from https://github.com/cguccione/human_host_filtration/
set -euo pipefail

THREADS="${1:-12}"
stage=$(mktemp -d ref/.minimap2.XXXXXXXX)
trap 'rc=$?; if (( rc != 0 )); then printf "Index build failed. Staging retained at %s\n" "$stage" >&2; fi' EXIT

build_index() {
    local input=$1 output=$2
    shift 2
    [[ -s $input ]] || { printf 'Missing or empty FASTA: %s\n' "$input" >&2; return 1; }
    minimap2 "$@" -d "$output" "$input"
    [[ -s $output ]] || { printf 'Missing or empty index: %s\n' "$output" >&2; return 1; }
}

echo "Building human minimap2 databases"
build_index ref/GRCh38_latest_genomic.fna "$stage/human-GRC-db.mmi" -ax sr -t "$THREADS"
build_index ref/human-T2T-phiX.fna "$stage/human-T2T-phiX-db.mmi" -ax sr -t "$THREADS"

shopt -s nullglob
mkdir "$stage/pangenomes"
for file in ref/pangenomes/*.fna ref/pangenomes/*.fa ref/pangenomes/*.fasta; do
    filename=${file##*/}
    index="$stage/pangenomes/${filename%.*}.mmi"
    [[ ! -e $index ]] || { printf 'Duplicate pangenome index name: %s\n' "$index" >&2; exit 1; }
    build_index "$file" "$index"
done

# Publish only after all requested indexes have built successfully.
mv "$stage"/human-*.mmi ref/
for index in "$stage"/pangenomes/*.mmi; do mv "$index" ref/pangenomes/; done
rm -f ref/GCA_009914755.4_T2T-CHM13v2.0_genomic.fna ref/GRCh38_latest_genomic.fna ref/human-T2T-phiX.fna
rmdir "$stage/pangenomes" "$stage"
echo "Done indexing"
