#!/usr/bin/env bash
set -euo pipefail

#script copied from https://github.com/cguccione/human_host_filtration/
# Feb 6th, 2025 

if [[ $# -gt 1 || ( $# -eq 1 && $1 != --host-only ) ]]; then
    printf 'Usage: %s [--host-only]\n' "$0" >&2
    exit 2
fi

check_fasta() {
    local fasta=$1 expected_count=$2 expected_bases=$3 expected_id=${4:-}
    LC_ALL=C awk -v count="$expected_count" -v bases="$expected_bases" -v id="$expected_id" '
        /^>/ {
            name = substr($1, 2)
            if (!name || seen[name]++ || (n && !length_last) || (id && name != id)) bad = 1
            n++; length_last = 0; next
        }
        NF {
            if (!n || NF != 1 || $0 !~ /^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$/) bad = 1
            length_last += length($0); total += length($0)
        }
        END {
            if (bad || !length_last || n != count || total != bases) {
                printf "ERROR: %s: got %d sequences / %.0f bases, expected %d / %.0f\n",
                    FILENAME, n, total, count, bases > "/dev/stderr"
                exit 1
            }
        }' "$fasta"
}

download_host_references() (
    mkdir -p ref
    stage=$(mktemp -d ref/.download_host.XXXXXXXX)
    trap 'rm -rf -- "$stage"' EXIT

    t2t=GCA_009914755.4_T2T-CHM13v2.0_genomic.fna
    grc=GCF_000001405.40_GRCh38.p14_genomic.fna
    ncbi=https://ftp.ncbi.nlm.nih.gov/genomes/all
    wget -q -O "$stage/$t2t.gz" "$ncbi/GCA/009/914/755/GCA_009914755.4_T2T-CHM13v2.0/$t2t.gz"
    wget -q -O "$stage/$grc.gz" "$ncbi/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/$grc.gz"
    wget -q -O "$stage/NC_001422.fna" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001422.1&rettype=fasta&retmode=text"
    (
        cd "$stage"
        # GRCh38.p14 MD5 is from NCBI; T2T and PhiX SHA-256 are from the deployed build record.
        printf '%s  %s\n' c30471567037b2b2389d43c908c653e1 "$grc.gz" | md5sum -c -
        printf '%s  %s\n' \
            a2f8b712a1958a41b590ce67743c324d64462e17b6b4fdc62747ff4de4b09c75 "$t2t.gz" \
            caa155c83967cc080f4f188f14f1f28c18d77448e87c3d00d3579ed348f4de2a NC_001422.fna | sha256sum -c -
        gzip -dc "$t2t.gz" > "$t2t"
        gzip -dc "$grc.gz" > GRCh38_latest_genomic.fna
        check_fasta "$t2t" 25 3117292070
        check_fasta GRCh38_latest_genomic.fna 705 3298430636
        check_fasta NC_001422.fna 1 5386 NC_001422.1
        cat "$t2t" NC_001422.fna > human-T2T-phiX.fna
        check_fasta human-T2T-phiX.fna 26 3117297456
    )
    mv "$stage/$t2t" "$stage/GRCh38_latest_genomic.fna" "$stage/NC_001422.fna" "$stage/human-T2T-phiX.fna" ref/
)

download_host_references
if [[ ${1:-} == --host-only ]]; then
    exit 0
fi

curl -o ref/link_index https://raw.githubusercontent.com/human-pangenomics/HPP_Year1_Assemblies/main/assembly_index/Year1_assemblies_v2_genbank.index

index_file="ref/link_index"

# Specify the output file
output_file="ref/hap1_aws_paths.txt"

# Use awk to extract everything after "://", and write to the output file
awk -F'\t' '{split($2, hap1_aws, "://"); split($3, hap2_aws, "://"); print hap1_aws[2] "\n" hap2_aws[2]}' "$index_file" > temp.txt

head -n -4 temp.txt > "$output_file"

echo "Last two rows removed. Output written to $output_file"

input_file=ref/hap1_aws_paths.txt

# Create a directory to store downloaded files (optional)
output_directory="ref/pangenomes"
mkdir -p "$output_directory"

# Iterate through each link in the file and use wget to download
while IFS= read -r link; do
    # Use wget to download the link to the output directory
    wget "https://s3-us-west-2.amazonaws.com/$link" -P "$output_directory"
done < "$input_file"

echo "Download complete. Files saved in $output_directory"

echo 'done downloading pangenomes'

input_directory=ref/pangenomes

for file in "$input_directory"/*.gz; do
    if [ -e "$file" ]; then
        echo "Decompressing: $file"
        gunzip "$file"
    fi
done

echo "Decompression complete."
