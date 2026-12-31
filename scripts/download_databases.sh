#!/usr/bin/env bash
# Download the two sequence databases scanned in the paper.
#
#   bash scripts/download_databases.sh db
#
# Writes db/refseq/ (the NCBI RefSeq plasmid release: FASTA plus the GenBank
# flat files, which carry the depositor topology on the LOCUS line) and
# db/plsdb/ (the PLSDB sequences and metadata archive).
#
# About 5 GB in total. Both sites support resuming, so the script can be
# re-run; files already present and complete are skipped by curl -C -.
set -euo pipefail

root="${1:-db}"
refseq="$root/refseq"
plsdb="$root/plsdb"
mkdir -p "$refseq" "$plsdb"

base=https://ftp.ncbi.nlm.nih.gov/refseq/release/plasmid
release=$(curl -fsSL https://ftp.ncbi.nlm.nih.gov/refseq/release/RELEASE_NUMBER)
echo "RefSeq release $release" | tee "$refseq/RELEASE_NUMBER"

# The release is split into numbered volumes; the count changes between
# releases, so the index is read rather than assumed.
curl -fsSL "$base/" \
  | grep -o -E 'plasmid\.[0-9]+(\.[0-9]+)?\.genomic\.(fna|gbff)\.gz' \
  | sort -u > "$refseq/files.txt"
echo "$(wc -l < "$refseq/files.txt") files in the release index"

while read -r f; do
    echo "[refseq] $f"
    curl -fsSL -C - -o "$refseq/$f" "$base/$f"
done < "$refseq/files.txt"

# PLSDB. The download endpoints always serve the current release; its version
# string is in the metadata archive and is recorded by
# scripts/extract_plsdb_metadata.py.
# PLSDB. One archive holds the sequences and every metadata table, so the
# separate FASTA endpoint is not needed. The archive is about 3.5 GB and the
# sequences expand to about 7.5 GB.
echo "[plsdb] archive"
curl -fsSL -C - -o "$plsdb/meta.tar.gz" \
    https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download_meta.tar.gz
tar -xzf "$plsdb/meta.tar.gz" -C "$plsdb" \
    README.md nuccore.csv taxonomy.csv amr.tsv sequences.fasta.bz2
bzip2 -dc "$plsdb/sequences.fasta.bz2" > "$plsdb/plsdb.fna"
grep -m1 -i "PLSDB version" "$plsdb/README.md" | cut -c1-60
ls -la "$plsdb"
echo "done"
