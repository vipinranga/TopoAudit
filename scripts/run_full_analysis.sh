#!/usr/bin/env bash
# Rebuild every result in the paper, from the two sequence databases to the
# figures and supplementary tables.
#
#   conda activate topoaudit
#   bash scripts/run_full_analysis.sh db results
#
# Needs about 5 GB of downloads and, on four cores, the better part of a day.
# Each step writes files the next step reads, so the script can be stopped and
# restarted after any step; steps whose outputs already exist are not skipped
# automatically, so delete what you want rebuilt.
#
# The ground-truth evaluation (README §2) is not repeated here; run it first,
# because the terminal-segment library and the marker database it builds are
# inputs to the scans below.
set -euo pipefail

db="${1:-db}"
results="${2:-results}"
threads="${THREADS:-4}"
mkdir -p "$results"

refseq_fna=("$db"/refseq/plasmid.*.genomic.fna.gz)
plsdb_fna="$db/plsdb/plsdb.fna"

echo "== 1. depositor metadata"
python scripts/extract_refseq_metadata.py \
    --gbff "$db"/refseq/plasmid.*.genomic.gbff.gz \
    --out data/refseq_plasmid_metadata.tsv
python scripts/extract_plsdb_metadata.py \
    --nuccore "$db/plsdb/nuccore.csv" \
    --taxonomy "$db/plsdb/taxonomy.csv" \
    --readme "$db/plsdb/README.md" \
    --out data/plsdb_metadata.tsv

echo "== 2. scan RefSeq"
topoaudit --fasta "${refseq_fna[@]}" \
    --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd \
    --out "$results/refseq" --threads "$threads"

echo "== 3. scan PLSDB"
topoaudit --fasta "$plsdb_fna" \
    --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd \
    --out "$results/plsdb" --threads "$threads"

echo "== 4. join the calls to the depositor topology"
python scripts/analyse_calls.py \
    --calls "$results/refseq_calls.tsv" \
    --metadata data/refseq_plasmid_metadata.tsv \
    --out-prefix "$results/refseq"
python scripts/analyse_calls.py \
    --calls "$results/plsdb_calls.tsv" \
    --metadata data/plsdb_metadata.tsv \
    --out-prefix "$results/plsdb"

echo "== 5. candidate sets"
python scripts/make_candidate_sets.py \
    --refseq-calls "$results/refseq_calls_annotated.tsv" \
    --plsdb-calls "$results/plsdb_calls_annotated.tsv" \
    --fasta "${refseq_fna[@]}" "$plsdb_fna" \
    --out "$results"

echo "== 6. rotation control"
python scripts/rotation_control.py \
    --fasta "${refseq_fna[@]}" \
    --accessions "$results/circular_asserted_complete.txt" \
    --out "$results/refseq_rotation_control.tsv" \
    --write-fasta "$results/refseq_rotated.fna.gz"
topoaudit --fasta "$results/refseq_rotated.fna.gz" \
    --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd \
    --out "$results/refseq_rotated" --threads "$threads"
python scripts/join_rotation.py \
    --deposited "$results/refseq_calls.tsv" \
    --rotated "$results/refseq_rotated_calls.tsv" \
    --accessions "$results/circular_asserted_complete.txt" \
    --out "$results/refseq_rotation_full_comparison.tsv"

echo "== 7. resistance genes on the candidates"
amrfinder --nucleotide "$results/candidates/candidates.fna" --plus \
    --threads "$threads" > "$results/candidates/candidates_amrfinder.tsv"
python scripts/summarise_amr.py \
    --amrfinder "$results/candidates/candidates_amrfinder.tsv" \
    --out "$results/candidates/candidates_amr_summary.tsv"

echo "== 8. the laboratory-confirmed plasmid the method misses"
echo "PP566944.1" > "$results/pEfa2048.txt"
python scripts/fetch_sequences.py --accessions "$results/pEfa2048.txt" \
    --out "$results/pEfa2048.fna"
topoaudit --fasta "$results/pEfa2048.fna" \
    --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd \
    --out "$results/external_pEfa2048" --threads "$threads"

echo "== 9. tables and figures"
python scripts/make_supplementary_tables.py --data data --results "$results" \
    --out "$results/supplementary"
python scripts/make_figure2.py --results "$results" --out figures/figure2_topology.png

echo "== 11. compare with the values the paper reports"
python scripts/check_against_paper.py --results "$results"

echo "done: $results/supplementary and figures/figure2_topology.png"
