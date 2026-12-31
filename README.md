# TopoAudit

Sequence-based detection of linear replicon topology in bacterial plasmid
databases, and assessment of the antimicrobial resistance genes carried by
replicons that are deposited as circular (or without a topology assertion) but
score as linear.

This repository holds the complete analysis code for the study *"Linear
vancomycin and oxazolidinone resistance plasmids of Enterococcus faecium are
recorded as circular in public databases"* (manuscript submitted).

The Python package is `topoaudit` and the command-line program is `topoaudit`.
Both were called `linplas` in earlier drafts; only the name changed.

## What the method does

Two architectures of linear bacterial replicon are known from laboratory work:

* **Invertrons** — long terminal inverted repeats (TIRs) with a terminal protein
  covalently bound to each 5' end (actinomycete giant linear plasmids such as
  SCP1, SLP2, pSLA2-L; *Rhodococcus* pBD2, pREL1).
* **Hairpin-telomere replicons** — covalently closed hairpin ends resolved by a
  telomere resolvase / protelomerase (*Borrelia* linear plasmids and chromosome,
  phage N15, and the clinically important pELF family of conjugative linear
  plasmids in *Enterococcus faecium*).

TopoAudit calls a replicon linear if **any** of three detectors fires:

| Detector | Signal | Threshold |
|---|---|---|
| `TIR` | terminal inverted repeat found by *k*-mer seed-and-chain between the 5' end and the reverse complement of the 3' end | chained repeat ≥ 20 bp, anchored within 150 bp of both ends |
| `TP` | homology to a terminal-protein family (Tpg, actinomycete terminal protein) in a gene predicted within 20 kb of either end | DIAMOND bitscore ≥ 100 |
| `TERM` | terminus-anchored BLASTN homology to the 1 kb terminal segment of a laboratory-confirmed linear replicon | bitscore ≥ 200, anchored within 50 bp of the terminus in both query and subject |

The three thresholds are **fixed constants**, chosen on the training split and
never fitted. They live in `src/topoaudit/classify.py`. The classifier has no
other parameters, so it cannot overfit beyond the choice of those three numbers.

Telomere resolvase homology is **computed and reported but deliberately excluded
from the call**: in the ground-truth set the only replicon carrying a telomere
resolvase is *Borreliella burgdorferi* cp26, which is circular. Resolvases act in
*trans* and are therefore not evidence that the replicon carrying them is itself
linear.

## Installation

```bash
conda env create -f environment.yml
conda activate topoaudit
pip install -e .
```

On an Apple Silicon Mac, bioconda has no `osx-arm64` builds of BLAST+, DIAMOND
or AMRFinderPlus, and the solver fails. Build the environment for `osx-64`
instead and let Rosetta 2 run those three programs:

```bash
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
conda activate topoaudit
conda config --env --set subdir osx-64
pip install -e .
```

The environment pins the versions used throughout the study: BLAST+ 2.17.0,
DIAMOND 2.2.9, HMMER 3.4, Prodigal 2.6.3, pyrodigal 3.7.1 and AMRFinderPlus
4.2.22 with the reference gene catalogue 2026-10-29.1.

Check the installation:

```bash
pytest                      # 30 unit tests, no databases needed
python scripts/verify_data.py
topoaudit --version
```

`scripts/verify_data.py` reruns the calling rule over every table shipped here —
the ground truth, the split, the evaluation and Tables S1–S5 — and needs no
downloads and no external programs.

## Repository layout

```
src/topoaudit/      the library
  fastaio.py        streaming (optionally gzipped) FASTA reader
  features.py       sequence encoding, GC, hairpin-stem scoring, feature matrix
  tir.py            k-mer seed-and-chain terminal inverted repeat detector
  markers.py        terminal gene prediction (pyrodigal) + DIAMOND marker search
  termini.py        terminal-segment BLASTN homology detector
  classify.py       fixed-threshold rule classifier, confusion matrix, metrics
  checks.py         early, readable errors for missing programs and files
  scan.py           the topoaudit command
scripts/
  download_databases.sh     download the RefSeq plasmid release and PLSDB
  fetch_sequences.py        download the ground-truth sequences from NCBI
  make_split.py             redraw the fixed training / held-out split
  build_reference_sets.py   download marker protein families, build the
                            DIAMOND database and the confirmed-linear
                            terminal-segment library
  scan.py                   the topoaudit command, as a script
  evaluate.py               held-out, leave-one-out and leave-one-taxon-out
                            evaluation on the ground-truth set
  rotation_control.py       rescore circular-asserted records rotated by half
                            their length: the specificity control
  extract_refseq_metadata.py   depositor topology from the RefSeq LOCUS lines
  extract_plsdb_metadata.py    depositor topology from PLSDB nuccore.csv
  analyse_calls.py          join calls to depositor topology, partition
                            complete records from WGS contigs, extract the
                            candidates and join the resistance annotations
  make_candidate_sets.py    the candidate set of each database, the accessions
                            the rotation control covers, and the candidate
                            sequences for AMRFinderPlus
  join_rotation.py          put the deposited and rotated scans side by side
  summarise_amr.py          collapse the AMRFinderPlus report to one row per
                            replicon
  run_full_analysis.sh      every step from the two databases to the figures
  make_supplementary_tables.py   build Tables S1-S5
  make_figure2.py                draw Figure 2
  verify_data.py            rerun the calling rule over the curated tables
  check_against_paper.py    compare a finished run with the published values
data/
  ground_truth.tsv          46 curated replicons with the experimental
                            evidence and reference for each topology call
  split.tsv                 the fixed stratified train / held-out split
  ground_truth_features.tsv the detector values for the ground-truth set
  expected_results.json     every value the paper reports, for comparison
                            with a run of your own
  reference_verification.json   every cited DOI, resolved and compared with
                            the work as cited
  external_validation.tsv   published linear plasmids used as an independent
                            test, with the experiment behind each
  external_validation_calls.tsv, pELF_family_concordance.tsv
                            the calls made on those published sets
figures/            the scripts that draw Figures 1 and 2
tests/              the unit test suite
environment.yml     conda environment with pinned tool versions
```

Nothing produced by the analysis is kept in this repository: no sequences, no
scan tables, no supplementary tables and no figure images. Everything a run
makes is written under `results/`, and the figure scripts write their PNG and
PDF into `figures/`. What ships is the code, the curated ground truth with the
evidence and reference behind every entry, the fixed split, the detector
values for the ground-truth replicons, the published calls used for the
external validation, and `data/expected_results.json`, which holds the values
the paper reports so that a run can be compared with them.

## What is and is not reproducible from this repository

Nothing here needs a cluster, and nothing needs credentials. Downloads are the
only real cost.

| Step | Needs | Roughly how long |
|---|---|---|
| Unit tests, `verify_data.py` | nothing beyond the package | seconds |
| Ground-truth evaluation (§2 below) | ~5 MB from NCBI and UniProt | 5 minutes |
| External validation on published plasmids (§3) | ~3 MB from NCBI | 2 minutes |
| Ground-truth rescan from sequence (§3) | the same download | 2 minutes |
| Full RefSeq scan (§5) | ~3.5 GB download, 130 988 records | 45 minutes on 4 cores |
| Full PLSDB scan (§5) | ~3.5 GB download, 70 863 records | 30 minutes on 4 cores |
| Rotation control over RefSeq (§7) | the RefSeq download above | 2 hours to rotate, 25 minutes to rescan |
| Resistance genes on the candidates (§8) | AMRFinderPlus catalogue | minutes |
| Figure 2 and Tables S2-S5 (§10) | the two full scans above | minutes, once the scans exist |

No analysis output is shipped, so every result is rebuilt by running the code:
the two scans from the databases, and the tables and figures from the scans.
Every step has a command in the sections below, and
`scripts/run_full_analysis.sh` runs sections 5 to 10 end to end.
`scripts/check_against_paper.py` then compares what the run produced with the
values the paper reports.

Both sites serve only their current release. RefSeq release 238 (12 November
2026) and PLSDB 2024_05_31_v2 are the versions scanned in the paper; a later
RefSeq release contains records that did not exist when the paper was written,
so counts drawn from it will differ.

### 1. Ground truth and reference sets

`data/ground_truth.tsv` lists 46 replicons — 24 linear and 22 circular — each
with the class of evidence (`lab` = experimental determination of topology,
`seq` = inferred from the assembly alone) and the primary reference. Only
`evidence_class = lab` replicons were used as positives.

`data/split.tsv` is the fixed stratified split. It can be redrawn from the seed:

```bash
python scripts/make_split.py --ground-truth data/ground_truth.tsv --out data/split.tsv
```

Download the ground-truth sequences and build the reference sets:

```bash
python scripts/fetch_sequences.py --out data/sequences/ground_truth.fna
python scripts/build_reference_sets.py --split all
python scripts/build_reference_sets.py --split train
```

This fetches the four marker protein families from UniProt (telomere resolvase,
terminal protein Tpg, telomere-associated protein Tap, actinomycete terminal
protein), builds `data/markers_db.dmnd`, and writes the terminal-segment library
`confirmed_linear_termini_train.fna` (training replicons only, for evaluating
the held-out set) and `confirmed_linear_termini_all.fna` (all confirmed linear
replicons, for the database scan).

### 2. Evaluate the caller on the ground-truth set

```bash
python scripts/evaluate.py \
    --features data/ground_truth_features.tsv \
    --sequences data/sequences/ground_truth.fna \
    --out results/classifier_evaluation.json
```

Reproduces the numbers reported in the paper: held-out sensitivity 0.875 and
specificity 1.000 (library built from the training split only), leave-one-out
sensitivity 0.792 and specificity 1.000, and the leave-one-taxon-out result —
all 10 actinobacterial invertrons recovered with the actinobacteria withheld,
none of the 12 *Borreliella* linear replicons and neither pELF plasmid with
their own family withheld.

### 3. Rescore the ground truth from sequence

Section 2 recomputes only the terminus-homology detector; it reads the other two
detector values from `data/ground_truth_features.tsv`. To recompute every
detector from the sequences, scan the 46 replicons themselves and compare the
calls with the stored detector values:

```bash
topoaudit --fasta data/sequences/ground_truth.fna \
    --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd \
    --out results/ground_truth --threads 4

python scripts/check_against_paper.py --results results
```

`check_against_paper.py` prints one line per published value, and says which
steps have not been run yet rather than counting them as failures. The scan's
own table can also be compared column by column with the stored detector
values:

```bash
python - <<'PY'
import csv
calls = {r["accession"]: r for r in csv.DictReader(open("results/ground_truth_calls.tsv"), delimiter="\t")}
stored = list(csv.DictReader(open("data/ground_truth_features.tsv"), delimiter="\t"))
bad = [r["accession"] for r in stored
       if int(float(calls[r["accession"]]["tir_len"])) != int(float(r["tir_len"] or 0))
       or float(calls[r["accession"]]["terminal_protein_bits"]) != float(r["terminal_protein_bits"] or 0)]
print("every detector value reproduced" if not bad else f"differs: {bad}")
PY
```

### 4. Scan a set of sequences

```bash
topoaudit \
    --fasta plasmid.1.1.genomic.fna.gz plasmid.2.1.genomic.fna.gz ... \
    --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd \
    --out results/refseq \
    --threads 4
```

Writes `results/refseq_calls.tsv`, one row per replicon, with the TIR length,
the terminal-protein and telomere-resolvase bitscores, the terminus-homology
bitscore and match, the call, and which detectors fired; and
`results/refseq_linear.fna` with the sequences called linear.

To rerun the external validation on the published plasmids of Hashimoto 2023 and
Bakthavatchalam 2022, whose calls are in `data/pELF_family_concordance.tsv` and
`data/external_validation_calls.tsv`:

```bash
cut -f1 data/pELF_family_concordance.tsv data/external_validation_calls.tsv \
    | grep -v accession | sort -u > published.txt
python scripts/fetch_sequences.py --accessions published.txt --out published.fna
topoaudit --fasta published.fna --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd --out results/published --threads 4
```

### 5. The two databases scanned in the paper

Neither database is redistributed here; both are public and free, and the
links below are where the paper's copies came from.

**NCBI RefSeq plasmid release**, release 238, files dated 12 November 2026:

* index of the release:
  <https://ftp.ncbi.nlm.nih.gov/refseq/release/plasmid/>
* the sequences: every `plasmid.N.M.genomic.fna.gz` in that folder (about
  3 GB in all)
* the depositor topology: every `plasmid.N.genomic.gbff.gz` in the same
  folder, whose LOCUS line carries it (about 3 GB in all)
* the release number currently served:
  <https://ftp.ncbi.nlm.nih.gov/refseq/release/RELEASE_NUMBER>

**PLSDB**, version 2024_05_31_v2:

* the database: <https://ccb-microbe.cs.uni-saarland.de/plsdb2025/>
* the archive used here, which holds the sequences
  (`sequences.fasta.bz2`), the record table (`nuccore.csv`, with the
  `NUCCORE_Topology` field), the host table (`taxonomy.csv`) and PLSDB's own
  AMRFinderPlus annotations (`amr.tsv`):
  <https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download_meta.tar.gz>
  (about 3.5 GB)

Both sites serve only their current release, and neither keeps an archive of
earlier ones. The versions above are what the paper scanned; a reader who
downloads a later RefSeq release will be scanning records that did not exist
when the paper was written, and should expect the counts to move.

```bash
bash scripts/download_databases.sh db
```

downloads both into `db/` from exactly those links — the RefSeq FASTA and
GenBank flat files, and the PLSDB archive, from which it extracts
`nuccore.csv`, `taxonomy.csv`, `amr.tsv` and the sequences as
`db/plsdb/plsdb.fna`. About 6.5 GB of downloads and 16 GB on disk once
expanded. The script prints the RefSeq release number and the PLSDB version
string; record both, because they decide whether the counts below are
comparable.

Turn the depositor topology into the metadata tables the analysis joins:

```bash
python scripts/extract_refseq_metadata.py \
    --gbff db/refseq/plasmid.*.genomic.gbff.gz \
    --out data/refseq_plasmid_metadata.tsv
python scripts/extract_plsdb_metadata.py \
    --nuccore db/plsdb/nuccore.csv --taxonomy db/plsdb/taxonomy.csv \
    --readme db/plsdb/README.md \
    --out data/plsdb_metadata.tsv
```

Then scan each database with the command of section 4, using
`db/refseq/plasmid.*.genomic.fna.gz` and `db/plsdb/plsdb.fna` and the output
prefixes `results/refseq` and `results/plsdb`.

### 6. Depositor topology, candidates and the records the control covers

```bash
python scripts/analyse_calls.py --calls results/refseq_calls.tsv \
    --metadata data/refseq_plasmid_metadata.tsv --out-prefix results/refseq
python scripts/analyse_calls.py --calls results/plsdb_calls.tsv \
    --metadata data/plsdb_metadata.tsv --out-prefix results/plsdb
```

`analyse_calls.py` writes `<prefix>_calls_annotated.tsv` (every call with the
depositor topology, the organism and whether the record is complete or a WGS
contig), `<prefix>_candidates.tsv` and `<prefix>_summary.json` with the
cross-tabulations and counts reported in the Results. Passing
`--plsdb-nuccore db/plsdb/nuccore.csv --plsdb-amr db/plsdb/amr.tsv` as well
adds the background resistance rate from PLSDB's own AMRFinderPlus
annotations, which is the 36.7% against 34.0% comparison in the paper.

```bash
python scripts/make_candidate_sets.py \
    --refseq-calls results/refseq_calls_annotated.tsv \
    --plsdb-calls results/plsdb_calls_annotated.tsv \
    --fasta db/refseq/plasmid.*.genomic.fna.gz db/plsdb/plsdb.fna \
    --out results
```

writes the conservative candidate set of each database
(`results/refseq_candidates_complete_circular.tsv`,
`results/plsdb_candidates.tsv`: complete records not deposited as linear that
score linear on the terminal-protein or terminus-homology detector),
`results/circular_asserted_complete.txt` (the denominator of the rotation
control) and `results/candidates/candidates.fna` (the candidate sequences, the
input to AMRFinderPlus).

### 7. Specificity control by rotation

A record deposited as circular has an arbitrary start coordinate, so no genuine
terminal feature can exist in it. Rotating such a record by half its length
cannot change the topology of the molecule, so the rate at which a detector
fires on the rotated sequences is its false-positive rate, measured on the same
sequences without a labelled negative set.

```bash
python scripts/rotation_control.py \
    --fasta db/refseq/plasmid.*.genomic.fna.gz \
    --accessions results/circular_asserted_complete.txt \
    --out results/refseq_rotation_control.tsv \
    --write-fasta results/refseq_rotated.fna.gz

topoaudit --fasta results/refseq_rotated.fna.gz \
    --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd \
    --out results/refseq_rotated --threads 4

python scripts/join_rotation.py \
    --deposited results/refseq_calls.tsv \
    --rotated results/refseq_rotated_calls.tsv \
    --accessions results/circular_asserted_complete.txt \
    --out results/refseq_rotation_full_comparison.tsv
```

`rotation_control.py` alone rescores the terminal inverted repeat; the full
rescan of the rotated sequences is what puts a false-positive rate on all three
detectors. `join_rotation.py` puts the two call tables side by side, one row per
record, and prints the counts of Table 1; its output is what Figure 2a and
Table S5 read.

### 8. Resistance genes

Resistance genes on the candidate replicons are annotated with AMRFinderPlus:

```bash
amrfinder -u                                        # once, to fetch the catalogue
amrfinder --nucleotide results/candidates/candidates.fna --plus --threads 4 \
    > results/candidates/candidates_amrfinder.tsv
python scripts/summarise_amr.py \
    --amrfinder results/candidates/candidates_amrfinder.tsv \
    --out results/candidates/candidates_amr_summary.tsv
```

`summarise_amr.py` keeps the rows whose `Type` is `AMR`, so that virulence and
metal or biocide resistance elements are not counted, and collapses them to one
row per replicon. Table S3 is the per-hit report, Table S2 and Figure 2b the
per-replicon summary. For the background rate, PLSDB's own distributed
AMRFinderPlus annotations (`amr.tsv`) are used, restricted to
`analysis_software_name = amrfinderplus` so that the numerator and denominator
come from the same tool.

### 9. The laboratory-confirmed plasmid the method misses

pEfa2048 is not in the RefSeq plasmid division, so it is fetched and scanned on
its own; Table S4 reports the call:

```bash
echo PP566944.1 > results/pEfa2048.txt
python scripts/fetch_sequences.py --accessions results/pEfa2048.txt \
    --out results/pEfa2048.fna
topoaudit --fasta results/pEfa2048.fna \
    --library data/confirmed_linear_termini_all.fna \
    --markers data/markers_db.dmnd \
    --out results/external_pEfa2048 --threads 4
```

### 10. Figures and supplementary tables

```bash
python scripts/make_supplementary_tables.py --data data --results results \
    --out results/supplementary
python scripts/make_figure2.py --results results --out figures/figure2_topology.png
cd figures && python Figure_1_study_design.py && python study_workflow_corrected.py
```

Figure 1 of the manuscript is `study_workflow_corrected.py`. Both figure scripts
write a 600 dpi PNG and a vector PDF beside themselves, and need no analysis
outputs. The tables and Figure 2 need the outputs of sections 5 to 9; each
script names any file that is missing rather than failing part way through.

### The whole thing in one command

Sections 5 to 10, after the ground-truth evaluation of sections 1 and 2 has
built the marker database and the terminal-segment library:

```bash
bash scripts/download_databases.sh db
bash scripts/run_full_analysis.sh db results
```

The second script ends by running `scripts/check_against_paper.py`, so the last
thing it prints is how the run compares with the published values.

On four cores this is the better part of a day, most of it gene prediction in
the two scans. The script stops at the first error and can be restarted from
the step that failed.
## Determinism

The train / held-out split uses a fixed seed (`SEED = 20261222`, in
`scripts/make_split.py`), and `scripts/verify_data.py` checks that redrawing it
returns `data/split.tsv` unchanged. The classifier has no fitted parameters
beyond the three thresholds, which are constants in the source. Given the same
input FASTA files and the same tool versions, the scan is deterministic.

## Checking a run against the paper

```bash
python scripts/check_against_paper.py --results results
```

compares whatever has been run with `data/expected_results.json`, which holds
the values the manuscript reports: the held-out and leave-one-out metrics, the
record counts of both databases, the candidate counts, the resistance-gene
counts, and every line of the rotation control. Steps not yet run are reported
as such.

`python scripts/verify_data.py` is the cheaper check: it reruns the calling
rule over the curated tables with no downloads and no external programs, and,
once `results/supplementary` exists, over the built Tables S1 to S5 as well.

The study was rerun from the sources on 31 December 2026, with both databases
downloaded again, and every value in `data/expected_results.json` came back
the same, so a reader starting from the versions named in section 5 should
expect the same. A later RefSeq release holds records that did not exist when
the paper was written, and will not give the same counts.

## Citation

See `CITATION.cff`.

## Licence

MIT. See `LICENSE`.
