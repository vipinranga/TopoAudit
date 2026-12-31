#!/usr/bin/env python3
"""Download the ground-truth replicon sequences from NCBI by accession.

The sequences are public but not redistributed in this repository. Each
accession in ``data/ground_truth.tsv`` (or in the file given to ``--accessions``) is fetched from NCBI E-utilities in
batches and written as one FASTA file, with the accession alone as the
identifier, which is what every later step expects.

Set the environment variable ``NCBI_API_KEY`` to raise the rate limit.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def fetch(accessions, tries: int = 4, timeout: int = 180) -> str:
    params = {"db": "nuccore", "id": ",".join(accessions),
              "rettype": "fasta", "retmode": "text"}
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    url = EUTILS + "?" + urllib.parse.urlencode(params)
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as response:
                text = response.read().decode()
            if text.startswith(">"):
                return text
            problem = text.strip()[:200]
        except (urllib.error.URLError, TimeoutError) as exc:
            problem = str(exc)[:200]
        if attempt == tries:
            raise SystemExit(f"topoaudit: NCBI request failed after {tries} tries: {problem}")
        sys.stderr.write(f"[fetch] retrying after: {problem}\n")
        time.sleep(3 * attempt)
    raise AssertionError  # unreachable


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ground-truth", default="data/ground_truth.tsv")
    ap.add_argument("--accessions",
                    help="file with one accession per line, in place of --ground-truth")
    ap.add_argument("--out", default="data/sequences/ground_truth.fna")
    ap.add_argument("--batch", type=int, default=10)
    args = ap.parse_args(argv)

    if args.accessions:
        with open(args.accessions) as fh:
            accessions = [line.strip() for line in fh if line.strip()]
    else:
        with open(args.ground_truth) as fh:
            accessions = [r["accession"] for r in csv.DictReader(fh, delimiter="\t")]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)

    written = 0
    with open(args.out, "w") as out:
        for i in range(0, len(accessions), args.batch):
            batch = accessions[i:i + args.batch]
            for record in fetch(batch).split("\n>"):
                record = record.lstrip(">")
                if not record.strip():
                    continue
                header, _, sequence = record.partition("\n")
                out.write(f">{header.split()[0]}\n{sequence.strip()}\n")
                written += 1
            sys.stderr.write(f"[fetch] {written}/{len(accessions)}\n")
            time.sleep(0.5)

    if written != len(accessions):
        raise SystemExit(f"topoaudit: expected {len(accessions)} records, got {written}")
    print(f"wrote {args.out}: {written} sequences")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
