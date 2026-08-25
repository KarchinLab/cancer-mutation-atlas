#!/usr/bin/env python3
"""
Generate an hg38 (GRCh38) BED file of coding-exon coordinates for a gene panel,
using the Ensembl REST API (https://rest.ensembl.org).

Requires internet access to rest.ensembl.org — this script must be run somewhere
with normal outbound network access (it will NOT work inside a network-locked
sandbox).

Install deps:
    pip install requests
    pip install pandas openpyxl   # only needed if reading gene names from an xlsx

Usage:
    # from a plain text file, one gene symbol per line
    python panel_to_hg38_bed.py --genes-file genes.txt --output panel_hg38.bed

    # from the OrigiMed Supplementary Data 12 xlsx (or any xlsx w/ a gene column)
    python panel_to_hg38_bed.py --xlsx supp14.xlsx --gene-column "Gene" --output panel_hg38.bed

What it does:
    1. Batch-resolves each gene symbol to its Ensembl gene ID + canonical transcript
       via POST /lookup/symbol/homo_sapiens (handles outdated/alias symbols with a
       warning, not silently).
    2. For each canonical transcript, pulls its CDS (coding-exon) blocks via
       GET /overlap/id/:transcript_id?feature=cds, filtered to that transcript's
       own Parent (the overlap endpoint returns everything overlapping the locus,
       not just the queried transcript, so this filter matters).
    3. Writes a sorted BED6 file (0-based, half-open), one row per coding exon,
       genome build GRCh38 (Ensembl REST's current default assembly).

What it deliberately does NOT do:
    - Does not add the TERT promoter or "select introns" used by panels like
      OrigiMed's CSYS or FoundationOne — those aren't derivable from a gene
      symbol list; add them manually if you have the specific coordinates.
    - Does not pad exons for splice-site buffer by default (use --pad).
    - Does not merge overlapping exons across alternative transcripts — only the
      single canonical transcript's CDS is used per gene, to match how these
      panels are usually described ("all coding exons of gene X").
"""
import argparse
import csv
import sys
import time

import requests

ENSEMBL_REST = "https://rest.ensembl.org"
HEADERS = {"Content-Type": "application/json"}
BATCH_SIZE = 200          # Ensembl's /lookup/symbol batch endpoint caps at 1000; keep well under
REQUEST_PAUSE = 0.08       # ~12-13 req/sec, under Ensembl's ~15 req/sec free-tier limit
MAX_RETRIES = 6            # covers Ensembl's routine 429/503 blips on a long panel run


def read_gene_list(args):
    if args.genes_file:
        with open(args.genes_file) as f:
            genes = sorted({line.strip() for line in f if line.strip()})
    elif args.xlsx:
        import pandas as pd
        df = pd.read_excel(args.xlsx)
        col = args.gene_column or df.columns[0]
        genes = sorted({str(g).strip() for g in df[col].dropna()})
    else:
        sys.exit("Provide --genes-file or --xlsx (with --gene-column)")
    if not genes:
        sys.exit("No gene symbols found in input")
    return genes


def request_with_retry(method, url, **kwargs):
    """Ensembl REST call, retrying on rate-limit (429) and transient 5xx.

    Ensembl's free tier returns 503 under load as readily as 429, and a
    450-gene panel makes hundreds of calls -- retrying only on 429 means one
    transient 503 aborts the whole run partway through.  Backoff honours
    Retry-After when present, otherwise doubles up to 30s.
    """
    last_error = None
    for attempt in range(MAX_RETRIES):
        try:
            r = requests.request(method, url, timeout=60, **kwargs)
        except requests.RequestException as e:      # connection reset, timeout
            last_error = e
            wait = min(2**attempt, 30)
            print(f"  {type(e).__name__} from Ensembl, retrying in {wait}s "
                  f"(attempt {attempt + 1}/{MAX_RETRIES})", file=sys.stderr)
            time.sleep(wait)
            continue
        if r.status_code == 429 or 500 <= r.status_code < 600:
            wait = float(r.headers.get("Retry-After", min(2**attempt, 30)))
            print(f"  HTTP {r.status_code} from Ensembl, retrying in {wait}s "
                  f"(attempt {attempt + 1}/{MAX_RETRIES})", file=sys.stderr)
            last_error = requests.HTTPError(f"{r.status_code} {r.reason}", response=r)
            time.sleep(wait)
            continue
        r.raise_for_status()
        return r
    raise RuntimeError(f"Ensembl request failed after {MAX_RETRIES} attempts: {url}") from last_error


def batch_lookup_symbols(symbols):
    """POST /lookup/symbol/homo_sapiens in batches -> dict symbol -> gene info."""
    results = {}
    for i in range(0, len(symbols), BATCH_SIZE):
        batch = symbols[i : i + BATCH_SIZE]
        r = request_with_retry(
            "POST",
            f"{ENSEMBL_REST}/lookup/symbol/homo_sapiens",
            headers=HEADERS,
            json={"symbols": batch, "expand": 1},
        )
        results.update(r.json())
        time.sleep(REQUEST_PAUSE)
    return results


def get_canonical_cds_exons(transcript_id):
    """GET /overlap/id/:transcript_id?feature=cds, filtered to this transcript only."""
    r = request_with_retry(
        "GET",
        f"{ENSEMBL_REST}/overlap/id/{transcript_id}",
        headers=HEADERS,
        params={"feature": "cds", "content-type": "application/json"},
    )
    data = r.json()
    parent = f"transcript:{transcript_id}"
    return [d for d in data if d.get("Parent") == parent]


def chrom_sort_key(chrom):
    c = chrom.replace("chr", "")
    return (0, int(c)) if c.isdigit() else (1, c)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes-file", help="text file, one gene symbol per line")
    ap.add_argument("--xlsx", help="xlsx file containing a gene symbol column")
    ap.add_argument("--gene-column", help="column name in --xlsx holding gene symbols (default: first column)")
    ap.add_argument("--output", required=True, help="output BED path")
    ap.add_argument("--pad", type=int, default=0, help="bp padding added to each exon on both sides (e.g. 2 for splice sites)")
    ap.add_argument("--min-gene-coverage", type=float, default=0.95,
                    help="fail rather than write the BED if fewer than this fraction of "
                         "requested genes resolved to coding exons (default 0.95)")
    args = ap.parse_args()

    genes = read_gene_list(args)
    print(f"{len(genes)} unique gene symbols to resolve", file=sys.stderr)

    gene_info = batch_lookup_symbols(genes)

    unresolved = [g for g in genes if g not in gene_info or gene_info.get(g) is None]
    if unresolved:
        print(
            f"WARNING: {len(unresolved)} symbols not resolved by Ensembl "
            f"(likely outdated names/aliases - check HGNC for current symbol): "
            f"{unresolved}",
            file=sys.stderr,
        )

    rows = []
    no_canonical = []
    fetch_errors = []
    for sym, info in gene_info.items():
        if not info or "id" not in info:
            continue
        canonical_raw = info.get("canonical_transcript", "")
        canonical = canonical_raw.split(".")[0] if canonical_raw else None
        if not canonical:
            no_canonical.append(sym)
            continue
        try:
            cds_blocks = get_canonical_cds_exons(canonical)
        except (requests.RequestException, ValueError, RuntimeError) as e:
            # One unreachable/garbled gene must not abort a 450-gene run; the
            # symbol is recorded in <output>.issues.txt instead.  ValueError
            # covers a non-JSON body getting past raise_for_status, RuntimeError
            # a gene whose retries were exhausted in request_with_retry.
            fetch_errors.append((sym, canonical, str(e)))
            continue
        if not cds_blocks:
            # non-coding canonical transcript, or lookup mismatch
            no_canonical.append(sym)
            continue
        for blk in cds_blocks:
            chrom = f"chr{blk['seq_region_name']}"
            start = max(0, blk["start"] - 1 - args.pad)  # GTF/Ensembl is 1-based; BED is 0-based half-open
            end = blk["end"] + args.pad
            strand = "+" if blk.get("strand", 1) == 1 else "-"
            rows.append((chrom, start, end, sym, 0, strand))
        time.sleep(REQUEST_PAUSE)

    rows.sort(key=lambda r: (chrom_sort_key(r[0]), r[1]))

    genes_covered = len({r[3] for r in rows})
    covered_frac = genes_covered / len(genes)

    # Write the diagnosis BEFORE any decision to abort, so a failed run is
    # debuggable.  Note the caveat on no_canonical: an empty CDS response from
    # a degraded Ensembl is indistinguishable here from a gene that genuinely
    # has no coding transcript, and it lands in this bucket either way.  A
    # well-known coding gene appearing below means the API misbehaved, not
    # that the gene lacks a CDS.
    if unresolved or no_canonical or fetch_errors:
        with open(args.output + ".issues.txt", "w") as f:
            if unresolved:
                f.write("UNRESOLVED SYMBOLS (not found by Ensembl):\n")
                f.write("\n".join(unresolved) + "\n\n")
            if no_canonical:
                f.write("NO CANONICAL/CODING TRANSCRIPT FOUND:\n")
                f.write("(a well-known coding gene here means a degraded Ensembl response,\n")
                f.write(" not biology -- re-run before trusting this list)\n")
                f.write("\n".join(no_canonical) + "\n\n")
            if fetch_errors:
                f.write("FETCH ERRORS:\n")
                for sym, tid, err in fetch_errors:
                    f.write(f"{sym}\t{tid}\t{err}\n")
        print(f"Some genes had issues - see {args.output}.issues.txt", file=sys.stderr)

    # Refuse to emit a silently-truncated design.  This BED becomes a coverage
    # DENOMINATOR: a partial one does not fail loudly downstream, it just
    # understates the footprint and overstates prevalence for every sample in
    # the study.  A transient Ensembl outage produced exactly this -- 0 exons
    # for TP53/KRAS/BRAF, a 0-byte BED, exit 0 -- so the check is not
    # hypothetical.  Nothing is written unless the result clears the bar.
    if not rows:
        sys.exit(
            f"ERROR: resolved 0 coding exons for 0/{len(genes)} genes - refusing to write "
            f"an empty BED to {args.output}.\n"
            f"  Check {args.output}.issues.txt; if it lists well-known coding genes, "
            f"Ensembl was degraded - re-run."
        )
    if covered_frac < args.min_gene_coverage:
        sys.exit(
            f"ERROR: only {genes_covered}/{len(genes)} genes ({covered_frac:.1%}) resolved to "
            f"coding exons, below --min-gene-coverage {args.min_gene_coverage:.0%} - refusing "
            f"to write a partial BED to {args.output}.\n"
            f"  See {args.output}.issues.txt. Re-run, or lower the threshold deliberately "
            f"if the missing genes are genuinely non-coding."
        )

    with open(args.output, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerows(rows)

    print(f"Wrote {len(rows)} coding-exon intervals for {genes_covered}/{len(genes)} genes "
          f"to {args.output} (GRCh38)", file=sys.stderr)

    print(
        "\nOptional post-processing (requires bedtools):\n"
        f"  sort -k1,1 -k2,2n {args.output} | bedtools merge -i - -c 4 -o distinct > {args.output}.merged.bed",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
