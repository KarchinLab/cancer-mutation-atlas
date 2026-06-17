#!/bin/bash
# Parallel downloader for open-access GDC files, driven by a GDC manifest.
#
# A robust alternative to `gdc-client download` for large numbers of small
# open-access files.  It avoids gdc-client's multiprocessing/pickle bug with
# `-n > 1` and produces the same on-disk layout:
#     <dest>/<file_id>/<file_name>
#
# Features: resumable (skips files already present with a matching md5),
# md5 verification, per-file retry, and a final success/failure count.
# No GDC token required — open-access only.
#
# Usage:
#     scripts/gdc_download/gdc_parallel_download.sh <manifest.txt> <dest_dir> [nproc]
#
# manifest.txt is tab-separated with a header and columns: id, filename, md5,
# size, state (as produced by scripts/gdc_tcga_maf_manifest.py).

set -uo pipefail

MANIFEST="${1:?usage: gdc_parallel_download.sh <manifest> <dest_dir> [nproc]}"
DEST="${2:?usage: gdc_parallel_download.sh <manifest> <dest_dir> [nproc]}"
NPROC="${3:-8}"
GDC_DATA_URL="https://api.gdc.cancer.gov/data"

export DEST GDC_DATA_URL

download_one() {
    # Single tab-delimited manifest line: id<TAB>filename<TAB>md5<TAB>...
    IFS=$'\t' read -r id name md5 _ <<< "$1"
    [[ -z "$id" || -z "$name" ]] && { echo "SKIP (bad line): $1" >&2; return 0; }

    local dir="$DEST/$id"
    local out="$dir/$name"
    mkdir -p "$dir"

    # Resume: keep an existing file only if its md5 matches the manifest.
    if [[ -f "$out" ]]; then
        if [[ -n "$md5" ]] && command -v md5sum >/dev/null 2>&1; then
            if echo "$md5  $out" | md5sum -c --status - 2>/dev/null; then
                return 0
            fi
        else
            return 0
        fi
    fi

    if ! curl -sSL --retry 5 --retry-delay 5 --fail \
            -o "$out" "$GDC_DATA_URL/$id"; then
        echo "FAIL (download): $id $name" >&2
        rm -f "$out"
        return 1
    fi

    if [[ -n "$md5" ]] && command -v md5sum >/dev/null 2>&1; then
        if ! echo "$md5  $out" | md5sum -c --status - 2>/dev/null; then
            echo "FAIL (md5 mismatch): $id $name" >&2
            rm -f "$out"
            return 1
        fi
    fi
    return 0
}
export -f download_one

n_total=$(($(wc -l < "$MANIFEST") - 1))
echo "Downloading $n_total files to $DEST with $NPROC workers..." >&2

# Null-delimit records so this works with both GNU and BSD xargs (BSD has no -d).
tail -n +2 "$MANIFEST" | tr '\n' '\0' \
    | xargs -0 -P "$NPROC" -I LINE bash -c 'download_one "LINE"'

# Final tally: count files actually present on disk vs. expected.
n_present=$(
    tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r id name _; do
        [[ -f "$DEST/$id/$name" ]] && echo 1
    done | wc -l
)
n_missing=$((n_total - n_present))
echo "Downloaded/present: $n_present / $n_total  (missing: $n_missing)" >&2
[[ "$n_missing" -eq 0 ]]
