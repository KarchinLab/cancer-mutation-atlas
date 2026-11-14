#!/usr/bin/env bash
# bootstrap_test_env.sh - minimal setup for running Snakemake integration tests.
#
# Downloads liftOver, the hg19→hg38 chain file, hg38.fa and hg19.fa, then installs
# OpenCravat with only the thousandgenomes module (sufficient for germline
# filter testing).  Much faster than the full bootstrap_tools.sh (~7 GB
# vs. 80+ GB for the complete OC module set).
#
# Usage:
#
#   bash workflow/bootstrap_test_env.sh [BASE_DIR]
#
# BASE_DIR defaults to test_base/ at the repo root, which is also the default
# location the integration tests look for tools without any env var.
#
# Then run tests with (no env var needed if BASE_DIR is the default):
#
#   uv run pytest -m snakemake_integration
#
# Requirements: wget, gunzip, samtools, python3
# Disk space: ~7 GB (dominated by hg38.fa and hg19.fa, ~3.1 GB each uncompressed)
#
# WARNING: Python virtual environments contain hardcoded absolute paths.
# Do not move BASE_DIR after bootstrapping — re-run this script at the new
# location instead (existing tools/ files will be skipped automatically).

set -euo pipefail

BASE_DIR="${1:-test_base}"
TOOLS_DIR="$BASE_DIR/tools"
OC_DIR="$BASE_DIR/OC"
mkdir -p "$TOOLS_DIR"

echo "==> Bootstrapping test environment in $BASE_DIR/"
echo "==> Installing tools into $TOOLS_DIR/"

# ---------------------------------------------------------------------------
# liftOver binary (architecture-aware)
# ---------------------------------------------------------------------------
OS="$(uname -s)"
ARCH="$(uname -m)"
if [[ "$OS" == "Darwin" && "$ARCH" == "arm64" ]]; then
    LIFTOVER_URL="https://hgdownload.soe.ucsc.edu/admin/exe/macOSX.arm64/liftOver"
elif [[ "$OS" == "Linux" ]]; then
    LIFTOVER_URL="https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver"
else
    echo "ERROR: unsupported platform $OS/$ARCH" >&2
    exit 1
fi

if [[ ! -x "$TOOLS_DIR/liftOver" ]]; then
    echo "--> Downloading liftOver binary ($OS/$ARCH)..."
    wget -q --show-progress "$LIFTOVER_URL" -O "$TOOLS_DIR/liftOver"
    chmod +x "$TOOLS_DIR/liftOver"
    echo "    OK: $TOOLS_DIR/liftOver"
else
    echo "    SKIP: $TOOLS_DIR/liftOver already exists"
fi

# ---------------------------------------------------------------------------
# hg19 -> hg38 chain file
# ---------------------------------------------------------------------------
if [[ ! -f "$TOOLS_DIR/hg19ToHg38.over.chain.gz" ]]; then
    echo "--> Downloading hg19ToHg38.over.chain.gz..."
    wget -q --show-progress \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz \
        -P "$TOOLS_DIR/"
    echo "    OK: $TOOLS_DIR/hg19ToHg38.over.chain.gz"
else
    echo "    SKIP: $TOOLS_DIR/hg19ToHg38.over.chain.gz already exists"
fi

# ---------------------------------------------------------------------------
# hg38 reference FASTA
# ---------------------------------------------------------------------------
if [[ ! -f "$TOOLS_DIR/hg38.fa" ]]; then
    echo "--> Downloading hg38.fa.gz (~825 MB)..."
    wget -q --show-progress \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz \
        -O "$TOOLS_DIR/hg38.fa.gz"
    echo "--> Decompressing hg38.fa.gz (~3.1 GB uncompressed)..."
    gunzip "$TOOLS_DIR/hg38.fa.gz"
    echo "    OK: $TOOLS_DIR/hg38.fa"
else
    echo "    SKIP: $TOOLS_DIR/hg38.fa already exists"
fi

if [[ ! -f "$TOOLS_DIR/hg38.fa.fai" ]]; then
    echo "--> Indexing hg38.fa with samtools faidx..."
    samtools faidx "$TOOLS_DIR/hg38.fa"
    echo "    OK: $TOOLS_DIR/hg38.fa.fai"
else
    echo "    SKIP: $TOOLS_DIR/hg38.fa.fai already exists"
fi

# ---------------------------------------------------------------------------
# hg19 reference FASTA (GENIE/FM ref-allele checks on their native build)
# ---------------------------------------------------------------------------
if [[ ! -f "$TOOLS_DIR/hg19.fa" ]]; then
    echo "--> Downloading hg19.fa.gz (~900 MB)..."
    wget -q --show-progress \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz \
        -O "$TOOLS_DIR/hg19.fa.gz"
    echo "--> Decompressing hg19.fa.gz (~3.1 GB uncompressed)..."
    gunzip "$TOOLS_DIR/hg19.fa.gz"
    echo "    OK: $TOOLS_DIR/hg19.fa"
else
    echo "    SKIP: $TOOLS_DIR/hg19.fa already exists"
fi

if [[ ! -f "$TOOLS_DIR/hg19.fa.fai" ]]; then
    echo "--> Indexing hg19.fa with samtools faidx..."
    samtools faidx "$TOOLS_DIR/hg19.fa"
    echo "    OK: $TOOLS_DIR/hg19.fa.fai"
else
    echo "    SKIP: $TOOLS_DIR/hg19.fa.fai already exists"
fi

# ---------------------------------------------------------------------------
# OpenCravat with thousandgenomes module only
# ---------------------------------------------------------------------------
OC_BIN="$OC_DIR/oc/bin/oc"

if [[ ! -x "$OC_BIN" ]]; then
    echo "--> Creating OpenCravat venv at $OC_DIR/oc/ ..."
    mkdir -p "$OC_DIR"
    python3 -m venv "$OC_DIR/oc"
    "$OC_DIR/oc/bin/pip" install --quiet open-cravat
    echo "    OK: $OC_BIN"
else
    echo "    SKIP: $OC_BIN already exists"
fi

# Only what germline_opencravat's `oc run -l hg38 -t text` needs, not
# `module install-base`, whose GUI widgets and hg38wgs/go data add ~3 GB.
echo "--> Installing OC modules (hg38, cravat-converter, textreporter, thousandgenomes)..."
"$OC_BIN" module install -y hg38 cravat-converter textreporter \
    tagsampler varmeta vcfinfo thousandgenomes
echo "    OK: OC modules installed"

echo ""
echo "==> Done. Run integration tests with:"
echo "    uv run pytest -m snakemake_integration"
echo ""
echo "    (BASE_DIR defaults to test_base/ at the repo root;"
echo "     set BASE_DIR=/other/path if you used a non-default location)"
