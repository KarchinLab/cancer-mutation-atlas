#!/usr/bin/env bash
# bootstrap_tools.sh - download all tools/ prerequisites for the CMA workflow
# and install OpenCravat with the required annotation modules.
#
# Run from the repository root (the directory containing data/, Manifests/, tools/):
#
#   bash workflow/bootstrap_tools.sh
#
# Requirements: wget, gunzip, samtools, python3
# Disk space: ~7 GB total (dominated by hg38.fa and hg19.fa, ~3.1 GB each uncompressed)

set -euo pipefail

TOOLS_DIR="${1:-tools}"
OC_DIR="${2:-OC}"
mkdir -p "$TOOLS_DIR"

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
# hg18 -> hg38 chain file (TCGA's NimbleGen 2.1M capture design only)
# ---------------------------------------------------------------------------
if [[ ! -f "$TOOLS_DIR/hg18ToHg38.over.chain.gz" ]]; then
    echo "--> Downloading hg18ToHg38.over.chain.gz..."
    wget -q --show-progress \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz \
        -P "$TOOLS_DIR/"
    echo "    OK: $TOOLS_DIR/hg18ToHg38.over.chain.gz"
else
    echo "    SKIP: $TOOLS_DIR/hg18ToHg38.over.chain.gz already exists"
fi

# ---------------------------------------------------------------------------
# hg38 reference FASTA
# Canonical chromosomes (chr1-22, X, Y, M); ~825 MB compressed, ~3.1 GB uncompressed.
# pyfaidx uses this for ref-allele validation (validate-refs step).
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
# hg19 reference FASTA
# ~900 MB compressed, ~3.1 GB uncompressed.  Only genie_panel_bad_data_stats
# reads it: GENIE ref alleles are checked on their native build, pre-liftover.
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
# Cancer Hotspots v3 (hotspots_v3.xls)
# The cancerhotspots.org server may reject automated downloads; if wget fails
# the user is shown the manual URL.
# ---------------------------------------------------------------------------
if [[ ! -f "$TOOLS_DIR/hotspots_v3.xls" ]]; then
    echo "--> Downloading hotspots_v3.xls..."
    if wget -q --show-progress \
            https://www.cancerhotspots.org/files/hotspots_v3.xls \
            -O "$TOOLS_DIR/hotspots_v3.xls"; then
        echo "    OK: $TOOLS_DIR/hotspots_v3.xls"
    else
        rm -f "$TOOLS_DIR/hotspots_v3.xls"
        echo ""
        echo "WARNING: automatic download of hotspots_v3.xls failed."
        echo "  Visit https://www.cancerhotspots.org/files/hotspots_v3.xls in a browser"
        echo "  and save the file to $TOOLS_DIR/hotspots_v3.xls before running the workflow."
    fi
else
    echo "    SKIP: $TOOLS_DIR/hotspots_v3.xls already exists"
fi

# ---------------------------------------------------------------------------
# OncoKB transcript snapshot (preserved until explicitly replaced).
if [[ ! -f "$TOOLS_DIR/oncokb_cancer_genes.tsv" ]]; then
    wget -q --show-progress https://www.oncokb.org/api/v1/utils/cancerGeneList.txt \
        -O "$TOOLS_DIR/oncokb_cancer_genes.tsv.part"
    mv "$TOOLS_DIR/oncokb_cancer_genes.tsv.part" "$TOOLS_DIR/oncokb_cancer_genes.tsv"
fi

# OpenCravat
# Installed into a dedicated venv at $OC_DIR/oc/ to match config.yaml:
#   oc_bin: "OC/oc/bin/oc"
# Modules required for germline filtering are installed after the venv is set up.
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

OC_MODULES="thousandgenomes gnomad4 allofus250k alfa regeneron esp6500"
echo "--> Installing OpenCravat modules: $OC_MODULES"
"$OC_BIN" module install -y $OC_MODULES
echo "    OK: OpenCravat modules installed"

echo ""
echo "==> Done. All available tools are in $TOOLS_DIR/ and OpenCravat is in $OC_DIR/."
