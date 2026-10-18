#!/usr/bin/env python3
"""
List the TCGA tumour samples in MC3's public MAF, for TCGA coverage assignment.

GDC's open masked MAFs went through MC3's masking: for a MAF whose tumour sample
is in MC3, calls outside Broad's agilent_1.1 target region are almost all removed,
so its coverage is agilent_1.1 (or a smaller design intersected with it) rather
than its capture design (notes/2026-10-17-tcga-capture-beds.md).  The
workflow reads this list to tell the two apart.  Run this on a networked host and
vendor the output, like workflow/resources/tcga_oncotree_cbioportal.csv.

Source: GDC's MC3 publication page, mc3.v0.2.8.PUBLIC.maf.gz (GDC file
1c8cfe5f-e52d-41ba-94da-f15ea1337efc, ~750 MB, hg19).  Output: one tumour sample
barcode per line (to the vial, e.g. TCGA-02-0003-01A), sorted, under a
`tumor_sample` header.

Usage:
    uv run scripts/fetch_mc3_tumor_samples.py workflow/resources/mc3_tumor_samples.txt \\
        [mc3.v0.2.8.PUBLIC.maf.gz]   # optional local copy instead of downloading
"""

import gzip
import shutil
import sys
import tempfile
import urllib.request
from pathlib import Path

MC3_PUBLIC_MAF = "https://api.gdc.cancer.gov/data/1c8cfe5f-e52d-41ba-94da-f15ea1337efc"
BARCODE_COL = "Tumor_Sample_Barcode"


def tumor_samples(maf: Path) -> list[str]:
    with gzip.open(maf, "rt") as f:
        header = next(f).rstrip("\n").split("\t")
        col = header.index(BARCODE_COL)
        return sorted({ln.split("\t", col + 1)[col][:16] for ln in f})


def main() -> None:
    out = Path(sys.argv[1])
    with tempfile.TemporaryDirectory() as td:
        if len(sys.argv) > 2:
            maf = Path(sys.argv[2])
        else:
            maf = Path(td) / "mc3.maf.gz"
            print(f"downloading {MC3_PUBLIC_MAF}", file=sys.stderr)
            with urllib.request.urlopen(MC3_PUBLIC_MAF) as r, open(maf, "wb") as f:
                shutil.copyfileobj(r, f)
        samples = tumor_samples(maf)
    out.write_text("tumor_sample\n" + "".join(f"{s}\n" for s in samples))
    print(f"wrote {len(samples)} tumour samples to {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
