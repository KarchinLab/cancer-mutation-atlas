"""Summarise PoN exclusion of hotspot variants from the hotspot QC supplements.

Usage (from the repository root, with both TSVs from the workflow output):

    uv run python notes/2026-09-28-hotspot-pon-exclusion.py \
        hotspot_sites.tsv hotspot_variants.tsv \
        > notes/2026-09-28-hotspot-pon-exclusion.tsv

Prints summary counts to stderr and writes one row per single-codon hotspot site
with at least one PoN-excluded carrier to stdout.
"""

import json
import re
import sys

import pandas as pd

sites = pd.read_csv(sys.argv[1], sep="\t")
variants = pd.read_csv(sys.argv[2], sep="\t")
sites["site"] = sites.gene + " " + sites.change
variants["sites"] = variants.hotspot_sites.map(json.loads)
ref_alt = variants.key.map(lambda k: json.loads(k)[2:])
variants["type"] = ["SNV" if len(r) == len(a) == 1 else "indel" for r, a in ref_alt]


def log(*args):
    print(*args, file=sys.stderr)


log("== Site status\n" + sites.status.value_counts().to_string())
log("\n== Variant status by type\n" + pd.crosstab(variants.type, variants.status).to_string())
carriers = variants.groupby("status").carriers.sum()
log("\n== Carriers by variant status\n" + carriers.to_string())
log(f"PoN share of carriers: {carriers.get('PoN excluded', 0) / carriers.sum():.1%}")

pon = variants[variants.status == "PoN excluded"].explode("sites")
touched = sites[sites.site.isin(pon.sites)]
log(f"\n== Status of the {len(touched)} sites containing a PoN-excluded variant")
log(touched.status.value_counts().to_string())

# Single-codon sites only: range sites overlap them and would repeat carriers.
single = variants.explode("sites")
single = single[single.sites.map(lambda s: re.search(r" codon \d+$", s) is not None)]
table = single.pivot_table(
    index="sites", columns="status", values="carriers", aggfunc="sum", fill_value=0
)
for status in ("Found / retained", "Rescued", "PoN excluded"):
    if status not in table:
        table[status] = 0
table["total"] = table[["Found / retained", "Rescued", "PoN excluded"]].sum(axis=1)
table["pon_fraction"] = (table["PoN excluded"] / table.total).round(3)
table = table[table["PoN excluded"] > 0].sort_values("PoN excluded", ascending=False)
table = table.join(sites.set_index("site")[["status"]].rename(columns={"status": "site_status"}))
log(f"\nSingle-codon sites with PoN-excluded carriers: {len(table)}")
log(f"  of which >=50% of carriers PoN-excluded: {(table.pon_fraction >= 0.5).sum()}")

top = (
    variants[variants.status == "PoN excluded"]
    .sort_values("carriers", ascending=False)
    .drop_duplicates("key")
    .set_index("key")
)
table["top_pon_allele"] = [
    "{}:{} {}>{}".format(*json.loads(top[top.sites.map(lambda s, site=site: site in s)].index[0]))
    for site in table.index
]
table.index.name = "site"
table.to_csv(sys.stdout, sep="\t")
