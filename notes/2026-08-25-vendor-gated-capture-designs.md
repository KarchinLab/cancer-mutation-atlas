# Vendor-gated capture designs: two resolved without contacting anyone (CMA-79)

CMA-48 group 2 put three studies behind a vendor portal or request form.
`dlbcl_duke_2017` and `nbl_target_2018_pub` need no vendor contact after all.
`crc_sysucc_2022` is abandoned — HapOnco WESPlus has no obtainable design.

## `dlbcl_duke_2017`: use AstraZeneca-NGS's native hg38 Agilent V5

`AstraZeneca-NGS/reference_data` — already the source for TCGA's `agilent_v2`
in `prepare_tcga_capture_kits.py` — also carries `hg38/bed/Exome-Agilent_V5.bed`,
native hg38, public URL:

```
https://raw.githubusercontent.com/AstraZeneca-NGS/reference_data/master/hg38/bed/Exome-Agilent_V5.bed
```

231,176 intervals, 50,491,323 bp. Verified against the real thing, not just
name-matched: `/home/cvaske/S04380110_hg38.zip` is the actual SureDesign
delivery for catalog 5190-6208/6209. The two agree to **99.7–99.8% mutual bp
overlap** (50.49 Mb vs 50.45 Mb) — same design, residual is probe-set noise.
Both cover BRAF V600E, TP53 R175H, KRAS G12D, MYD88, EZH2.

**Use the AstraZeneca-NGS URL and skip SureDesign entirely** — same
public-URL-over-manual-file pattern as `AGILENT_V2_URL`. Add an `agilent_v5`
builder next to `build_agilent_v2`.

For the record, if the zip *were* needed: **`S04380110_Covered.bed`**
(`_Regions.bed` is identical). Not `_Padded` (bakes in a non-standard ±100bp,
vs. the atlas's own 15bp `coverage_pad_bp`), not `_AllTracks` (union of
Covered+Padded), not `_Targets.txt` (the design wizard's input accession
list, not coordinates).

## `nbl_target_2018_pub`: GDC resolves 7%, the rest is already banked in `tools/`

Querying all 1,076 study patients (cBioPortal patient IDs = TARGET submitter
IDs, confirmed against `GDC /cases`) via `gdc_tcga_capture_kits.py`'s logic:

| | cases | % |
| --- | ---: | ---: |
| kit name resolved | 79 | 7.3% |
| WXS reads present, kit name blank | 143 | 13.3% |
| no WXS Aligned Reads in GDC at all | 854 | 79.4% |

**79 cases** carry `Custom V2 Exome Bait, 48 RXN X 16 tubes` — Broad-branded,
no catalog SKU, Agilent-chemistry, already mapped by `KIT_RULES` to
`agilent_v2`. Matches the ticket's "Broad custom ~33Mb RNA-bait, never a
commercial SKU" closely enough to reuse the banked `agilent_v2.bed` rather
than source a separate BED. (GDC's own kit-region URL for it 404s — a dead
bitbucket repo — which is exactly why the repo collapses onto the canonical
design instead of trusting per-kit URLs.)

**The other 997 cases get no capture-kit info from GDC at all** — presumably
the paper's Roche NimbleGen SeqCap EZ Human Exome Library v2.0 batch (catalog
05860504001, retired), but nothing in GDC confirms that.

**No Roche contact needed either** — the batch is already covered by
`/scratch/cma-base/tools/sorted-SeqCap_EZ_ExomeV3_Plus_UTR_hg38_liftover_capture_annotated.bed`,
which is exactly the file `prepare_tcga_capture_kits.py`'s `build_seqcap_ez_v3`
already expects via `--seqcap-bed` (same T2T `CP068*`-contig / hg19-in-column-4
layout it documents).

**Flag this as an unconfirmed proxy.** SeqCap EZ **v2.0** (~36.5 Mb, named in
the ticket) and SeqCap EZ **V3+UTR** (~64 Mb+UTR, the file in hand) are
different Roche product generations. Same posture ICE was in for
`cll_broad_2022` before CMA-81 confirmed it against the study's own calls
(`notes/2026-08-25-cll-broad-2022-ice-confirmation.md`). Run the equivalent
check here once `nbl_target_2018_pub`'s MAF is available — left to the
onboarding issue, since it needs data not yet in the repo.

**Net: no vendor contact needed.** 79 cases → existing `agilent_v2.bed`; 997 →
banked `seqcap_ez_v3.bed` as an unconfirmed proxy.

## `crc_sysucc_2022`: abandoned

HapOnco WESPlus (HaploX) has no obtainable design — no catalog number, no BED,
no reachable kit disclosure. Dropped from CMA-73's scope; no gene-list
fallback either (no clean gene list published for it).

## Next

Neither design is wired into the workflow yet — the coverage rule belongs in
each study's own `.smk`, added at onboarding (CMA-87, CMA-88).
