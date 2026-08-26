# cBioPortal panel coverage: the directly-downloadable designs (CMA-76)

CMA-48 triaged the coverage designs for the selected non-TCGA/MSK cBioPortal
studies into three groups: **(1)** a public URL that serves the design outright,
**(2)** a vendor portal or kit model number needing a human to request the file,
**(3)** a gene list a BED has to be *built* from. CMA-76 is group 1.

All seven group-1 URLs were live on 2026-08-25 and every file parsed.
`scripts/fetch_cbioportal_panel_beds.py` turns them into hg38 BEDs:

```bash
uv run scripts/fetch_cbioportal_panel_beds.py prepared/resources/panels \
    --liftover <tools>/liftOver --chain <tools>/hg19ToHg38.over.chain.gz
```

### Where these live, and why not in git

**The BEDs are generated output and are not committed.** Every source is a plain
unauthenticated URL, and this repo's dividing line is whether a file *can* be
fetched: `tools/` is the escape hatch for auth-gated designs (Synapse's SeqCap,
Illumina's Nextera) that a rule cannot download, while anything with a public
URL is fetched at run time into `prepared/resources/`. `prepare_tcga_capture_kits.py`
already auto-downloads Agilent V2 and VCRome from GitHub raw exactly this way, so
these seven belong in the same category, not in `tools/` and not in git.

Putting them in `tools/` would turn an automatic fetch into a manual setup step
for every checkout and cluster run; committing them would put 3.4 MB of derived
bytes in a `workflow/resources/` that is otherwise a few hundred KB. `prepared/`
already gives the "fetch once and be done" property — Snakemake builds the output
once per tree and won't refetch.

What **is** committed is `workflow/resources/cbioportal_panel_sources.json`
(written via `--manifest`): per panel, the source URL, the SHA-256 of the bytes
downloaded, and interval/bp counts at every step. It is the drift lock —
regenerate to a scratch directory, diff it, and a changed `source_sha256` means
an upstream design moved under us. Output is byte-identical across runs, which
is what makes that diff meaningful.

The residual risk this accepts is upstream rot: if papaemmelab's repo or the
Springer URL disappears, the design goes with it. The manifest detects that but
does not preserve the bytes. The repo already accepts the same risk for Agilent
V2 and VCRome.

## What it produces

| Panel | Studies | Source asm | Src intervals | hg38 intervals | hg38 bp | Lift-dropped |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| `impact341` | *none* — QC only, see below | hg19/b37 | 5,166 | 5,165 | 930,186 | 1 |
| `impact410` | *none* — QC only, see below | hg19/b37 | 5,768 | 5,767 | 1,055,340 | 1 |
| `impact468` | *none* — QC only, see below | hg19/b37 | 6,585 | 6,543 | 1,285,440 | 1 |
| `mds_iwg_pm.all` | mds_iwg_2022 | hg19/b37 | 3,819 | 3,806 | 602,754 | 2 |
| `mds_iwg_pm.genes_only` | mds_iwg_2022 | hg19/b37 | 3,819 | 2,344 | 456,177 | 1 |
| `prad_p1000_wes_intersect` | prad_p1000 | hg19/b37 | 204,578 | 203,440 | 36,512,248 | 156 |
| `broad_ice_exome` | cll_broad_2022 | **hg38 native** | 217,159 | 216,451 | 38,692,858 | — |

Liftover attrition is negligible everywhere (≤2 intervals for the panels,
156/204,578 = 0.08% for prad_p1000). The three IMPACT footprints (0.93 / 1.06 /
1.29 Mb) match MSK's published panel sizes, which is the main external check
available on them.

BEDs are written **gzipped** (`.hg38.bed.gz`, 3.4 MB total) — two of these
designs are exome-scale, ~5 MB plain each. The workflow already reads `.gz` BEDs
(`prepare_tcga_capture_kits.py` fetches VCRome that way).

## What the five studies actually are

The ticket is titled "MSK direct-download studies", which misleads twice: cBioPortal
is itself an MSK product, so "MSK" doesn't distinguish anything, and only two of
these five were sequenced on MSK-IMPACT.

| study | cohort | n | assay |
| --- | --- | ---: | --- |
| `mds_iwg_2022` | MDS, the IPSS-M derivation cohort (Bernard, *NEJM Evid* 2022), Papaemmanuil Lab | 3,323 | IWG-PM 152-gene myeloid panel |
| `paired_bladder_2022` | Bladder (MSK, *Cell Rep* 2022) | 1,659 samples / 1,244 patients | **MSK-IMPACT**: 1,107 IM6, 246 IM5, 93 IM7, 65 IM3, +132 XS1 |
| `acc_2019` | Adenoid cystic carcinoma, multi-institute (*J Clin Invest* 2019) | 1,049 | mixed: ~98 MSK-IMPACT, 28 FMI, rest JHU / MDA / Sanger WGS-WES arms |
| `prad_p1000` | Prostate (MSK/DFCI, Armenia *Nat Genet* 2018) | 1,013 | WES |
| `cll_broad_2022` | CLL (Broad, Knisbacher *Nature* 2022) | 1,154 | WGS/WES |

## The MSK-IMPACT panels serve no study (CMA-47)

**CMA-47's decision: skip the primarily-MSK cBioPortal studies, and rely on
continued updates to AACR GENIE as the most comprehensive de-duplicated source
of MSK-IMPACT samples.**

That retires the studies `impact341`/`410`/`468` were fetched for.
`paired_bladder_2022` is entirely MSK-IMPACT, so it is skipped outright.
`acc_2019` is not primarily MSK — its IMPACT arm is ~98 of 1,049 samples — so
the study itself survives the decision, but that arm is exactly what GENIE is
now supposed to supply.

The reason the decision matters this much: MSK contributes to GENIE under
`SEQ_ASSAY_ID = MSK-IMPACT341/410/468/505`, the atlas includes GENIE with **no
MSK exclusion** (the only curated panel dropouts in `config.yaml` are
`DUKE-F1-T5A` and `VICC-01-T5A`), and `paired_bladder_2022`'s sample IDs are the
native MSK DMP IDs — `P-0000034-T01-IM3`, i.e. GENIE's own IDs minus the
`GENIE-MSK-` prefix. Adding it would have double-counted ~1,244 patients, and
unlike the GENIE↔FM overlap in CMA-66 the duplication would have been plainly
visible by string match. Taking MSK-IMPACT from one source removes the problem
rather than requiring it to be detected.

**The three IMPACT BEDs are kept anyway, for a different job.** Routing all
MSK-IMPACT through GENIE makes GENIE's own panel disclosures in
`genomic_information.txt` load-bearing for every MSK-IMPACT sample in the atlas,
and MSK's published target files are the only independent check on them. These
BEDs are that check. They are a QC asset, not a coverage input — nothing should
wire them in as a denominator. Delete them if that check isn't wanted; the
script regenerates them in seconds.

## Things a consumer needs to know

### `mds_iwg_2022`'s BED is not a gene panel

`iwg-pm-targets.bed` is the IWG-PM (IPSS-M) assay's full target list, and a
third of it is not gene exons: 1,116 of 3,819 tiles are 100 bp rsID genotyping
tiles, plus `CNVGENESNP*` copy-number probes, one HGMD-accession tile
(`CM003625`), one variant-specific tile (`LEU1007FSINSC`), and a set of
Y-chromosome probes (`AMELY`, `SRY`, `ZFY`, `TSPY4`, `TTTY23`, `USP9Y`,
`PRKY`, `RPS4Y2`, `DAZ1`) for Y-loss calling.

Both readings are banked because they answer different questions, and the
choice belongs to whoever onboards the study:

- **`.all`** (603 kb) — where could this assay call a base at all?
- **`.genes_only`** (456 kb) — where does the study's MAF plausibly report?
  Keeps the 2,356 tiles whose name resolves to a gene in cBioPortal's own
  `MDSIWG152` panel.

The gene filter doubles as the cross-check CMA-48 asked for, and it came out
clean: **all 152 MDSIWG152 genes have tiles in the BED, and every alias in the
map was used.** The BED predates several HUGO renames, so matching needed an
explicit alias map (`IWG_PM_GENE_ALIASES`): `MLL`/`MLL2`/`MLL3` →
`KMT2A`/`KMT2D`/`KMT2C`, `H3F3A`/`H3F3B` → `H3-3A`/`H3-3B`, `WHSC1` → `NSD2`,
`FAM175A` → `ABRAXAS1`, `PAPD5` → `TENT4B`, and five `MIR*` renames. Tile
names also mix gene and SNP tokens (`CBL;RS2510152`, `RS16754;WT1`), so a tile
is kept when *any* `;`-token resolves to a panel gene.

### `broad_ice_exome` was a proxy; CMA-81 confirmed it

CMA-48 flagged the Broad ICE design as an unconfirmed stand-in for
`cll_broad_2022`, and nothing *here* confirmed it — it was banked as a proxy.
**CMA-81 has since confirmed it** and the manifest description no longer says
PROXY. No source names the study's kit, so the confirmation is empirical: ICE
contains 99.98% of the study's 40,401 calls at the atlas's 15 bp pad, uniformly
across all six cohorts, while every alternative design leaves 0.5-13% of them in
territory it never baited. See
`notes/2026-08-25-cll-broad-2022-ice-confirmation.md` and
`scripts/cll_broad_2022_capture_design_check.py`; that note also records the
sample-scope trap for whoever onboards the study (the design covers 984 exome
samples, not the 1,075 cBioPortal labels `WXS`).

Broad publishes ICE natively in hg38, so that file is used directly and never
lifted — strictly better than lifting the hg19 copy. The hg19 file is
downloaded anyway and its size recorded under `reference_only` in the manifest:
37,693,246 bp (hg19) vs 38,692,858 bp (hg38), a 2.6% difference that is a
property of the two assemblies' own annotation, not of anything this script did.

### Padding is deliberately *not* applied

The banked BEDs are unpadded (`--pad 0`, the default). The atlas pads every
panel design by `coverage_pad_bp` (15 bp) **before liftover**, per design — see
"Intron padding" in `workflow/README.md`. Padding here would have baked a
policy number into a committed resource, and padding post-hoc at consumption
time would not reproduce the workflow's pre-liftover order.

`--pad N` exists so a study rule can regenerate a design with the pad applied in
the right place. **Whoever wires these into `STUDY_SPEC` (CMA-73) has to decide
between the two**: re-run with `--pad`, or pad the banked hg38 BED and accept
the ordering difference. At 15 bp the two differ only at chain boundaries, but
the choice should be explicit rather than inherited by accident.

### IMPACT505 is not here, and no longer needs to be

It is absent from `mskcc/voyager_resources`, which is why CMA-48 put it in
group 2. Under CMA-47 that is moot: every MSK-IMPACT sample, 505 included, now
comes from AACR GENIE's `genomic_information.txt`, which the `AACR_genie` study
already downloads and which `fm_coverage_hg19` already reads for FM.

`acc_2019`'s FoundationOne arm has no coordinate file at all; the existing
reconstructed FM design is the intended stand-in.

## Verification done

Beyond the manifest counts, each output BED was checked to be sorted, disjoint
(no overlapping or touching intervals after merge) and non-degenerate, and
probed at known hg38 hotspot coordinates. All seven cover BRAF V600E
(chr7:140,753,336), TP53 R175H (chr17:7,675,088), KRAS G12D (chr12:25,245,350),
SF3B1 K700E (chr2:197,402,110) and JAK2 V617F (chr9:5,073,770). The two
`mds_iwg_pm` BEDs correctly do **not** cover AR (chrX:67,723,701) — it is a
myeloid panel — while the exomes and IMPACT panels do. Hitting hg38 hotspot
coordinates is also the check that the liftover actually happened: the same
probes miss under hg19 coordinates.

## Not covered by CMA-76

Groups 2 and 3 from CMA-48 remain open, and nothing here guesses at a design it
could not download:

- **Group 2 (vendor/portal):** `dlbcl_duke_2017` (Agilent SureSelect V5),
  `nbl_target_2018_pub` (Roche NimbleGen SeqCap EZ v2.0), MSK-IMPACT505,
  `acc_2019`'s FoundationOne arm, `crc_sysucc_2022` (HapOnco WESPlus).
- **Group 3 (build from gene list):** `pan_origimed_2020` (450 genes),
  `brca_metabric` (`METABRIC_173`). Handled by CMA-78 —
  `scripts/panel_to_hg38_bed.py` builds both, and the section below measures how
  far the result sits from a real design.

---

# CMA-78: building a design from a gene list

`pan_origimed_2020` (10,194 samples) and `brca_metabric` (2,433) published gene
lists and no coordinates. `scripts/panel_to_hg38_bed.py` builds a coverage
denominator from the coding exons of each named gene.

Gene lists come from cBioPortal's gene-panel API (`pan_origimed_2020_panel` and
`METABRIC_173`). Coordinates come from UCSC's `ncbiRefSeqSelect` table, which
provides one representative transcript per gene. Each exon is clipped to
`[cdsStart, cdsEnd)`, excluding UTRs. UCSC publishes the table for both hg19 and
hg38, so this path needs no liftover. The manifest records the SHA-256 of both
inputs, and rebuilds are byte-identical.

An earlier version resolved each symbol through Ensembl REST: about 775 calls,
a retry layer, and a hard block when the GRCh37 endpoint failed. The downloaded
table runs in one second.

## Padding

`--pad` defaults to `coverage_pad_bp` from `workflow/config.yaml`; a missing key
is an error rather than a silent 15. Unlike `fetch_cbioportal_panel_beds.py`, it
banks these designs with padding because the reconstructed exon boundaries are
not a published artifact worth preserving unpadded.

METABRIC's methods describe ±500 bp per gene, but that is bait layout rather
than a callable region. Using it would make `brca_metabric` about 30 times more
permissive at each exon edge than every other panel study.

## Calibration

`MDSIWG152` is the only panel where the atlas holds both a gene list and the
real target file (`iwg-pm-targets.bed`, CMA-76).
`scripts/calibrate_gene_panel_bed.py` rebuilds it from symbols and diffs the
two in hg19, against gene-named tiles only — the 1,425 rsID and CNV tiles are
not something a gene list could imply.

At 15 bp padding, bp-level **recall is 94.1%** and **precision is 92.7%**.
Misses shrink the denominator and overstate prevalence; excess inflates it and
understates prevalence. Total footprint lands within 1.5% of the real design,
but that is two errors partly cancelling. Median per-gene recall is 0.94, with
69 of 152 genes above 0.95.

Twelve genes account for 92% of the excess: IWG-PM covers one hotspot tile, but
the reconstruction takes the whole CDS. Examples are ALK (240→4,863 bp), KDM5D
(100→4,620), EGFR (254→3,633), JAK3 (120→3,375), and PIK3CA (240→3,207). TERT
fails both ways: the panel targets its promoter (302 bp), the method takes its
coding exons (3,399 bp), and they share only 16 bp.

Misses are more diffuse: the top twelve account for 32%. One transcript is
insufficient for genes such as GNAS (0.28 recall), CDKN2A (0.55; two reading
frames with alternative first exons), and CUX1. Six non-coding miRNAs contribute
0 bp and are unreachable by this method.

These rates do not transfer directly. MDSIWG152 is a myeloid panel that covers
solid-tumour genes with hotspot-only tiles, driving the excess. Both target
panels use full-gene designs, so their excess is likely smaller. Missing
coverage should transfer more closely and is likely worse for OrigiMed (TERT,
nine rearrangement genes, and documented intron targeting) than for METABRIC
(ALK, BRAF, CDKN2A, and ROS1; no miRNAs or TERT).

## Output

The script writes three hg38 BEDs, padded by 15 bp, to
`prepared/resources/panels/`. The generated BEDs are not committed. The
committed `workflow/resources/gene_panel_sources.json` manifest detects source
drift: a changed `gene_list_sha256` or `annotation_sha256` means an upstream
source moved.

| panel | genes | intervals | bp |
|---|---|---|---|
| `pan_origimed_2020_panel` | 449/450 | 6,912 | 1,448,895 |
| `METABRIC_173` | 173/173 | 4,132 | 891,119 |
| `MDSIWG152` | 146/152 | 2,480 | 535,305 |

OrigiMed's unresolved gene is `PCA3`, a lncRNA. `MDSIWG152` is built for
calibration only — `mds_iwg_2022` has the real design.

All three BEDs are sorted and disjoint. They cover BRAF V600E, TP53 R175H, KRAS
G12D, PIK3CA H1047R, and SF3B1 K700E. Only `pan_origimed_2020_panel` covers AR,
matching the gene lists.

## Wiring

Neither target study is in `STUDY_SPEC`. When CMA-73 onboards them, CMA-85 and
CMA-86 will add coverage rules to their study-specific `.smk` files, following
the `prad_p1000` pattern:

```python
rule brca_metabric_coverage_panel:
    output:
        bed_gz=f"{OUT}/resources/panels/METABRIC_173.hg38.bed.gz",
        manifest=f"{OUT}/brca_metabric/coverage_panel_manifest.json",
    params:
        pad=COVERAGE_PAD_BP,
    shell:
        "python {SCRIPTS}/panel_to_hg38_bed.py {OUT}/resources/panels"
        " --only METABRIC_173 --pad {params.pad} --manifest {output.manifest}"
```

Read the calibration section first. These are approximations with known failure
modes, not designs.
