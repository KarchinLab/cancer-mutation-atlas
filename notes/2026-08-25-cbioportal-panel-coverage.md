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

`pan_origimed_2020` (10,194 samples) and `brca_metabric` (2,433) published a
list of gene names and no coordinates. To give them a coverage denominator,
`scripts/panel_to_hg38_bed.py` takes the coding exons of each named gene and
calls that the covered region.

Gene lists come from cBioPortal's gene-panel API — `pan_origimed_2020_panel`
(450 genes) and `METABRIC_173` (173). Both resolve without a single manual
symbol fix.

## Coordinates come from a downloaded table, not a per-gene API

The builder reads UCSC's `ncbiRefSeqSelect` table: one representative
transcript per gene, published for hg19 and hg38 alike, 2.5 MB. Coding exons
are each exon clipped to `[cdsStart, cdsEnd)`, so UTR ends are excluded.

An earlier version resolved every symbol through Ensembl REST instead. That
meant ~775 calls across the three registered panels, a retry layer for the 429s
and 503s that came back, and — during CMA-78 — a hard block, because Ensembl's
GRCh37 endpoint returned 500 or timed out on essentially every request while
the GRCh38 one was fine. A 152-gene run took over 28 minutes and never
finished. The same run against the downloaded table takes one second.

Two other things fall out of the switch. There is no liftover anywhere in this
path: UCSC publishes the table for both builds, so an hg19 comparison and an
hg38 output are the same method rather than one plus a chain file. And the
build is reproducible by hash — the manifest records the SHA-256 of both the
gene list and the annotation table, and a rebuild is byte-identical.

The Ensembl path also had a defect worth recording, since it is easy to repeat:
the symbol lookup passed `expand=1`, which inlines every transcript and every
exon of every gene. `canonical_transcript` is returned without it. That flag
alone was what made the batch lookups fail.

## Padding: 15 bp, from the config

`--pad` defaults to `coverage_pad_bp` read out of `workflow/config.yaml`, not a
hardcoded 15, so the two cannot drift. A missing key is an error rather than a
silent fallback.

This differs from `fetch_cbioportal_panel_beds.py`, which banks its designs
unpadded and leaves padding to the study rule. That script handles real target
files, where an unpadded copy faithfully records a published artifact. There is
no faithful unpadded artifact here — the exon boundaries are already a
reconstruction — so nothing is preserved by withholding the pad. Output is
native to the requested build, so the pre-liftover ordering problem that made
`prad_p1000_coverage_panel` re-run the fetcher with `--pad` does not arise.

METABRIC's Methods describe a ±500 bp window around each gene. That describes
the assay's bait layout, not the region the atlas will call variants in. Using
it would make `brca_metabric`'s denominator ~30x more permissive at every exon
edge than every other panel study. The config value is used instead.

## Calibration: how wrong is this?

`MDSIWG152` is the only panel where the atlas holds both a gene list and the
real published target file (`iwg-pm-targets.bed`, banked by CMA-76). Rebuilding
it from its 152 symbols and diffing against the real file is the only available
measure of the method's error. `scripts/calibrate_gene_panel_bed.py` does this,
in hg19, against the gene-named tiles only — the panel's 1,425 rsID genotyping
tiles and CNV probes are not something any gene list could imply.

At the atlas's 15 bp pad:

| | bp |
|---|---|
| reconstruction | 534,537 |
| real design | 526,640 |
| shared | 495,596 |

- **Recall 94.1%** — the reconstruction covers 94.1% of the real design. What it
  misses makes the denominator too small, which **overstates** prevalence.
- **Precision 92.7%** — 7.3% of the reconstruction is region the assay never
  targeted. That makes the denominator too big, which **understates** prevalence,
  and admits variants from places the assay could not call.
- Total footprint lands within 1.5% of the real design, but that near-match is
  two errors partly cancelling, not agreement.

Median per-gene recall is 0.94; 69 of 152 genes clear 0.95.

### The error is concentrated, and predictable

92% of the over-claim comes from twelve genes, all the same case: IWG-PM covers
them with one small hotspot tile, and the reconstruction takes the entire
coding sequence.

| gene | reconstruction | real design | excess |
|---|---|---|---|
| ALK | 4,863 | 240 | 4,724 |
| KDM5D | 4,620 | 100 | 4,520 |
| EGFR | 3,633 | 254 | 3,422 |
| TERT | 3,399 | 302 | 3,383 |
| JAK3 | 3,375 | 120 | 3,260 |
| PIK3CA | 3,207 | 240 | 2,987 |

TERT is the worst case and fails in both directions at once: the panel targets
the promoter (302 bp), the reconstruction takes the coding exons (3,399 bp),
and the two share 16 bp. A coding-exon method cannot reach a promoter.

The misses are more diffuse — the top twelve are only 32% of the total — and
come from genes where one representative transcript is not enough:

- **GNAS** (recall 0.28) and **CUX1**: many isoforms, one transcript chosen.
- **CDKN2A** (0.55): two reading frames from alternative first exons; picking
  one transcript structurally loses the other.
- **six miRNAs** (`MIR142`, `MIR1267`, `MIR516A1`, `MIR516B2`, `MIR632`,
  `MIR891A`): non-coding, so there is no CDS to take. 1,402 bp, and unreachable
  by any version of this method.

### What this implies for the two studies

The gene classes that break the method are present in both target panels:

- `pan_origimed_2020_panel`: TERT, plus ABL1, ALK, BRAF, FGFR2, MYB, NTRK1, RET,
  ROS1 — and the assay is documented as targeting select introns of 39
  rearrangement genes, which no coding-exon reconstruction will produce. Also
  CDKN2A, GNAS, U2AF1.
- `METABRIC_173`: ALK, BRAF, CDKN2A, ROS1. No miRNAs and no TERT, so its
  reconstruction should be the cleaner of the two.

One caveat on transferring the 94% / 93% numbers: MDSIWG152 is a myeloid panel
carrying solid-tumour genes as hotspot-only tiles, which is what drives the
over-claim. Both target panels are described as full-gene designs, so their
over-claim is likely **smaller** than the calibration suggests. The under-claim
side — isoforms, promoters, targeted introns — should transfer roughly as
measured, and is worse for OrigiMed than for METABRIC.

## Output

Three panels, hg38, padded 15 bp, into `prepared/resources/panels/`:

| panel | genes | intervals | bp |
|---|---|---|---|
| `pan_origimed_2020_panel` | 449/450 | 6,912 | 1,448,895 |
| `METABRIC_173` | 173/173 | 4,132 | 891,119 |
| `MDSIWG152` | 146/152 | 2,480 | 535,305 |

`MDSIWG152` is built for calibration only and must never be wired in as a
coverage denominator — `mds_iwg_2022` has the real design. OrigiMed's one
unresolved gene is `PCA3`, a lncRNA with no coding sequence.

The BEDs are generated output and are not committed. The manifest at
`workflow/resources/gene_panel_sources.json` is, and is the drift lock:
regenerate to a scratch directory, diff it, and a changed `gene_list_sha256` or
`annotation_sha256` means an upstream source moved.

### Verification

Rebuilds are byte-identical. All three BEDs are sorted and disjoint. All three
cover BRAF V600E (chr7:140,753,336), TP53 R175H (chr17:7,675,088), KRAS G12D
(chr12:25,245,350), PIK3CA H1047R (chr3:179,234,297) and SF3B1 K700E
(chr2:197,402,110). Only `pan_origimed_2020_panel` covers AR
(chrX:67,723,701), which is the correct answer — AR is on OrigiMed's gene list
and on neither of the other two.

## Not wired into the workflow yet

Neither study is in `STUDY_SPEC`, so there is no rule chain to attach a
coverage rule to. This follows CMA-76 → CMA-82: bank the design and commit the
manifest now, and let the study's own `.smk` add its coverage rule when CMA-73
onboards it. The builder is already shaped for that — `--only`, `--pad`,
`--manifest` — so the rule is the same shape as `prad_p1000_coverage_panel`:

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

No liftover inputs, unlike the CMA-76 panels — this path is native hg38.

Whoever wires these in should read the calibration section first. The
denominators are approximations with known, named failure modes, not designs.
