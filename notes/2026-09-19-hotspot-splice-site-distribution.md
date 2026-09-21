# Cancer Hotspots splice-site distribution

Date: 2026-09-19  
Updated: 2026-09-20 — agreed rescue policy and FAM58A/CCNQ correction

Issue: [CMA-114](https://linear.app/vaske-genomics/issue/CMA-114/evaluate-presence-of-cancer-hotspot-mutations-egfr-eg-t790m)

## Finding

The splice hotspots in Cancer Hotspots v3 are concentrated at essential splice
sites: **206 of 214 distinct genomic positions (96.3%)** are donor +1/+2 or
acceptor −1/−2. These positions account for **1,161 of 1,176 reported observations
(98.7%)**. No listed position is deep intronic relative to the selected transcripts.

This analysis informs the splice-rescue policy; it does not establish that every
variant in a wider splice region should be rescued.

## Inputs and method

- Local `hotspots_v3.xls`, sheet `SNV_Variants`: all 86 rows with
  `Variant_Amino_Acid=sp`, across 36 genes. All are labeled `Hotspot_Version=v2`.
- Local `hotspots_v2.xls`, sheet `SNV-hotspots`: all 86 corresponding rows with
  `Variant_Amino_Acid` beginning `splice:`. The gene/codon sets match exactly.
- [OncoKB Cancer Gene List](https://www.oncokb.org/api/v1/utils/cancerGeneList.txt),
  retrieved for this investigation: selected `GRCh37 Isoform` ENST IDs, resolving
  gene aliases using the same file. GRCh37 is required because the v2 positions
  are hg19. The distribution below was evaluated in GRCh37; the subsequent
  GRCh38 implementation check and FAM58A mapping are described separately.
- [Ensembl GRCh37 REST lookup](https://grch37.rest.ensembl.org/documentation/info/lookup_post),
  queried with `expand=1` for the 36 selected transcripts. Every returned
  annotation identifies its assembly as GRCh37.

V3 gives a gene, codon, and `sp` label but no genomic positions or coding HGVS.
V2 supplies the corresponding `X<codon>_splice` label and a `Genomic_Position`
field containing chromosome-position/count pairs. Each pair was parsed directly;
its count was not paired with a separate codon-change list.

Each reported position was compared with internal exon boundaries on the selected
transcript, accounting for strand. The nearest boundary determined donor versus
acceptor and distance into the intron or exon. Coding bases were counted along
the transcript's coding exons to check whether the boundary's coding-position
anchor corresponds to the workbook's codon number.

The position counts sum to the `splice:<count>` value for every source row.
The 214 gene/hotspot-position records also represent 214 distinct genomic
positions, so there is no duplicated position in the distribution below.

## Distribution

Offsets are in transcript orientation. Donor +1/+2 are the first two intronic
bases; acceptor −1/−2 are the last two intronic bases before the downstream exon.

| Location | Distinct positions | Reported observations |
| --- | ---: | ---: |
| Donor +1 | 53 | 412 |
| Donor +2 | 44 | 118 |
| Acceptor −1 | 56 | 371 |
| Acceptor −2 | 53 | 260 |
| Donor +3 | 1 | 1 |
| First exonic base after acceptor | 6 | 13 |
| Penultimate exonic base before donor | 1 | 1 |
| **Total** | **214** | **1,176** |

“Reported observations” means the workbook's genomic-position counts. These
are not independently deduplicated patients, and they are not CMA frequencies.

The 86 hotspot entries break down as follows:

| Boundary types represented within an entry | Entries |
| --- | ---: |
| Both donor and acceptor | 37 |
| Acceptor only | 29 |
| Donor only | 20 |

A splice-hotspot label therefore does not necessarily identify one junction end.

## Positions outside the essential intronic bases

Coordinates below are 1-based GRCh37/hg19 positions.

| Hotspot | Position | Location | Observations |
| --- | --- | --- | ---: |
| TP53 X187 | chr17:7578289 | First exonic base after acceptor | 2 |
| TP53 X307 | chr17:7576926 | First exonic base after acceptor | 1 |
| TP53 X261 | chr17:7577496 | Donor +3 | 1 |
| EIF1AX X113 | chrX:20148725 | First exonic base after acceptor | 2 |
| CDKN2A X51 | chr9:21971207 | First exonic base after acceptor | 1 |
| STK11 X97 | chr19:1207201 | Penultimate exonic base before donor | 1 |
| RECQL4 X766 | chr8:145738768 | First exonic base after acceptor | 6 |
| FBXW7 X195 | chr4:153268223 | First exonic base after acceptor | 1 |

This is a distribution of reported positions. The aggregated source fields do
not establish the full nucleotide alleles or spans of individual observations;
the table alone cannot determine why each exceptional observation was classified
as splice-altering.

## Transcript discrepancy: RBM10 X91

For 85 of the 86 entries, all position-associated boundary anchors agree with
the listed codon. The exception is **RBM10 X91**: its positions correspond to
codon **168** on OncoKB's selected GRCh37 transcript, `ENST00000377604`.

| Position | Boundary | Observations |
| --- | --- | ---: |
| chrX:47034417 | Acceptor −1 | 2 |
| chrX:47034416 | Acceptor −2 | 2 |
| chrX:47032597 | Donor +1 | 1 |

All three are essential splice positions despite the numbering discrepancy.
The follow-up below explains the discrepancy through alternative transcripts.
Current transcript selection must not be assumed to reproduce every historical
hotspot codon label without checking.

### Follow-up: alternative transcripts explain X91

On 2026-09-19, the GRCh37 Ensembl gene model for `ENSG00000182872` was retrieved
with expanded transcript/exon annotations. Two alternative coding transcripts
place all three source positions at the splice junction labeled X91:

| Transcript | GRCh37 version | Protein length | Donor coding anchor | Acceptor coding anchor | Splice label |
| --- | ---: | ---: | --- | --- | --- |
| ENST00000377604 (OncoKB-selected) | 3 | 930 aa | c.502 | c.503 | X168 |
| ENST00000345781 | 6 | 853 aa | c.271 | c.272 | X91 |
| ENST00000329236 | 7 | 852 aa | c.271 | c.272 | X91 |

For the longer transcript, the listed positions are c.502+1 (chrX:47032597),
c.503−2 (chrX:47034416), and c.503−1 (chrX:47034417). For both shorter
transcripts, those same positions are c.271+1, c.272−2, and c.272−1.

The longer transcript includes the coding exon at **chrX:47030427–47030657**
(1-based inclusive), whereas both shorter transcripts omit it. Its 231 coding
bases explain the **77-codon shift: 168 − 77 = 91**. All three transcripts have
the same coding start at chrX:47006881; the discrepancy is not a different
translation-start assumption. The further one-residue length difference between
the two shorter proteins does not affect this junction.

This is consistent with the experimentally described RBM10 isoforms that include
or exclude exon 4; see [Loiselle et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4336493/).
The transcript-specific coordinate comparison above comes from Ensembl's GRCh37
models, not from inferring exon boundaries from protein lengths.

**Interpretation:** the workbook's X91 label and genomic positions are mutually
consistent on alternative RBM10 transcripts. This does not establish which of
those transcripts the authors actually used, and it is not evidence that the
authors made a numbering error. A useful question for the resource maintainers
would be to clarify or supply the transcript accession/version associated with
the hotspot label. For CMA, substituting current OncoKB transcript numbering for
historical hotspot numbering without reconciling the source site would miss this
otherwise valid hotspot.

### Cross-check: RBM10 R153

The v2 SNV sheet also lists R153* (7 observations) and R153G (1 observation).
Both rows carry the same aggregate position, **chrX:47038526**, with total count
8, and codon changes `CGA>TGA` and `CGA>GGA`. These duplicated position counts
must not be summed across the two substitution rows.

That genomic base is the first base of codon 230 (`c.688`) on
`ENST00000377604.3`, and the first base of codon 153 (`c.457`) on both
`ENST00000345781.6` and `ENST00000329236.7`. Thus R153 independently supports
the same 77-residue shift identified for X91. Both hotspot sites consistently
use numbering compatible with the exon-4-skipping transcripts. Neither site
distinguishes the 853-aa transcript from the 852-aa transcript, since their
coding exon structures through these positions are identical.

## Agreed CMA rescue policy (2026-09-20)

Rescue applies to mutations excluded by the final population-frequency germline
filter. Panel-of-normals exclusions and upstream REBC artifact filtering are not
rescued by this policy.

- **Coding hotspots:** rescue any mutation overlapping the listed codon or
  indel interval, without requiring the workbook's alternate amino acid.
- **Splice hotspots:** protect donor +1/+2 and acceptor −1/−2 at the junction
  ends represented in the source entry, plus the eight exceptional positions
  listed above. This includes the listed TP53 donor +3 and seven exonic bases;
  it does not extend every splice hotspot to donor +3 or a wider region.
- **Spanning variants:** a deletion overlapping a protected position qualifies.
  An insertion qualifies only when both flanking bases are within the protected
  coding interval or splice targets.

Matching uses OpenCRAVAT's coding HGVS on the selected transcript to determine
which positions a mutation overlaps. It does not require a particular alternate
protein change or a splice consequence label. Unambiguous OncoKB gene aliases
are resolved, including FAM58A to CCNQ.

Two specific corrections reconcile the source labels with the annotations:

| Gene | Source hotspot | Implemented matching rule |
| --- | --- | --- |
| RBM10 | X91 and R153 | Select ENST00000345781, the shorter transcript that explains both labels. For X91, protect c.271+1/+2 and c.272−2/−1. |
| FAM58A / CCNQ | X141 | Keep selected transcript ENST00000576892 and match c.429+1/+2, the donor corresponding to the source c.423+1/+2. Preserve X141 as the source label. |

RBM10 changes the selected transcript; FAM58A changes the coding coordinates
used to match one splice junction. These are distinct corrections. The audit
records the RBM10 transcript override and the FAM58A source and corrected
coordinates. Missing or unusable OpenCRAVAT annotations remain reported as
assessment limitations rather than presumed matches.

## Detailed results

### Implementation check against GRCh38

The coding splice anchors were subsequently checked against Ensembl's GRCh38
models for all 36 selected transcripts, using ENST00000345781 for RBM10.
All essential anchors agree except the FAM58A (current symbol CCNQ) donor at
c.423 for X141: it is not an exon boundary on the OncoKB-selected GRCh38
transcript ENST00000576892. This is a separate assembly/transcript-selection
check from the GRCh37 distribution above. The correction agreed on 2026-09-20
below enables rescue at the corresponding donor; FAM58A is no longer disabled.

The agreed splice policy includes the essential bases at source-associated
junction ends and the eight explicitly listed exceptional positions. Coding
hotspots use codon/indel-interval overlap without requiring alternate identity.

The accompanying [position-level TSV](2026-09-19-hotspot-splice-site-distribution.tsv)
contains all 214 positions, source counts, selected transcripts, boundary
classifications, coding anchors, and codon-agreement checks. In that TSV,
`offset` is positive into the intron, zero at the adjacent exonic boundary base,
and negative farther into the exon; `kind` distinguishes donor from acceptor.

### 2026-09-20: FAM58A/CCNQ donor correction

The source FAM58A X141 donor at GRCh37 chrX:152860004 maps to GRCh38
chrX:153594546. It follows c.423 on ENST00000406277.2 and c.429 on
ENST00000576892.8. These are the same genomic junction with different coding
numbering. OncoKB lists the former stable ENST ID for GRCh37 and the latter
for GRCh38; it does not specify their version suffixes.

OncoKB also lists NM_152274.4 for both builds. That RefSeq record starts its
CDS at transcript base 105 and ends the relevant exon at base 533, giving
429 coding bases and codon 143. Thus X141 versus X143 is a transcript-model
difference, not simply a genome-build distinction.

The agreed correction preserves the workbook label X141 but matches coding
HGVS c.429+1/+2 on the selected CCNQ transcript. The audit retains the source
c.423+1/+2 targets and the reason for the correction. Donor +3 is not included;
a deletion spanning either protected base qualifies under the existing policy.
RBM10 remains the only transcript-ID override.

Sources: [OncoKB gene list](https://www.oncokb.org/api/v1/utils/cancerGeneList.txt),
[RefSeq NM_152274.4](https://www.ncbi.nlm.nih.gov/nuccore/NM_152274.4),
and Ensembl GRCh37/GRCh38 transcript models and assembly mapping.


Validation of the correction: all 23 hotspot tests passed. The FAM58A test
checks matching at c.429+1 and c.429+2 and a spanning deletion, exclusion of
c.423+1 and c.429+3, retention of the X141 source label, and recording of the
coordinate correction. This verifies local matching behavior; rescue counts
and hotspot frequencies still require running the updated pipeline on the atlas.


### 2026-09-20: QC summary by hotspot site

The HTML report now counts generalized hotspot sites (coding codons, indel
intervals, or protected splice positions associated with a splice-codon label),
not each workbook protein change or each overlapping nucleotide variant.
A sheet-by-outcome table counts each site once: rescued takes precedence over
retained without rescue, followed by PoN excluded, then not found. Unresolved
site definitions or unavailable filter outcomes are unassessed. Sites shared
between sheets appear in a combined sheet row to avoid double counting.

The germline filter records actual outcomes for matching nucleotide variants.
Gene-wide missing-transcript counts do not establish that a hotspot site was
missed and no longer cause that site to fail QC. Detailed site and variant
records are linked TSV supplements rather than exhaustive HTML tables.
The scatter uses pre-filter carrier counts for all plotted variants, including
PoN exclusions, with independent axes and colors for actual filter outcomes.
