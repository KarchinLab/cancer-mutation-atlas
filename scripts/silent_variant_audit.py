#!/usr/bin/env python3
"""Detect call sets that filter out silent (synonymous) variants -- CMA-43.

A diagnostic tool, not a production filter.  MSK-IMPACT was reported to skip
silent variants that do not change the protein.  If a
call set drops silent variants, prevalence for a silent variant is understated and
its coverage denominator must later exclude that study's samples (the downstream
CMA-43 fix -- NOT done here; this script only produces the per-panel verdict + flag
list that drives it).

The signal
----------
For coding SNVs, an unfiltered call set carries a substantial, predictable
synonymous ("Silent") share -- empirically ~20-30% even under driver selection.
A call set that drops silent variants shows that share at or near 0%.  So the
diagnostic reduces to: per call set, what fraction of its distinct coding SNVs
are synonymous?

Unit of analysis is the *panel*, not the study: silent-filtering is a reporting
policy of a sequencing center/panel, so GENIE is split by SEQ_ASSAY_ID (from
data_clinical_sample.txt), isolating MSK-IMPACT (341/410/468) from other centers.

Two phases
----------
Phase A -- study-native classification (no OpenCravat).  MAF-based studies carry
    Variant_Classification; cross-tabulate it x panel.  Silent <=>
    Variant_Classification == "Silent"; denominator = SNV-capable coding classes
    (CODING_SNV_CLASSES).  Panels whose MAF lacks the column are NEEDS_ANNOTATION.

Phase B -- uniform OpenCravat re-annotation + panel-matched baseline + test.
    Re-derive coding consequence for every distinct SNV via OC's base gene-mapper
    (the sqlite `variant` table's base__so / base__coding columns), so VCF studies
    (REBC) and any NEEDS_ANNOTATION panel are measured the same way and each
    submitter's own classification is independently cross-checked.  A known-
    unfiltered reference (TCGA; --baseline-study) supplies the expected synonymous
    fraction p0, and a one-sided binomial test finalizes each verdict.

Usage
-----
    # Phase A only -- GENIE per-panel audit from MAF + clinical sample sheet
    uv run python scripts/silent_variant_audit.py \
        --genie-maf      <base>/data/AACR_genie/v20/data_mutations_extended.txt \
        --genie-clinical <base>/data/AACR_genie/v20/data_clinical_sample.txt \
        --out silent_audit.tsv --flags silent_filtered_panels.tsv \
        --json silent_variant_stats.json          # standardized QC artifact

    # Phase B -- hg38 studies (TCGA + REBC) with OpenCravat + a TCGA baseline.
    # TCGA MAFs are one-per-case; pass them all (distinct-variant dedup handles
    # aliquot overlap).  Provide --oc-bin to run OC, or --oc-sqlite to reuse a run.
    uv run python scripts/silent_variant_audit.py \
        --maf <base>/data/TCGA/*/*.maf.gz --study TCGA \
        --vcf-list rebc_vcfs.txt --vcf-study REBC \
        --oc-bin <base>/OC/oc/bin/oc --oc-run-dir oc_run --oc-genome hg38 \
        --baseline-study TCGA \
        --out silent_audit.tsv --flags silent_filtered_panels.tsv

IMPORTANT -- coordinate genome.  GENIE is hg19 (lifted to hg38 later in the
workflow); TCGA and REBC are hg38 native.  `oc run -l` takes a single genome, so
do NOT mix GENIE with TCGA/REBC in one OC run.  GENIE carries Variant_Classification
already, so run it Phase-A (native, no OC, no coordinates) -- that is the direct
answer to the MSK-IMPACT question.  Use OC only for REBC (no consequence column)
with TCGA as the hg38 baseline.  To also put GENIE on the OC footing, run it alone
with --oc-genome hg19.

Without --oc-bin/--oc-sqlite the OC-input TSV is still written (--oc-input-out or a
default next to --out) so OC can be run out-of-band and fed back via --oc-sqlite.
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import math
import os
import subprocess
import sys
from collections import defaultdict

# --- MAF Variant_Classification buckets (Phase A) --------------------------
# "Silent" is the MAF synonymous class.  The coding-SNV denominator is the set
# of SNV-capable classes that alter (or could alter) the coding sequence; a
# call set that retains silent calls populates all of them.  Splice_Site is
# tracked separately (coding-adjacent but not a codon-level silent/non-silent
# call, so it is not part of the ratio).
SILENT_CLASSES = {"Silent"}
CODING_SNV_CLASSES = {
    "Silent",
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Nonstop_Mutation",
    "Translation_Start_Site",
}
SPLICE_CLASSES = {"Splice_Site", "Splice_Region"}

# --- OpenCravat base-mapper SO codes (Phase B) -----------------------------
# The sqlite `variant` table stores base__so as OC's short code (not the long
# sequence-ontology term) and base__coding as "Y"/"N".  Codes transcribed from
# cravat/vcfanno.py.  The protein-neutral SNV consequences are the silent set;
# the coding denominator is taken from base__coding == "Y" restricted to SNVs.
OC_SILENT_SO = {
    "SYN",  # synonymous_variant  (the classic "Silent")
    "STR",  # stop_retained_variant
    "MRT",  # start_retained_variant
}
OC_CODING_YES = "Y"

# --- MAF column names (GENIE data_mutations_extended.txt / GDC MAF) ---------
COL_CHROM = "Chromosome"
COL_POS = "Start_Position"
COL_REF = "Reference_Allele"
COL_ALT = "Tumor_Seq_Allele2"
COL_SAMPLE = "Tumor_Sample_Barcode"
COL_VCLASS = "Variant_Classification"

VariantKey = tuple  # (chrom, pos, ref, alt)


def _open(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def is_snv(ref: str, alt: str) -> bool:
    """True for a single-base substitution.  GENIE encodes indels with '-'."""
    return (
        len(ref) == 1
        and len(alt) == 1
        and ref in "ACGT"
        and alt in "ACGT"
        and ref != alt
    )


def norm_chrom(chrom: str) -> str:
    return chrom if chrom.startswith("chr") else f"chr{chrom}"


# ---------------------------------------------------------------------------
# Per-panel accumulation
# ---------------------------------------------------------------------------

class PanelCounts:
    """Distinct-variant tallies for one panel.

    Variants are counted once per (contig, pos, ref, alt) site -- a driver
    reported by many samples is a single data point about the panel's reporting
    policy, so recurrent sites do not dominate the ratio.  For SNVs we retain the
    native Variant_Classification (Phase A + OC concordance in Phase B); non-SNVs
    are counted but excluded from the silent ratio.
    """

    __slots__ = ("indel_keys", "snv_class")

    def __init__(self) -> None:
        # SNV key -> native MAF Variant_Classification ("" when unknown, e.g. VCF)
        self.snv_class: dict[VariantKey, str] = {}
        self.indel_keys: set[VariantKey] = set()

    def add(self, chrom: str, pos: int, ref: str, alt: str, vclass: str) -> None:
        key = (chrom, pos, ref, alt)
        if is_snv(ref, alt):
            # Keep the first non-empty class seen for this site.
            if key not in self.snv_class or (vclass and not self.snv_class[key]):
                self.snv_class[key] = vclass
        else:
            self.indel_keys.add(key)

    # --- Phase A (native) tallies -----------------------------------------
    @property
    def n_variants(self) -> int:
        return len(self.snv_class) + len(self.indel_keys)

    @property
    def n_indel(self) -> int:
        return len(self.indel_keys)

    def native_counts(self) -> tuple[int, int, int]:
        """(n_coding_snv, n_silent, n_splice_snv) from native classification."""
        coding = silent = splice = 0
        for vclass in self.snv_class.values():
            if vclass in CODING_SNV_CLASSES:
                coding += 1
                if vclass in SILENT_CLASSES:
                    silent += 1
            elif vclass in SPLICE_CLASSES:
                splice += 1
        return coding, silent, splice

    # --- Phase B (OpenCravat) tallies -------------------------------------
    def oc_counts(
        self, oc: dict[VariantKey, tuple[str, str]]
    ) -> tuple[int, int, int]:
        """(n_coding_snv, n_silent, n_unannotated) from OC base-mapper output.

        ``oc`` maps variant key -> (base__so, base__coding).  Keys absent from OC
        (unmapped / OC error) are counted as unannotated and left out of the
        coding denominator.
        """
        coding = silent = unann = 0
        for key in self.snv_class:
            hit = oc.get(key)
            if hit is None:
                unann += 1
                continue
            so, cflag = hit
            if cflag == OC_CODING_YES:
                coding += 1
                if so in OC_SILENT_SO:
                    silent += 1
        return coding, silent, unann

    def concordance(
        self, oc: dict[VariantKey, tuple[str, str]]
    ) -> tuple[int, int]:
        """(agreements, comparable) of native-Silent vs OC-silent on coding SNVs.

        Comparable = SNVs that are coding by either source and carry a native
        class.  Validates the OC classifier against the study's own label column.
        """
        agree = comparable = 0
        for key, vclass in self.snv_class.items():
            if not vclass:
                continue
            hit = oc.get(key)
            if hit is None:
                continue
            so, cflag = hit
            native_coding = vclass in CODING_SNV_CLASSES
            if not (native_coding or cflag == OC_CODING_YES):
                continue
            comparable += 1
            if (vclass in SILENT_CLASSES) == (so in OC_SILENT_SO):
                agree += 1
        return agree, comparable


# ---------------------------------------------------------------------------
# Input readers
# ---------------------------------------------------------------------------

def load_sample_panel(clinical_path: str) -> dict[str, str]:
    """Map SAMPLE_ID -> SEQ_ASSAY_ID from a GENIE data_clinical_sample.txt.

    The clinical file carries leading ``#`` comment lines before the header row.
    """
    with open(clinical_path, newline="") as fh:
        rows = (ln for ln in fh if not ln.startswith("#"))
        reader = csv.DictReader(rows, delimiter="\t")
        return {
            r["SAMPLE_ID"]: (r.get("SEQ_ASSAY_ID") or "__no_panel__")
            for r in reader
        }


def tabulate_maf(
    maf_paths: list[str],
    sample_panel: dict[str, str] | None,
    default_panel: str,
) -> tuple[dict[str, PanelCounts], bool]:
    """Stream one or more MAFs, accumulating per-panel distinct-variant counts.

    Multiple paths are pooled (TCGA stores one masked MAF per case under
    ``data/TCGA/<file_id>/<file_name>``; pass them all -- distinct-variant dedup
    makes aliquot overlap harmless).  ``sample_panel`` maps Tumor_Sample_Barcode
    -> panel; when None every row is assigned ``default_panel`` (single-panel
    studies such as TCGA).  Returns the per-panel counts and whether any MAF
    carried a Variant_Classification column.
    """
    panels: dict[str, PanelCounts] = defaultdict(PanelCounts)
    has_vclass = False
    for maf_path in maf_paths:
        with _open(maf_path) as fh:
            rows = (ln for ln in fh if not ln.startswith("#"))
            reader = csv.DictReader(rows, delimiter="\t")
            file_has_vclass = (reader.fieldnames is not None
                               and COL_VCLASS in reader.fieldnames)
            has_vclass = has_vclass or file_has_vclass
            for row in reader:
                try:
                    chrom = norm_chrom(row[COL_CHROM])
                    pos = int(row[COL_POS])
                    ref = row[COL_REF]
                    alt = row[COL_ALT]
                except (KeyError, ValueError):
                    continue
                sample = row.get(COL_SAMPLE, "")
                if sample_panel is not None:
                    panel = sample_panel.get(sample, "__unmapped_sample__")
                else:
                    panel = default_panel
                vclass = row.get(COL_VCLASS, "") if file_has_vclass else ""
                panels[panel].add(chrom, pos, ref, alt, vclass)
    return dict(panels), has_vclass


def tabulate_vcfs(vcf_paths: list[str], study: str) -> dict[str, PanelCounts]:
    """Accumulate distinct PASS variants from a set of VCFs into one panel.

    Light reader for consequence-free callers (REBC Mutect2): a study that emits
    raw calls cannot be filtering on protein consequence, so it is expected to
    RETAIN silent variants.  Multi-allelic ALTs are split; FILTER must be PASS/.
    """
    counts = PanelCounts()
    for path in vcf_paths:
        with _open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 7:
                    continue
                filt = f[6]
                if filt not in ("PASS", "."):
                    continue
                try:
                    chrom = norm_chrom(f[0])
                    pos = int(f[1])
                    ref = f[3]
                except (IndexError, ValueError):
                    continue
                for alt in f[4].split(","):
                    if alt in (".", ""):
                        continue
                    counts.add(chrom, pos, ref, alt, "")
    return {study: counts}


# ---------------------------------------------------------------------------
# OpenCravat (Phase B)
# ---------------------------------------------------------------------------

def write_oc_input(keys: set[VariantKey], path: str) -> None:
    """Write the OC input TSV (no header): chrom, pos, +, ref, alt."""
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        for chrom, pos, ref, alt in sorted(keys):
            w.writerow([chrom, pos, "+", ref, alt])


def run_oc(oc_bin: str, oc_input: str, run_dir: str, genome: str = "hg38") -> str:
    """Run ``oc run`` (base mapper only) and return the produced sqlite path."""
    os.makedirs(run_dir, exist_ok=True)
    cmd = [oc_bin, "run", oc_input, "-l", genome, "-d", run_dir, "-t", "text"]
    sys.stderr.write("running: " + " ".join(cmd) + "\n")
    subprocess.run(cmd, check=True)
    sqlite = os.path.join(run_dir, os.path.basename(oc_input) + ".sqlite")
    if not os.path.exists(sqlite):
        hits = glob.glob(os.path.join(run_dir, "*.sqlite"))
        if not hits:
            raise FileNotFoundError(f"no sqlite produced in {run_dir}")
        sqlite = hits[0]
    return sqlite


def parse_oc_so(oc_sqlite_path: str) -> dict[VariantKey, tuple[str, str]]:
    """Read base__so / base__coding per variant from an OC sqlite.

    Keyed on the original_input__ coordinate columns so indel/anchor handling
    matches the atlas VCF representation (mirrors germline.parse_oc_output).
    """
    import contextlib
    import sqlite3

    result: dict[VariantKey, tuple[str, str]] = {}
    with contextlib.closing(sqlite3.connect(oc_sqlite_path)) as conn:
        conn.row_factory = sqlite3.Row
        cols = {r[1] for r in conn.execute("PRAGMA table_info(variant)")}
        need = {"original_input__chrom", "original_input__pos",
                "original_input__ref_base", "original_input__alt_base",
                "base__so", "base__coding"}
        missing = need - cols
        if missing:
            raise KeyError(f"OC variant table missing columns: {sorted(missing)}")
        query = (
            'SELECT original_input__chrom AS chrom, original_input__pos AS pos, '
            'original_input__ref_base AS ref, original_input__alt_base AS alt, '
            'base__so AS so, base__coding AS coding FROM variant'
        )
        for row in conn.execute(query):
            try:
                key = (norm_chrom(row["chrom"] or ""), int(row["pos"]),
                       row["ref"] or "", row["alt"] or "")
            except (TypeError, ValueError):
                continue
            result[key] = (row["so"] or "", row["coding"] or "")
    return result


# ---------------------------------------------------------------------------
# Statistics (Phase B)
# ---------------------------------------------------------------------------

def _log_binom_pmf(k: int, n: int, p: float) -> float:
    if p <= 0.0:
        return 0.0 if k == 0 else -math.inf
    if p >= 1.0:
        return 0.0 if k == n else -math.inf
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
            + k * math.log(p) + (n - k) * math.log1p(-p))


def binom_cdf_lower(k: int, n: int, p: float) -> float:
    """P(X <= k) for X ~ Binomial(n, p), summed in log space.

    Used only for the depleted (observed < expected) tail, where k is small, so
    the k+1-term sum is cheap and numerically stable.
    """
    if n <= 0:
        return 1.0
    k = max(0, min(k, n))
    terms = [_log_binom_pmf(i, n, p) for i in range(k + 1)]
    m = max(terms)
    if m == -math.inf:
        return 0.0
    return min(1.0, math.exp(m) * sum(math.exp(t - m) for t in terms))


# ---------------------------------------------------------------------------
# Verdicts
# ---------------------------------------------------------------------------

def verdict_native(
    c: PanelCounts, has_vclass: bool, min_coding_snv: int, filter_frac: float
) -> str:
    """First-pass Phase-A verdict from native classification."""
    if not has_vclass:
        return "NEEDS_ANNOTATION"
    coding, silent, _ = c.native_counts()
    if coding < min_coding_snv:
        return "INSUFFICIENT_DATA"
    return "FILTERS_SILENT" if silent / coding <= filter_frac else "RETAINS_SILENT"


def verdict_oc(
    coding: int, silent: int, p0: float,
    min_coding_snv: int, filter_frac: float, alpha: float,
) -> tuple[str, float]:
    """Phase-B verdict + one-sided binomial p-value against baseline p0.

    FILTERS_SILENT requires the silent share to be both absolutely tiny (<=
    filter_frac) and significantly below the panel-matched expectation p0.
    """
    if coding < min_coding_snv:
        return "INSUFFICIENT_DATA", float("nan")
    frac = silent / coding
    if frac >= p0:
        return "RETAINS_SILENT", 1.0
    pval = binom_cdf_lower(silent, coding, p0)
    if frac <= filter_frac and pval < alpha:
        return "FILTERS_SILENT", pval
    return "RETAINS_SILENT", pval


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def _read_vcf_list(list_path: str) -> list[str]:
    base = os.path.dirname(os.path.abspath(list_path))
    out = []
    with open(list_path) as fh:
        for line in fh:
            p = line.strip()
            if not p or p.startswith("#"):
                continue
            out.append(p if os.path.isabs(p) else os.path.join(base, p))
    missing = [p for p in out if not os.path.exists(p)]
    if missing:
        sys.stderr.write(f"WARN {len(missing)} VCF paths not found "
                         f"(first: {missing[0]})\n")
    return [p for p in out if os.path.exists(p)]


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    # Inputs
    ap.add_argument("--genie-maf", help="GENIE data_mutations_extended.txt")
    ap.add_argument("--genie-clinical",
                    help="GENIE data_clinical_sample.txt (SAMPLE_ID -> SEQ_ASSAY_ID)")
    ap.add_argument("--maf", nargs="+", help="one or more single-panel MAFs pooled "
                    "under --study (e.g. TCGA data/TCGA/*/*.maf.gz)")
    ap.add_argument("--study", default="STUDY", help="study label for --maf rows")
    ap.add_argument("--vcf-list", help="file of VCF paths (one per line) for a "
                    "consequence-free study (e.g. REBC)")
    ap.add_argument("--vcf-study", default="REBC", help="study label for --vcf-list")
    # Phase B / OpenCravat
    ap.add_argument("--oc-bin", help="path to the `oc` binary; triggers Phase B")
    ap.add_argument("--oc-run-dir", default="oc_run", help="dir for the OC run")
    ap.add_argument("--oc-genome", default="hg38",
                    help="liftover genome for `oc run -l` (hg38 for TCGA/REBC; "
                    "hg19 for a GENIE-only run -- do NOT mix genomes in one run)")
    ap.add_argument("--oc-sqlite", help="reuse an existing OC sqlite (skip running)")
    ap.add_argument("--oc-input-out", help="where to write the OC input TSV "
                    "(default: alongside --out)")
    ap.add_argument("--baseline-study", help="study/panel name whose OC silent "
                    "fraction is the expected p0 (e.g. TCGA)")
    ap.add_argument("--baseline-frac", type=float, default=0.22,
                    help="fallback p0 when --baseline-study is absent (default 0.22)")
    ap.add_argument("--alpha", type=float, default=1e-6,
                    help="binomial significance threshold for FILTERS_SILENT")
    # Thresholds / output
    ap.add_argument("--min-coding-snv", type=int, default=20)
    ap.add_argument("--filter-frac", type=float, default=0.02,
                    help="silent share at/below this floor is a FILTERS candidate")
    ap.add_argument("--out", default="silent_audit.tsv")
    ap.add_argument("--flags", help="write FILTERS_SILENT panels to this TSV")
    ap.add_argument("--json", help="write the standardized QC JSON "
                    "(silent_variant_stats.json) to this path")
    a = ap.parse_args()

    if not (a.genie_maf or a.maf or a.vcf_list):
        ap.error("provide at least one of --genie-maf, --maf, --vcf-list")

    phase_b = bool(a.oc_bin or a.oc_sqlite)

    # --- gather per-study panels -----------------------------------------
    tables: dict[str, dict[str, PanelCounts]] = {}
    has_vclass: dict[str, bool] = {}

    if a.genie_maf:
        sample_panel = None
        if a.genie_clinical:
            sample_panel = load_sample_panel(a.genie_clinical)
            sys.stderr.write(f"GENIE clinical: {len(sample_panel)} samples, "
                             f"{len(set(sample_panel.values()))} panels\n")
        else:
            sys.stderr.write("WARN --genie-maf without --genie-clinical: rows "
                             "pooled into one panel\n")
        panels, hv = tabulate_maf([a.genie_maf], sample_panel, "AACR_genie")
        tables["AACR_genie"] = panels
        has_vclass["AACR_genie"] = hv

    if a.maf:
        panels, hv = tabulate_maf(a.maf, None, a.study)
        tables[a.study] = panels
        has_vclass[a.study] = hv

    if a.vcf_list:
        vcfs = _read_vcf_list(a.vcf_list)
        sys.stderr.write(f"VCF study {a.vcf_study}: {len(vcfs)} VCFs\n")
        tables[a.vcf_study] = tabulate_vcfs(vcfs, a.vcf_study)
        has_vclass[a.vcf_study] = False

    # --- Phase B: OpenCravat annotation ----------------------------------
    oc: dict[VariantKey, tuple[str, str]] = {}
    if phase_b or a.oc_input_out:
        all_keys: set[VariantKey] = set()
        for panels in tables.values():
            for c in panels.values():
                all_keys.update(c.snv_class)
        oc_input = a.oc_input_out or (os.path.splitext(a.out)[0] + ".oc_input.tsv")
        write_oc_input(all_keys, oc_input)
        sys.stderr.write(f"wrote OC input: {oc_input} ({len(all_keys)} distinct SNVs)\n")
        sqlite = a.oc_sqlite
        if a.oc_bin and not sqlite:
            sqlite = run_oc(a.oc_bin, oc_input, a.oc_run_dir, a.oc_genome)
        if sqlite:
            oc = parse_oc_so(sqlite)
            sys.stderr.write(f"parsed OC: {len(oc)} annotated variants from {sqlite}\n")
        elif phase_b:
            sys.stderr.write("WARN Phase B requested but no sqlite available\n")

    # --- baseline p0 ------------------------------------------------------
    p0 = a.baseline_frac
    if phase_b and oc and a.baseline_study:
        b_panels = tables.get(a.baseline_study)
        if b_panels:
            bc = bs = 0
            for c in b_panels.values():
                cc, ss, _ = c.oc_counts(oc)
                bc += cc
                bs += ss
            if bc:
                p0 = bs / bc
                sys.stderr.write(f"baseline p0 from {a.baseline_study}: "
                                 f"{bs}/{bc} = {p0:.4f}\n")
            else:
                sys.stderr.write(f"WARN baseline {a.baseline_study} has no coding "
                                 f"SNVs; using --baseline-frac {p0}\n")
        else:
            sys.stderr.write(f"WARN baseline study {a.baseline_study} not found; "
                             f"using --baseline-frac {p0}\n")

    # --- assemble one typed record per call set --------------------------
    # ``records`` is the single source of truth; the TSV, flags, stderr and the
    # standardized JSON are all derived from it.  Numeric fields are None (not "")
    # when undefined, so the JSON carries proper nulls.
    records: list[dict] = []
    for study, panels in tables.items():
        hv = has_vclass[study]
        for panel, c in sorted(panels.items()):
            n_splice = 0
            concord = None
            if phase_b and oc:
                coding, silent, _unann = c.oc_counts(oc)
                source = "opencravat"
                exp = p0
                v, pval = verdict_oc(coding, silent, p0, a.min_coding_snv,
                                     a.filter_frac, a.alpha)
                binom_p = None if pval != pval else pval  # noqa: PLR0124 - nan -> None
                agree, comparable = c.concordance(oc)
                if comparable:
                    concord = {"agree": agree, "comparable": comparable}
            else:
                coding, silent, n_splice = c.native_counts()
                source = "native" if hv else "none"
                exp = None
                binom_p = None
                v = verdict_native(c, hv, a.min_coding_snv, a.filter_frac)
            records.append({
                "study": study, "panel": panel,
                "n_variants": c.n_variants, "n_indel": c.n_indel,
                "n_coding_snv": coding, "n_silent": silent,
                "silent_fraction": (silent / coding if coding else None),
                "n_splice_snv": n_splice, "source": source,
                "expected_fraction": exp, "binom_p": binom_p,
                "oc_concordance": concord, "verdict": v,
            })

    write_outputs(records, a, phase_b, oc, p0)


def _num(x, digits=6):
    """Round floats for stable JSON; pass ints/None through."""
    return round(x, digits) if isinstance(x, float) else x


def write_outputs(records, a, phase_b, oc, p0) -> None:
    """Write the audit TSV, the flags TSV, the standardized JSON, and a summary."""
    def cell(x):  # TSV cell: floats -> 4dp, None -> ""
        if x is None:
            return ""
        return f"{x:.4g}" if isinstance(x, float) else x

    cols = ["study", "panel", "n_variants", "n_indel", "n_coding_snv", "n_silent",
            "silent_fraction", "n_splice_snv", "source", "expected_fraction",
            "binom_p", "oc_concordance", "verdict"]
    with open(a.out, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in records:
            conc = (f"{r['oc_concordance']['agree']}/{r['oc_concordance']['comparable']}"
                    if r["oc_concordance"] else "")
            w.writerow([r["study"], r["panel"], r["n_variants"], r["n_indel"],
                        r["n_coding_snv"], r["n_silent"], cell(r["silent_fraction"]),
                        r["n_splice_snv"], r["source"], cell(r["expected_fraction"]),
                        cell(r["binom_p"]), conc, r["verdict"]])

    filters_silent = [{"study": r["study"], "panel": r["panel"]}
                      for r in records if r["verdict"] == "FILTERS_SILENT"]

    if a.flags:
        with open(a.flags, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["study", "panel", "silent_fraction", "n_coding_snv",
                        "expected_fraction", "binom_p"])
            for r in records:
                if r["verdict"] == "FILTERS_SILENT":
                    w.writerow([r["study"], r["panel"], cell(r["silent_fraction"]),
                                r["n_coding_snv"], cell(r["expected_fraction"]),
                                cell(r["binom_p"])])

    # --- standardized QC JSON --------------------------------------------
    if a.json:
        classifier = "opencravat" if (phase_b and oc) else "native"
        by_verdict: dict[str, int] = defaultdict(int)
        for r in records:
            by_verdict[r["verdict"]] += 1
        params = {"min_coding_snv": a.min_coding_snv, "filter_frac": a.filter_frac,
                  "alpha": a.alpha}
        baseline = None
        if classifier == "opencravat":
            params["oc_genome"] = a.oc_genome
            src = ("opencravat" if (a.baseline_study and oc)
                   else "literature_default")
            baseline = {"study": a.baseline_study, "source": src,
                        "expected_silent_fraction": _num(p0)}
        doc = {
            "schema_version": 1,
            "check": "silent_variant_filtering",
            "generated_by": "scripts/silent_variant_audit.py",
            "classifier": classifier,
            "parameters": params,
            "baseline": baseline,
            "call_sets": [
                {**r,
                 "silent_fraction": _num(r["silent_fraction"]),
                 "expected_fraction": _num(r["expected_fraction"]),
                 # p-values kept lossless: rounding to decimals would flatten a
                 # tiny FILTERS_SILENT p (e.g. 3e-07) to 0.0.
                 "binom_p": r["binom_p"]}
                for r in records
            ],
            "filters_silent": filters_silent,
            "summary": {"n_call_sets": len(records), "by_verdict": dict(by_verdict)},
        }
        import json
        with open(a.json, "w") as fh:
            json.dump(doc, fh, indent=2)
            fh.write("\n")

    # --- stderr summary ---------------------------------------------------
    sys.stderr.write(f"\nwrote {a.out} ({len(records)} call sets)\n\n")
    hdr = (f"{'study':<12}{'panel':<18}{'coding':>8}{'silent':>7}{'silent%':>9}"
           f"{'exp%':>7}{'concord':>9}  verdict")
    sys.stderr.write(hdr + "\n" + "-" * len(hdr) + "\n")
    for r in records:
        f = r["silent_fraction"]
        e = r["expected_fraction"]
        pct = f"{f:.1%}" if isinstance(f, float) else "-"
        exp = f"{e:.1%}" if isinstance(e, float) else "-"
        conc = (f"{r['oc_concordance']['agree']}/{r['oc_concordance']['comparable']}"
                if r["oc_concordance"] else "-")
        sys.stderr.write(f"{r['study']:<12}{r['panel']:<18}{r['n_coding_snv']:>8}"
                         f"{r['n_silent']:>7}{pct:>9}{exp:>7}{conc:>9}  {r['verdict']}\n")
    n_filt = len(filters_silent)
    n_need = sum(1 for r in records if r["verdict"] == "NEEDS_ANNOTATION")
    sys.stderr.write(f"\nFILTERS_SILENT: {n_filt}   NEEDS_ANNOTATION: {n_need}\n")


if __name__ == "__main__":
    main()
