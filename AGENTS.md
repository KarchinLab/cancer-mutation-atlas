# AGENTS.md

Project guidance for coding agents working in this repository.

## What this is

Cancer Mutation Atlas (CMA): aggregate somatic cancer mutation prevalence across
studies. A Python package (`cancer_mutation_atlas`, CLI `cma`) plus a Snakemake
workflow that normalises already-downloaded per-study data into a collated atlas.

## Environment & commands

Python tooling is [`uv`](https://docs.astral.sh/uv/). Always use `uv run`, never a
bare `python`/`python3`.

- Snakemake and its deps live in the optional `workflow` extra, so run the
  workflow with `uv run --extra workflow snakemake …`.
- Run the pipeline from the `workflow/` directory (it reads `config.yaml` and a
  `base_dir` from there): `cd workflow && uv run --extra workflow snakemake -n -p`.
- Tests: `uv run pytest`. End-to-end workflow tests are marked
  `snakemake_integration` and need external tools + fixture data
  (see `workflow/bootstrap_test_env.sh`).
- Lint / types (dev extra): `uv run ruff check` and `uv run pyright`.

## Workflow structure

The Snakemake workflow is modular:

- `workflow/Snakefile` — thin top-level file: the preamble, the `STUDY_SPEC`
  registry, `rule all`, the shared `oncotree` rule, the study-agnostic tail
  (`cma_manifest`, `cma_collate`, `report_*`, `germline_*`), and a registry-driven
  include loop.
- `workflow/rules/<STUDY>.smk` — one file per study, holding that study's rule
  chain (`genie_*`, `rebc_*`, `tcga_*`). Included for every study in
  `ALL_STUDIES` via `for _study in ALL_STUDIES: include: f"rules/{_study}.smk"`.

Key invariants:

- **`STUDY_SPEC` (top of `Snakefile`) is the single source of truth** for which
  studies exist and their per-study facts. Extend it rather than adding a parallel
  lookup. Add fields only when a rule in the same change actually reads them.
- **All studies are always included**; the defined rule set does not depend on
  config. Study *selection* (`config["studies"]`, default all) prunes unrequested
  outputs from the DAG — it never changes which rules are defined. Verify a subset
  run with `--config studies='["TCGA"]'`.
- **`.smk` files are not standalone.** They execute in the `Snakefile`'s global
  namespace (config paths, `STUDY_SPEC`, `pd`, `Path`, …) and must be included
  after the preamble.
- **`workflow.source_path(...)` inside a `.smk` resolves relative to `rules/`**, so
  paths into `workflow/notebooks/` etc. need a `../` prefix. `workflow.basedir`
  always points at the top-level `Snakefile`'s directory.

Each study produces three normalised files under `prepared/<STUDY>/` —
`coverage.bed`, `mutations.tsv`, `samples.tsv` — which `cma collate` consumes via
an auto-generated `prepared/manifest.json`.

- **The atlas counts patients, merging samples.** `samples.tsv` carries a required
  `patient` column, and collation collapses a study's samples onto patient by
  OncoTree units before counting anything (`collate.collapse_to_patients`);
  every count downstream -- denominators, TMB, the per-patient parquet -- is per
  patient. Prep stages still count samples. Studies merge everything a case
  has rather than selecting among its files; `patient_id_source` in each
  `StudySpec` records where the ids come from.

`coverage`, `samples`, and `prep_stats` are genuinely study-specific (kept
per-study); only byte-identical families like `validate_refs` are candidates for
templating off `STUDY_SPEC`.

See `workflow/README.md` for the full data documentation and the "Adding a new
study" onboarding steps.

## Verifying workflow changes

The real `data/` tree usually lives outside a worktree, so a full `snakemake -n`
DAG run may not be possible locally. For structural/refactor changes:

- `uv run --extra workflow snakemake --list` loads all includes and lists every
  rule without needing input files — diff it before/after to confirm the rule set
  is unchanged, for both the default and a single-study selection.
- A full `snakemake -n` before/after diff (where `data/` exists) is the
  authoritative behaviour-preservation check for a refactor.

## Conventions

- **Do not create git commits** unless explicitly asked; leave changes staged for
  the user to review and commit.
  