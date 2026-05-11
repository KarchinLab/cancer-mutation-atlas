# Contributing to Cancer Mutation Atlas

Thank you for your interest in contributing. Please take a moment to read these guidelines before opening an issue or pull request.

## Code of Conduct

This project follows the [Citizen Code of Conduct](CODE_OF_CONDUCT.md). By participating you agree to abide by its terms.

## Reporting Bugs

Open an issue and include:

 * A clear description of the problem
 * Steps to reproduce it
 * What you expected to happen
 * Your OS, Python version, and relevant dependency versions

## Suggesting Features

Open an issue describing the feature and the use case it addresses. If you plan to implement it yourself, mention that so we can discuss the approach before you invest significant time.

## Development Setup

This project uses [uv](https://docs.astral.sh/uv/) to manage dependencies.

```bash
git clone https://github.com/KarchinLab/cancer-mutation-atlas.git
cd cancer-mutation-atlas
```

Install based on your role:

- **Pipeline runner** (Snakemake workflow only):
  ```bash
  pip install -e ".[workflow]"   # or: uv pip install -e ".[workflow]"
  ```

- **Developer** (workflow + dev tools):
  ```bash
  pip install -e ".[dev]"   # or: uv pip install -e ".[dev]"
  ```

Activate the pre-push hook (runs linting and tests automatically before every push) — run once after cloning:

```bash
git config core.hooksPath .githooks
```

## Running Checks

```bash
uv run ruff check src/ tests/   # linting
uv run pytest                   # tests with coverage summary
```

All checks must pass before a pull request can be merged.

## Integration Tests

The unit tests above run entirely in-process and need no external tools.
A separate suite of Snakemake integration tests exercises the full pipeline
end-to-end; they are marked `snakemake_integration` and skipped by default.

**One-time setup** — bootstrap a tools directory with liftOver, hg38.fa, and
a minimal OpenCravat installation (~3.5 GB, dominated by hg38.fa):

```bash
mkdir -p /some/base/dir
bash workflow/bootstrap_test_env.sh /some/base/dir/tools /some/base/dir/OC
```

The `thousandgenomes` OpenCravat module (~5 GB) is downloaded as part of the
bootstrap and is required for the two OC-dependent tests (`test_atlas_stats`,
`test_report_generation`).

**Running the tests:**

```bash
# Full suite (all 10 tests, including OC)
BASE_DIR=/some/base/dir uv run pytest -m snakemake_integration

# Non-OC tests only (~30 s, no OpenCravat needed)
BASE_DIR=/some/base/dir uv run pytest -m snakemake_integration \
    -k "not test_atlas_stats and not test_report_generation"
```

The fixture data under `test_data/snakemake/` is fully synthetic (no real
patient data).  See `test_data/snakemake/README.md` for a detailed description
of the engineered attrition counters each fixture exercises.

## Pull Requests

 * Open PRs against `main`.
 * Keep each PR focused on a single change. If you find a separate bug while working on something, open a new issue or PR for it.
 * Describe what changed and why in the PR description.
 * Add or update tests for any new behavior.
 * CI runs ruff, pyright, and pytest on every push — check that all three pass before requesting review.

## Project Layout

```
src/cancer_mutation_atlas/   # library: model, io, vcf, collate, germline, report, cli
tests/                       # pytest tests
workflow/                    # Snakemake pipeline (Snakefile + config.yaml)
scripts/                     # standalone helper scripts
```

Data-processing logic belongs in the library. The Snakefile orchestrates the pipeline by calling `cma` CLI subcommands; heavy computation should not live in inline `run:` blocks.
