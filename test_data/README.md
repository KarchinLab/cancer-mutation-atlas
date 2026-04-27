# Test Data

Each subdirectory is a test instance containing input studies and an expected output.

## Structure

```text
<instance>/
  manifest.json
  expected_output.tsv
  <study>/
    coverage.bed
    mutations.tsv
    samples.tsv
```

## Adding a Test Instance

1. Create a new directory under `test_data/`.
2. Add study subdirectories with `coverage.bed`, `mutations.tsv`, and `samples.tsv` per the formats in the project README.
3. Add `expected_output.tsv` with the expected collated result.
4. Add a `manifest.json`:

```json
{
  "name": "<instance>",
  "description": "Brief description of what this tests",
  "studies": [
    {
      "name": "StudyX",
      "coverage": "studyX/coverage.bed",
      "mutations": "studyX/mutations.tsv",
      "samples": "studyX/samples.tsv"
    }
  ],
  "expected_output": "expected_output.tsv"
}
```

All paths in the manifest are relative to the instance directory.
