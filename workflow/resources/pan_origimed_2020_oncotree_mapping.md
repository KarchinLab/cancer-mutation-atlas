# pan_origimed_2020 OncoTree mapping provenance

`workflow/oncotree_mapping.pan_origimed_2020.csv` is a checked-in human-review
artifact extracted from the `pan_origmed_2020` sheet of
`CMA Cancer Type Mappings.crosswalk.xlsx`, supplied with CMA-85. The workbook's
`recommended_code` column is authoritative.

The source workbook keys recommendations by `CANCER_TYPE_DETAILED`. The checked-in
CSV also retains cBioPortal's parent `CANCER_TYPE` for each observed pair, so the
mapping exactly represents the 113 clinical pairs seen in the 10,194-sample live
download. There are 112 detailed labels: `Ewing Sarcoma` occurs under both Bone
Sarcoma and Soft Tissue Sarcoma, and the workbook recommends `ES` for both.

The workbook itself is an input drop and is not committed. Update the CSV only
from a newly human-reviewed workbook, then verify that every live clinical row
maps many-to-one and that every recommended code exists in the vendored
`workflow/resources/oncotree.json` snapshot.
