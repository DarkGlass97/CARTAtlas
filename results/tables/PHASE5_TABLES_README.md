# Phase 5 RNA Detection Tables — Slice Aggregation Guide

`results/tables/phase5_rna_detection_donor_metrics.csv` and `results/tables/phase5_rna_detection_summary.csv` stack **5** `(detection_basis, detection_threshold)` slices per `(stratum, gene_symbol)`, identified by `slice_id`:

- `raw_counts__gt_0`
- `raw_counts__gt_1`
- `raw_counts__gt_4`
- `normalized_expression__gt_0`
- `normalized_expression__gt_0.5`

## Aggregation Rule (`total_cells_aggregation_rule`)

**Do NOT sum `total_cells` across `slice_id` or across `gene_symbol`.** Each cell is repeated once per `(slice_id, gene_symbol)` combination, so summing `total_cells` across all `CD19` rows yields `5×` the true cell count (`140,365` instead of `28,073` for `GSE130116`, and `16,765` instead of `3,353` for `GSE182434`).

To count unique cells per dataset in pandas:

```python
unique_cells = (
    df[(df["gene_symbol"] == "CD19") & (df["slice_id"] == "raw_counts__gt_0")]
    .groupby("dataset_accession")["total_cells"]
    .sum()
)
```
