"""Explicit Data Contract enforcement for all processed CARTAtlas datasets."""

from typing import Any


REQUIRED_DATA_CONTRACT_FIELDS = (
    "assay_type",
    "value_scale",
    "normalization_method",
    "log_transform",
    "genome_build",
    "gene_identifier_type",
    "raw_counts_available",
    "raw_counts_layer",
    "source_accession",
    "processing_version",
)

ALLOWED_ASSAY_TYPES = ("scrna_seq", "bulk_microarray", "cite_seq")
ALLOWED_VALUE_SCALES = (
    "raw_counts",
    "log1p_cpm_normalized",
    "log1p_normalized",
    "log2_ratio_normalized",
    "log2_intensity_normalized",
)
ALLOWED_LOG_TRANSFORMS = ("none", "log1p", "log2", "log10")


def validate_data_contract(
    target: Any,
    *,
    expected_assay_type: str | None = None,
    allowed_value_scales: tuple[str, ...] | None = None,
    require_raw_counts: bool = False,
) -> dict[str, Any]:
    """
    Fail-fast validation of the 10-field CARTAtlas Data Contract on an AnnData object
    (via adata.uns['data_contract']) or a raw contract dict.
    Never guesses expression scale from numerical matrix values.
    """
    if hasattr(target, "uns"):
        if "data_contract" not in target.uns or not isinstance(target.uns["data_contract"], dict):
            raise ValueError(
                "Missing 'data_contract' in AnnData.uns; expression scale cannot be guessed from numbers."
            )
        contract = target.uns["data_contract"]
        adata = target
    elif isinstance(target, dict):
        contract = target
        adata = None
    else:
        raise ValueError(
            f"Expected AnnData or contract dict for data_contract validation, got {type(target).__name__}."
        )

    missing = [field for field in REQUIRED_DATA_CONTRACT_FIELDS if field not in contract]
    if missing:
        raise ValueError(f"Data contract missing required fields: {missing}.")

    for str_field in (
        "assay_type",
        "value_scale",
        "normalization_method",
        "log_transform",
        "genome_build",
        "gene_identifier_type",
        "source_accession",
        "processing_version",
    ):
        val = contract.get(str_field)
        if not isinstance(val, str) or not val.strip():
            raise ValueError(f"Data contract field '{str_field}' must be a non-empty string.")

    assay_type = contract["assay_type"].strip()
    if assay_type not in ALLOWED_ASSAY_TYPES:
        raise ValueError(
            f"Unsupported assay_type '{assay_type}'; expected one of {ALLOWED_ASSAY_TYPES}."
        )

    value_scale = contract["value_scale"].strip()
    if value_scale not in ALLOWED_VALUE_SCALES:
        raise ValueError(
            f"Unsupported value_scale '{value_scale}'; expected one of {ALLOWED_VALUE_SCALES}."
        )

    log_transform = contract["log_transform"].strip()
    if log_transform not in ALLOWED_LOG_TRANSFORMS:
        raise ValueError(
            f"Unsupported log_transform '{log_transform}'; expected one of {ALLOWED_LOG_TRANSFORMS}."
        )

    raw_avail = contract["raw_counts_available"]
    if not isinstance(raw_avail, bool):
        raise ValueError(
            f"Data contract field 'raw_counts_available' must be bool, got {raw_avail!r}."
        )

    raw_layer = contract["raw_counts_layer"]
    if raw_avail:
        if not isinstance(raw_layer, str) or not raw_layer.strip():
            raise ValueError(
                "Data contract declares raw_counts_available=True but 'raw_counts_layer' is empty."
            )
        if adata is not None and raw_layer not in adata.layers:
            raise ValueError(
                f"Data contract declares raw_counts_layer='{raw_layer}', but layer is absent in AnnData.layers."
            )
    else:
        if raw_layer is not None:
            raise ValueError(
                f"Data contract declares raw_counts_available=False, so 'raw_counts_layer' must be None (got {raw_layer!r})."
            )

    if expected_assay_type is not None and assay_type != expected_assay_type:
        raise ValueError(
            f"Incompatible assay_type '{assay_type}'; expected '{expected_assay_type}'."
        )

    if allowed_value_scales is not None and value_scale not in allowed_value_scales:
        raise ValueError(
            f"Incompatible value_scale '{value_scale}'; allowed: {allowed_value_scales}."
        )

    if require_raw_counts and not raw_avail:
        raise ValueError(
            f"Analysis requires raw counts, but dataset '{contract['source_accession']}' declares raw_counts_available=False."
        )

    return dict(contract)


def attach_data_contract(adata: Any, contract: dict[str, Any]) -> dict[str, Any]:
    """Attach and validate a 10-field Data Contract onto AnnData.uns['data_contract']."""
    adata.uns["data_contract"] = dict(contract)
    return validate_data_contract(adata)
