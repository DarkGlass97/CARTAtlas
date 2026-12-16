# CARTAtlas — Dataset Provenance & Source Validation Audit

**Schema Version:** `2.0` (`config/dataset_manifest.yaml`)  
**Organism:** *Homo sapiens* (`tax_id: 9606`, Genome Build: `GRCh38` / `hg38`)  
**Primary Approved Targets:** `CD19`, `MS4A1` (`CD20`), `CD22`  
**Isolated Conditional Secondary Layer:** `TNFRSF13C`, `CD79B`, `ROR1`, `CD37` (strictly disease-gated per `docs/release/stage3_target_data_eligibility.csv`)  
**Path Policy:** Strictly portable repository-relative paths (zero user-specific absolute paths).  
**Integrity Verification:** SHA-256 checksums enforced via `src/provenance.py::verify_source_file_checksums()`.

---

## 1. Dataset Inclusion Status Categories

| Status | Governance Meaning |
| :--- | :--- |
| `included` | Verified disease cohort approved for primary/complementary analysis (`GSE182434`, `GSE32018`, `GSE130116`, `GSE153358`, `GSE303064`, `ROIDER_2020_HEIDATA`). |
| `pending_download` | Registered candidate cohort not yet downloaded locally; blocked from active analysis. |
| `pending_validation` | Downloaded resource awaiting schema/version validation. |
| `excluded` | Blocked from malignant B-cell quantification due to selection bias (`GSE184031` — `CD19`-depleted PBMCs; permitted only in `microenvironment_only` mode). |
| `reference_only` | Normal human developmental, single-patient case-study, diagnosis-only pediatric, or tissue/variant reference (`Jardine 2021`, `King 2021`, `GSE132509`, `GSE153697`, `GTEx v10`, `HPA v26.0`, `AlphaMissense`, `AlphaGenome`). |

---

## 2. GEO / heiDATA Cohorts & Normal Developmental Reference Registry

| Accession / ID | Disease / Role | Manifest Status | Publication, PMID & DOI | Release Date | Download Date | Samples / Reconstructed Scope |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`GSE182434`** | `LBCL` (scRNA-seq) | `included` | Steen CB et al., *Cancer Cell* 2021 (`PMID: 34597589`; `DOI: 10.1016/j.ccell.2021.09.009`) | `2021-09-30` (`GEO_2021-10-14`) | `2026-12-08` | `16` samples (`8` donors), `28,416` total (`3,353` malignant B in `_malignant_bcells_reconstructed.h5ad`) |
| **`GSE32018`** | `MCL` (bulk Agilent 4x44K) | `included` | Gómez-Abad C et al., *Blood* 2011 (`PMID: 21937691`; `DOI: 10.1182/blood-2011-03-340893`) | `2011-10-17` (`GEO_2019-01-23`) | `2026-12-08` | `127` GEO samples (`24` MCL + `13` controls in `gse32018_mcl_bulk_reconstructed.h5ad`) |
| **`GSE130116`** | `R/R B-ALL` (scRNA-seq) | `included` | Witkowski MT et al., *Cancer Cell* 2020 (`PMID: 32470390`; `DOI: 10.1016/j.ccell.2020.04.015`) | `2020-06-08` | `2026-12-08` | `24` samples (`7` paired B-ALL + `4` healthy BM), `159,703` total (`28,073` B-lineage in `_bcells_reconstructed.h5ad`) |
| **`GSE184031`** | `MCL` TME only | `excluded` (`allowed_roles: [microenvironment_only]`) | GEO direct submission (no primary PMID indexed) | `2022-09-02` (`GEO_2022-09-04`) | `2026-12-08` | `4` Stage IV MCL samples, `5,849` cells (`CD19`-depleted) |
| **`GSE132509`** | Pediatric diagnosis B-ALL & separate healthy PBMMC | `reference_only` | Caron M et al., *Sci. Rep.* 2020 (`PMID: 32415257`; `DOI: 10.1038/s41598-020-64929-x`) | `2020-05-15` | `2026-12-10` | `26,339` diagnosis B-ALL (`4` `ETV6-RUNX1`, `2` `HHD`); `6,897` healthy `PBMMC` separate; `5,686` `PRE-T` excluded |
| **`GSE153358`** | `R/R B-ALL` CITE-seq complement (`GSE134759`) | `included` (complementary) | Witkowski MT et al., *Cancer Cell* 2020 (`PMID: 32470390`; `DOI: 10.1016/j.ccell.2020.04.015`) | `2020-06-08` | `2026-12-10` | `12` samples (`4` patients x `3` timepoints), `42,621` cells, RNA + `CD19`/`CD20`/`CD22` ADT |
| **`GSE303064`** | `MCL` scRNA-seq complement | `included` (complementary) | *Cell Rep Med* 2025 (`PMID: 40876452`; GEO HDF5; raw FASTQ at SND `DOI: 10.48723/kfy8-5r05`) | `2025-07-19` | `2026-12-10` | `20` samples (`11` patients, `4` paired P/R), `125,203` cells (no author cell labels) |
| **`GSE153697`** | Post-CAR-T B-ALL `n=1` case study | `reference_only` | Rabilloud T et al., *Nat. Commun.* 2021 (`PMID: 33558546`; `DOI: 10.1038/s41467-021-21168-6`) | `2020-12-11` (`GEO_2021-02-16`) | `2026-12-10` | `n=1` patient, `2,919` cells across `4` hashed groups (`T1`/`T2` x `CD19+`/`CD19-`) |
| **`ROIDER_2020_HEIDATA`** | Unsorted nodal `DLBCL` vs `rLN` | `included` (complementary) | Roider T et al., *Nat. Cell Biol.* 2020 (`PMID: 32541878`; `DOI: 10.1038/s41556-020-0532-x`; heiDATA `DOI: 10.11588/data/VRJUNV`) | `2020-07-13` | `2026-12-10` | `3` `DLBCL` + `3` `rLN` (`16,214` cells; `CC BY 4.0`; `FL`/`tFL` excluded) |
| **`JARDINE_2021_FETAL_BM_ATLAS`** | Fetal BM normal B reference (RNA + ADT) | `reference_only` | Jardine L et al., *Nature* 2021 (`PMID: 34588693`; `DOI: 10.1038/s41586-021-03929-x`) | `2021-09-29` | `2026-12-08` | `8,978` total / `3,507` B-lineage cells (`donor_id='pooled'`) + `CD19`/`CD20`/`CD22` ADT |
| **`KING_2021_TONSIL_BCELL_ATLAS`** | Tonsil normal B reference (RNA only) | `reference_only` | King HW et al., *Sci. Immunol.* 2021 (`PMID: 33579751`; `DOI: 10.1126/sciimmunol.abe6291`) | `2021-02-12` | `2026-12-08` | `25,728` cells (`7` donors; `Total` `23,796` vs `MBC_enriched` `1,932`) |

---

## 3. Sorting, Enrichment & `CD19+` / `CD19-` Fraction Separation Audit

* **`GSE182434` (`LBCL`):** Each of the 8 donors (`DLBCL002`, `DLBCL007`, `DLBCL008`, `DLBCL111`, `FL1–FL3`, `T2`) was FACS-sorted into paired **`CD19+/CD20+` B-cell (`*B`)** and **`CD19-/CD20-` non-B-cell (`*NB`)** fractions (`16` samples total). `FL1–FL3` are excluded from `LBCL` analyses. Reconstructed active inputs: `gse182434_lbcl_reconstructed.h5ad` and `gse182434_lbcl_malignant_bcells_reconstructed.h5ad` (`3,353` cells). Because FACS enriched `CD19+/CD20+` B cells, `ROIDER_2020_HEIDATA` (`DLBCL1–3`, `rLN1–3`) was ingested in Stage 4 as an unsorted nodal cross-check.
* **`GSE130116` & `GSE153358` (`R/R B-ALL`):** Bone marrow mononuclear specimens were FACS-sorted into **`1:5` `CD19+ : CD19-CD45+`** fractions (`4` healthy BM donors in `GSE130116` sorted `CD45+`). `GSE153358` belongs to the same SuperSeries (`GSE134759`) and shares patients `ETV003` and `PH002` with `GSE130116`, so it serves strictly as a non-independent RNA-vs-ADT check. Reconstructed active files: `gse130116_rr_ball_reconstructed.h5ad` (`159,703` cells), `gse130116_rr_ball_bcells_reconstructed.h5ad` (`28,073` cells), and `gse153358_ball_citeseq_reconstructed.h5ad` (`42,621` cells).
* **`GSE184031` (`MCL`):** Peripheral blood mononuclear cells from 4 male Stage IV MCL patients were **`CD19`-depleted** prior to methanol fixation (`-80°C`). Strictly **`excluded`** from malignant B-cell target quantification (`microenvironment_only` permitted).
* **`GSE32018` (`MCL`):** Unsorted bulk RNA (`log2_ratio_normalized`) from frozen lymph node MCL tumors (`n=24`), reactive lymph node controls (`n=7`), and reactive tonsil controls (`n=6`), reconstructed with exact `float32` median probe aggregation into `gse32018_mcl_bulk_reconstructed.h5ad`.
* **`GSE303064` (`MCL` scRNA-seq):** Public GEO CellRanger HDF5 matrices across `20` tumor samples (`11` patients; `4` matched Primary/Relapse pairs). Author cell-type labels are absent from the public GEO bundle (accepted limitation; results reported at unsorted whole-sample patient level and never labeled malignant B-cell specific). Raw FASTQs are controlled-access on SND (`doi:10.48723/kfy8-5r05`).
* **`GSE153697` (`R/R B-ALL` post-CAR-T case):** Single patient (`n=1`) sorted into `4` HTO groups (`T1-CD19pos`, `T1-CD19neg`, `T2-CD19pos`, `T2-CD19neg`). Descriptive case study only (`gse153697_ball_post_cart_reconstructed.h5ad`).

---

## 4. Specific Source & Citation Audits

### 4.1 `GSE32018` / `PMID: 21937691` Citation Audit
* GEO Series `GSE32018` (`GPL6480` Agilent 4x44K) is linked to **`PMID: 21937691`** (`DOI: 10.1182/blood-2011-03-340893`), **Gómez-Abad C et al., *Blood* 2011 — *"PIM2 inhibition as a rational therapeutic approach in B-cell lymphoma"***.

### 4.2 `GSE132509` Status & Pediatric Separation Audit
* `GSE132509` (`PMID: 32415257`, `DOI: 10.1038/s41598-020-64929-x`) was downloaded and reconstructed in Stage 4 into two separate H5ADs: `gse132509_pediatric_ball_reconstructed.h5ad` (`26,339` cells from `4` `ETV6-RUNX1` and `2` `HHD` diagnosis samples; `5,686` `PRE-T` cells excluded) and `gse132509_healthy_pediatric_bm_reconstructed.h5ad` (`6,897` cells from `PBMMC_1..3` healthy pediatric BM controls). Never treated as a paired relapse cohort.

### 4.3 Normal Developmental Exclusion (`CELLXGENE_BONEMARROWMAP`)
* `CELLXGENE_BONEMARROWMAP` is explicitly **excluded** from active project manifests, ingestion, and reports. Normal developmental B-cell analyses rely strictly on `Jardine 2021` (`3,507` fetal BM B-lineage cells, RNA + `CD19`/`CD20`/`CD22` ADT) and `King 2021` (`25,728` tonsil B cells, RNA only), plus `GSE182434` tonsil `T2` Plasma Cells (`n=20`). `results/phase9c_normal_bcell_atlas/` is the zero-loss developmental reference (`3,507` Jardine + `25,728` King), whereas `results/tables/phase6_bcell_development_rna_summary.csv` and `phase8_04` drop `2,489` Jardine and `788` King cells under `unknown_stage_policy="exclude"` (`1,018` Jardine + `24,940` King + `20` `T2` retained). Four canonical stages (`Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B`) remain explicitly `not_sampled_in_dataset`. See [`docs/release/COUNT_RECONCILIATION.md`](../release/COUNT_RECONCILIATION.md).

### 4.4 Human Protein Atlas (`HPA`) Release Audit
* **Active Local Release:** **Human Protein Atlas v26.0** (`data/raw/reference/hpa_v26_three_targets_protein.csv`, `HPA_v26`, `293` cell-type/tissue records across `CD19`, `MS4A1`, and `CD22`) fetched live via `src/data_acquisition/hpa_fetcher.py` alongside baseline GTEx v10 RNA TPM (`data/raw/reference/gtex_normal_tissue_tpm.csv`).

### 4.5 AlphaGenome Version & Citation Separation
* **Python Package Version Installed:** `alphagenome==2.1.0` (pinned in `requirements.txt`).
* **Model Version:** `AlphaGenome 1 (AG1)` (`v1:CL:0000236` human B cell).
* **Atlas / AVI Source:** `AlphaGenome Atlas (GENCODE v46 / GRCh38)` (`https://deepmind.google.com/science/alphagenome/atlas`).
* **Primary Citation:** Avsec Ž et al., *Nature* 649, 1206–1218 (2026); `DOI: 10.1038/s41586-025-10014-0`.

---

## 5. Exact Source URLs & Verified SHA-256 Checksums

All `48` raw source files registered in `config/dataset_manifest.yaml` were verified against their SHA-256 digests during Stage 4 ingestion (`48/48` matched) using portable repository-relative paths. For storage minimization, publicly recoverable large raw archives (`data/raw/GSE*`, `data/raw/ROIDER_2020_HEIDATA`, and `data/raw/bcell_reference`) were removed locally in Stage 5C and are excluded from Git via `.gitignore`; their exact source URLs, filenames, byte sizes, licenses, and SHA-256 checksums are preserved in `config/dataset_manifest.yaml` and `docs/release/stage5c_raw_source_inventory.csv`.

Run offline checksum verification for locally retained reference files (`strict=False`), or verify all `48` registered source files after re-downloading raw archives via `src/data_acquisition/geo_downloader.py` (`strict=True`):

```bash
python -c "from src.provenance import verify_source_file_checksums; print(verify_source_file_checksums(strict=False)['verified_count'])"
python -c "from src.provenance import verify_source_file_checksums; print(verify_source_file_checksums(strict=True)['verified_count'])"
```
