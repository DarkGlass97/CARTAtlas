# CARTAtlas — Dataset Provenance & Source Validation Audit

**Schema Version:** `2.0` (`config/dataset_manifest.yaml`)  
**Organism:** *Homo sapiens* (`tax_id: 9606`, Genome Build: `GRCh38` / `hg38`)  
**Approved Analytical Target Scope:** `CD19`, `MS4A1` (`CD20`), `CD22` ONLY  
**Path Policy:** Strictly portable repository-relative paths (zero user-specific absolute paths).  
**Integrity Verification:** SHA-256 checksums enforced via `src/provenance.py::verify_source_file_checksums()`.

---

## 1. Dataset Inclusion Status Categories

| Status | Governance Meaning |
| :--- | :--- |
| `included` | Verified primary disease cohort approved for malignant/control target analysis (`GSE182434`, `GSE32018`, `GSE130116`). |
| `pending_download` | Registered candidate cohort not yet downloaded locally (`GSE132509`); blocked from active analysis. |
| `pending_validation` | Downloaded resource awaiting schema/version validation. |
| `excluded` | Blocked from malignant B-cell quantification due to selection bias (`GSE184031` — `CD19`-depleted PBMCs; permitted only in `microenvironment_only` mode). |
| `reference_only` | Normal human developmental or tissue/variant reference (`Jardine 2021`, `King 2021`, `GTEx v10`, `HPA`, `AlphaMissense`, `AlphaGenome`); never used as malignant disease quantification. |

---

## 2. GEO Cohort & Normal Developmental Reference Registry

| Accession / ID | Disease / Role | Inclusion Status | Publication, PMID & DOI | GEO Release Date | Download Date | Samples / Cells |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`GSE182434`** | `LBCL` (scRNA-seq) | `included` | Steen CB et al., *Cancer Cell* 2021 (`PMID: 34597589`; `DOI: 10.1016/j.ccell.2021.09.009`) | `2021-09-30` (`GEO_2021-10-14`) | `2026-12-08` | `16` samples (`8` donors), `28,416` cells |
| **`GSE32018`** | `MCL` (bulk Agilent 4x44K) | `included` | Gómez-Abad C et al., *Blood* 2011 — *"PIM2 inhibition as a rational therapeutic approach in B-cell lymphoma"* (`PMID: 21937691`; `DOI: 10.1182/blood-2011-03-340893`) | `2011-10-17` (`GEO_2019-01-23`) | `2026-12-08` | `127` GEO samples (`24` MCL + `13` controls analyzed) |
| **`GSE130116`** | `R/R B-ALL` (scRNA-seq) | `included` | Witkowski MT et al., *Cancer Cell* 2020 (`PMID: 32470390`; `DOI: 10.1016/j.ccell.2020.04.015`) | `2020-06-08` | `2026-12-08` | `24` samples (`7` B-ALL + `4` healthy BM), `159,703` cells |
| **`GSE184031`** | `MCL` TME only | `excluded` (`allowed_roles: [microenvironment_only]`) | GEO direct submission (no primary PMID indexed) | `2022-09-02` (`GEO_2022-09-04`) | `2026-12-08` | `4` Stage IV MCL samples, `5,849` cells (`1,496` QC T cells) |
| **`GSE132509`** | Pediatric developmental reference | `pending_download` | Caron M et al., *Sci. Rep.* 2020 (`PMID: 32404982`; `DOI: 10.1038/s41598-020-64929-x`) | `2020-01-30` | `null` | `11` samples (`8` pediatric ALL + `3` healthy pediatric PBMMCs) |
| **`JARDINE_2021_FETAL_BM_ATLAS`** | Fetal BM normal B reference | `reference_only` | Jardine L et al., *Nature* 2021 (`PMID: 34588693`; `DOI: 10.1038/s41586-021-03929-x`) | `2021-09-29` | `2026-12-08` | `3,507` selected B-lineage cells |
| **`KING_2021_TONSIL_BCELL_ATLAS`** | Tonsil normal B reference | `reference_only` | King HW et al., *Sci. Immunol.* 2021 (`PMID: 33579751`; `DOI: 10.1126/sciimmunol.abe6291`) | `2021-02-12` | `2026-12-08` | `25,728` selected B-lineage cells (`7` donors) |

---

## 3. Sorting, Enrichment & `CD19+` / `CD19-` Fraction Separation Audit

* **`GSE182434` (`LBCL`):** Each of the 8 donors (`DLBCL002`, `DLBCL007`, `DLBCL008`, `DLBCL111`, `FL1`, `FL2`, `FL3`, `T2`) was FACS-sorted into paired **`CD19+/CD20+` B-cell (`*B`)** and **`CD19-/CD20-` non-B-cell (`*NB`)** fractions (`16` samples total). `FL1–FL3` are excluded from `LBCL` analyses. Processed files separate `gse182434_lbcl_malignant_bcells.h5ad`, `gse182434_lbcl_tme_tcells.h5ad`, and `gse182434_normal_bcell_atlas.h5ad`.
* **`GSE130116` (`R/R B-ALL`):** Bone marrow mononuclear specimens were FACS-sorted on a Sony SY3200 (FITC anti-CD45, APC anti-CD19, PE anti-CD10, DAPI). B-ALL samples (`5` `ETV6-RUNX1`: `ETV001–ETV005`; `2` `Ph+`: `PH001–PH002`; across `Diagnosis`, `Remission`, `Relapse`) were recombined at a **`1:5` ratio of `CD19+ : CD19-CD45+`** cells, whereas the `4` healthy BM donors were sorted as **`CD45+`** bone marrow cells. Downstream `.h5ad` artifacts separate malignant B-lineage (`gse130116_rr_ball_bcells.h5ad`), healthy BM B cells (`gse130116_healthy_bm_bcells.h5ad`), and TME T cells (`gse130116_rr_ball_tme_tcells.h5ad`).
* **`GSE184031` (`MCL`):** Peripheral blood mononuclear cells from 4 male Stage IV MCL patients were **`CD19`-depleted** prior to methanol fixation (`-80°C`) and 10x 3' v3 sequencing. Because `CD19+` B cells were physically removed, `GSE184031` is strictly **`excluded`** from malignant B-cell target quantification and permitted only for TME T-cell profiling.
* **`GSE32018` (`MCL`):** Unsorted bulk RNA from freshly frozen lymph nodes and reactive tonsil controls (no `CD19`/`CD20` FACS sorting).

---

## 4. Specific Source & Citation Audits

### 4.1 `GSE32018` / `PMID: 21937691` Citation Audit
* GEO Series `GSE32018` (*"Gene-expression profile in a series of non-Hodgkin lymphoma (NHL) patients"*, `GPL6480` Agilent 4x44K) is linked to **`PMID: 21937691`** (`DOI: 10.1182/blood-2011-03-340893`), which is **Gómez-Abad C et al., *Blood* 2011 — *"PIM2 inhibition as a rational therapeutic approach in B-cell lymphoma"*** (127 GEO samples total; filtered strictly to 24 MCL tumors vs. 13 normal controls).

### 4.2 `GSE132509` Status & Pediatric Separation Audit
* `GSE132509` (Caron et al., *Sci. Rep.* 2020) remains **`pending_download`** and is **blocked from active analysis** while local files are absent.
* When downloaded and validated in a future phase, its **healthy pediatric PBMMC controls** must be evaluated **separately** from its **pediatric diagnosis leukemia samples** (`ETV6-RUNX1`, High Hyperdiploid, `Pre-T ALL`) as an additional pediatric developmental reference. `GSE132509` is **not** a paired relapse-validation cohort.

### 4.3 Human Protein Atlas (`HPA`) Release Audit
* **Archived Local Data:** `data/raw/reference/hpa_normal_tissue_protein.csv` and `normal_tissue_rna_gtex_hpa.csv` were retrieved from **HPA v24** on `2026-12-08`.
* **Current Upstream Release:** **Human Protein Atlas v26.0** was released on **November 11, 2026** (introducing the standalone Immune Cell Resource, Isoform Resource, and antibody QC updates across 2,050 genes). Local files were not overwritten in Phase 2; re-validation against **HPA v26.0** is tracked explicitly as a pending upstream refresh.

### 4.4 AlphaGenome Version & Citation Separation
* **Python Package Version Installed:** `alphagenome==2.1.0` (distinct from the minimum dependency constraint `alphagenome>=0.9.0` in `requirements.txt` and `environment.yml`).
* **Model Version:** `AlphaGenome 1 (AG1)` via `v1` DNA client (`v1:CL:0000236` human B cell).
* **Atlas / AVI Source:** `AlphaGenome Atlas AVI` (`https://deepmind.google.com/science/alphagenome/atlas`, queried `2026-12-08`).
* **Primary Citation:** Avsec Ž et al., *Nature* 649, 1206–1218 (2026); `DOI: 10.1038/s41586-025-10014-0` (preprint `bioRxiv DOI: 10.1101/2025.06.25.661532`).

---

## 5. Exact Source URLs & Verified SHA-256 Checksums

All raw source files in `config/dataset_manifest.yaml` are indexed by portable relative paths and verified against their SHA-256 digests (`data/raw/GSE182434/*`, `data/raw/GSE32018/*`, `data/raw/GSE184031/*`, `data/raw/GSE130116/*`, `data/raw/bcell_reference/*`, and `data/raw/reference/*`). Run offline verification at any time with:

```bash
python -c "from src.provenance import verify_source_file_checksums; print(verify_source_file_checksums()['verified_count'])"
```
