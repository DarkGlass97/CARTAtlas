# Third-Party Data Terms & Repository Code Licensing Governance

> **Critical Governance Rule:** Open-source software licenses applicable to repository Python code do **not** apply to, relicense, or waive third-party biological databases, published cohorts, or API terms of service. Each external dataset and API retains its own upstream license and usage restrictions.

---

## 1. Repository Source Code License Status (`LICENSE`)

- **Current Status:** **Pending Owner Confirmation — No root `LICENSE` file has been generated automatically.**
- **Rationale:** Applying a permissive (`MIT`, `BSD-3-Clause`, `Apache-2.0`) or copyleft (`GPL-3.0`) license requires explicit authorization from the repository owner (`DarkGlass97/CARTAtlas`) and alignment with academic/institutional IP policies.
- Once repository ownership and intended software license terms are confirmed, a root `LICENSE` file should cover **code, configuration schemas, and documentation authored in `CARTAtlas` only**, explicitly excluding `data/` archives and third-party API outputs.

---

## 2. Third-Party Datasets, Atlases & API Licensing Inventory

| Resource | Upstream Source / Custodian | License / Terms of Use | Local Attribution / Governance Status |
| :--- | :--- | :--- | :--- |
| **NCBI RefSeq & Entrez** (`CD19`, `MS4A1`, `CD22`) | National Center for Biotechnology Information (NLM/NIH) | Public domain U.S. government data; standard NCBI Disclaimer & Copyright terms apply | Raw sequences retained with accession & TaxID provenance; never distributed as third-party-proprietary claims |
| **GEO Cohorts** (`GSE182434`, `GSE32018`, `GSE130116`, `GSE184031`, `GSE132509`) | NCBI Gene Expression Omnibus & original study authors | Open academic repository data subject to original publication citation and human-subject ethical non-reidentification terms | Manifest records PMIDs, DOIs, release dates, and cohort exclusions (`GSE184031` TME-only; `GSE132509` `pending_download`) |
| **Normal B-Cell Reference Atlases** (`Jardine et al. 2021`, `King et al. 2021`) | CELLxGENE / ArrayExpress (`E-MTAB-9003`) | `CC BY 4.0` (standard CELLxGENE / Nature / Sci. Immunol. open-access reuse with attribution) | Full donor/age/tissue provenance retained; raw `.h5ad` files excluded via `.gitignore` |
| **GTEx Portal (`v10`)** | Broad Institute / NIH Common Fund GTEx Consortium | GTEx Portal Open-Access Summary Terms; see [`.licenses/gtex_database_LICENSE.txt`](../.licenses/gtex_database_LICENSE.txt) | Median normal-tissue TPM (`gtex_normal_tissue_tpm.csv`) used strictly with research-only disclaimer |
| **Human Protein Atlas (`v26.0`)** | Science for Life Laboratory (SciLifeLab) / HPA Consortium | `CC BY-SA 3.0` (Creative Commons Attribution-ShareAlike 3.0 International); see [`.licenses/human_protein_atlas_database_LICENSE.txt`](../.licenses/human_protein_atlas_database_LICENSE.txt) | Live `HPA_v26` XML attribution, antibody reliability (`enhanced`), and release version retained per record |
| **AlphaMissense** (`AF-P15391`, `AF-P11836`, `AF-P20273`) | Google DeepMind / EMBL-EBI AlphaFold DB | AlphaMissense precomputed predictions shared under `CC BY 4.0` with academic/non-commercial caveats noted in upstream release | Full EBI source URLs & timestamps retained; `.csv.gz` variants excluded from Git via `.gitignore` |
| **Google DeepMind AlphaGenome SDK & Atlas API** | Google DeepMind (`alphagenome==2.1.0`) | `alphagenome` Python SDK (`Apache-2.0`); **AlphaGenome Atlas API & AVI predictions strictly Research-Only / Non-Commercial / Non-Clinical ToS** (prohibits clinical diagnosis or treatment decision support) | Authenticated key loaded optionally via `.env` (gitignored); clinical non-decision disclaimer enforced in all reports and provenance logs |
| **R / `limma` Parity Note** | CRAN / Bioconductor `limma` (`GPL (>= 2)`) | Not bundled or linked in this repository | Not installed in local runtime (`Rscript` absent); Python Smyth (2004) empirical Bayes equivalent (`scipy` / `numpy`) implemented natively under `CARTAtlas` |
