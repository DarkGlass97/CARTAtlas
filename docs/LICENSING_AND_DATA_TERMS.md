# Third-Party Data Terms & Repository Code Licensing Governance

> **Critical Governance Rule:** Open-source software licenses applicable to repository Python code do **not** apply to, relicense, or waive third-party biological databases, published cohorts, or API terms of service. Each external dataset and API retains its own upstream license and usage restrictions.

---

## 1. Repository Source Code License Status (`LICENSE`)

- **Current Status:** **MIT License committed at root [`LICENSE`](../LICENSE) (Copyright `2026 DarkGlass97`).**
- **Scope Boundary:** Applies **solely to Python source code, configuration schemas, and documentation authored in `CARTAtlas`**, explicitly excluding third-party datasets, GEO/CELLxGENE/heiDATA archives, and external API outputs.

---

## 2. Third-Party Datasets, Atlases & API Licensing Inventory

| Resource | Upstream Source / Custodian | License / Terms of Use | Local Attribution / Governance Status |
| :--- | :--- | :--- | :--- |
| **NCBI RefSeq & Entrez** (`CD19`, `MS4A1`, `CD22`) | National Center for Biotechnology Information (NLM/NIH) | Public domain U.S. government data; standard NCBI Disclaimer & Copyright terms apply | Raw sequences retained with accession & TaxID provenance; never distributed as third-party-proprietary claims |
| **Primary GEO Cohorts** (`GSE182434`, `GSE32018`, `GSE130116`, `GSE184031`) | NCBI Gene Expression Omnibus & original study authors | Open academic repository data subject to original publication citation and human-subject ethical non-reidentification terms | Manifest records PMIDs, DOIs, release dates, and `GSE184031` exclusion from B-cell targets |
| **Stage 4 GEO Complementary Cohorts** (`GSE153358`, `GSE303064`, `GSE153697`, `GSE132509`) | NCBI GEO & original study authors (`GSE303064` raw FASTQs at SND) | GEO open processed matrices (`GSE303064` controlled raw FASTQs governed by SND `doi:10.48723/kfy8-5r05`) | Only public GEO processed files ingested; `GSE132509` healthy `PBMMC` kept separate (`Pre-T` excluded); `GSE153697` `n=1` descriptive only |
| **Unsorted Nodal Lymphoma Cohort** (`ROIDER_2020_HEIDATA`) | Heidelberg heiDATA (`doi:10.11588/data/VRJUNV`) / Roider et al. *Nat Cell Biol* 2020 | `CC BY 4.0` (verified unrestricted metadata & `DLBCL1–3`/`rLN1–3` zips) | Attribution preserved; `FL1–4` and `tFL1–2` excluded |
| **Normal B-Cell Reference Atlases** (`Jardine et al. 2021`, `King et al. 2021`) | CELLxGENE / ArrayExpress (`E-MTAB-9003`) | `CC BY 4.0` (standard CELLxGENE / Nature / Sci. Immunol. open-access reuse with attribution) | Full donor/age/tissue provenance retained; raw `.h5ad` files excluded via `.gitignore` |
| **GTEx Portal (`v10`)** | Broad Institute / NIH Common Fund GTEx Consortium | GTEx Portal Open-Access Summary Terms; see [`.licenses/gtex_database_LICENSE.txt`](../.licenses/gtex_database_LICENSE.txt) | Median normal-tissue TPM (`gtex_normal_tissue_tpm.csv`) used strictly with research-only disclaimer |
| **Human Protein Atlas (`v26.0`)** | Science for Life Laboratory (SciLifeLab) / HPA Consortium | `CC BY-SA 3.0` (Creative Commons Attribution-ShareAlike 3.0 International); see [`.licenses/human_protein_atlas_database_LICENSE.txt`](../.licenses/human_protein_atlas_database_LICENSE.txt) | Live `HPA_v26` XML attribution, antibody reliability (`enhanced`), and release version retained per record |
| **AlphaMissense** (`AF-P15391`, `AF-P11836`, `AF-P20273`) | Google DeepMind / EMBL-EBI AlphaFold DB | AlphaMissense precomputed predictions shared under `CC BY 4.0` with academic/non-commercial caveats noted in upstream release | Full EBI source URLs & timestamps retained; `.csv.gz` variants excluded from Git via `.gitignore` |
| **Google DeepMind AlphaGenome SDK & Atlas API** | Google DeepMind (`alphagenome==2.1.0`) | `alphagenome` Python SDK (`Apache-2.0`); **AlphaGenome Atlas API & AVI predictions strictly Research-Only / Non-Commercial / Non-Clinical ToS** (prohibits clinical diagnosis or treatment decision support) | Authenticated key loaded optionally via `.env` (gitignored); clinical non-decision disclaimer enforced in all reports and provenance logs |
| **R / `limma` Parity Note** | CRAN / Bioconductor `limma` (`GPL (>= 2)`) | Not bundled or linked in this repository | Not installed in local runtime (`Rscript` absent); Python Smyth (2004) empirical Bayes equivalent (`scipy` / `numpy`) implemented natively under `CARTAtlas` |

---

## 3. Redistribution of Derived Tables & Repository Outputs

- **Derived Summary Tables (`results/tables/*.csv`, `results/phase9c_normal_bcell_atlas/*.csv`):** Derived aggregate statistics and summary tables generated from NCBI RefSeq, GEO, heiDATA (`CC BY 4.0`), `Jardine 2021` / `King 2021` (`CC BY 4.0`), GTEx Open Access, HPA v26.0 (`CC BY-SA 3.0`), and AlphaMissense (`CC BY 4.0`) may be redistributed for academic/research use with upstream attribution and share-alike notice where applicable (`HPA`).
- **Restricted / Non-Redistributed Assets:**
  1. **`GSE303064` Raw FASTQs:** Controlled-access at Swedish National Data Service (`doi:10.48723/kfy8-5r05`) — **not** downloaded or redistributed; only public GEO processed matrices were used.
  2. **AlphaGenome Atlas AVI Scores:** Governed by Google DeepMind Research-Only / Non-Commercial / Non-Clinical Terms of Service; clinical diagnosis or treatment decision support is strictly prohibited.
  3. **Large Raw Archives & `.h5ad` Files:** Excluded from Git via `.gitignore` and not redistributed in the repository.
