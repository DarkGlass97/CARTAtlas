# CARTAtlas — Stage 3 Public Dataset Search Strategy & Audit Log

**Execution Date:** `2026-12-10`  
**Mode:** Strictly Read-Only Discovery (API metadata & HTTP `HEAD` size checks only; zero archives downloaded)

---

## 1. Repositories & APIs Queried

1. **NCBI GEO DataSets (`gds`) & GEO Accession SOFT Brief Pages:**
   - Endpoints: `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds`, `esummary.fcgi?db=gds`, `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=<GSE>&targ=self&form=text&view=brief`, and HTTP `HEAD` on `https://ftp.ncbi.nlm.nih.gov/geo/series/...`.
2. **CZ CELLxGENE Discover Curation API v1:**
   - Endpoints: `https://api.cellxgene.cziscience.com/curation/v1/collections` (`414` collections scanned; `26` matched) and `/collections/<collection_id>` for exact dataset counts, cell types, donor counts, raw data locations, and `.h5ad` file sizes.
3. **EBI BioStudies / ArrayExpress REST API v1:**
   - Endpoint: `https://www.ebi.ac.uk/biostudies/api/v1/search` for DLBCL (`76` hits), MCL (`66` hits), and B-ALL (`32` hits) single-cell publications/accessions.
4. **NCBI PubMed E-utilities & ClinicalTrials.gov API v2:**
   - Endpoints: `esummary.fcgi?db=pubmed`, `efetch.fcgi?db=pubmed`, and `https://clinicaltrials.gov/api/v2/studies/NCT02706392` for primary publication verification (`PMID: 31439577`, `38745479`, `40876452`, `40579588`, `42320984`, `32415257`, `32404982`, `33558546`, `32541878`).

---

## 2. Exact Query Strings Executed

### 2.1 NCBI GEO (`db=gds`)
- **MCL scRNA-seq:**
  - `mantle cell lymphoma AND single cell RNA sequencing AND Homo sapiens[Organism] AND gse[Entry Type]`
  - `mantle cell lymphoma[Title/Summary] AND (single-cell OR scRNA-seq OR 10x) AND gse[Entry Type]`
  - `mantle cell lymphoma AND RNA-seq AND Homo sapiens[Organism] AND gse[Entry Type]`
- **LBCL / DLBCL scRNA-seq:**
  - `diffuse large B-cell lymphoma AND single-cell RNA-seq AND Homo sapiens[Organism] AND gse[Entry Type]`
  - `large B cell lymphoma tumor single cell transcriptome patients AND gse[Entry Type] AND Homo sapiens[Organism]`
  - `("diffuse large B-cell lymphoma" OR DLBCL) AND ("single-cell RNA" OR scRNA-seq) AND ("tumor" OR "lymph node") AND Homo sapiens[Organism] AND gse[Entry Type]`
  - `nodal B-cell lymphoma AND single-cell AND gse[Entry Type]`
- **R/R B-ALL & Post-CAR-T Relapse scRNA-seq:**
  - `B-cell acute lymphoblastic leukemia AND single-cell RNA-seq AND relapse AND Homo sapiens[Organism] AND gse[Entry Type]`
  - `acute lymphoblastic leukemia AND single cell RNA-seq AND Homo sapiens[Organism] AND gse[Entry Type]`
  - `B-ALL AND relapse AND single-cell AND gse[Entry Type]`
  - `acute lymphoblastic leukemia CAR T relapse CD19 negative single-cell AND gse[Entry Type]`
  - `ETV6-RUNX1 AND single cell AND gse[Entry Type]`
- **Normal Human B-Cell Development:**
  - `human bone marrow AND B cell progenitors AND single-cell AND gse[Entry Type]`
  - `human B cell development AND single cell AND Homo sapiens[Organism] AND gse[Entry Type]`
  - `plasma cells AND single-cell RNA-seq AND human AND bone marrow AND gse[Entry Type]`
  - `tonsil AND single-cell AND B cells AND Homo sapiens[Organism] AND gse[Entry Type]`

### 2.2 CZ CELLxGENE Collection Keywords
- Filtered all `414` live collections for: `lymphoma`, `dlbcl`, `mantle`, `b-all`, `acute lymphoblastic`, `tonsil`, `bone marrow`, `fetal bone marrow`, `immune cells across tissues`, `tabula sapiens` (`26` collections matched; top 5 inspected in full).

### 2.3 EBI BioStudies Queries
- `"diffuse large B-cell lymphoma" AND "single-cell"`
- `"mantle cell lymphoma" AND "single-cell"`
- `"B-cell acute lymphoblastic leukemia" AND "single-cell"`

---

## 3. Screening, Inclusion & Exclusion Criteria

- **Minimum Inclusion Gates:** (1) *Homo sapiens* primary patient or healthy donor tissue; (2) explicit disease or normal B-cell lineage identity; (3) measurable primary (`CD19`, `MS4A1`, `CD22`) and/or conditional secondary targets (`TNFRSF13C`, `CD79B`, `ROR1`, `CD37`); (4) verifiable accession and primary source; (5) sample/donor metadata present; (6) raw counts or reproducible processed matrices openly accessible (or explicitly tracked as controlled-access `PENDING_DATA_ACCESS`).
- **Automatic Exclusions:** Cell lines (`GSE162234`), non-human cohorts, CD19-depleted samples for B-cell target quantification (`GSE184031`), TME/LME-only or PBMC-only objects lacking malignant tumor B cells (`CELLXGENE_LBCL_LME_2025`, `GSE267097`), and follicular lymphoma (excluded from main LBCL analyses).
- **Local Resource Guardrail:** Local workstation has `18 GiB` free disk space and `8 GB` RAM; any archive `> 2 GB` (`GSE241405` `7.66 GB`, `CELLXGENE_LBCL_LME_2025` `6.51 GB`) is flagged for explicit user confirmation before any download in Stage 4.
