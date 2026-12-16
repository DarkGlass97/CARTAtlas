# CARTAtlas v1.0.0 — Public Summary

CARTAtlas is an open-source, 100% dry-lab bioinformatics atlas examining `CD19`, `MS4A1` (`CD20`), and `CD22`—plus four evidence-gated secondary candidates (`TNFRSF13C`, `CD79B`, `ROR1`, `CD37`)—across LBCL, MCL, and R/R B-ALL.

Integrating `31,426` independent primary single cells, `37` bulk microarrays, and `280,874` total cells across primary and complementary cohorts, CARTAtlas separates RNA detection, CITE-seq surface ADT (`Jardine 2021`, `GSE153358`), normal-tissue RNA/IHC (`GTEx v10`, `HPA v26.0`), and theoretical variant impact (`32,300` AlphaMissense, `9,000` AlphaGenome SNVs) without composite ranking scores. Every table and figure is traceable by SHA-256 checksums and validated by deterministic offline tests.

CARTAtlas is strictly for dry-lab research and education, not clinical decision-making. RNA expression does not prove surface antigen positivity or dual-target CAR superiority, and computational variant scores reflect theoretical saturation models rather than observed tumour mutations. Source code is MIT-licensed; upstream datasets remain governed by their respective academic and research-only terms.
