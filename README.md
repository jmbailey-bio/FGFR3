# 5'-Kinase Functional Genomics, Multi-Cohort Transcriptomics, Indication-Stratified Pharmacovigilance, and Structure-Guided Isoform-Selective PROTAC Design Hypotheses for Oncogenic *FGFR3*

Not yet passed internal AI review.

**Preprint DOI:** [10.5281/zenodo.24932101](https://doi.org/10.5281/zenodo.24932101)

[![Verified Reproducible](https://github.com/jmbailey-bio/FGFR3/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/FGFR3/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey (Independent Researcher)  
**ORCID:** [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Target:** Human Fibroblast Growth Factor Receptor 3 (*FGFR3*; Ensembl `ENSG00000068078`, UniProt `P22607`, Chr4p16.3)  
**Date:** December 7, 2026  
**Preprint:** [FGFR3_Translational_Pharmacology_Preprint.pdf](FGFR3_Translational_Pharmacology_Preprint.pdf) ([Markdown source](FGFR3_Translational_Pharmacology_Preprint.md))  
**License:** CC-BY-4.0 / MIT

---

## Executive Summary

This repository contains all offline-deterministic Python analysis pipelines, primary-source empirical CSV tables, archived zero-shot `CellGemma` perturbation outputs, 300-DPI publication figures, and the compiled preprint PDF for a multi-modal translational pharmacology investigation of oncogenic *FGFR3* across five primary-data modalities:

1. **5'-Kinase sgRNA Architecture, Exact Donor Deduplication & Expression-Gated Addiction (`Open Targets 26.12`, `N = 1,361` Unique Models / `1,310` Deduplicated Clusters [`1,160` Documented `24Q4` `PatientID` Donors + `150` Post-24Q4 Model-ID Fallbacks]; `Broad DepMap 24Q4`):**
   - Unlike 3'-kinase fusions (*RET*, *ALK*), **13/13 (100.0%)** physical Broad/Sanger DepMap sgRNAs (`4` Avana, `4` Humagne across `2` dual-guide constructs, `5` KY) cut retained *FGFR3–TACC3* exons upstream (`−1,490` to `−7,633 bp`) of the Exon-17 breakpoint (`chr4:1,806,934`). However, `1/4` Humagne guide (`Set C g2`, `chr4:1,803,694`) maps inside mesenchymal `FGFR3-IIIc` Exon 8c and misses epithelial urothelial `FGFR3-IIIb` (`12/13`). Exons 9–17 (transmembrane + intracellular kinase domain) are 100% identical between `FGFR3-IIIb` (`808 aa`) and `FGFR3-IIIc` (`806 aa`).
   - Exact donor deduplication collapses duplicate-patient sublines `RT-112` (`−0.9911`) and `RT112/84` (`−0.8711`, `PatientID = PT-ESM25t`, Cellosaurus `derived-from: RT-112 [CVCL_1670]`), reducing essential counts from `10/1,361` (`0.73%`) to `9/1,310` clusters (`0.69%`; `8/1,160` documented `PatientID` donors) and shifting urothelial altered-versus-WT Mann–Whitney significance from `p = 0.0192` to `p = 0.0742`.
   - Within *FGFR3*-altered models (`N = 18`), CRISPR addiction is strictly expression-gated (`Spearman ρ = −0.7523`, `p = 3.16 × 10⁻⁴`; `ρ = −0.7647` excluding `LP-1`), peaking in strictly *FGFR3*-high `t(4;14)` myeloma (`N = 4`, `75.0%` essential `< −0.5`, median `−0.9909`, `p = 5.16 × 10⁻⁴`; `60.0%` across all `N = 5` `t(4;14)` lines including *FGFR3*-low `IGH–NSD2` line `LP-1`, `p = 0.0103`; `NSD2` `0.0%` essential in 2D CRISPR). `CRBN` is `0.15%` essential pan-cancer (`0.00%` urothelial and myeloma) versus 2D-normoxia `VHL` `75.39%` (paired Wilcoxon `p = 1.70 × 10⁻²²⁰`; caveated for normoxic HIF1α stabilization).

2. **Seven-Cohort Human *FGFR3*-Altered Transcriptomics (`12` Contrasts, `64` Unique Analyzed Profiles) & Verbatim Archived `CellGemma` Audit:**
   - Re-analysis of `GSE89127`, `GSE201395`, `GSE125547`, `GSE84732`, `GSE278672`, `GSE92651`, and `GSE157089` establishes conserved MAPK/PEA3 collapse (`DUSP6` `−2.44` to `−6.05`, `ETV5` `−1.25` to `−5.59` `log₂FC`), luminal urothelial differentiation (`UPK2` `+1.14` to `+3.38`), and universal **`ERBB3` adaptive rebound (`+1.23` to `+2.03` `log₂FC`)** across all four canonical acute/siRNA cohorts (blunted by `THZ1` `+1.70 → +0.58`, inverted `−0.35` in `GSE157089` `S249C` gain-of-function). In `ERBB3`-low (`0.066` FPKM) `MGH-U3` (`GSE278672`), erdafitinib induces rapid **`EGFR` bypass (`+1.60`, `3.5×`)** with `CDKN1A` `+1.84`, `FGFR3` `−0.44` (`−1.51` in `COPA-KO`), and `DUSP6` `+2.69`.
   - Auditing five archived zero-shot `CellGemma-e4b` runs (`cellgemma_fgfr3_predictions.json`) reveals `79.9%–100.0%` DEG concordance on canonical cohorts driven by `100.0%` E2F cell-cycle arrest concordance, alongside `0/10–2/10` MAPK/PEA3 recall, same-run opposing-sign conflicts on `ERBB3` (`erdafitinib` rank 6 `−` vs. 477 `+`; `FGFR3 PROTAC` rank 2 `−` vs. 209 `+`), and collapse to `28.95%–47.37%` in `EGFR`-bypass `MGH-U3`.

3. **27-Quarter Primary-Source FDA FAERS (`2020Q1–2026Q3`, `N = 9,779,939` Deduplicated Cases; `60,429` Matched Deletions Purged; `ROLE_COD == 'DN'` Excluded), Active-Comparator Stratification & Verbatim DailyMed SPL Labels:**
   - In cancer-restricted `Urothelial_Bladder_Only` (`N = 16,433`; `97.5%` erdafitinib PS-linked), erdafitinib (`BALVERSA`, v14 Nov 17, 2025, `N = 314`) separates sharply from enfortumab vedotin (`PADCEV`, v18 Aug 17, 2026 Boxed Warning, `N = 4,194`) on hyperphosphatemia (`ROR 230.99` [86.52–616.89]; H2H `OR 300.52`), nail/onycholysis (`ROR 125.82`; `OR 130.96`), and strict RPED/CSR/retinopathy (`ROR 71.21`; `OR 85.25`) while sparing `PADCEV` SCAR/SJS-TEN (`OR 0.19`) and neuropathy/hyperglycemia (`OR 0.18`).
   - Within cancer-restricted biliary CCA (`N = 7,996`), covalent futibatinib (`LYTGOBI`, v9 Nov 9, 2026, `N = 106`) exhibits **`3.2×` higher hyperphosphatemia reporting odds** (`2.58×` rate ratio) than reversible pemigatinib (`PEMAZYRE`, v17 Jun 15, 2026, `N = 440`; `30.84%` vs. `11.99%`, `OR 0.31`, `q = 4.20 × 10⁻⁵`), and `4.8×` higher global odds than erdafitinib (`25.00%` vs. `6.55%`, `OR 0.21`, `q = 1.44 × 10⁻¹¹`, caveated for indication/Weber/PD-titration confounding). Global PS trajectories capture the `7.4×` `EV-302`/perioperative `PADCEV` surge (`231 → 1,700/yr`), `65.4%` global `BALVERSA` contraction (`240 → 83/yr`, despite a `2026` urothelial-only rebound), and `TRUSELTIQ` extinction (`0` in `2024–2026`).
   - Strictly disjoint DDIs highlight `Erda + CYP2C9/3A4i` hospitalization (`OR 8.09`, `p = 0.0031`; `0/9` complete `THER` dates), `Erda + EV` neuropathy (`OR 45.33`, `q = 7.43 × 10⁻⁴`) and nominal skin/PPE (`OR 7.51`, `q = 0.112`), `Erda + Phosphate Binder` reporting suppression (`0/17` hyperphosphatemia), and `Erda + Statin` null acute endpoints (`OR 1.35/1.25`) alongside chronic nail/stomatitis ascertainment bias (`OR 2.53/2.26`).

4. **16-Structure Atomic-Resolution Human FGFR3 & FGFR1 Atlas (`1.40–2.94 Å`) & Standalone RDKit PROTAC Design Hypotheses:**
   - Kabsch alignment to experimental FGFR3 `V555M` (`8UDV`) confirms that all four approved/clinical pan-FGFR TKIs clash with `Met555` (`5EW8` erdafitinib `2.42 Å`, `3TT0` infigratinib `2.56 Å`, `6MZQ` futibatinib pre-covalent reversible mode `2.60 Å`, `7WCL` pemigatinib `2.77 Å`), whereas isoform-selective scaffolds completely clear `Met555` while engaging FGFR3-specific `Ala559` (`9CD7` dabogratinib/`TYRA-300` `5.39 Å`, `12WW` vepugratinib/`LOXO-435` `6.10 Å`, `9VMB`/`9VM9` covalent `10t`/`10s` `6.44–6.45 Å`), and lie `7.61–8.45 Å` from molecular-brake `Asn540`. Full crystallographic lattice-packing ablation via `gemmi` identifies solid-state crystal burial on `9CD7` (`−53.40 Å²` NCS) and `12WW` (`−53.37 Å²` symmetry mate) while confirming unobstructed monomeric host-chain exit channels (`9CD7 N6→S1` `8.10 Å` bond / `8.64 Å` centroid clearance at `+6 Å`, `8` resolved-`NZ` surface lysines).
   - Standalone RDKit validation (`13/13` unit tests passing, enforcing authentic C4-`(S)`-lenalidomide and `(2S,4R)`-VH032 and rejecting C5/C7 regioisomers; `0` PAINS, `0` labile alerts, `0` unassigned stereocenters, explicit Brenk motif disclosure) defines six **computational PROTAC design hypotheses** led by `FGFR3-DEG-2` (`TYRA300-9CD7-N6-Azet-CRBN`, `MW 864.75 Da`, `cLogP 4.41`, `TPSA 183.26 Å²`, `HBD 2`, `BasN 0`, `InChIKey: XPGWMPNJBXCLGC-NHRFMIRVSA-N`) and matched VHL pair `FGFR3-DEG-3` (`KGFLUPHLJJMNJX-YJSVHRJCSA-N`), plus Series B `9VMB` reversible CRBN/VHL degraders (`FGFR3-DEG-4`/`5`) and `5EW8` comparator (`FGFR3-DEG-6`).

---

## Repository Contents

| Category | Files | Description |
| :--- | :--- | :--- |
| **Preprint** | `FGFR3_Translational_Pharmacology_Preprint.md`, `FGFR3_Translational_Pharmacology_Preprint.pdf`, `build_pdf.py` | Complete manuscript (6 tables, 4 embedded 300-DPI figures, 51 live-verified references) and Chrome-headless PDF compiler with automated HTTPS link-hygiene verification |
| **Module 1 (DepMap)** | `depmap_fgfr3_analysis.py`, `depmap_fgfr3_sgrna_audit.csv`, `depmap_fgfr3_models_summary.csv`, `depmap_fgfr3_lineage_summary.csv`, `depmap_fgfr3_codependencies.csv` | Open Targets `26.12` (`N = 1,361`), Broad DepMap `24Q4` metadata & 13/13 physical guides, Ensembl GRCh38 `FGFR3` exon-17/8c/IIIb-IIIc invariance, Cellosaurus curation |
| **Module 2 (GEO & `CellGemma`)** | `geo_fgfr3_rnaseq_audit.py`, `cellgemma_fgfr3_predictions.json`, `geo_fgfr3_cohort_metadata.csv`, `geo_fgfr3_rnaseq_summary.csv`, `cellgemma_fgfr3_concordance_audit.csv` | Seven human *FGFR3*-altered GEO transcriptomic cohorts (`12` contrasts, `64` unique analyzed profiles) and directional/conflict audit of 5 verbatim `CellGemma-e4b` runs |
| **Module 3 (FAERS & SPL)** | `faers_fgfr3_analysis.py`, `faers_fgfr3_cohort_demographics.csv`, `faers_fgfr3_disproportionality.csv`, `faers_fgfr3_head_to_head.csv`, `faers_fgfr3_ddi_summary.csv`, `faers_fgfr3_temporal_trends.csv`, `faers_fgfr3_label_audit.csv` | 27-quarter (`2020Q1–2026Q3`) deduplicated FDA FAERS ASCII pipeline (`N = 9,779,939`), cancer-restricted disjoint strata & DDIs, verbatim 2025–2026 DailyMed XML labels |
| **Module 4 & 5 (PDB & RDKit)** | `pdb_fgfr3_structure_sasa.py`, `fgfr3_pdb_sasa_summary.csv`, `fgfr3_pdb_exit_vectors.csv`, `fgfr3_pdb_lysines.csv`, `validate_fgfr3_protacs_rdkit.py`, `fgfr3_protac_candidates.csv` | 16-crystal Kabsch `V555M` superposition, `gemmi` NCS/symmetry lattice-packing SASA ablation, dual exit-vector clearance, resolved-`NZ` lysines, and 13-test RDKit validation |
| **Figures** | `make_fgfr3_figures.py`, `figures/fig1_fgfr3_depmap_architecture.png`, `figures/fig2_fgfr3_transcriptomics_cellgemma.png`, `figures/fig3_fgfr3_faers_safety.png`, `figures/fig4_fgfr3_structure_protac.png` | Publication-grade 300-DPI figures rendered strictly from tracked CSV tables |
| **Metadata & CI** | `CITATION.cff`, `.gitignore`, `.github/workflows/verify.yml` | Citation metadata and automated Python syntax, portability, and deliverable checks |

---

## Reproduction

All pipelines auto-populate a gitignored `.cache/` directory from public APIs (Open Targets GraphQL, Ensembl REST, Cellosaurus REST, NCBI GEO FTP, FDA FAERS QDE, NIH DailyMed REST, and RCSB PDB), execute 100% offline-deterministically once cached, and contain zero hardcoded local filesystem paths.

```bash
# 1. Create a Python 3.12 virtual environment and install dependencies
python3 -m venv .cache/venv
source .cache/venv/bin/activate
pip install numpy scipy pandas matplotlib statsmodels rdkit pymupdf markdown requests biopython gemmi pillow openpyxl

# 2. Run all five analytical pipelines (regenerates all tracked CSVs)
python3 depmap_fgfr3_analysis.py
python3 geo_fgfr3_rnaseq_audit.py
python3 faers_fgfr3_analysis.py
python3 pdb_fgfr3_structure_sasa.py
python3 validate_fgfr3_protacs_rdkit.py

# 3. Regenerate all four 300-DPI figures from tracked CSVs and compile the preprint PDF
python3 make_fgfr3_figures.py
python3 build_pdf.py
```

---

## Citation

If you use these analyses, tables, or reproducible scripts, please cite this repository via [`CITATION.cff`](CITATION.cff):

> Bailey JM. 5'-Kinase Functional Genomics, Multi-Cohort Transcriptomics, Indication-Stratified Pharmacovigilance, and Structure-Guided Isoform-Selective PROTAC Design Hypotheses for Oncogenic *FGFR3*. 2026. Repository: https://github.com/jmbailey-bio/FGFR3
