# Translational Pharmacology of ERBB2 (HER2) Across Breast, Gastroesophageal, and Exon-20 Mutant NSCLC

Not yet passed internal AI review.

[![Source and artifact checks](https://github.com/jmbailey-bio/ERBB2/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/ERBB2/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey (`Independent Researcher`, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Date:** December 7, 2026 | **Target:** *ERBB2* (*HER2*, `ENSG00000141736`, UniProt `P04626`)  
**Preprint PDF:** [ERBB2_Translational_Pharmacology_Preprint.pdf](ERBB2_Translational_Pharmacology_Preprint.pdf) | **Preprint DOI:** [10.5281/zenodo.24926091](https://doi.org/10.5281/zenodo.24926091)

## Study Overview

This repository provides the standalone computational code, empirical CSV tables, 300-DPI figures, and compiled preprint manuscript for a five-modality translational pharmacology investigation of *ERBB2* (*HER2*) spanning breast cancer, gastroesophageal adenocarcinoma (GEA), and *ERBB2* exon-20 mutant non-small cell lung cancer (NSCLC):

1. **Functional Genomics ([depmap_erbb2_analysis.py](depmap_erbb2_analysis.py)):** Open Targets Platform `26.09` (`DepMap 2026Q1`, `N = 1,208` models; release metadata pinned offline in `.cache/depmap/ot_release_meta.json`) paired with Broad DepMap `24Q4` metadata (`1,192` matched; `16` unmatched models disclosed), Cellosaurus donor-deduplicated sensitivity (`44 → 40` unique donors), dual *PIK3CA*-wild-type co-dependency audits (*PIK3CA* hotspot-negative `n = 30`, `q = 1.90 × 10⁻⁵`; strict any-protein-change-excluded *PIK3CA*-WT excluding `J82` `p.P124L`, `n = 29 vs. 1,024`, median `−0.723`, `q = 2.30 × 10⁻⁵`), obligate *ERBB3* heterodimer coupling (within-Breast `r = −0.754`, `q = 4.62 × 10⁻⁴`), complete 11-construct / 13-spacer Avana/Humagne/KY sgRNA audit (exporting Humagne dual-guide `sgRNA2`/`GenomeAlignment2`), CRL4 adaptor *DDB1* (`100.0%` CommonEssential), and *CRBN* (`0.0%`) vs. *VHL* (`84.1%` 2D normoxic culture artifact) / *CUL2* (`45.5%` vs. `64.7%`, `q = 0.0262`) E3-ligase asymmetry.
2. **Multi-Cohort Human Bulk RNA-Seq & `CellGemma` Audit ([geo_erbb2_rnaseq_audit.py](geo_erbb2_rnaseq_audit.py)):** Re-analysis of five peer-reviewed NCBI GEO cohorts (`GSE252799`, `GSE181673`, `GSE245851`, `GSE304195`, `GSE231525`; **`N = 48` unique human GSM samples across 6 cell-line models** forming 9 biological-replicate contrasts) quantifying acute catalytic MAPK/ETS collapse, compensatory *ERBB3* (`+0.24` to `+2.28`, significant in `5/6` acute/DTP TKI contrasts), variable *CRBN* (`+0.22` to `+1.03`, significant in `2/6` GI contrasts), non-universal *HK2* (`+0.64` in SK-BR-3), orthogonal T-DXd Top1i DNA-damage signaling (`CDKN1A` `+1.37*`, `ABCG2` `+0.74*`), and both 54-gene panel (`0.0–30.0%` recall) and genome-wide (~505-gene) directional concordance auditing of five tracked zero-shot `CellGemma` (`e4b`) runs ([cellgemma_erbb2_predictions.json](cellgemma_erbb2_predictions.json)).
3. **Indication-Stratified Primary FDA FAERS (`2021Q1–2026Q3`) & 2026 Labels ([faers_erbb2_analysis.py](faers_erbb2_analysis.py)):** `N = 8,356,689` deduplicated cases (`50,501` FDA-deleted cases and `1,146` `ROLE_COD = DN` Drug-Not-Administered rows excluded) across versioned Indication Dictionary v2.0 strata: `Breast-only` (`N = 142,741`, 98.3% `INDI_DRUG_SEQ`-to-PS linkage), `NSCLC-only` (`N = 55,842`, 98.5% linkage), and `GEA-only` (`N = 13,506`, 98.4% linkage; strict Gastric/GEJ sensitivity `N = 11,986`) across 11 HER2 modalities (including `margetuximab`, `n = 40`). Quantifies T-DXd ILD (`ROR = 6.74` Breast, `4.20` GEA, `2.98` NSCLC; NSCLC vs. Breast `OR = 1.52`, Japan-stratified Mantel–Haenszel `OR = 1.46`), pooled vs. contemporaneous calendar-window NSCLC zongertinib vs. T-DXd (`2021–2026Q3` ILD `OR = 0.34, q = 0.0273` → `2025–2026Q3` `OR = 0.43, p = 0.0936` NS → `2026Q1–Q3` `OR = 0.63, p = 0.429` null; `2025–2026Q3` diarrhea `OR = 8.76, q = 1.06 × 10⁻⁵`), Breast T-DXd vs. T-DM1 polarity inversion, neratinib vs. tucatinib diarrhea (`OR = 2.98` composite / `OR = 3.27` diarrhea-PT-only), yearly Weber (`2021–2026Q3`) and Japan vs. non-Japan sensitivities, and offline verification of 10 version-pinned 2026 NIH DailyMed SPL XML labels ([faers_erbb2_label_manifest.csv](faers_erbb2_label_manifest.csv)).
4. **3D Structural Biology, Crystal-Lattice SASA & ECD Interfaces ([pdb_erbb2_structure_sasa.py](pdb_erbb2_structure_sasa.py)):** 14 RCSB PDB structures (`1.48–7.50 Å`) demonstrating `2.64–2.78 Å` HER2 `Ser783:OG` hydrogen bonds in `8VB5` (tucatinib) and `8U8X` (`W9N` compound 27) vs. active `αC`-in WT-EGFR engagement (`2.95 Å` `Lys745–Glu762`, `4.87 Å` from `Cys775:SG`) by sevabertinib (`9QXN`), full space-group + neighboring unit-cell crystal-lattice packing SASA occlusion (`16.09 Å²` `8VB5`, `6.04 Å²` `8U8X`, `58.22 Å²` `7PCD`; `0.00 Å²` `3PP0`/`3RCD`/`7JXH`/`9QXN`), centroid-ray and valence-bond-axis exit clearances, C-lobe-aligned maximum Cα displacements, `_struct_ref_seq`-verified UniProt `P04626` ECD interfaces (`7MN8` HER2 chain B `2,384.9 Å²` total / `1,563.4 Å²` pairwise vs. HER3 chain A), and 9 `NZ`-resolved cytoplasmic lysines within `30 Å` of tucatinib `C2`.
5. **Standalone Stereodefined RDKit PROTAC Validation ([validate_erbb2_protacs_rdkit.py](validate_erbb2_protacs_rdkit.py)):** Eight external clinical/crystal benchmarks (`8/8` InChIKey-verified, including complete RCSB CCD `W9N` `HOVNOYPBTGQGSF-JKHIJQBDSA-N`) and eight crystal-anchored, `PAINS = 0`, `hemiaminal = 0`, `0`-unassigned-stereocenter, heuristic `BasN (pH 7.4) = 0` HER2 PROTAC blueprints (`ERBB2-PROTAC-1..8`), including four `(*S*)-CRBN` oral-bRo5 leads (`MW 750.8–885.0 Da`, `TPSA 192.7–198.7 Å²`; `trans`-1,3-cyclobutane PROTAC-5 and `(4R)`-3,3-difluoropiperidine PROTAC-7) and four modern-CIP `Hyp(2S,4R)/tLeu(S)` VHL parenteral comparators with exact graph-computed shortest-path linker lengths (`5–9` heavy atoms), passing `11/11` standalone negative-control unit tests.

## Reproducibility

```bash
python3 depmap_erbb2_analysis.py
python3 geo_erbb2_rnaseq_audit.py
python3 faers_erbb2_analysis.py
python3 pdb_erbb2_structure_sasa.py
python3 validate_erbb2_protacs_rdkit.py
python3 make_erbb2_figures.py
python3 build_pdf.py
```

All tracked figure scripts read exclusively from tracked root CSVs (`16` CSV files). All five pillar scripts replay 100% offline with zero network calls once primary downloads are cached in `.cache/` (gitignored).

## Primary Input Provenance, Checksums & Runtime Dependencies

- **Reference Runtime:** Python `3.12.16` | `pandas 3.1.2` | `numpy 2.5.5` | `scipy 1.18.1` | `matplotlib 3.11.2` | `rdkit 2026.09.3` | `pymupdf 2.2` | `markdown 3.11.4` | `Pillow 13.0.0` | Headless Chrome PDF engine.
- **Primary Source Versions & Key SHA-256 Fingerprints (16-hex prefix of `.cache/` primary inputs):**
  - Open Targets Platform `26.09` (`DepMap 2026Q1` GraphQL manifest): `ot_release_meta.json` (`78e9632fc43ab86e`)
  - Broad DepMap `24Q4`: `Model.csv` (`b7a0c1385e6cef30`), `OmicsSomaticMutations.csv` (`92e86ab6a8457ef9`), `OmicsAbsoluteCNGene.csv` (`5f530c797bf12bce`), `CRISPRInferredCommonEssentials.csv`, `AvanaGuideMap.csv`, `HumagneGuideMap.csv`, `KYGuideMap.csv`
  - NCBI GEO Bulk RNA-Seq: `GSE252799`, `GSE181673`, `GSE245851`, `GSE304195`, `GSE231525` (`48` unique GSMs)
  - FDA FAERS QDE ASCII ZIPs: 23 consecutive quarterly releases `2021Q1–2026Q3` (`faers_ascii_2021q1.zip` through `faers_ascii_2026q3.zip`)
  - NIH DailyMed 2026 SPL XMLs: 10 version-pinned XML records audited in [faers_erbb2_label_manifest.csv](faers_erbb2_label_manifest.csv)
  - RCSB PDB mmCIF & CCD: 14 structures (`8VB5` `ab7e8439c86636b3`, `8U8X` `6ce23e806435175d`, `7PCD` `3dc65cdab9441816`, `9QXN` `f8e740b2368f743d`, `7MN8` `da047fa40d3db49c`, plus `3PP0`, `3RCD`, `7JXH`, `1N8Z`, `1S78`, `8FFJ`, `8PWH`, `8VQE`, `9L1S`) and CCD `W9N.cif` (`b7bd6c01a6548be5`)

## License

MIT License — see [LICENSE](LICENSE).
