# Translational Pharmacology of ERBB2 (HER2) Across Breast, Gastric/GEJ, and Exon-20 Mutant NSCLC

[![Verified Reproducible](https://github.com/jmbailey-bio/ERBB2/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/ERBB2/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey (`Independent Researcher`, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Date:** December 7, 2026 | **Target:** *ERBB2* (*HER2*, `ENSG00000141736`, UniProt `P04626`)  
**Preprint PDF:** [ERBB2_Translational_Pharmacology_Preprint.pdf](ERBB2_Translational_Pharmacology_Preprint.pdf) | **Preprint DOI:** `Pending Zenodo Publication`

## Study Overview

This repository provides the complete, standalone computational code, empirical CSV tables, 300-DPI figures, and compiled preprint manuscript for a five-modality translational pharmacology investigation of *ERBB2* (*HER2*) spanning breast cancer, gastric/gastroesophageal junction (GEJ) adenocarcinoma, and *ERBB2* exon-20 mutant non-small cell lung cancer (NSCLC):

1. **Functional Genomics ([depmap_erbb2_analysis.py](depmap_erbb2_analysis.py)):** Open Targets Platform `26.09` (`DepMap 2026Q1`, `N = 1,208` models) paired with Broad DepMap `24Q4` metadata (`1,192` matched; `16` newly added `2026Q1` IDs disclosed), Cellosaurus donor-deduplicated sensitivity (`44 → 40` unique donors), `PIK3CA`-wild-type co-dependency analysis (`PIK3CA` `q = 1.90 × 10⁻⁵`, obligate `ERBB3` within-Breast `r = −0.754`), and `CRBN` (`0.0%`) vs. `VHL` (`84.1%`) E3-ligase asymmetry.
2. **Multi-Cohort Human Bulk RNA-Seq & `CellGemma` Audit ([geo_erbb2_rnaseq_audit.py](geo_erbb2_rnaseq_audit.py)):** Re-analysis of five peer-reviewed NCBI GEO cohorts (`GSE252799`, `GSE181673`, `GSE245851`, `GSE304195`, `GSE231525`; `N = 51` human samples, 9 contrasts) quantifying conserved MAPK/ETS collapse, universal compensatory `+ERBB3` (`+0.83` to `+2.28`) and `+CRBN` (`+0.48` to `+1.03`) induction under catalytic TKIs, orthogonal T-DXd Top1i DNA-damage signaling (`CDKN1A` `+1.37`, `ABCG2` `+0.74`), and systematic `-ERBB3` / T-DXd inversion in tracked zero-shot `CellGemma` (`e4b`) predictions ([cellgemma_erbb2_predictions.json](cellgemma_erbb2_predictions.json)).
3. **Indication-Stratified Primary FDA FAERS (`2021Q1–2026Q3`) & 2026 Labels ([faers_erbb2_analysis.py](faers_erbb2_analysis.py)):** `N = 8,356,689` deduplicated cases (`50,501` FDA-deleted cases removed) across `Breast_Cancer_Only` (`N = 144,928`), `NSCLC_Only` (`N = 56,427`), and `Gastric_GEJ_Only` (`N = 13,953`) cohorts, contrasting T-DXd ILD (`ROR = 6.70` Breast, `4.16` Gastric, `3.06` NSCLC; NSCLC vs. Breast `OR = 1.55`), head-to-head NSCLC zongertinib vs. T-DXd (`ILD OR = 0.32`, `DILI OR = 2.97`, `Diarrhea OR = 7.57`), Breast T-DXd vs. T-DM1 polarity inversion, neratinib vs. tucatinib diarrhea (`OR = 3.03`), early sevabertinib/zanidatamab signals, yearly Weber (`2021–2026Q3`) and Japan vs. non-Japan sensitivity, and verbatim 2026 NIH DailyMed XML labels.
4. **3D Structural Biology & Biological-Assembly SASA ([pdb_erbb2_structure_sasa.py](pdb_erbb2_structure_sasa.py)):** 14 RCSB PDB structures (`1.48–7.50 Å`) demonstrating `2.64–2.78 Å` HER2 `Ser783:OG` hydrogen bonds in `8VB5` (tucatinib) and `8U8X` (`BI-W9N`) vs. active `αC`-in WT-EGFR binding (`2.95 Å` `Lys745–Glu762`, `4.87 Å` from `Cys775:SG`) by sevabertinib (`9QXN`), `0.0 Å²` ASU crystal-packing occlusion, and 9 `NZ`-resolved cytoplasmic lysines within `30 Å` of tucatinib `C2`.
5. **Standalone RDKit PROTAC Validation ([validate_erbb2_protacs_rdkit.py](validate_erbb2_protacs_rdkit.py)):** Eight clinical/crystal benchmarks (100% InChIKey-verified) and eight crystal-anchored, `PAINS = 0`, `BasN_pH7.4 = 0` HER2 PROTAC blueprints (`ERBB2-PROTAC-1..8`), including four oral-bRo5 CRBN leads (`MW 750.8–885.0 Da`, `TPSA 192.7–198.7 Å²`) and four modern-CIP `Hyp(2S,4R)/tLeu(S)` VHL anti-escape degraders, passing all 8/8 standalone negative-control unit tests.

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

All tracked figure scripts read exclusively from tracked root CSVs. Large primary downloads (DepMap 24Q4 CSVs, FAERS quarterly ASCII ZIPs, GEO matrices, PDB `.cif` files) are cached locally in `.cache/` (gitignored).

## License

MIT License — see [LICENSE](LICENSE).
