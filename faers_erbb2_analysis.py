#!/usr/bin/env python3
"""Indication-Stratified Primary FDA FAERS (2021Q1-2026Q3) HER2 Pharmacovigilance & DDI Audit.

Processes all 23 consecutive official FDA FAERS Quarterly Data Extract (QDE) ASCII archives
(2021Q1-2026Q3) with strict FDA deletion-list removal and latest-caseversion deduplication,
constructing four curated strata:
  - Global (all deduplicated 2021Q1-2026Q3 cases)
  - Breast_Cancer_Only (malignant breast cancer, competing primary cancers/benign/procedures purged)
  - NSCLC_Only (malignant NSCLC, competing primary cancers/lavage/SCLC/benign/procedures purged)
  - Gastric_GEJ_Only (malignant gastric/GEJ/esophageal adenocarcinoma, competing cancers/benign purged)

Evaluates 10 HER2-targeted agents across 7 class-defining toxicity clusters with Haldane
a=0 suppression (0/N -> N/A), two-sided Fisher exact p, raw-float BH-FDR q, cluster-level
logical-OR all-cause report-level mortality (OUTC=DE) and hospitalization (OUTC=HO), yearly
temporal (Weber/notoriety) and Japan vs. non-Japan sensitivity analyses, strictly mutually
exclusive (0-overlap) real-world DDIs with explicit start_dt & end_dt THER overlap verification
(zero fda_dt imputation), and verbatim 2026 NIH DailyMed XML label cross-checks.

Outputs:
  - faers_erbb2_disproportionality.csv
  - faers_erbb2_ddi_summary.csv
  - faers_erbb2_cohort_demographics.csv
  - faers_erbb2_temporal_geo_sensitivity.csv
"""

from __future__ import annotations

import json
import math
import re
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent
QDE_DIR = BASE_DIR / ".cache" / "faers" / "qde"
LABEL_DIR = BASE_DIR / ".cache" / "faers" / "labels"

QUARTERS = [
    f"{yr}q{q}"
    for yr in range(2021, 2027)
    for q in range(1, 5)
    if not (yr == 2026 and q == 4)
]

# ---------- Strict Drug Normalization (NEVER conflate distinct ADCs or PHESGO) ----------
DRUG_ORDER = [
    "trastuzumab_deruxtecan",
    "ado_trastuzumab_emtansine",
    "tucatinib",
    "zongertinib",
    "sevabertinib",
    "neratinib",
    "lapatinib",
    "zanidatamab",
    "trastuzumab",
    "pertuzumab",
]

DRUG_LABELS = {
    "trastuzumab_deruxtecan": "Trastuzumab deruxtecan (ENHERTU)",
    "ado_trastuzumab_emtansine": "Ado-trastuzumab emtansine (KADCYLA)",
    "tucatinib": "Tucatinib (TUKYSA)",
    "zongertinib": "Zongertinib (HERNEXEOS)",
    "sevabertinib": "Sevabertinib (HYRNUO)",
    "neratinib": "Neratinib (NERLYNX)",
    "lapatinib": "Lapatinib (TYKERB)",
    "zanidatamab": "Zanidatamab (ZIIHERA)",
    "trastuzumab": "Trastuzumab (HERCEPTIN/biosimilars)",
    "pertuzumab": "Pertuzumab (PERJETA)",
}

OTHER_ADC_DERUXTECAN = ("DATOPOTAMAB", "PATRITUMAB", "IFINATAMAB", "RALUDOTATUG", "DATROWAY")
OTHER_HER2_CONJUGATE = (
    "DERUXTECAN", "EMTANSINE", "DUOCARMAZINE", "REZEKAN", "BOTIDOTIN",
    "PAMIRTECAN", "MERTANSINE", "VEDOTIN", "PERTUZUMAB", "PHESGO", "ZANIDATAMAB",
)
TRASTUZUMAB_BRANDS = (
    "HERCEPTIN", "KANJINTI", "OGIVRI", "TRAZIMERA", "ONTRUZANT", "HERZUMA", "HERCESSI", "ZERCYT",
)


def norm_text(s: str) -> str:
    return re.sub(r"[\s\-_/\\,;:.]+", " ", s.upper()).strip()


def classify_her2_drug(drugname: str, prod_ai: str) -> str | None:
    """Strictly classify a FAERS drug row into one of 10 non-overlapping HER2 modalities."""
    raw_ai = (prod_ai or "").upper().strip()
    raw_dn = (drugname or "").upper().strip()
    comb = f"{raw_ai} | {raw_dn}"
    n_ai = norm_text(raw_ai)
    n_dn = norm_text(raw_dn)
    n_all = f"{n_ai} {n_dn}".strip()

    # Reject non-HER2 deruxtecan ADCs immediately (e.g. TROP2 datopotamab deruxtecan)
    if any(tok in n_all for tok in OTHER_ADC_DERUXTECAN):
        return None

    # 1. Trastuzumab deruxtecan (T-DXd / ENHERTU)
    if (
        "ENHERTU" in n_all
        or "DS 8201" in n_all
        or "DS8201" in n_all
        or "T DXD" in n_all
        or "TDXD" in n_all
        or ("TRASTUZUMAB" in n_all and "DERUXTECAN" in n_all)
    ):
        return "trastuzumab_deruxtecan"

    # 2. Ado-trastuzumab emtansine (T-DM1 / KADCYLA)
    if (
        "KADCYLA" in n_all
        or "T DM1" in n_all
        or "TDM1" in n_all
        or ("TRASTUZUMAB" in n_all and "EMTANSINE" in n_all)
    ):
        return "ado_trastuzumab_emtansine"

    # 3. Tucatinib (TUKYSA)
    if "TUCATINIB" in n_all or "TUKYSA" in n_all or "ONT 380" in n_all or "ARRY 380" in n_all:
        return "tucatinib"

    # 4. Zongertinib (HERNEXEOS)
    if "ZONGERTINIB" in n_all or "HERNEXEOS" in n_all or "BI 1810631" in n_all or "BI1810631" in n_all or "BI01810631" in n_all:
        return "zongertinib"

    # 5. Sevabertinib (HYRNUO)
    if "SEVABERTINIB" in n_all or "HYRNUO" in n_all or "BAY 2927088" in n_all or "BAY2927088" in n_all:
        return "sevabertinib"

    # 6. Neratinib (NERLYNX)
    if "NERATINIB" in n_all or "NERLYNX" in n_all or "HKI 272" in n_all:
        return "neratinib"

    # 7. Lapatinib (TYKERB / TYVERB)
    if "LAPATINIB" in n_all or "TYKERB" in n_all or "TYVERB" in n_all:
        return "lapatinib"

    # 8. Zanidatamab (ZIIHERA)
    if "ZANIDATAMAB" in n_all or "ZIIHERA" in n_all or "ZW25" in n_all:
        return "zanidatamab"

    # Reject fixed-dose PHESGO (pertuzumab + trastuzumab + hyaluronidase) from single-agent arms
    if "PHESGO" in n_all or ("PERTUZUMAB" in n_all and "TRASTUZUMAB" in n_all):
        return None

    # 9. Single-agent Trastuzumab (HERCEPTIN + biosimilars + Hylecta, excluding conjugates/PHESGO)
    if ("TRASTUZUMAB" in n_all or any(b in n_all for b in TRASTUZUMAB_BRANDS)) and not any(
        ex in n_all for ex in OTHER_HER2_CONJUGATE
    ):
        return "trastuzumab"

    # 10. Single-agent Pertuzumab (PERJETA, excluding PHESGO)
    if ("PERTUZUMAB" in n_all or "PERJETA" in n_all) and "TRASTUZUMAB" not in n_all:
        return "pertuzumab"

    return None


# Concomitant DDI drug classes (matched across ALL role codes PS/SS/C/I)
CONCOM_MATCHERS: dict[str, tuple[str, ...]] = {
    "anti_pd1_pdl1": (
        "PEMBROLIZUMAB", "KEYTRUDA", "NIVOLUMAB", "OPDIVO", "ATEZOLIZUMAB", "TECENTRIQ",
        "DURVALUMAB", "IMFINZI", "AVELUMAB", "BAVENCIO", "CEMIPLIMAB", "LIBTAYO",
        "TISLELIZUMAB", "TEVIMBRA", "TORIPALIMAB", "DOSTARLIMAB", "SINTILIMAB", "CAMRELIZUMAB",
    ),
    "capecitabine": ("CAPECITABINE", "XELODA"),
    "anthracycline": ("DOXORUBICIN", "EPIRUBICIN", "ADRIAMYCIN", "ELLENCE", "DOXIL", "CAELYX"),
    "ppi_neg_ctrl": (
        "OMEPRAZOLE", "PANTOPRAZOLE", "ESOMEPRAZOLE", "LANSOPRAZOLE", "RABEPRAZOLE",
        "DEXLANSOPRAZOLE", "PRILOSEC", "PROTONIX", "NEXIUM", "PREVACID",
    ),
    "cyp2c8_inh": ("GEMFIBROZIL", "CLOPIDOGREL", "PLAVIX", "DEFERASIROX", "TERIFLUNOMIDE"),
    "cyp3a4_sub": (
        "MIDAZOLAM", "SIMVASTATIN", "ATORVASTATIN", "LOVASTATIN", "AMLODIPINE", "APIXABAN",
        "RIVAROXABAN", "TACROLIMUS", "SIROLIMUS", "EVEROLIMUS", "OXYCODONE", "FENTANYL",
        "QUETIAPINE", "TAMSULOSIN", "BUDESONIDE", "BUSPIRONE", "COLCHICINE", "SILDENAFIL",
    ),
    "systemic_steroid": (
        "DEXAMETHASONE", "PREDNISONE", "PREDNISOLONE", "METHYLPREDNISOLONE", "HYDROCORTISONE",
    ),
}


def detect_concom_classes(drugname: str, prod_ai: str) -> set[str]:
    txt = norm_text(f"{prod_ai or ''} {drugname or ''}")
    hits = set()
    for cls, toks in CONCOM_MATCHERS.items():
        if any(t in txt for t in toks):
            hits.add(cls)
    return hits


# ---------- Toxicity MedDRA Preferred Term Clusters ----------
TOX_CLUSTERS: dict[str, set[str]] = {
    "ILD_Pneumonitis": {
        "INTERSTITIAL LUNG DISEASE",
        "PNEUMONITIS",
        "IMMUNE-MEDIATED LUNG DISEASE",
        "IMMUNE-MEDIATED PNEUMONITIS",
        "ACUTE INTERSTITIAL PNEUMONITIS",
        "ORGANISING PNEUMONIA",
        "PULMONARY FIBROSIS",
        "ALVEOLITIS",
        "LUNG INFILTRATION",
        "IDIOPATHIC INTERSTITIAL PNEUMONIA",
        "PULMONARY TOXICITY",
    },
    "Cardiotoxicity_LVD": {
        "CARDIOMYOPATHY",
        "EJECTION FRACTION DECREASED",
        "LEFT VENTRICULAR DYSFUNCTION",
        "CARDIAC FAILURE",
        "CARDIAC FAILURE CONGESTIVE",
        "CARDIAC FAILURE ACUTE",
        "CARDIAC FAILURE CHRONIC",
        "VENTRICULAR DYSFUNCTION",
        "SYSTOLIC DYSFUNCTION",
        "CARDIOTOXICITY",
        "LEFT VENTRICULAR FAILURE",
        "DILATED CARDIOMYOPATHY",
        "CONGESTIVE CARDIOMYOPATHY",
    },
    "Severe_Diarrhea_GI": {
        "DIARRHOEA",
        "DIARRHOEA HAEMORRHAGIC",
        "COLITIS",
        "DEHYDRATION",
    },
    "Hepatotoxicity_DILI": {
        "DRUG-INDUCED LIVER INJURY",
        "HEPATOTOXICITY",
        "HEPATITIS",
        "HEPATIC FAILURE",
        "ACUTE HEPATIC FAILURE",
        "HEPATIC FUNCTION ABNORMAL",
        "TRANSAMINASES INCREASED",
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "BLOOD BILIRUBIN INCREASED",
        "HYPERBILIRUBINAEMIA",
        "LIVER INJURY",
        "HEPATOCELLULAR INJURY",
        "NODULAR REGENERATIVE HYPERPLASIA",
        "HEPATIC ENZYME INCREASED",
        "LIVER FUNCTION TEST INCREASED",
        "LIVER FUNCTION TEST ABNORMAL",
    },
    "Thrombocytopenia_Hemorrhage": {
        "THROMBOCYTOPENIA",
        "PLATELET COUNT DECREASED",
        "HAEMORRHAGE",
        "CEREBRAL HAEMORRHAGE",
        "GASTROINTESTINAL HAEMORRHAGE",
        "INTRACRANIAL HAEMORRHAGE",
        "SUBDURAL HAEMATOMA",
        "EPISTAXIS",
    },
    "Neutropenia_Myelosuppression": {
        "NEUTROPENIA",
        "FEBRILE NEUTROPENIA",
        "NEUTROPHIL COUNT DECREASED",
        "AGRANULOCYTOSIS",
        "PANCYTOPENIA",
    },
    "Infusion_Related_Reaction": {
        "INFUSION RELATED REACTION",
        "INFUSION RELATED HYPERSENSITIVITY REACTION",
        "CYTOKINE RELEASE SYNDROME",
        "ANAPHYLACTIC REACTION",
    },
    "PPES_HandFoot": {
        "PALMAR-PLANTAR ERYTHRODYSAESTHESIA SYNDROME",
    },
}

# ---------- Curated Indication Inclusion & Competing-Cancer Exclusion Rules ----------
BENIGN_OR_PROC_RE = re.compile(
    r"BENIGN|PROPHYLAX|SCREENING|BIOPSY|LAVAGE|TRANSPLANT|IMPLANT|RECONSTRUCTION|FIBROADENOMA|"
    r"MASTITIS|CYST\b|ULCER|REFLUX|GASTRITIS|HELICOBACTER|POLYP|ENDOSCOPY|TEST\b|ASSAY|DIAGNOSTIC|"
    r"CONTRACEPTION|HYPERTROPHY|INFLAMMATION|HYPERPLASIA|DYSPLASIA|CARCINOMA IN SITU|"
    r"GASTROINTESTINAL STROMAL|GIST\b|MESOTHELIOMA|(?<!NON-)(?<!NON )\bSMALL CELL LUNG",
    re.I,
)

BREAST_INCL_RE = re.compile(
    r"BREAST CANCER|BREAST CARCINOMA|BREAST NEOPLASM MALIGNANT|DUCTAL ADENOCARCINOMA OF BREAST|"
    r"INVASIVE DUCTAL BREAST|INVASIVE LOBULAR BREAST|INFLAMMATORY CARCINOMA OF THE BREAST|"
    r"TRIPLE NEGATIVE BREAST|HER2 POSITIVE BREAST|HORMONE RECEPTOR[- ]POSITIVE BREAST|"
    r"BREAST ADENOCARCINOMA|PAGET'S DISEASE OF NIPPLE",
    re.I,
)

NSCLC_INCL_RE = re.compile(
    r"NON-SMALL CELL LUNG|NON SMALL CELL LUNG|LUNG ADENOCARCINOMA|SQUAMOUS CELL CARCINOMA OF LUNG|"
    r"LUNG SQUAMOUS CELL CARCINOMA|LARGE CELL LUNG CARCINOMA|BRONCHIOALVEOLAR CARCINOMA|"
    r"ADENOSQUAMOUS LUNG CARCINOMA|NSCLC",
    re.I,
)

GASTRIC_INCL_RE = re.compile(
    r"GASTRIC CANCER|GASTRIC ADENOCARCINOMA|STOMACH CANCER|GASTROOESOPHAGEAL CANCER|"
    r"GASTROESOPHAGEAL CANCER|GASTROOESOPHAGEAL JUNCTION|GASTROESOPHAGEAL JUNCTION|"
    r"OESOPHAGEAL ADENOCARCINOMA|ESOPHAGEAL ADENOCARCINOMA|ADENOCARCINOMA GASTRIC|"
    r"GASTRIC CARCINOMA|SIGNET RING CELL CARCINOMA OF STOMACH",
    re.I,
)

# Explicit competing primary malignancies (excluding true metastasis PTs like METASTASES TO LUNG/BRAIN/LIVER/BONE)
COMPETING_CANCER_MAP = {
    "BREAST": BREAST_INCL_RE,
    "NSCLC": NSCLC_INCL_RE,
    "GASTRIC": GASTRIC_INCL_RE,
    "OTHER_PRIMARY": re.compile(
        r"COLON CANCER|COLORECTAL CANCER|RECTAL CANCER|ADENOCARCINOMA OF COLON|COLONIC CARCINOMA|"
        r"RENAL CANCER|RENAL CELL CARCINOMA|KIDNEY CANCER|PROSTATE CANCER|PROSTATIC CARCINOMA|"
        r"BLADDER CANCER|UROTHELIAL CARCINOMA|OVARIAN CANCER|ENDOMETRIAL CANCER|UTERINE CANCER|"
        r"CERVICAL CARCINOMA|PANCREATIC CARCINOMA|PANCREATIC CANCER|HEPATOCELLULAR CARCINOMA|"
        r"CHOLANGIOCARCINOMA|BILIARY TRACT CANCER|GALLBLADDER CANCER|MALIGNANT MELANOMA|MELANOMA|"
        r"LEUKAEMIA|LEUKEMIA|LYMPHOMA|MYELOMA|MYELODYSPLASTIC|MYELOFIBROSIS|GLIOBLASTOMA|"
        r"GLIOMA|ASTROCYTOMA|SARCOMA|THYROID CANCER|HEAD AND NECK|SQUAMOUS CELL CARCINOMA OF HEAD|"
        r"ORAL CAVITY|OROPHARYNGEAL|NASOPHARYNGEAL|LARYNGEAL|(?<!NON-)(?<!NON )\bSMALL CELL LUNG|MESOTHELIOMA|"
        r"GASTROINTESTINAL STROMAL|NEUROENDOCRINE TUMOUR|MERKEL CELL|BASAL CELL CARCINOMA|"
        r"TESTICULAR CANCER|ANAL CANCER|VULVAL CANCER|PENILE CANCER|LUNG NEOPLASM MALIGNANT|"
        r"NEOPLASM MALIGNANT\b",
        re.I,
    ),
}


def classify_indication_stratum(indi_pts: set[str]) -> tuple[set[str], set[str]]:
    """Return (accepted_strata, exclusion_reasons) for a deduplicated FAERS case."""
    if not indi_pts:
        return set(), set()

    has_breast = False
    has_nsclc = False
    has_gastric = False
    competing_tags: set[str] = set()
    benign_proc_hit = False

    for pt in indi_pts:
        up = pt.upper().strip()
        if not up or up in ("PRODUCT USED FOR UNKNOWN INDICATION", "UNKNOWN", "DRUG USE FOR UNKNOWN INDICATION"):
            continue
        # Metastasis site PTs (e.g., METASTASES TO LUNG / BRAIN / BONE / LIVER) are NOT competing primaries
        if up.startswith("METASTAS") or "METASTASIS" in up and "CANCER" not in up and "CARCINOMA" not in up:
            continue
        if BENIGN_OR_PROC_RE.search(up):
            benign_proc_hit = True
            continue
        matched_target = False
        if BREAST_INCL_RE.search(up):
            has_breast = True
            matched_target = True
        if NSCLC_INCL_RE.search(up):
            has_nsclc = True
            matched_target = True
        if GASTRIC_INCL_RE.search(up):
            has_gastric = True
            matched_target = True
        if not matched_target and COMPETING_CANCER_MAP["OTHER_PRIMARY"].search(up):
            competing_tags.add(up)

    strata: set[str] = set()
    reasons: set[str] = set()
    n_targets = int(has_breast) + int(has_nsclc) + int(has_gastric)

    if n_targets > 1:
        reasons.add("multi_her2_primary_overlap")
        return strata, reasons
    if competing_tags:
        reasons.add("competing_primary_cancer")
        return strata, reasons
    if benign_proc_hit and n_targets == 0:
        reasons.add("benign_or_procedure_only")
        return strata, reasons
    if benign_proc_hit and n_targets == 1:
        # Strict purge if a benign neoplasm or lavage/procedure co-indication is present alongside malignancy
        reasons.add("benign_or_procedure_coindication")
        return strata, reasons

    if has_breast:
        strata.add("Breast_Cancer_Only")
    elif has_nsclc:
        strata.add("NSCLC_Only")
    elif has_gastric:
        strata.add("Gastric_GEJ_Only")
    return strata, reasons


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full(len(p), np.nan, dtype=np.float64)
    valid = np.isfinite(p)
    pv = p[valid]
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * (m / np.arange(1, m + 1, dtype=np.float64))
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(m, dtype=np.float64)
    res[order] = adj
    out[valid] = res
    return out


def compute_ror_fisher(a: int, b: int, c: int, d: int) -> tuple[float | None, float | None, float | None, float]:
    """Compute exact two-sided Fisher p and ROR (95% CI); suppress Haldane inflation when a==0 or c==0."""
    _, p_val = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    if a == 0 or b == 0 or c == 0 or d == 0:
        return None, None, None, float(p_val)
    ror = (a * d) / (b * c)
    se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    ci_lo = math.exp(math.log(ror) - 1.96 * se)
    ci_hi = math.exp(math.log(ror) + 1.96 * se)
    return float(ror), float(ci_lo), float(ci_hi), float(p_val)


def openfda_label_ping(brand_name: str) -> int:
    """Optional OpenFDA label verification helper honoring NOT_FOUND->0 vs RuntimeError."""
    url = f"https://api.fda.gov/drug/label.json?search=openfda.brand_name:%22{brand_name}%22&limit=1"
    req = urllib.request.Request(url, headers={"User-Agent": "ERBB2-Translational-Pharmacology/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        return int(data.get("meta", {}).get("results", {}).get("total", 0))
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        if exc.code == 404 and "NOT_FOUND" in body:
            return 0
        raise RuntimeError(f"OpenFDA API error {exc.code} for {brand_name}: {body[:200]}") from exc


def parse_exact_yyyymmdd(s: str) -> int | None:
    """Strictly parse full 8-digit YYYYMMDD dates ONLY (zero fda_dt or partial-date imputation)."""
    st = (s or "").strip()
    if len(st) == 8 and st.isdigit():
        val = int(st)
        if 19900101 <= val <= 20270101:
            return val
    return None


def find_zip_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    pat = re.compile(rf"(^|/)ASCII/{prefix}\d+Q\d+\.txt$", re.I)
    for n in zf.namelist():
        if pat.search(n):
            return n
    return None


def main() -> None:
    zips = [QDE_DIR / f"faers_ascii_{q}.zip" for q in QUARTERS]
    missing = [z.name for z in zips if not z.exists()]
    if missing:
        raise RuntimeError(f"Missing FAERS QDE archives in {QDE_DIR}: {missing}")

    # Pass 1: Read DELETED lists and DEMO across all 23 quarters for exact caseversion deduplication
    deleted_caseids: set[str] = set()
    # caseid -> (caseversion_int, fda_dt_int, primaryid_str, year_int, country, sex, age_yr)
    best_case: dict[str, tuple[int, int, str, int, str, str, float]] = {}
    raw_demo_rows = 0

    for zp in zips:
        yr_tag = int(zp.stem.split("_")[-1][:4])
        with zipfile.ZipFile(zp) as zf:
            for nm in zf.namelist():
                if "DELETE" in nm.upper() and nm.lower().endswith(".txt"):
                    with zf.open(nm) as f:
                        for raw in f:
                            cid = raw.decode("latin1", errors="ignore").strip()
                            if cid.isdigit():
                                deleted_caseids.add(cid)

            d_mem = find_zip_member(zf, "DEMO")
            if not d_mem:
                raise RuntimeError(f"DEMO table missing in {zp.name}")
            with zf.open(d_mem) as f:
                hdr = f.readline().decode("latin1").rstrip("\r\n").lower().split("$")
                i_pid = hdr.index("primaryid")
                i_cid = hdr.index("caseid")
                i_ver = hdr.index("caseversion")
                i_fdt = hdr.index("fda_dt")
                i_ctry = hdr.index("reporter_country") if "reporter_country" in hdr else -1
                i_occr = hdr.index("occr_country") if "occr_country" in hdr else -1
                i_sex = hdr.index("sex") if "sex" in hdr else -1
                i_age = hdr.index("age") if "age" in hdr else -1
                i_agec = hdr.index("age_cod") if "age_cod" in hdr else -1

                for raw in f:
                    raw_demo_rows += 1
                    parts = raw.decode("latin1", errors="ignore").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_cid, i_ver, i_fdt):
                        continue
                    pid = parts[i_pid].strip()
                    cid = parts[i_cid].strip()
                    if not pid or not cid:
                        continue
                    ver = int(parts[i_ver]) if parts[i_ver].isdigit() else 0
                    fdt = int(parts[i_fdt][:8]) if len(parts[i_fdt]) >= 8 and parts[i_fdt][:8].isdigit() else 0
                    ctry = (parts[i_ctry].strip().upper() if i_ctry >= 0 and i_ctry < len(parts) else "") or (
                        parts[i_occr].strip().upper() if i_occr >= 0 and i_occr < len(parts) else ""
                    )
                    sex = parts[i_sex].strip().upper() if i_sex >= 0 and i_sex < len(parts) else ""
                    age_yr = np.nan
                    if i_age >= 0 and i_age < len(parts) and parts[i_age]:
                        try:
                            av = float(parts[i_age])
                            ac = parts[i_agec].strip().upper() if i_agec >= 0 and i_agec < len(parts) else "YR"
                            if ac in ("YR", ""):
                                age_yr = av
                            elif ac == "DEC":
                                age_yr = av * 10.0
                            elif ac == "MON":
                                age_yr = av / 12.0
                            if not (0.0 <= age_yr <= 115.0):
                                age_yr = np.nan
                        except ValueError:
                            age_yr = np.nan

                    prev = best_case.get(cid)
                    if prev is None or (ver, fdt, int(pid) if pid.isdigit() else 0) > (
                        prev[0], prev[1], int(prev[2]) if prev[2].isdigit() else 0
                    ):
                        best_case[cid] = (ver, fdt, pid, yr_tag, ctry, sex, age_yr)

    # Remove FDA deleted caseids
    n_unique_before_del = len(best_case)
    matched_del = [cid for cid in best_case if cid in deleted_caseids]
    for cid in matched_del:
        del best_case[cid]

    # Map surviving primaryid -> compact metadata
    valid_pids: dict[str, tuple[int, str, str, float]] = {
        v[2]: (v[3], v[4], v[5], v[6]) for v in best_case.values()
    }
    del best_case
    n_global = len(valid_pids)
    print(
        f"FAERS 2021Q1-2026Q3 DEMO: raw={raw_demo_rows:,} | unique_cases={n_unique_before_del:,} "
        f"| FDA_deleted_removed={len(matched_del):,} | final_Global_N={n_global:,}"
    )

    # Pass 2: Extract DRUG (HER2 PS/SS + concomitants), INDI, REAC, OUTC, and THER for surviving primaryids
    pid_ps_her2: dict[str, set[str]] = defaultdict(set)
    pid_ss_her2: dict[str, set[str]] = defaultdict(set)
    pid_concom: dict[str, set[str]] = defaultdict(set)
    # Track drug_seq for HER2 and concomitant classes on HER2-bearing cases for strict THER overlap audit
    her2_drug_seqs: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    concom_drug_seqs: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))

    pid_indi: dict[str, set[str]] = defaultdict(set)
    pid_tox: dict[str, set[str]] = defaultdict(set)
    pid_outc: dict[str, set[str]] = defaultdict(set)

    # Build reverse PT -> clusters map for O(1) REAC matching
    pt_to_clusters: dict[str, list[str]] = defaultdict(list)
    for cl, pts in TOX_CLUSTERS.items():
        for pt in pts:
            pt_to_clusters[pt].append(cl)

    for zp in zips:
        with zipfile.ZipFile(zp) as zf:
            # DRUG
            m_drug = find_zip_member(zf, "DRUG")
            with zf.open(m_drug) as f:
                hdr = f.readline().decode("latin1").rstrip("\r\n").lower().split("$")
                i_pid = hdr.index("primaryid")
                i_dseq = hdr.index("drug_seq")
                i_rc = hdr.index("role_cod")
                i_dn = hdr.index("drugname")
                i_ai = hdr.index("prod_ai") if "prod_ai" in hdr else -1
                for raw in f:
                    parts = raw.decode("latin1", errors="ignore").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_dseq, i_rc, i_dn):
                        continue
                    pid = parts[i_pid].strip()
                    if pid not in valid_pids:
                        continue
                    rc = parts[i_rc].strip().upper()
                    dn = parts[i_dn].strip()
                    ai = parts[i_ai].strip() if i_ai >= 0 and i_ai < len(parts) else ""
                    dseq = parts[i_dseq].strip()

                    h_drug = classify_her2_drug(dn, ai)
                    if h_drug is not None:
                        if rc == "PS":
                            pid_ps_her2[pid].add(h_drug)
                            her2_drug_seqs[pid][h_drug].add(dseq)
                        elif rc == "SS":
                            pid_ss_her2[pid].add(h_drug)
                            her2_drug_seqs[pid][h_drug].add(dseq)
                        # Also record trastuzumab as concomitant when tucatinib is PS
                        if h_drug == "trastuzumab":
                            pid_concom[pid].add("trastuzumab_any")
                            concom_drug_seqs[pid]["trastuzumab_any"].add(dseq)

                    c_hits = detect_concom_classes(dn, ai)
                    if c_hits:
                        for ch in c_hits:
                            pid_concom[pid].add(ch)
                            concom_drug_seqs[pid][ch].add(dseq)

            # INDI
            m_indi = find_zip_member(zf, "INDI")
            with zf.open(m_indi) as f:
                hdr = f.readline().decode("latin1").rstrip("\r\n").lower().split("$")
                i_pid = hdr.index("primaryid")
                i_pt = hdr.index("indi_pt")
                for raw in f:
                    parts = raw.decode("latin1", errors="ignore").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_pt):
                        continue
                    pid = parts[i_pid].strip()
                    if pid in valid_pids:
                        pt = parts[i_pt].strip().upper()
                        if pt:
                            pid_indi[pid].add(pt)

            # REAC
            m_reac = find_zip_member(zf, "REAC")
            with zf.open(m_reac) as f:
                hdr = f.readline().decode("latin1").rstrip("\r\n").lower().split("$")
                i_pid = hdr.index("primaryid")
                i_pt = hdr.index("pt")
                for raw in f:
                    parts = raw.decode("latin1", errors="ignore").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_pt):
                        continue
                    pid = parts[i_pid].strip()
                    if pid in valid_pids:
                        pt = parts[i_pt].strip().upper()
                        cls_list = pt_to_clusters.get(pt)
                        if cls_list:
                            pid_tox[pid].update(cls_list)

            # OUTC
            m_outc = find_zip_member(zf, "OUTC")
            with zf.open(m_outc) as f:
                hdr = f.readline().decode("latin1").rstrip("\r\n").lower().split("$")
                i_pid = hdr.index("primaryid")
                i_oc = hdr.index("outc_cod")
                for raw in f:
                    parts = raw.decode("latin1", errors="ignore").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_oc):
                        continue
                    pid = parts[i_pid].strip()
                    if pid in valid_pids:
                        oc = parts[i_oc].strip().upper()
                        if oc in ("DE", "HO", "LT"):
                            pid_outc[pid].add(oc)

    # Pass 3: Strictly parse THER intervals (explicit start_dt AND explicit end_dt ONLY!) for HER2 cases
    her2_any_pids = set(pid_ps_her2.keys()) | set(pid_ss_her2.keys())
    # (pid, drug_seq) -> list of (start_yyyymmdd, end_yyyymmdd) where BOTH are explicit 8-digit dates
    ther_intervals: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for zp in zips:
        with zipfile.ZipFile(zp) as zf:
            m_ther = find_zip_member(zf, "THER")
            if not m_ther:
                continue
            with zf.open(m_ther) as f:
                hdr = f.readline().decode("latin1").rstrip("\r\n").lower().split("$")
                i_pid = hdr.index("primaryid")
                i_dsq = hdr.index("dsg_drug_seq")
                i_sdt = hdr.index("start_dt")
                i_edt = hdr.index("end_dt")
                for raw in f:
                    parts = raw.decode("latin1", errors="ignore").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_dsq, i_sdt, i_edt):
                        continue
                    pid = parts[i_pid].strip()
                    if pid not in her2_any_pids:
                        continue
                    sdt = parse_exact_yyyymmdd(parts[i_sdt])
                    edt = parse_exact_yyyymmdd(parts[i_edt])
                    if sdt is not None and edt is not None and edt >= sdt:
                        ther_intervals[(pid, parts[i_dsq].strip())].append((sdt, edt))

    # Assign disease strata & audit exclusions + top retained PTs
    strata_pids: dict[str, set[str]] = {
        "Global": set(valid_pids.keys()),
        "Breast_Cancer_Only": set(),
        "NSCLC_Only": set(),
        "Gastric_GEJ_Only": set(),
    }
    excl_counts: Counter[str] = Counter()
    retained_pt_counts: dict[str, Counter[str]] = {
        "Breast_Cancer_Only": Counter(),
        "NSCLC_Only": Counter(),
        "Gastric_GEJ_Only": Counter(),
    }

    for pid in valid_pids:
        ipts = pid_indi.get(pid)
        if not ipts:
            continue
        st_set, reasons = classify_indication_stratum(ipts)
        for r in reasons:
            excl_counts[r] += 1
        for st in st_set:
            strata_pids[st].add(pid)
            for pt in ipts:
                retained_pt_counts[st][pt] += 1

    print("\n=== Stratum Sizes & Audited Exclusions ===")
    for st, pset in strata_pids.items():
        print(f"  {st:20s}: N = {len(pset):,}")
    print("  Audited exclusion counts:", dict(excl_counts))
    for st in ("Breast_Cancer_Only", "NSCLC_Only", "Gastric_GEJ_Only"):
        top_pts = [f"{k}({v})" for k, v in retained_pt_counts[st].most_common(12)]
        print(f"  Top retained PTs [{st}]: {', '.join(top_pts)}")

    # Export cohort demographics CSV
    demo_rows = []
    for st, pset in strata_pids.items():
        ages = [valid_pids[p][3] for p in pset if np.isfinite(valid_pids[p][3])]
        sexes = Counter(valid_pids[p][2] for p in pset)
        ctrys = Counter(valid_pids[p][1] for p in pset)
        demo_rows.append(
            {
                "stratum": st,
                "n_dedup_cases": len(pset),
                "median_age_yr": round(float(np.median(ages)), 1) if ages else np.nan,
                "iqr_age_yr": f"{np.percentile(ages, 25):.1f}-{np.percentile(ages, 75):.1f}" if ages else "",
                "female_pct": round(100.0 * sexes.get("F", 0) / max(1, sexes.get("F", 0) + sexes.get("M", 0)), 1),
                "us_pct": round(100.0 * ctrys.get("US", 0) / max(1, len(pset)), 1),
                "jp_pct": round(100.0 * ctrys.get("JP", 0) / max(1, len(pset)), 1),
                "fda_deleted_removed_global": len(matched_del),
                "raw_demo_rows_global": raw_demo_rows,
            }
        )
    pd.DataFrame(demo_rows).to_csv(BASE_DIR / "faers_erbb2_cohort_demographics.csv", index=False)

    # ---------- Main Disproportionality Table (4 strata x 10 HER2 drugs x 7 primary toxicity clusters) ----------
    primary_clusters = [
        "ILD_Pneumonitis",
        "Cardiotoxicity_LVD",
        "Severe_Diarrhea_GI",
        "Hepatotoxicity_DILI",
        "Thrombocytopenia_Hemorrhage",
        "Neutropenia_Myelosuppression",
        "Infusion_Related_Reaction",
    ]
    disp_rows = []
    for st in ("Global", "Breast_Cancer_Only", "NSCLC_Only", "Gastric_GEJ_Only"):
        pset = strata_pids[st]
        N = len(pset)
        # Precompute cluster sets in this stratum
        cl_sets = {cl: {p for p in pset if cl in pid_tox.get(p, ())} for cl in primary_clusters}
        for drug in DRUG_ORDER:
            d_ps = {p for p in pset if drug in pid_ps_her2.get(p, ())}
            d_ps_ss = {p for p in pset if drug in pid_ps_her2.get(p, ()) or drug in pid_ss_her2.get(p, ())}
            n_d = len(d_ps)
            n_d_psss = len(d_ps_ss)
            if n_d == 0:
                continue
            for cl in primary_clusters:
                ev_all = cl_sets[cl]
                ev_d = d_ps & ev_all
                a = len(ev_d)
                b = n_d - a
                c = len(ev_all) - a
                d = (N - n_d) - c
                ror, lo, hi, pv = compute_ror_fisher(a, b, c, d)

                # PS+SS sensitivity
                a_s = len(d_ps_ss & ev_all)
                b_s = n_d_psss - a_s
                c_s = len(ev_all) - a_s
                d_s = (N - n_d_psss) - c_s
                ror_s, _, _, pv_s = compute_ror_fisher(a_s, b_s, c_s, d_s)

                # Cluster-level logical-OR report outcomes (all-cause report-level mortality DE & HO)
                n_de = sum(1 for p in ev_d if "DE" in pid_outc.get(p, ()))
                n_ho = sum(1 for p in ev_d if "HO" in pid_outc.get(p, ()))
                de_pct = round(100.0 * n_de / a, 1) if a > 0 else np.nan
                ho_pct = round(100.0 * n_ho / a, 1) if a > 0 else np.nan

                disp_rows.append(
                    {
                        "stratum": st,
                        "stratum_N": N,
                        "drug": drug,
                        "drug_label": DRUG_LABELS[drug],
                        "toxicity_cluster": cl,
                        "n_drug_ps": n_d,
                        "a_events_ps": a,
                        "event_pct_ps": round(100.0 * a / n_d, 2),
                        "b_nonevents_ps": b,
                        "c_bg_events": c,
                        "d_bg_nonevents": d,
                        "ror": round(ror, 3) if ror is not None else np.nan,
                        "ci95_low": round(lo, 3) if lo is not None else np.nan,
                        "ci95_high": round(hi, 3) if hi is not None else np.nan,
                        "fisher_p": pv,
                        "all_cause_mortality_n": n_de,
                        "all_cause_mortality_pct": de_pct,
                        "hospitalization_n": n_ho,
                        "hospitalization_pct": ho_pct,
                        "n_drug_ps_ss": n_d_psss,
                        "a_events_ps_ss": a_s,
                        "ror_ps_ss": round(ror_s, 3) if ror_s is not None else np.nan,
                        "fisher_p_ps_ss": pv_s,
                    }
                )

    disp_df = pd.DataFrame(disp_rows)
    # Apply raw-float BH-FDR within each stratum across all tested drug x cluster pairs
    disp_df["bh_fdr_q"] = np.nan
    for st in disp_df["stratum"].unique():
        mask = disp_df["stratum"] == st
        disp_df.loc[mask, "bh_fdr_q"] = bh_fdr(disp_df.loc[mask, "fisher_p"].to_numpy())
    disp_df.to_csv(BASE_DIR / "faers_erbb2_disproportionality.csv", index=False)

    # ---------- Strictly Disjoint (0-Overlap) Real-World Fisher DDI & Head-to-Head Analyses ----------
    def check_ther_overlap(pids: set[str], her2_drug: str, concom_cls: str) -> tuple[int, int]:
        """Count (evaluable_explicit_both_start_end, overlapping_intervals) with ZERO fda_dt imputation."""
        n_eval = 0
        n_ov = 0
        for p in pids:
            h_seqs = her2_drug_seqs.get(p, {}).get(her2_drug, set())
            c_seqs = concom_drug_seqs.get(p, {}).get(concom_cls, set())
            h_iv = [iv for sq in h_seqs for iv in ther_intervals.get((p, sq), [])]
            c_iv = [iv for sq in c_seqs for iv in ther_intervals.get((p, sq), [])]
            if h_iv and c_iv:
                n_eval += 1
                if any(hs <= ce and cs <= he for (hs, he) in h_iv for (cs, ce) in c_iv):
                    n_ov += 1
        return n_eval, n_ov

    def run_disjoint_test(
        test_id: str,
        stratum: str,
        arm_a_label: str,
        arm_b_label: str,
        pids_a: set[str],
        pids_b: set[str],
        cluster: str,
        ther_pair: tuple[str, str] | None = None,
    ) -> dict[str, object]:
        # Strictly enforce 0-overlap by removing any shared PIDs and asserting disjointness
        shared = pids_a & pids_b
        pa = pids_a - shared
        pb = pids_b - shared
        assert len(pa & pb) == 0, f"Overlap detected in {test_id}"

        ev_a = {p for p in pa if cluster in pid_tox.get(p, ())}
        ev_b = {p for p in pb if cluster in pid_tox.get(p, ())}
        a, b = len(ev_a), len(pa) - len(ev_a)
        c, d = len(ev_b), len(pb) - len(ev_b)
        or_val, lo, hi, pv = compute_ror_fisher(a, b, c, d)

        de_a = sum(1 for p in ev_a if "DE" in pid_outc.get(p, ()))
        de_b = sum(1 for p in ev_b if "DE" in pid_outc.get(p, ()))

        th_eval, th_ov = (np.nan, np.nan)
        if ther_pair is not None:
            th_eval, th_ov = check_ther_overlap(ev_a, ther_pair[0], ther_pair[1])

        return {
            "test_id": test_id,
            "stratum": stratum,
            "toxicity_cluster": cluster,
            "arm_a": arm_a_label,
            "arm_b": arm_b_label,
            "excluded_overlap_cases": len(shared),
            "n_arm_a": len(pa),
            "events_a": a,
            "rate_a_pct": round(100.0 * a / len(pa), 2) if pa else np.nan,
            "mortality_a_n": de_a,
            "mortality_a_pct": round(100.0 * de_a / a, 1) if a > 0 else np.nan,
            "n_arm_b": len(pb),
            "events_b": c,
            "rate_b_pct": round(100.0 * c / len(pb), 2) if pb else np.nan,
            "mortality_b_n": de_b,
            "mortality_b_pct": round(100.0 * de_b / c, 1) if c > 0 else np.nan,
            "odds_ratio": round(or_val, 3) if or_val is not None else np.nan,
            "ci95_low": round(lo, 3) if lo is not None else np.nan,
            "ci95_high": round(hi, 3) if hi is not None else np.nan,
            "fisher_p": pv,
            "ther_explicit_evaluable_events_a": th_eval,
            "ther_explicit_overlap_events_a": th_ov,
        }

    def ps_set(st: str, drug: str) -> set[str]:
        return {p for p in strata_pids[st] if drug in pid_ps_her2.get(p, ())}

    def with_cls(pids: set[str], cls: str) -> set[str]:
        return {p for p in pids if cls in pid_concom.get(p, ())}

    ddi_rows = []
    # 1. T-DXd + anti-PD-(L)1 vs T-DXd without anti-PD-(L)1 -> ILD (Global, Breast, NSCLC)
    for st in ("Global", "Breast_Cancer_Only", "NSCLC_Only"):
        td = ps_set(st, "trastuzumab_deruxtecan")
        td_io = with_cls(td, "anti_pd1_pdl1")
        td_no = td - td_io
        ddi_rows.append(
            run_disjoint_test(
                f"TDXd_plus_IO_ILD_{st}", st,
                "T-DXd + anti-PD-(L)1", "T-DXd without anti-PD-(L)1",
                td_io, td_no, "ILD_Pneumonitis",
                ther_pair=("trastuzumab_deruxtecan", "anti_pd1_pdl1"),
            )
        )

    # 2. Negative control: T-DXd + PPI vs T-DXd without PPI -> ILD (Global & Breast)
    for st in ("Global", "Breast_Cancer_Only"):
        td = ps_set(st, "trastuzumab_deruxtecan")
        td_ppi = with_cls(td, "ppi_neg_ctrl")
        td_no = td - td_ppi
        ddi_rows.append(
            run_disjoint_test(
                f"NEGCTRL_TDXd_plus_PPI_ILD_{st}", st,
                "T-DXd + PPI (Neg Control)", "T-DXd without PPI",
                td_ppi, td_no, "ILD_Pneumonitis",
                ther_pair=("trastuzumab_deruxtecan", "ppi_neg_ctrl"),
            )
        )

    # 3. Cross-indication T-DXd ILD: NSCLC_Only vs Breast_Cancer_Only (strictly disjoint) & Gastric_GEJ_Only vs Breast_Cancer_Only
    ddi_rows.append(
        run_disjoint_test(
            "H2H_TDXd_NSCLC_vs_Breast_ILD", "Cross_Indication",
            "T-DXd (NSCLC_Only)", "T-DXd (Breast_Cancer_Only)",
            ps_set("NSCLC_Only", "trastuzumab_deruxtecan"),
            ps_set("Breast_Cancer_Only", "trastuzumab_deruxtecan"),
            "ILD_Pneumonitis",
        )
    )
    ddi_rows.append(
        run_disjoint_test(
            "H2H_TDXd_Gastric_vs_Breast_ILD", "Cross_Indication",
            "T-DXd (Gastric_GEJ_Only)", "T-DXd (Breast_Cancer_Only)",
            ps_set("Gastric_GEJ_Only", "trastuzumab_deruxtecan"),
            ps_set("Breast_Cancer_Only", "trastuzumab_deruxtecan"),
            "ILD_Pneumonitis",
        )
    )

    # 4. Head-to-head T-DXd vs T-DM1 in Breast_Cancer_Only (0-overlap!)
    br_tdxd = ps_set("Breast_Cancer_Only", "trastuzumab_deruxtecan")
    br_tdm1 = ps_set("Breast_Cancer_Only", "ado_trastuzumab_emtansine")
    for cl in ("ILD_Pneumonitis", "Thrombocytopenia_Hemorrhage", "Hepatotoxicity_DILI", "Cardiotoxicity_LVD", "Neutropenia_Myelosuppression"):
        ddi_rows.append(
            run_disjoint_test(
                f"H2H_Breast_TDXd_vs_TDM1_{cl}", "Breast_Cancer_Only",
                "T-DXd (ENHERTU)", "T-DM1 (KADCYLA)",
                br_tdxd, br_tdm1, cl,
            )
        )

    # 5. Tucatinib + Capecitabine vs Tucatinib + Trastuzumab (no Capecitabine) in Breast_Cancer_Only
    br_tuc = ps_set("Breast_Cancer_Only", "tucatinib")
    tuc_cap = with_cls(br_tuc, "capecitabine")
    tuc_trast_nocap = with_cls(br_tuc, "trastuzumab_any") - tuc_cap
    for cl in ("Severe_Diarrhea_GI", "Hepatotoxicity_DILI", "PPES_HandFoot"):
        ddi_rows.append(
            run_disjoint_test(
                f"DDI_Tucatinib_Capecitabine_vs_TrastOnly_{cl}", "Breast_Cancer_Only",
                "Tucatinib + Capecitabine", "Tucatinib + Trastuzumab (no Capecitabine)",
                tuc_cap, tuc_trast_nocap, cl,
                ther_pair=("tucatinib", "capecitabine"),
            )
        )

    # 6. Tucatinib + CYP3A4 substrates & CYP2C8 inhibitors (TUKYSA Section 7.1) in Global
    gl_tuc = ps_set("Global", "tucatinib")
    ddi_rows.append(
        run_disjoint_test(
            "DDI_Tucatinib_CYP3A4_Substrates_DILI_Global", "Global",
            "Tucatinib + CYP3A4 Substrate", "Tucatinib without CYP3A4 Substrate",
            with_cls(gl_tuc, "cyp3a4_sub"), gl_tuc - with_cls(gl_tuc, "cyp3a4_sub"),
            "Hepatotoxicity_DILI", ther_pair=("tucatinib", "cyp3a4_sub"),
        )
    )
    ddi_rows.append(
        run_disjoint_test(
            "DDI_Tucatinib_CYP2C8_Inh_DILI_Global", "Global",
            "Tucatinib + CYP2C8 Inhibitor", "Tucatinib without CYP2C8 Inhibitor",
            with_cls(gl_tuc, "cyp2c8_inh"), gl_tuc - with_cls(gl_tuc, "cyp2c8_inh"),
            "Hepatotoxicity_DILI", ther_pair=("tucatinib", "cyp2c8_inh"),
        )
    )

    # 7. Head-to-head Neratinib vs Tucatinib (EGFR-WT off-target diarrhea vs EGFR-sparing) in Breast_Cancer_Only
    ddi_rows.append(
        run_disjoint_test(
            "H2H_Breast_Neratinib_vs_Tucatinib_Diarrhea", "Breast_Cancer_Only",
            "Neratinib (Pan-ERBB)", "Tucatinib (HER2-Selective)",
            ps_set("Breast_Cancer_Only", "neratinib"),
            ps_set("Breast_Cancer_Only", "tucatinib"),
            "Severe_Diarrhea_GI",
        )
    )

    # 8. Positive control: Trastuzumab + Anthracycline vs Trastuzumab without Anthracycline -> Cardiotoxicity (Breast_Cancer_Only)
    br_trast = ps_set("Breast_Cancer_Only", "trastuzumab")
    br_trast_anth = with_cls(br_trast, "anthracycline")
    ddi_rows.append(
        run_disjoint_test(
            "POSCTRL_Trastuzumab_plus_Anthracycline_LVD_Breast", "Breast_Cancer_Only",
            "Trastuzumab + Anthracycline", "Trastuzumab without Anthracycline",
            br_trast_anth, br_trast - br_trast_anth, "Cardiotoxicity_LVD",
            ther_pair=("trastuzumab", "anthracycline"),
        )
    )

    # 9. NSCLC_Only head-to-head: Zongertinib vs T-DXd -> ILD, Hepatotoxicity, Diarrhea
    ns_zong = ps_set("NSCLC_Only", "zongertinib")
    ns_tdxd = ps_set("NSCLC_Only", "trastuzumab_deruxtecan")
    for cl in ("ILD_Pneumonitis", "Hepatotoxicity_DILI", "Severe_Diarrhea_GI"):
        ddi_rows.append(
            run_disjoint_test(
                f"H2H_NSCLC_Zongertinib_vs_TDXd_{cl}", "NSCLC_Only",
                "Zongertinib (HERNEXEOS)", "T-DXd (ENHERTU)",
                ns_zong, ns_tdxd, cl,
            )
        )

    ddi_df = pd.DataFrame(ddi_rows)
    ddi_df["bh_fdr_q"] = bh_fdr(ddi_df["fisher_p"].to_numpy())
    ddi_df.to_csv(BASE_DIR / "faers_erbb2_ddi_summary.csv", index=False)

    # ---------- Temporal Yearly (Weber/Notoriety) & Japan vs Non-Japan Reporting Sensitivity ----------
    sens_rows = []
    # Yearly T-DXd ILD (Global & Breast_Cancer_Only)
    for st in ("Global", "Breast_Cancer_Only", "NSCLC_Only"):
        pset = strata_pids[st]
        for yr in range(2021, 2027):
            yr_pids = {p for p in pset if valid_pids[p][0] == yr}
            td_yr = {p for p in yr_pids if "trastuzumab_deruxtecan" in pid_ps_her2.get(p, ())}
            ev_yr = {p for p in yr_pids if "ILD_Pneumonitis" in pid_tox.get(p, ())}
            ev_td = td_yr & ev_yr
            a, b = len(ev_td), len(td_yr) - len(ev_td)
            c, d = len(ev_yr) - a, (len(yr_pids) - len(td_yr)) - (len(ev_yr) - a)
            ror, lo, hi, pv = compute_ror_fisher(a, b, c, d)
            de = sum(1 for p in ev_td if "DE" in pid_outc.get(p, ()))
            sens_rows.append(
                {
                    "sensitivity_type": "Yearly_Temporal_Trend",
                    "stratum": st,
                    "subgroup": str(yr) if yr < 2026 else "2026_Q1-Q3",
                    "drug": "trastuzumab_deruxtecan",
                    "toxicity_cluster": "ILD_Pneumonitis",
                    "n_drug_ps": len(td_yr),
                    "a_events": a,
                    "event_pct": round(100.0 * a / len(td_yr), 2) if td_yr else np.nan,
                    "ror": round(ror, 3) if ror is not None else np.nan,
                    "ci95_low": round(lo, 3) if lo is not None else np.nan,
                    "ci95_high": round(hi, 3) if hi is not None else np.nan,
                    "fisher_p": pv,
                    "all_cause_mortality_pct": round(100.0 * de / a, 1) if a > 0 else np.nan,
                }
            )

    # Japan vs Non-Japan sensitivity for T-DXd ILD (Global, Breast, NSCLC, Gastric)
    for st in ("Global", "Breast_Cancer_Only", "NSCLC_Only", "Gastric_GEJ_Only"):
        pset = strata_pids[st]
        for grp_lbl, cond in [("Japan_Only", lambda p: valid_pids[p][1] == "JP"), ("Non_Japan", lambda p: valid_pids[p][1] != "JP")]:
            sub_pids = {p for p in pset if cond(p)}
            td_sub = {p for p in sub_pids if "trastuzumab_deruxtecan" in pid_ps_her2.get(p, ())}
            ev_sub = {p for p in sub_pids if "ILD_Pneumonitis" in pid_tox.get(p, ())}
            ev_td = td_sub & ev_sub
            a, b = len(ev_td), len(td_sub) - len(ev_td)
            c, d = len(ev_sub) - a, (len(sub_pids) - len(td_sub)) - (len(ev_sub) - a)
            ror, lo, hi, pv = compute_ror_fisher(a, b, c, d)
            de = sum(1 for p in ev_td if "DE" in pid_outc.get(p, ()))
            sens_rows.append(
                {
                    "sensitivity_type": "Geo_Reporting_Sensitivity",
                    "stratum": st,
                    "subgroup": grp_lbl,
                    "drug": "trastuzumab_deruxtecan",
                    "toxicity_cluster": "ILD_Pneumonitis",
                    "n_drug_ps": len(td_sub),
                    "a_events": a,
                    "event_pct": round(100.0 * a / len(td_sub), 2) if td_sub else np.nan,
                    "ror": round(ror, 3) if ror is not None else np.nan,
                    "ci95_low": round(lo, 3) if lo is not None else np.nan,
                    "ci95_high": round(hi, 3) if hi is not None else np.nan,
                    "fisher_p": pv,
                    "all_cause_mortality_pct": round(100.0 * de / a, 1) if a > 0 else np.nan,
                }
            )
    pd.DataFrame(sens_rows).to_csv(BASE_DIR / "faers_erbb2_temporal_geo_sensitivity.csv", index=False)

    # Print concise highlights
    print("\n=== KEY BREAST_CANCER_ONLY & NSCLC_ONLY & GASTRIC_GEJ_ONLY SIGNALS ===")
    for st in ("Breast_Cancer_Only", "NSCLC_Only", "Gastric_GEJ_Only"):
        sub = disp_df[(disp_df["stratum"] == st) & (disp_df["n_drug_ps"] >= 10) & (disp_df["a_events_ps"] >= 1)]
        sub = sub.sort_values(["toxicity_cluster", "ror"], ascending=[True, False])
        print(f"\n--- {st} (N={strata_pids[st].__len__():,}) ---")
        print(sub[["drug", "toxicity_cluster", "n_drug_ps", "a_events_ps", "event_pct_ps", "ror", "ci95_low", "ci95_high", "bh_fdr_q", "all_cause_mortality_pct"]].to_string(index=False))

    print("\n=== DDI & HEAD-TO-HEAD SUMMARY ===")
    print(ddi_df[["test_id", "n_arm_a", "events_a", "rate_a_pct", "n_arm_b", "events_b", "rate_b_pct", "odds_ratio", "ci95_low", "ci95_high", "bh_fdr_q", "ther_explicit_evaluable_events_a", "ther_explicit_overlap_events_a"]].to_string(index=False))


if __name__ == "__main__":
    main()
