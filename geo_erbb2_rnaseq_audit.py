#!/usr/bin/env python3
"""Multi-Cohort Human ERBB2 Bulk RNA-Seq Atlas & Tracked CellGemma Perturbation Audit.

Re-analyzes five independent peer-reviewed human ERBB2-driven cancer bulk RNA-seq studies
from NCBI GEO (9 pairwise n = 3 vs. 3 contrasts [54 contrast memberships], N = 48 unique human
GSM samples across 6 cell-line models, accounting for shared 3-replicate controls in GSE245851
[NCI-N87 GSM7849943-45] and GSE231525 [BT-474 GSM7287671-73]):
  1. GSE252799 (PMID: 39248702) — NCI-N87 (HER2-amp gastric) & PC-9_YVMA-5 (HER2 YVMA NSCLC):
     Zongertinib (BI 1810631, 250 nM, 24h) vs. time-matched DMSO (24h), n = 3 vs. 3.
  2. GSE181673 (PMID: 35883003) — NCI-H1781 (endogenous HER2 G776delinsVC NSCLC) & OE19
     (HER2-amp GEJ): EGFR-sparing HER2 TKI BI-4142 (6h) vs. time-matched DMSO (6h), n = 3 vs. 3.
  3. GSE245851 (PMID: 39449023) — NCI-N87 (HER2-amp gastric): Trastuzumab deruxtecan (T-DXd,
     1 ug/mL) and Trastuzumab (1 ug/mL) vs. Vehicle, n = 3 vs. 3 each.
  4. GSE304195 (PMID: 41490884) — SK-BR-3 (HER2-amp breast): Lapatinib vs. DMSO, n = 3 vs. 3.
  5. GSE231525 (PMID: 38886591) — BT-474 (HR+/HER2+ breast): Lapatinib Day-9 Drug-Tolerant
     Persisters (DTP) and Month-9 Resistant vs. Control Day 0, n = 3 vs. 3 each.

For all raw-count cohorts (GSE252799, GSE181673, GSE245851), library totals are summed over
ALL genome-wide genes BEFORE subsetting to the audit panel to guarantee zero gene-drop CPM
bias. Both global genome-wide BH-FDR (q_global) and local audit-panel BH-FDR (q_panel) are
reported alongside exact directional concordance against all five tracked runs in
cellgemma_erbb2_predictions.json.

Outputs:
  - geo_erbb2_rnaseq_summary.csv
  - cellgemma_erbb2_concordance_audit.csv
"""

from __future__ import annotations

import gzip
import json
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent
GEO_DIR = BASE_DIR / ".cache" / "geo"
GEO_DIR.mkdir(parents=True, exist_ok=True)

CELLGEMMA_JSON = BASE_DIR / "cellgemma_erbb2_predictions.json"

# 50 CellGemma source genes + 4 mechanistic HER2/T-DXd DDR markers (CDKN1A, MDM2, PHLDA1, DUSP4)
AUDIT_ENSEMBL: dict[str, str] = {
    "ERBB2": "ENSG00000141736",
    "ERBB3": "ENSG00000065361",
    "EGFR": "ENSG00000146648",
    "ERBB4": "ENSG00000178568",
    "NRG1": "ENSG00000157168",
    "GRB2": "ENSG00000177885",
    "SHC1": "ENSG00000160691",
    "GAB1": "ENSG00000109458",
    "PTPN11": "ENSG00000179295",
    "SOS1": "ENSG00000115904",
    "KRAS": "ENSG00000133703",
    "BRAF": "ENSG00000157764",
    "MAP2K1": "ENSG00000169032",
    "MAPK1": "ENSG00000100030",
    "DUSP6": "ENSG00000139318",
    "SPRY4": "ENSG00000187678",
    "ETV4": "ENSG00000175832",
    "ETV5": "ENSG00000244405",
    "FOSL1": "ENSG00000175592",
    "MYC": "ENSG00000136997",
    "CCND1": "ENSG00000110092",
    "CDK4": "ENSG00000135446",
    "CDK6": "ENSG00000105810",
    "MKI67": "ENSG00000148773",
    "PIK3CA": "ENSG00000121879",
    "AKT1": "ENSG00000142208",
    "MTOR": "ENSG00000198793",
    "PTEN": "ENSG00000171862",
    "BCL2L1": "ENSG00000171552",
    "MCL1": "ENSG00000143384",
    "ESR1": "ENSG00000091831",
    "FOXA1": "ENSG00000129514",
    "GATA3": "ENSG00000107485",
    "MET": "ENSG00000105976",
    "AXL": "ENSG00000167601",
    "TOP1": "ENSG00000198900",
    "SLFN11": "ENSG00000172716",
    "ABCG2": "ENSG00000118777",
    "ABCB1": "ENSG00000085563",
    "FASN": "ENSG00000169710",
    "SCD": "ENSG00000099194",
    "LDLR": "ENSG00000130164",
    "HK2": "ENSG00000159399",
    "SLC2A1": "ENSG00000117394",
    "ERRFI1": "ENSG00000116285",
    "DDIT4": "ENSG00000168209",
    "ATF4": "ENSG00000128272",
    "CRBN": "ENSG00000113851",
    "VHL": "ENSG00000134086",
    "CYP3A4": "ENSG00000160868",
    "CDKN1A": "ENSG00000124762",
    "MDM2": "ENSG00000135679",
    "PHLDA1": "ENSG00000139289",
    "DUSP4": "ENSG00000120875",
}
ENS_TO_SYM = {v: k for k, v in AUDIT_ENSEMBL.items()}

DOWNLOAD_URLS = {
    "GSE252799_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252799/suppl/GSE252799_RAW.tar",
    "GSE181673_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE181nnn/GSE181673/suppl/GSE181673_RAW.tar",
    "GSE245851_N87_processed_data.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245851/suppl/GSE245851_N87_processed_data.xlsx",
    "GSE304195_SKBR3_DESeq2_normalized_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304195/suppl/GSE304195_SKBR3_DESeq2_normalized_counts.txt.gz",
    "GSE231525_BT474_NormalizedData.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE231nnn/GSE231525/suppl/GSE231525_BT474_NormalizedData.tsv.gz",
}


def ensure_file(fname: str) -> Path:
    fp = GEO_DIR / fname
    if not fp.exists():
        req = urllib.request.Request(
            DOWNLOAD_URLS[fname], headers={"User-Agent": "ERBB2-Translational-Pharmacology/1.0"}
        )
        with urllib.request.urlopen(req, timeout=180) as resp, open(fp, "wb") as out:
            while True:
                chunk = resp.read(1024 * 256)
                if not chunk:
                    break
                out.write(chunk)
    return fp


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


def load_featurecounts_from_tar(tar_path: Path, gsm_ids: list[str]) -> pd.DataFrame:
    """Extract raw featureCounts for requested GSM IDs from a GEO RAW.tar; returns full-genome count matrix."""
    cols: dict[str, pd.Series] = {}
    with tarfile.open(tar_path, "r") as tf:
        members = {m.name.split("_")[0]: m for m in tf.getmembers() if m.isfile()}
        for gsm in gsm_ids:
            if gsm not in members:
                raise RuntimeError(f"{gsm} not found in {tar_path.name}")
            fobj = tf.extractfile(members[gsm])
            assert fobj is not None
            raw = gzip.decompress(fobj.read()) if members[gsm].name.endswith(".gz") else fobj.read()
            df = pd.read_csv(
                pd.io.common.BytesIO(raw),
                sep="\t",
                comment="#",
                usecols=[0, 6],
                names=["Geneid", gsm],
                header=0,
            )
            df["Geneid"] = df["Geneid"].astype(str).str.split(".").str[0]
            cols[gsm] = df.set_index("Geneid")[gsm].astype(np.float64)
    mat = pd.DataFrame(cols)
    return mat


def compute_contrast_full_genome(
    expr_df: pd.DataFrame,
    ctrl_cols: list[str],
    trt_cols: list[str],
    is_raw_counts: bool,
    id_is_ensembl: bool,
    meta: dict[str, str],
    gw_ens_to_sym: dict[str, str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute full-genome CPM (if raw counts), Welch t-test, global BH-FDR, and panel BH-FDR."""
    sub = expr_df[ctrl_cols + trt_cols].copy()
    sub = sub.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    n_genome_total = len(sub)

    if is_raw_counts:
        # Sum ALL genome-wide raw counts BEFORE filtering to audit genes (zero gene-drop CPM bias)
        lib_sizes = sub.sum(axis=0).to_numpy(dtype=np.float64)
        if np.any(lib_sizes <= 0):
            raise RuntimeError(f"Zero library size encountered in {meta['contrast_id']}")
        norm = sub.div(lib_sizes, axis=1) * 1e6
    else:
        norm = sub

    log2_mat = np.log2(norm.to_numpy(dtype=np.float64) + 1.0)
    n_ctrl = len(ctrl_cols)
    c_vals = log2_mat[:, :n_ctrl]
    t_vals = log2_mat[:, n_ctrl:]

    c_mean = c_vals.mean(axis=1)
    t_mean = t_vals.mean(axis=1)
    lfc = t_mean - c_mean

    # Filter expressed genes (mean > 0 in at least one arm) for global BH-FDR denominator
    expressed = (c_vals.max(axis=1) > 0.0) | (t_vals.max(axis=1) > 0.0)
    pvals = np.full(len(sub), np.nan, dtype=np.float64)
    for i in np.where(expressed)[0]:
        cv = c_vals[i]
        tv = t_vals[i]
        if np.std(cv) == 0.0 and np.std(tv) == 0.0:
            pvals[i] = 1.0
        else:
            _, pv = stats.ttest_ind(tv, cv, equal_var=False)
            pvals[i] = float(pv) if np.isfinite(pv) else 1.0

    q_global = bh_fdr(pvals)
    n_expressed_global = int(expressed.sum())

    full_res = pd.DataFrame(
        {
            "feature_id": sub.index.astype(str),
            "ctrl_mean_log2": c_mean,
            "trt_mean_log2": t_mean,
            "log2fc": lfc,
            "pval": pvals,
            "q_global": q_global,
        }
    )

    if id_is_ensembl:
        full_res["gene"] = full_res["feature_id"].map(ENS_TO_SYM)
        sym_map = dict(gw_ens_to_sym or {})
        sym_map.update(ENS_TO_SYM)
        full_res["gw_symbol"] = full_res["feature_id"].map(sym_map)
    else:
        full_res["gene"] = full_res["feature_id"].where(full_res["feature_id"].isin(AUDIT_ENSEMBL))
        full_res["gw_symbol"] = full_res["feature_id"]

    panel = full_res[full_res["gene"].notna()].copy()
    # If duplicate symbols exist in normalized tables, retain highest mean expression row
    panel["mean_expr"] = 0.5 * (panel["ctrl_mean_log2"] + panel["trt_mean_log2"])
    panel = panel.sort_values("mean_expr", ascending=False).drop_duplicates("gene").copy()
    panel["q_panel"] = bh_fdr(panel["pval"].to_numpy())

    # Attach metadata
    for k, v in meta.items():
        panel[k] = v
    panel["n_ctrl"] = len(ctrl_cols)
    panel["n_trt"] = len(trt_cols)
    panel["ctrl_gsms"] = ";".join(ctrl_cols)
    panel["trt_gsms"] = ";".join(trt_cols)
    panel["n_genome_genes"] = n_genome_total
    panel["n_expressed_global"] = n_expressed_global

    gw = full_res[full_res["gw_symbol"].notna()].copy()
    gw["mean_expr"] = 0.5 * (gw["ctrl_mean_log2"] + gw["trt_mean_log2"])
    gw = gw.sort_values("mean_expr", ascending=False).drop_duplicates("gw_symbol").copy()
    gw["contrast_id"] = meta["contrast_id"]

    return (
        panel[
            [
                "contrast_id", "gse", "pmid", "cell_line", "lineage", "her2_alteration",
                "perturbation", "timepoint", "normalization", "n_ctrl", "n_trt",
                "ctrl_gsms", "trt_gsms", "n_genome_genes", "n_expressed_global",
                "gene", "ctrl_mean_log2", "trt_mean_log2", "log2fc", "pval", "q_panel", "q_global",
            ]
        ],
        gw[["contrast_id", "gw_symbol", "log2fc", "pval", "q_global"]],
    )


def main() -> None:
    all_panels: list[pd.DataFrame] = []
    gw_by_contrast: dict[str, pd.DataFrame] = {}

    # Build offline genome-wide Ensembl -> HGNC symbol map from cached DepMap annotation + AUDIT_ENSEMBL
    fp_245 = ensure_file("GSE245851_N87_processed_data.xlsx")
    df_245 = pd.read_excel(fp_245)
    df_245 = df_245[df_245["Gene_Symbol"].notna()].copy()
    gw_ens_to_sym: dict[str, str] = {}
    mut_fp = BASE_DIR / ".cache" / "depmap" / "OmicsSomaticMutations.csv"
    if mut_fp.exists():
        m_map = pd.read_csv(mut_fp, usecols=["HugoSymbol", "EnsemblGeneID"]).dropna().drop_duplicates()
        for sym_s, ens_s in zip(m_map["HugoSymbol"], m_map["EnsemblGeneID"]):
            ens_id = str(ens_s).split(".")[0].strip()
            sym_clean = str(sym_s).strip()
            if ens_id.startswith("ENSG") and sym_clean and ens_id not in gw_ens_to_sym:
                gw_ens_to_sym[ens_id] = sym_clean
    gw_ens_to_sym.update(ENS_TO_SYM)

    def add_contrast(res: tuple[pd.DataFrame, pd.DataFrame]) -> None:
        p_df, g_df = res
        all_panels.append(p_df)
        gw_by_contrast[str(p_df["contrast_id"].iloc[0])] = g_df.set_index("gw_symbol")

    # 1. GSE252799 (PMID: 39248702) — Zongertinib (BI 1810631, 250 nM, 24h) in NCI-N87 & PC-9_YVMA-5
    tar_252 = ensure_file("GSE252799_RAW.tar")
    n87_ctrl = ["GSM8008000", "GSM8008001", "GSM8008002"]
    n87_zong = ["GSM8007988", "GSM8007989", "GSM8007990"]
    pc9_ctrl = ["GSM8007982", "GSM8007983", "GSM8007984"]
    pc9_zong = ["GSM8007970", "GSM8007971", "GSM8007972"]
    mat_252 = load_featurecounts_from_tar(tar_252, n87_ctrl + n87_zong + pc9_ctrl + pc9_zong)

    add_contrast(
        compute_contrast_full_genome(
            mat_252, n87_ctrl, n87_zong, is_raw_counts=True, id_is_ensembl=True,
            gw_ens_to_sym=gw_ens_to_sym,
            meta={
                "contrast_id": "NCI-N87_Zongertinib_24h",
                "gse": "GSE252799",
                "pmid": "39248702",
                "cell_line": "NCI-N87",
                "lineage": "Gastric",
                "her2_alteration": "ERBB2_amp",
                "perturbation": "Zongertinib (250 nM)",
                "timepoint": "24h",
                "normalization": "Full-library CPM (raw featureCounts)",
            },
        )
    )
    add_contrast(
        compute_contrast_full_genome(
            mat_252, pc9_ctrl, pc9_zong, is_raw_counts=True, id_is_ensembl=True,
            gw_ens_to_sym=gw_ens_to_sym,
            meta={
                "contrast_id": "PC9-YVMA_Zongertinib_24h",
                "gse": "GSE252799",
                "pmid": "39248702",
                "cell_line": "PC-9_YVMA-5",
                "lineage": "NSCLC",
                "her2_alteration": "ERBB2_exon20_YVMA",
                "perturbation": "Zongertinib (250 nM)",
                "timepoint": "24h",
                "normalization": "Full-library CPM (raw featureCounts)",
            },
        )
    )

    # 2. GSE181673 (PMID: 35883003) — BI-4142 (EGFR-sparing HER2 TKI, 6h time-matched) in NCI-H1781 & OE19
    tar_181 = ensure_file("GSE181673_RAW.tar")
    h1781_ctrl = ["GSM5509099", "GSM5509100", "GSM5509101"]
    h1781_bi = ["GSM5509105", "GSM5509106", "GSM5509107"]
    oe19_ctrl = ["GSM5509114", "GSM5509115", "GSM5509116"]
    oe19_bi = ["GSM5509120", "GSM5509121", "GSM5509122"]
    mat_181 = load_featurecounts_from_tar(tar_181, h1781_ctrl + h1781_bi + oe19_ctrl + oe19_bi)

    add_contrast(
        compute_contrast_full_genome(
            mat_181, h1781_ctrl, h1781_bi, is_raw_counts=True, id_is_ensembl=True,
            gw_ens_to_sym=gw_ens_to_sym,
            meta={
                "contrast_id": "NCI-H1781_BI4142_6h",
                "gse": "GSE181673",
                "pmid": "35883003",
                "cell_line": "NCI-H1781",
                "lineage": "NSCLC",
                "her2_alteration": "ERBB2_G776delinsVC",
                "perturbation": "BI-4142 (300 nM)",
                "timepoint": "6h",
                "normalization": "Full-library CPM (raw featureCounts)",
            },
        )
    )
    add_contrast(
        compute_contrast_full_genome(
            mat_181, oe19_ctrl, oe19_bi, is_raw_counts=True, id_is_ensembl=True,
            gw_ens_to_sym=gw_ens_to_sym,
            meta={
                "contrast_id": "OE19_BI4142_6h",
                "gse": "GSE181673",
                "pmid": "35883003",
                "cell_line": "OE19",
                "lineage": "Esophageal/GEJ",
                "her2_alteration": "ERBB2_amp",
                "perturbation": "BI-4142 (100 nM)",
                "timepoint": "6h",
                "normalization": "Full-library CPM (raw featureCounts)",
            },
        )
    )

    # 3. GSE245851 (PMID: 39449023) — NCI-N87 T-DXd & Trastuzumab vs Vehicle (raw Read_Count summed genome-wide)
    rc_cols = [
        "N87-0_Read_Count", "N87-0-2_Read_Count", "N87-0-3_Read_Count",
        "N87-DS-1_Read_Count", "N87-DS-2_Read_Count", "N87-DS-3_Read_Count",
        "N87-T2b_Read_Count", "N87-T2b-2_Read_Count", "N87-T2b-3_Read_Count",
    ]
    mat_245 = df_245.groupby("Gene_Symbol")[rc_cols].sum()
    mat_245.columns = [
        "GSM7849943", "GSM7849944", "GSM7849945",
        "GSM7849949", "GSM7849950", "GSM7849951",
        "GSM7849946", "GSM7849947", "GSM7849948",
    ]
    add_contrast(
        compute_contrast_full_genome(
            mat_245,
            ["GSM7849943", "GSM7849944", "GSM7849945"],
            ["GSM7849949", "GSM7849950", "GSM7849951"],
            is_raw_counts=True, id_is_ensembl=False,
            meta={
                "contrast_id": "NCI-N87_TDXd",
                "gse": "GSE245851",
                "pmid": "39449023",
                "cell_line": "NCI-N87",
                "lineage": "Gastric",
                "her2_alteration": "ERBB2_amp",
                "perturbation": "Trastuzumab deruxtecan (1 ug/mL)",
                "timepoint": "72h",
                "normalization": "Full-library CPM (raw Read_Count)",
            },
        )
    )
    add_contrast(
        compute_contrast_full_genome(
            mat_245,
            ["GSM7849943", "GSM7849944", "GSM7849945"],
            ["GSM7849946", "GSM7849947", "GSM7849948"],
            is_raw_counts=True, id_is_ensembl=False,
            meta={
                "contrast_id": "NCI-N87_Trastuzumab",
                "gse": "GSE245851",
                "pmid": "39449023",
                "cell_line": "NCI-N87",
                "lineage": "Gastric",
                "her2_alteration": "ERBB2_amp",
                "perturbation": "Trastuzumab (1 ug/mL)",
                "timepoint": "72h",
                "normalization": "Full-library CPM (raw Read_Count)",
            },
        )
    )

    # 4. GSE304195 (PMID: 41490884) — SK-BR-3 Lapatinib vs DMSO (DESeq2 normalized full-genome counts)
    fp_304 = ensure_file("GSE304195_SKBR3_DESeq2_normalized_counts.txt.gz")
    df_304 = pd.read_csv(fp_304, sep=None, engine="python")
    df_304 = df_304.rename(
        columns={
            "D1": "GSM9144883", "D2": "GSM9144884", "D3": "GSM9144885",
            "DL1": "GSM9144886", "DL2": "GSM9144887", "DL3": "GSM9144888",
        }
    )
    add_contrast(
        compute_contrast_full_genome(
            df_304,
            ["GSM9144883", "GSM9144884", "GSM9144885"],
            ["GSM9144886", "GSM9144887", "GSM9144888"],
            is_raw_counts=False, id_is_ensembl=False,
            meta={
                "contrast_id": "SK-BR-3_Lapatinib",
                "gse": "GSE304195",
                "pmid": "41490884",
                "cell_line": "SK-BR-3",
                "lineage": "Breast",
                "her2_alteration": "ERBB2_amp",
                "perturbation": "Lapatinib",
                "timepoint": "Acute",
                "normalization": "DESeq2 normalized counts",
            },
        )
    )

    # 5. GSE231525 (PMID: 38886591) — BT-474 Lapatinib Day-9 DTP & Month-9 Resistant vs Control Day 0
    fp_231 = ensure_file("GSE231525_BT474_NormalizedData.tsv.gz")
    df_231 = pd.read_csv(fp_231, sep="\t")
    df_231 = df_231[df_231["Symbol"].notna()].copy()
    bt_cols = ["con_1", "con_2", "con_3", "DTP_1", "DTP_2", "DTP_3", "resistant_1", "resistant_2", "resistant_3"]
    mat_231 = df_231.groupby("Symbol")[bt_cols].mean()
    mat_231.columns = [
        "GSM7287671", "GSM7287672", "GSM7287673",
        "GSM7287674", "GSM7287675", "GSM7287676",
        "GSM7287680", "GSM7287681", "GSM7287682",
    ]
    add_contrast(
        compute_contrast_full_genome(
            mat_231,
            ["GSM7287671", "GSM7287672", "GSM7287673"],
            ["GSM7287674", "GSM7287675", "GSM7287676"],
            is_raw_counts=False, id_is_ensembl=False,
            meta={
                "contrast_id": "BT-474_Lapatinib_DTP9d",
                "gse": "GSE231525",
                "pmid": "38886591",
                "cell_line": "BT-474",
                "lineage": "Breast (HR+/HER2+)",
                "her2_alteration": "ERBB2_amp",
                "perturbation": "Lapatinib (Day-9 DTP)",
                "timepoint": "Day 9",
                "normalization": "Author-normalized expression",
            },
        )
    )
    add_contrast(
        compute_contrast_full_genome(
            mat_231,
            ["GSM7287671", "GSM7287672", "GSM7287673"],
            ["GSM7287680", "GSM7287681", "GSM7287682"],
            is_raw_counts=False, id_is_ensembl=False,
            meta={
                "contrast_id": "BT-474_Lapatinib_Res9mo",
                "gse": "GSE231525",
                "pmid": "38886591",
                "cell_line": "BT-474",
                "lineage": "Breast (HR+/HER2+)",
                "her2_alteration": "ERBB2_amp",
                "perturbation": "Lapatinib (Month-9 Resistant)",
                "timepoint": "Month 9",
                "normalization": "Author-normalized expression",
            },
        )
    )

    summary_df = pd.concat(all_panels, ignore_index=True)
    # Verify exact unique GSM sample denominator (48 unique GSMs across 6 cell-line models)
    uniq_gsms = set()
    for s in pd.concat([summary_df["ctrl_gsms"], summary_df["trt_gsms"]]).unique():
        uniq_gsms.update(x.strip() for x in str(s).split(";") if x.strip())
    assert len(uniq_gsms) == 48, f"Expected 48 unique GSMs, got {len(uniq_gsms)}"
    summary_df.to_csv(BASE_DIR / "geo_erbb2_rnaseq_summary.csv", index=False)

    # Audit all 5 tracked CellGemma runs directly from cellgemma_erbb2_predictions.json
    cg = json.loads(CELLGEMMA_JSON.read_text(encoding="utf-8"))
    source_set = set(cg["source_genes"])

    audit_rows = []
    for run_name, run_obj in cg["runs"].items():
        pdir_map: dict[str, int] = {}
        for g, sym in run_obj["parsed_directions"].items():
            if sym in ("+", 1, "up"):
                pdir_map[g] = 1
            elif sym in ("-", -1, "down"):
                pdir_map[g] = -1
        panel_preds = {g: d for g, d in pdir_map.items() if g in AUDIT_ENSEMBL}
        source_preds = {g: d for g, d in pdir_map.items() if g in source_set}

        for cid, grp in summary_df.groupby("contrast_id", sort=False):
            gmap = grp.set_index("gene")
            # All predicted panel genes present in contrast
            n_eval_all = 0
            n_match_all = 0
            # Predicted panel genes that are empirically DE (q_panel < 0.05 & |log2FC| >= 0.25)
            n_eval_sig = 0
            n_match_sig = 0
            matched_genes = []
            inverted_genes = []

            for g, pred_s in sorted(panel_preds.items()):
                if g not in gmap.index:
                    continue
                row = gmap.loc[g]
                lfc = float(row["log2fc"])
                qp = float(row["q_panel"])
                emp_s = 1 if lfc > 0 else (-1 if lfc < 0 else 0)
                if emp_s == 0:
                    continue
                n_eval_all += 1
                if pred_s == emp_s:
                    n_match_all += 1
                if np.isfinite(qp) and qp < 0.05 and abs(lfc) >= 0.25:
                    n_eval_sig += 1
                    tag = f"{'+' if pred_s>0 else '-'}{g}({lfc:+.2f})"
                    if pred_s == emp_s:
                        n_match_sig += 1
                        matched_genes.append(tag)
                    else:
                        inverted_genes.append(tag)

            # Recall of empirically significant source genes (|log2FC| >= 0.5 & q_panel < 0.05)
            sig_emp_src = grp[(grp["gene"].isin(source_set)) & (grp["q_panel"] < 0.05) & (grp["log2fc"].abs() >= 0.5)]
            n_sig_emp = len(sig_emp_src)
            n_recalled = int(sig_emp_src["gene"].isin(source_preds).sum())
            n_recalled_dir = sum(
                1 for _, r in sig_emp_src.iterrows()
                if r["gene"] in source_preds and ((r["log2fc"] > 0 and source_preds[r["gene"]] == 1) or (r["log2fc"] < 0 and source_preds[r["gene"]] == -1))
            )

            # Genome-wide directional concordance across ALL ~500 CellGemma predicted genes
            gw_map = gw_by_contrast[cid]
            gw_eval_all = 0
            gw_match_all = 0
            gw_eval_sig = 0
            gw_match_sig = 0
            for g, pred_s in pdir_map.items():
                if g not in gw_map.index:
                    continue
                grow = gw_map.loc[g]
                glfc = float(grow["log2fc"])
                gpv = float(grow["pval"])
                emp_s = 1 if glfc > 0 else (-1 if glfc < 0 else 0)
                if emp_s == 0:
                    continue
                gw_eval_all += 1
                if pred_s == emp_s:
                    gw_match_all += 1
                if np.isfinite(gpv) and gpv < 0.05 and abs(glfc) >= 0.25:
                    gw_eval_sig += 1
                    if pred_s == emp_s:
                        gw_match_sig += 1

            audit_rows.append(
                {
                    "cellgemma_run": run_name,
                    "contrast_id": cid,
                    "gse": grp["gse"].iloc[0],
                    "n_total_parsed_genes": len(pdir_map),
                    "n_source_panel_predicted": len(source_preds),
                    "n_audit_panel_predicted": len(panel_preds),
                    "n_eval_all_pred": n_eval_all,
                    "n_concordant_all_pred": n_match_all,
                    "concordance_all_pct": round(100.0 * n_match_all / n_eval_all, 1) if n_eval_all else np.nan,
                    "n_eval_sig_pred": n_eval_sig,
                    "n_concordant_sig_pred": n_match_sig,
                    "concordance_sig_pct": round(100.0 * n_match_sig / n_eval_sig, 1) if n_eval_sig else np.nan,
                    "n_emp_sig_source_degs": n_sig_emp,
                    "n_source_degs_predicted": n_recalled,
                    "n_source_degs_direction_matched": n_recalled_dir,
                    "source_deg_directional_recall_pct": round(100.0 * n_recalled_dir / n_sig_emp, 1) if n_sig_emp else np.nan,
                    "gw_n_eval_all": gw_eval_all,
                    "gw_concordance_all_pct": round(100.0 * gw_match_all / gw_eval_all, 1) if gw_eval_all else np.nan,
                    "gw_n_eval_sig": gw_eval_sig,
                    "gw_n_concordant_sig": gw_match_sig,
                    "gw_concordance_sig_pct": round(100.0 * gw_match_sig / gw_eval_sig, 1) if gw_eval_sig else np.nan,
                    "sig_concordant_genes": "; ".join(matched_genes),
                    "sig_inverted_genes": "; ".join(inverted_genes),
                }
            )

    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(BASE_DIR / "cellgemma_erbb2_concordance_audit.csv", index=False)

    # Print key diagnostic matrices
    piv = summary_df.pivot(index="gene", columns="contrast_id", values="log2fc")
    key_genes = [
        "ERBB2", "ERBB3", "EGFR", "DUSP6", "SPRY4", "ETV4", "ETV5", "FOSL1", "PHLDA1", "DUSP4",
        "MYC", "CCND1", "MKI67", "FASN", "SCD", "LDLR", "HK2", "BCL2L1", "MCL1", "ESR1", "FOXA1",
        "GATA3", "CDKN1A", "MDM2", "DDIT4", "ATF4", "ERRFI1", "CRBN", "VHL",
    ]
    print("=== KEY EMPIRICAL LOG2FC ACROSS 9 CONTRASTS (5 INDEPENDENT GEO COHORTS) ===")
    print(piv.reindex(key_genes).round(2).to_string())

    print(f"Verified unique GEO samples: N = {len(uniq_gsms)} unique GSMs across {summary_df['cell_line'].nunique()} cell-line models ({summary_df['contrast_id'].nunique()} contrasts)")
    print("\n=== TRACKED CELLGEMMA AUDIT SUMMARY (MATCHED PERTURBATION PAIRS + GENOME-WIDE) ===")
    cols_a = ["cellgemma_run", "contrast_id", "n_eval_sig_pred", "n_concordant_sig_pred", "concordance_sig_pct", "source_deg_directional_recall_pct", "gw_n_eval_sig", "gw_concordance_sig_pct"]
    print(audit_df[cols_a].to_string(index=False))


if __name__ == "__main__":
    main()
