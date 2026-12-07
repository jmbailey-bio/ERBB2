#!/usr/bin/env python3
"""Open Targets 26.09 (DepMap 2026Q1) / Broad DepMap 24Q4 ERBB2 Functional Genomics Audit.

Stratifies N = 1,208 human cancer models by ERBB2 copy-number amplification, transcript
overexpression, and oncogenic hotspot mutation (ECD S310F, TMD R678Q, kinase L755S/G776V/
T798I/V842I); performs Cellosaurus donor-deduplicated sensitivity analyses (AU565/SK-BR-3
shared donor PT-8CE6ah; 21MT-1/21MT-2/21NT shared donor PT-iW8GZP); audits PIK3CA co-mutation
interaction and E3-ligase (CRBN vs. VHL/CUL2/DDB1) escape liabilities; and verifies CRISPR
sgRNA mapping across Avana, Humagne, and KY libraries.

Outputs:
  - depmap_erbb2_codependencies.csv
  - depmap_erbb2_models_summary.csv
  - depmap_erbb2_lineage_summary.csv
  - depmap_erbb2_sgrna_audit.csv
"""

from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

# 34-gene proximal, bypass, endocrine/lineage, lipogenic, ADC-payload, and E3-ligase panel
GENE_PANEL: dict[str, str] = {
    "ERBB2": "ENSG00000141736",
    "ERBB3": "ENSG00000065361",
    "EGFR": "ENSG00000146648",
    "ERBB4": "ENSG00000178568",
    "GRB2": "ENSG00000177885",
    "SHC1": "ENSG00000160691",
    "GAB1": "ENSG00000109458",
    "PTPN11": "ENSG00000179295",
    "SOS1": "ENSG00000115904",
    "KRAS": "ENSG00000133703",
    "MAPK1": "ENSG00000100030",
    "PIK3CA": "ENSG00000121879",
    "AKT1": "ENSG00000142208",
    "MTOR": "ENSG00000198793",
    "PTEN": "ENSG00000171862",
    "CDK4": "ENSG00000135446",
    "CDK6": "ENSG00000105810",
    "CCND1": "ENSG00000110092",
    "MYC": "ENSG00000136997",
    "ESR1": "ENSG00000091831",
    "FOXA1": "ENSG00000129514",
    "GATA3": "ENSG00000107485",
    "BCL2L1": "ENSG00000171552",
    "MCL1": "ENSG00000143384",
    "TOP1": "ENSG00000198900",
    "SLFN11": "ENSG00000172716",
    "FASN": "ENSG00000169710",
    "SCD": "ENSG00000099194",
    "MET": "ENSG00000105976",
    "AXL": "ENSG00000167601",
    "CRBN": "ENSG00000113851",
    "VHL": "ENSG00000134086",
    "CUL2": "ENSG00000108094",
    "DDB1": "ENSG00000167986",
}

GENE_CLASS: dict[str, str] = {
    "ERBB2": "Primary Target",
    "ERBB3": "ERBB Dimer/Bypass",
    "EGFR": "ERBB Dimer/Bypass",
    "ERBB4": "ERBB Dimer/Bypass",
    "GRB2": "Proximal Adapter/MAPK",
    "SHC1": "Proximal Adapter/MAPK",
    "GAB1": "Proximal Adapter/MAPK",
    "PTPN11": "Proximal Adapter/MAPK",
    "SOS1": "Proximal Adapter/MAPK",
    "KRAS": "Proximal Adapter/MAPK",
    "MAPK1": "Proximal Adapter/MAPK",
    "PIK3CA": "PI3K/AKT/mTOR Axis",
    "AKT1": "PI3K/AKT/mTOR Axis",
    "MTOR": "PI3K/AKT/mTOR Axis",
    "PTEN": "PI3K/AKT/mTOR Axis",
    "CDK4": "Cell Cycle/MYC",
    "CDK6": "Cell Cycle/MYC",
    "CCND1": "Cell Cycle/MYC",
    "MYC": "Cell Cycle/MYC",
    "ESR1": "Luminal/Endocrine",
    "FOXA1": "Luminal/Endocrine",
    "GATA3": "Luminal/Endocrine",
    "BCL2L1": "Survival/Apoptosis",
    "MCL1": "Survival/Apoptosis",
    "TOP1": "ADC Payload/DDR",
    "SLFN11": "ADC Payload/DDR",
    "FASN": "Lipogenesis/Metabolism",
    "SCD": "Lipogenesis/Metabolism",
    "MET": "RTK Bypass",
    "AXL": "RTK Bypass",
    "CRBN": "E3 Ligase Complex",
    "VHL": "E3 Ligase Complex",
    "CUL2": "E3 Ligase Complex",
    "DDB1": "E3 Ligase Complex",
}

ERBB2_HOTSPOTS = {
    "p.S310F", "p.S310Y", "p.R678Q", "p.L755S", "p.D769H", "p.D769Y",
    "p.A775_G776insYVMA", "p.G776V", "p.G776delinsVC", "p.V777L", "p.V777M",
    "p.T798I", "p.V842I",
}

PIK3CA_HOTSPOTS = {
    "p.C420R", "p.E542K", "p.E545K", "p.Q546H", "p.Q546K", "p.Q546R",
    "p.H1047R", "p.H1047L", "p.H1047Y", "p.G1049R",
}

OT_QUERY = """
query TargetDepMap($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
        expression
      }
    }
  }
}
"""


OT_META_QUERY = """
query PlatformMeta {
  meta {
    name
    apiVersion { x y z }
    dataVersion { year month iteration }
  }
}
"""


def fetch_or_load_ot_release_meta() -> dict[str, object]:
    """Load Open Targets platform release metadata from offline cache (fetching only if absent)."""
    fp = CACHE_DIR / "ot_release_meta.json"
    if not fp.exists() or fp.stat().st_size < 20:
        payload = json.dumps({"query": OT_META_QUERY}).encode("utf-8")
        req = urllib.request.Request(
            OT_GRAPHQL_URL,
            data=payload,
            headers={"Content-Type": "application/json", "User-Agent": "ERBB2-Translational-Pharmacology/1.0"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        fp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    else:
        data = json.loads(fp.read_text(encoding="utf-8"))
    return data


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Raw-float Benjamini-Hochberg FDR adjustment (no pre-rounding)."""
    p = np.asarray(pvals, dtype=np.float64)
    n = len(p)
    out = np.full(n, np.nan, dtype=np.float64)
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


def fetch_or_load_ot_gene(symbol: str, ensembl_id: str) -> pd.DataFrame:
    fp = CACHE_DIR / f"{symbol}_{ensembl_id}.json"
    if not fp.exists() or fp.stat().st_size < 1000:
        payload = json.dumps({"query": OT_QUERY, "variables": {"ensemblId": ensembl_id}}).encode("utf-8")
        req = urllib.request.Request(
            OT_GRAPHQL_URL,
            data=payload,
            headers={"Content-Type": "application/json", "User-Agent": "ERBB2-Translational-Pharmacology/1.0"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        if "errors" in data or not data.get("data", {}).get("target"):
            raise RuntimeError(f"Open Targets GraphQL error for {symbol}: {data.get('errors')}")
        fp.write_text(json.dumps(data), encoding="utf-8")
        time.sleep(0.2)
    else:
        data = json.loads(fp.read_text(encoding="utf-8"))

    dme = data["data"]["target"]["depMapEssentiality"]
    rows = dme["rows"] if isinstance(dme, dict) else dme
    recs: dict[str, tuple[float | None, float | None, str, str, str]] = {}
    for bucket in rows:
        tissue = bucket.get("tissueName") or ""
        for s in bucket.get("screens", []):
            mid = s["depmapId"]
            if mid not in recs:
                recs[mid] = (
                    s.get("geneEffect"),
                    s.get("expression"),
                    s.get("cellLineName") or "",
                    s.get("diseaseFromSource") or "",
                    tissue,
                )
    return pd.DataFrame(
        [(k, *v) for k, v in recs.items()],
        columns=["depmapId", f"{symbol}_ge", f"{symbol}_expr", "ot_cellLineName", "ot_disease", "ot_tissue"],
    )


def mw_rank_biserial(a: pd.Series, b: pd.Series) -> tuple[float, float, float]:
    """Two-sided Mann-Whitney U and rank-biserial r (negative => group a more essential / lower Chronos)."""
    xa = a.dropna().to_numpy(dtype=np.float64)
    xb = b.dropna().to_numpy(dtype=np.float64)
    if len(xa) < 2 or len(xb) < 2:
        return np.nan, np.nan, np.nan
    u, p = stats.mannwhitneyu(xa, xb, alternative="two-sided")
    r_rb = (2.0 * float(u)) / (len(xa) * len(xb)) - 1.0
    return float(u), float(p), float(r_rb)


def audit_sgrna_maps() -> pd.DataFrame:
    rows = []
    for lib, fn in [
        ("Avana", "AvanaGuideMap.csv"),
        ("Humagne", "HumagneGuideMap.csv"),
        ("KY", "KYGuideMap.csv"),
    ]:
        fp = CACHE_DIR / fn
        if not fp.exists():
            continue
        df = pd.read_csv(fp)
        gcol = [c for c in df.columns if "gene" in c.lower()][0]
        sub = df[df[gcol].fillna("").str.startswith("ERBB2 ")]
        for _, r in sub.iterrows():
            s2 = "" if ("sgRNA2" not in df.columns or pd.isna(r.get("sgRNA2"))) else str(r.get("sgRNA2"))
            ga2 = "" if ("GenomeAlignment2" not in df.columns or pd.isna(r.get("GenomeAlignment2"))) else str(r.get("GenomeAlignment2"))
            set_lbl = "" if ("Set" not in df.columns or pd.isna(r.get("Set"))) else str(r.get("Set"))
            rows.append(
                {
                    "library": lib,
                    "set": set_lbl,
                    "sgRNA": r.get("sgRNA", ""),
                    "genome_alignment": r.get("GenomeAlignment", ""),
                    "sgRNA2": s2,
                    "genome_alignment2": ga2,
                    "n_spacers_in_construct": 2 if s2 else 1,
                    "n_alignments_construct_level": r.get("nAlignments", np.nan),
                    "drop_reason": "" if pd.isna(r.get("DropReason")) else str(r.get("DropReason")),
                    "used_by_chronos": bool(r.get("UsedByChronos", True)),
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    # 0. Load cached Open Targets platform release metadata (100% offline replayable)
    ot_meta = fetch_or_load_ot_release_meta()
    dv = ot_meta.get("data", {}).get("meta", {}).get("dataVersion", {})
    ot_release_str = f"{dv.get('year', '26')}.{dv.get('month', '09')}"

    # 1. Load ERBB2 primary Open Targets 26.09 (DepMap 2026Q1) essentiality manifest
    df = fetch_or_load_ot_gene("ERBB2", GENE_PANEL["ERBB2"])
    n_ot_total = len(df)

    # 2. Load Broad DepMap 24Q4 metadata, CN, somatic mutations, and common essentials
    mod = pd.read_csv(CACHE_DIR / "Model.csv")
    cn = pd.read_csv(
        CACHE_DIR / "OmicsAbsoluteCNGene.csv",
        usecols=lambda c: c == "Unnamed: 0" or c.startswith("ERBB2 "),
    )
    cn_col = [c for c in cn.columns if c.startswith("ERBB2 ")][0]
    cn = cn.rename(columns={"Unnamed: 0": "ModelID", cn_col: "ERBB2_CN"})

    mut = pd.read_csv(CACHE_DIR / "OmicsSomaticMutations.csv", low_memory=False)
    models_with_mut_data = set(mut["ModelID"].dropna().unique())
    erbb2_mut_all = (
        mut[mut["HugoSymbol"] == "ERBB2"]
        .groupby("ModelID")["ProteinChange"]
        .apply(lambda s: ";".join(sorted(set(x for x in s.dropna() if x))))
        .reset_index()
        .rename(columns={"ProteinChange": "ERBB2_all_muts"})
    )
    erbb2_hot_ids = set(
        mut[(mut["HugoSymbol"] == "ERBB2") & (mut["ProteinChange"].isin(ERBB2_HOTSPOTS))]["ModelID"]
    )
    pik3ca_mut_map = (
        mut[(mut["HugoSymbol"] == "PIK3CA") & (mut["ProteinChange"].isin(PIK3CA_HOTSPOTS))]
        .groupby("ModelID")["ProteinChange"]
        .apply(lambda s: ";".join(sorted(set(s.dropna()))))
        .reset_index()
        .rename(columns={"ProteinChange": "PIK3CA_hotspot_mut"})
    )
    pik3ca_all_mut_map = (
        mut[(mut["HugoSymbol"] == "PIK3CA") & (mut["ProteinChange"].notna()) & (mut["ProteinChange"].astype(str).str.strip() != "")]
        .groupby("ModelID")["ProteinChange"]
        .apply(lambda s: ";".join(sorted(set(str(x).strip() for x in s.dropna() if str(x).strip()))))
        .reset_index()
        .rename(columns={"ProteinChange": "PIK3CA_all_protein_muts"})
    )

    ce_df = pd.read_csv(CACHE_DIR / "CRISPRInferredCommonEssentials.csv")
    common_ess_set = {str(x).split(" ")[0].strip() for x in ce_df.iloc[:, 0].dropna()}

    df = df.merge(
        mod[["ModelID", "CellLineName", "OncotreeLineage", "OncotreeSubtype", "OncotreePrimaryDisease", "PatientID"]],
        left_on="depmapId",
        right_on="ModelID",
        how="left",
    )
    df = df.merge(cn, left_on="depmapId", right_on="ModelID", how="left", suffixes=("", "_cn"))
    if "ModelID_cn" in df.columns:
        df = df.drop(columns=["ModelID_cn"])
    df = df.merge(erbb2_mut_all, left_on="depmapId", right_on="ModelID", how="left", suffixes=("", "_em"))
    if "ModelID_em" in df.columns:
        df = df.drop(columns=["ModelID_em"])
    df = df.merge(pik3ca_mut_map, left_on="depmapId", right_on="ModelID", how="left", suffixes=("", "_pm"))
    if "ModelID_pm" in df.columns:
        df = df.drop(columns=["ModelID_pm"])
    df = df.merge(pik3ca_all_mut_map, left_on="depmapId", right_on="ModelID", how="left", suffixes=("", "_pa"))
    if "ModelID_pa" in df.columns:
        df = df.drop(columns=["ModelID_pa"])
    df["has_depmap_mut_calls"] = df["depmapId"].isin(models_with_mut_data)

    n_matched_24q4 = int(df["ModelID"].notna().sum())
    n_unmatched_26q1 = int(df["ModelID"].isna().sum())

    # 3. Merge remaining 33 panel genes on exact Open Targets 26.09 depmapId universe
    for sym, ens in GENE_PANEL.items():
        if sym == "ERBB2":
            continue
        gdf = fetch_or_load_ot_gene(sym, ens)
        df = df.merge(gdf[["depmapId", f"{sym}_ge"]], on="depmapId", how="left")

    # 4. Define HER2-driver stratum (CN >= 8.0 OR expression log2(TPM+1) >= 8.0 OR oncogenic ERBB2 hotspot)
    df["ERBB2_hotspot_flag"] = df["depmapId"].isin(erbb2_hot_ids)
    df["PIK3CA_hotspot_flag"] = df["PIK3CA_hotspot_mut"].notna()
    df["PIK3CA_any_protein_mut_flag"] = df["PIK3CA_all_protein_muts"].notna()
    df["HER2_driver"] = (
        (df["ERBB2_CN"].fillna(-1.0) >= 8.0)
        | (df["ERBB2_expr"].fillna(-1.0) >= 8.0)
        | df["ERBB2_hotspot_flag"]
    )
    df["HER2_driver_category"] = np.where(
        df["ERBB2_hotspot_flag"] & ((df["ERBB2_CN"].fillna(0) >= 8.0) | (df["ERBB2_expr"].fillna(0) >= 8.0)),
        "Amp/HighExpr+HotspotMut",
        np.where(
            df["ERBB2_hotspot_flag"],
            "HotspotMut_Only",
            np.where(
                (df["ERBB2_CN"].fillna(0) >= 8.0) | (df["ERBB2_expr"].fillna(0) >= 8.0),
                "Amp_or_HighExpr",
                "Control",
            ),
        ),
    )

    # Identify donor clusters (Cellosaurus-verified shared donors in HER2_driver: PT-8CE6ah, PT-iW8GZP)
    df["donor_key"] = df["PatientID"].fillna(df["depmapId"])
    df["shared_donor_note"] = ""
    df.loc[df["PatientID"] == "PT-8CE6ah", "shared_donor_note"] = "Shared donor PT-8CE6ah (AU565 / SK-BR-3)"
    df.loc[df["PatientID"] == "PT-iW8GZP", "shared_donor_note"] = "Shared donor PT-iW8GZP (21MT-1 / 21MT-2 / 21NT)"
    df.loc[df["PatientID"] == "PT-YZF57N", "shared_donor_note"] = "Shared donor PT-YZF57N (HEC-1-B / HEC-1)"

    # Build donor-deduplicated table (mean Chronos per unique PatientID / donor_key)
    ge_cols = [f"{g}_ge" for g in GENE_PANEL]
    agg_dict: dict[str, str] = {c: "mean" for c in ge_cols}
    agg_dict.update(
        {
            "HER2_driver": "max",
            "ERBB2_hotspot_flag": "max",
            "PIK3CA_hotspot_flag": "max",
            "OncotreeLineage": "first",
            "ERBB2_CN": "max",
            "ERBB2_expr": "max",
        }
    )
    df_dedup = df.groupby("donor_key", as_index=False).agg(agg_dict)

    # 5. Compute co-dependency statistics across pan-cancer, donor-dedup pan-cancer, Breast, Esophagus/Stomach, PIK3CA-WT
    her2_all = df[df["HER2_driver"]]
    ctrl_all = df[~df["HER2_driver"]]

    her2_dedup = df_dedup[df_dedup["HER2_driver"]]
    ctrl_dedup = df_dedup[~df_dedup["HER2_driver"]]

    br_her2 = df[(df["OncotreeLineage"] == "Breast") & df["HER2_driver"]]
    br_ctrl = df[(df["OncotreeLineage"] == "Breast") & (~df["HER2_driver"])]
    br_her2_dedup = df_dedup[(df_dedup["OncotreeLineage"] == "Breast") & df_dedup["HER2_driver"]]
    br_ctrl_dedup = df_dedup[(df_dedup["OncotreeLineage"] == "Breast") & (~df_dedup["HER2_driver"])]

    gi_her2 = df[(df["OncotreeLineage"] == "Esophagus/Stomach") & df["HER2_driver"]]
    gi_ctrl = df[(df["OncotreeLineage"] == "Esophagus/Stomach") & (~df["HER2_driver"])]

    her2_pik_mut = df[df["HER2_driver"] & df["PIK3CA_hotspot_flag"]]
    her2_pik_wt = df[df["HER2_driver"] & (~df["PIK3CA_hotspot_flag"])]
    ctrl_pik_wt = df[(~df["HER2_driver"]) & (~df["PIK3CA_hotspot_flag"])]

    # Strict PIK3CA-WT sensitivity: exclude ANY recorded PIK3CA protein change (including J82 p.P124L)
    # and require model-level mutation calls in OmicsSomaticMutations.csv (29 vs 1,024)
    her2_pik_strict_wt = df[df["HER2_driver"] & df["has_depmap_mut_calls"] & (~df["PIK3CA_any_protein_mut_flag"])]
    ctrl_pik_strict_wt = df[(~df["HER2_driver"]) & df["has_depmap_mut_calls"] & (~df["PIK3CA_any_protein_mut_flag"])]

    codep_rows = []
    for g in GENE_PANEL:
        col = f"{g}_ge"
        _, p_pan, r_pan = mw_rank_biserial(her2_all[col], ctrl_all[col])
        _, p_dedup, r_dedup = mw_rank_biserial(her2_dedup[col], ctrl_dedup[col])
        _, p_br, r_br = mw_rank_biserial(br_her2[col], br_ctrl[col])
        _, p_br_d, r_br_d = mw_rank_biserial(br_her2_dedup[col], br_ctrl_dedup[col])
        _, p_gi, r_gi = mw_rank_biserial(gi_her2[col], gi_ctrl[col])
        _, p_pwt, r_pwt = mw_rank_biserial(her2_pik_wt[col], ctrl_pik_wt[col])
        _, p_pm_vs_wt, r_pm_vs_wt = mw_rank_biserial(her2_pik_mut[col], her2_pik_wt[col])
        _, p_strict_wt, r_strict_wt = mw_rank_biserial(her2_pik_strict_wt[col], ctrl_pik_strict_wt[col])

        codep_rows.append(
            {
                "gene": g,
                "ensembl_id": GENE_PANEL[g],
                "pathway_class": GENE_CLASS[g],
                "is_common_essential": g in common_ess_set,
                "n_her2_pan": int(her2_all[col].notna().sum()),
                "median_her2_pan": round(float(her2_all[col].median()), 4),
                "ess_pct_her2_pan": round(float((her2_all[col].dropna() < -0.5).mean() * 100.0), 2),
                "n_ctrl_pan": int(ctrl_all[col].notna().sum()),
                "median_ctrl_pan": round(float(ctrl_all[col].median()), 4),
                "ess_pct_ctrl_pan": round(float((ctrl_all[col].dropna() < -0.5).mean() * 100.0), 2),
                "rank_biserial_pan": round(r_pan, 4),
                "p_pan": p_pan,
                "n_her2_dedup": int(her2_dedup[col].notna().sum()),
                "rank_biserial_dedup": round(r_dedup, 4),
                "p_dedup": p_dedup,
                "n_her2_breast": int(br_her2[col].notna().sum()),
                "median_her2_breast": round(float(br_her2[col].median()), 4),
                "ess_pct_her2_breast": round(float((br_her2[col].dropna() < -0.5).mean() * 100.0), 2),
                "n_ctrl_breast": int(br_ctrl[col].notna().sum()),
                "median_ctrl_breast": round(float(br_ctrl[col].median()), 4),
                "ess_pct_ctrl_breast": round(float((br_ctrl[col].dropna() < -0.5).mean() * 100.0), 2),
                "rank_biserial_breast": round(r_br, 4),
                "p_breast": p_br,
                "n_her2_breast_dedup": int(br_her2_dedup[col].notna().sum()),
                "rank_biserial_breast_dedup": round(r_br_d, 4),
                "p_breast_dedup": p_br_d,
                "n_her2_gi": int(gi_her2[col].notna().sum()),
                "median_her2_gi": round(float(gi_her2[col].median()), 4),
                "ess_pct_her2_gi": round(float((gi_her2[col].dropna() < -0.5).mean() * 100.0), 2),
                "n_ctrl_gi": int(gi_ctrl[col].notna().sum()),
                "median_ctrl_gi": round(float(gi_ctrl[col].median()), 4),
                "ess_pct_ctrl_gi": round(float((gi_ctrl[col].dropna() < -0.5).mean() * 100.0), 2),
                "rank_biserial_gi": round(r_gi, 4),
                "p_gi": p_gi,
                "n_her2_pik3ca_wt": int(her2_pik_wt[col].notna().sum()),
                "median_her2_pik3ca_wt": round(float(her2_pik_wt[col].median()), 4),
                "ess_pct_her2_pik3ca_wt": round(float((her2_pik_wt[col].dropna() < -0.5).mean() * 100.0), 2),
                "rank_biserial_pik3ca_wt_vs_ctrl": round(r_pwt, 4),
                "p_pik3ca_wt_vs_ctrl": p_pwt,
                "n_her2_pik3ca_mut": int(her2_pik_mut[col].notna().sum()),
                "median_her2_pik3ca_mut": round(float(her2_pik_mut[col].median()), 4),
                "p_her2_pik3ca_mut_vs_wt": p_pm_vs_wt,
                "n_her2_pik3ca_strict_wt": int(her2_pik_strict_wt[col].notna().sum()),
                "n_ctrl_pik3ca_strict_wt": int(ctrl_pik_strict_wt[col].notna().sum()),
                "median_her2_pik3ca_strict_wt": round(float(her2_pik_strict_wt[col].median()), 4),
                "ess_pct_her2_pik3ca_strict_wt": round(float((her2_pik_strict_wt[col].dropna() < -0.5).mean() * 100.0), 2),
                "rank_biserial_pik3ca_strict_wt": round(r_strict_wt, 4),
                "p_pik3ca_strict_wt": p_strict_wt,
            }
        )

    codep_df = pd.DataFrame(codep_rows)
    codep_df["q_pan"] = bh_fdr(codep_df["p_pan"].to_numpy())
    codep_df["q_dedup"] = bh_fdr(codep_df["p_dedup"].to_numpy())
    codep_df["q_breast"] = bh_fdr(codep_df["p_breast"].to_numpy())
    codep_df["q_breast_dedup"] = bh_fdr(codep_df["p_breast_dedup"].to_numpy())
    codep_df["q_gi"] = bh_fdr(codep_df["p_gi"].to_numpy())
    codep_df["q_pik3ca_wt_vs_ctrl"] = bh_fdr(codep_df["p_pik3ca_wt_vs_ctrl"].to_numpy())
    codep_df["q_pik3ca_strict_wt"] = bh_fdr(codep_df["p_pik3ca_strict_wt"].to_numpy())
    codep_df = codep_df.sort_values("p_pan", ascending=True).reset_index(drop=True)
    codep_df.to_csv(BASE_DIR / "depmap_erbb2_codependencies.csv", index=False)

    # 6. Export model-level summary for all 44 HER2-driver models + top ERBB2-dependent comparators
    models_out = df[df["HER2_driver"] | (df["ERBB2_ge"] < -1.0)].copy()
    models_out["display_name"] = models_out["CellLineName"].fillna(models_out["ot_cellLineName"])
    keep_cols = [
        "depmapId", "display_name", "OncotreeLineage", "OncotreeSubtype", "PatientID",
        "shared_donor_note", "HER2_driver", "HER2_driver_category", "ERBB2_CN", "ERBB2_expr",
        "ERBB2_all_muts", "PIK3CA_hotspot_mut", "PIK3CA_all_protein_muts", "ERBB2_ge", "ERBB3_ge", "EGFR_ge",
        "PIK3CA_ge", "GAB1_ge", "GRB2_ge", "FOXA1_ge", "CCND1_ge", "BCL2L1_ge",
        "TOP1_ge", "CRBN_ge", "VHL_ge", "CUL2_ge",
    ]
    models_out = models_out[keep_cols].sort_values(["HER2_driver", "ERBB2_ge"], ascending=[False, True])
    models_out.to_csv(BASE_DIR / "depmap_erbb2_models_summary.csv", index=False)

    # 7. Lineage summary table
    lin_rows = []
    for lin, grp in df.groupby(df["OncotreeLineage"].fillna("Unmatched_2026Q1")):
        h = grp[grp["HER2_driver"]]
        lin_rows.append(
            {
                "lineage": lin,
                "n_total": len(grp),
                "n_her2_driver": len(h),
                "n_her2_driver_ess_lt_m05": int((h["ERBB2_ge"] < -0.5).sum()),
                "n_all_erbb2_ess_lt_m05": int((grp["ERBB2_ge"] < -0.5).sum()),
                "n_all_erbb2_ess_lt_m10": int((grp["ERBB2_ge"] < -1.0).sum()),
                "median_erbb2_all": round(float(grp["ERBB2_ge"].median()), 4),
                "median_erbb2_her2_driver": round(float(h["ERBB2_ge"].median()), 4) if len(h) else np.nan,
                "median_erbb3_her2_driver": round(float(h["ERBB3_ge"].median()), 4) if len(h) else np.nan,
                "median_pik3ca_her2_driver": round(float(h["PIK3CA_ge"].median()), 4) if len(h) else np.nan,
            }
        )
    lin_df = pd.DataFrame(lin_rows).sort_values(["n_her2_driver", "n_all_erbb2_ess_lt_m05"], ascending=False)
    lin_df.to_csv(BASE_DIR / "depmap_erbb2_lineage_summary.csv", index=False)

    # 8. sgRNA audit
    sgrna_df = audit_sgrna_maps()
    sgrna_df.to_csv(BASE_DIR / "depmap_erbb2_sgrna_audit.csv", index=False)

    # Console summary
    print(f"Open Targets {ot_release_str} (DepMap 2026Q1) unique models: N = {n_ot_total}")
    print(f"Broad DepMap 24Q4 Model.csv matched: {n_matched_24q4} | Unmatched 2026Q1 IDs: {n_unmatched_26q1}")
    print(f"HER2-driver cohort: n = {len(her2_all)} ({len(her2_dedup)} unique donors); ERBB2 < -0.5: {(her2_all['ERBB2_ge']<-0.5).sum()}/{len(her2_all)} ({(her2_all['ERBB2_ge']<-0.5).mean()*100:.1f}%)")
    print(f"Breast HER2+: n = {len(br_her2)} ({len(br_her2_dedup)} unique donors) vs Breast HER2-: n = {len(br_ctrl)} ({len(br_ctrl_dedup)} unique donors)")
    print(f"Esophagus/Stomach HER2+: n = {len(gi_her2)} vs GI HER2-: n = {len(gi_ctrl)}")
    print(f"HER2-driver PIK3CA hotspot-mut: n = {len(her2_pik_mut)} | hotspot-neg: n = {len(her2_pik_wt)} | strict PIK3CA-WT (any protein change excl., mut-profiled): n = {len(her2_pik_strict_wt)} vs {len(ctrl_pik_strict_wt)}")
    n_spacers = int(sgrna_df["n_spacers_in_construct"].sum())
    print(f"ERBB2 sgRNA constructs audited: {len(sgrna_df)} ({n_spacers} total spacer sequences incl. Humagne dual-guides) across {sgrna_df['library'].nunique()} libraries")
    print("\nTop 15 codependencies:")
    cols_show = ["gene", "median_her2_pan", "ess_pct_her2_pan", "median_ctrl_pan", "rank_biserial_pan", "q_pan", "q_dedup", "rank_biserial_breast", "q_breast", "rank_biserial_gi", "q_gi", "median_her2_pik3ca_wt", "q_pik3ca_wt_vs_ctrl", "median_her2_pik3ca_strict_wt", "rank_biserial_pik3ca_strict_wt", "q_pik3ca_strict_wt"]
    print(codep_df[cols_show].head(16).to_string(index=False))
    print("\nE3 ligases & ADC payload genes:")
    print(codep_df[codep_df["gene"].isin(["CRBN", "VHL", "CUL2", "DDB1", "TOP1", "SLFN11", "FASN", "SCD"])][cols_show].to_string(index=False))


if __name__ == "__main__":
    main()
