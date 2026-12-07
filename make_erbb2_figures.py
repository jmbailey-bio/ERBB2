#!/usr/bin/env python3
"""Generate Publication-Grade 300-DPI Figures 1-5 for ERBB2 Translational Pharmacology Preprint.

Strictly reads ONLY tracked empirical CSV files in the workspace root (zero cache-directory reads)
for 100% standalone reproducibility:
  - Figure 1: figures/fig1_erbb2_depmap_codependency.png
  - Figure 2: figures/fig2_erbb2_transcriptomics_cellgemma.png
  - Figure 3: figures/fig3_erbb2_faers_safety.png
  - Figure 4: figures/fig4_erbb2_structure_protac.png
  - Figure 5: figures/fig5_erbb2_protac_2d_structures.png
"""

from __future__ import annotations

import argparse
import io
import math
from pathlib import Path

import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
        "font.size": 8.5,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
    }
)


def make_fig1_depmap() -> None:
    codep = pd.read_csv(BASE_DIR / "depmap_erbb2_codependencies.csv")
    models = pd.read_csv(BASE_DIR / "depmap_erbb2_models_summary.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.15), gridspec_kw={"width_ratios": [1.18, 1.0]})

    # Panel A: Essentiality rates (% Chronos < -0.5) across 15 focal genes
    genes = [
        "ERBB2", "PIK3CA", "ERBB3", "FOXA1", "GAB1", "GRB2", "CCND1", "EGFR",
        "BCL2L1", "PTPN11", "TOP1", "VHL", "CUL2", "DDB1", "CRBN",
    ]
    sub = codep.set_index("gene").reindex(genes).reset_index()
    y = np.arange(len(genes))
    h = 0.36

    ax1.barh(y - h / 2, sub["ess_pct_her2_pan"], height=h, color="#1d4ed8", alpha=0.90, label="HER2-Driver Pan-Cancer (n = 44)")
    ax1.barh(y + h / 2, sub["ess_pct_her2_breast"], height=h, color="#0d9488", alpha=0.88, label="HER2+ Breast (n = 15)")
    ax1.scatter(sub["ess_pct_ctrl_pan"], y, marker="D", s=26, color="#0f172a", zorder=5, label="Non-HER2 Controls (n = 1,164)")

    for i, r in sub.iterrows():
        q_p = r["q_pan"]
        q_b = r["q_breast"]
        star = ""
        if pd.notna(q_p) and q_p < 0.05 and pd.notna(q_b) and q_b < 0.05:
            star = "**"
        elif pd.notna(q_p) and q_p < 0.05:
            star = "*"
        x_txt = max(r["ess_pct_her2_pan"], r["ess_pct_her2_breast"], r["ess_pct_ctrl_pan"]) + 1.8
        if star:
            ax1.text(min(x_txt, 103.0), i, star, va="center", ha="left", fontsize=8.5, fontweight="bold", color="#b91c1c")

    # Highlight CRBN vs VHL E3 zone
    ax1.axhspan(10.55, 14.45, color="#fef3c7", alpha=0.45, zorder=0)
    ax1.text(31.0, 14.02, "CRBN: 0.0% essential\n(high lossless escape)", fontsize=6.9, color="#92400e", va="center",
             bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#f59e0b", lw=0.7))

    ax1.set_yticks(y)
    ax1.set_yticklabels(genes, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 111)
    ax1.set_xlabel("CRISPR Essentiality Rate (% Models with Chronos < −0.5)\n*Pan-cancer BH-FDR q < 0.05; **Both Pan-Cancer & Within-Breast q < 0.05")
    ax1.set_title("A. ERBB2 Co-Dependencies & E3-Ligase Escape Asymmetry (OT 26.09)")
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=6.9)

    # Panel B: ERBB2 vs ERBB3 Chronos scatter across HER2-driver & high-dependency models
    her2_m = models[models["HER2_driver"] == True].copy()
    ctrl_m = models[models["HER2_driver"] == False].copy()

    ax2.axvline(-0.5, color="#64748b", linestyle="--", lw=0.9, alpha=0.7)
    ax2.axhline(-0.5, color="#64748b", linestyle="--", lw=0.9, alpha=0.7)
    ax2.scatter(ctrl_m["ERBB2_ge"], ctrl_m["ERBB3_ge"], s=24, color="#94a3b8", alpha=0.55, label="Non-HER2 ERBB2 < −1.0 (other)")

    lin_styles = [
        ("Breast", "#1d4ed8", "o", "HER2+ Breast (n = 15)"),
        ("Esophagus/Stomach", "#0d9488", "s", "HER2+ Gastric/GEJ (n = 11)"),
        ("Other_HER2", "#dc2626", "^", "HER2-Alt Other Lineages (n = 18)"),
    ]
    for key, col, mk, lbl in lin_styles:
        if key == "Other_HER2":
            s = her2_m[~her2_m["OncotreeLineage"].isin(["Breast", "Esophagus/Stomach"])]
        else:
            s = her2_m[her2_m["OncotreeLineage"] == key]
        ax2.scatter(s["ERBB2_ge"], s["ERBB3_ge"], s=46, c=col, marker=mk, edgecolors="white", lw=0.55, alpha=0.92, zorder=4, label=lbl)

    # Carefully placed non-overlapping model callouts (including MDA-MB-361 & AU565!)
    callouts = {
        "MDA-MB-361": (-3.47, -2.88, (-2.85, -2.85)),
        "ESO26": (-3.04, -0.77, (-3.42, -0.32)),
        "AU565": (-2.29, -2.05, (-3.22, -2.08)),
        "SK-BR-3": (-1.81, -1.35, (-2.55, -1.52)),
        "TGBC18TKB": (-2.09, -0.17, (-1.92, 0.08)),
        "NCI-N87": (-1.27, -0.50, (-1.62, -0.95)),
        "HCC1954": (-0.61, -0.28, (-0.18, -0.82)),
        "JIMT-1": (-0.33, -0.20, (0.04, 0.12)),
    }
    m_by_name = her2_m.set_index("display_name")
    for nm, (_, _, (tx, ty)) in callouts.items():
        if nm in m_by_name.index:
            r = m_by_name.loc[nm]
            x0, y0 = float(r["ERBB2_ge"]), float(r["ERBB3_ge"])
            tag = f"{nm} (CN 250)" if nm == "HCC1954" else (f"{nm} (S310F)" if nm == "TGBC18TKB" else (f"{nm}*" if nm in ("AU565", "SK-BR-3") else nm))
            ax2.annotate(
                tag, xy=(x0, y0), xytext=(tx, ty),
                fontsize=6.7, fontweight="bold", color="#0f172a",
                arrowprops=dict(arrowstyle="-", color="#475569", lw=0.65, shrinkA=1, shrinkB=3),
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#cbd5e1", alpha=0.92, lw=0.5),
                zorder=6,
            )

    ax2.set_xlim(-3.78, 0.58)
    ax2.set_ylim(-3.12, 0.34)
    ax2.set_xlabel("ERBB2 CRISPR Chronos Gene Effect (OT 26.09)")
    ax2.set_ylabel("ERBB3 CRISPR Chronos Gene Effect (Obligate Heterodimer)")
    ax2.set_title("B. HER2/HER3 Heterodimer Coupling & PIK3CA/Amplicon Attenuation")
    ax2.grid(True, linestyle=":", alpha=0.4)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=6.9)
    ax2.text(-3.70, 0.21, "*AU565 & SK-BR-3 share donor PT-8CE6ah", fontsize=6.5, color="#475569", style="italic")

    plt.tight_layout(w_pad=2.0)
    fig.savefig(FIG_DIR / "fig1_erbb2_depmap_codependency.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig1_erbb2_depmap_codependency.png")


def make_fig2_geo_cellgemma() -> None:
    geo = pd.read_csv(BASE_DIR / "geo_erbb2_rnaseq_summary.csv")
    audit = pd.read_csv(BASE_DIR / "cellgemma_erbb2_concordance_audit.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.8), gridspec_kw={"width_ratios": [1.38, 1.0]})

    # Panel A: TwoSlopeNorm(vcenter=0) diverging log2FC heatmap
    contrast_order = [
        ("NCI-N87_Zongertinib_24h", "NCI-N87\nZong 24h"),
        ("PC9-YVMA_Zongertinib_24h", "PC9-YVMA\nZong 24h"),
        ("NCI-H1781_BI4142_6h", "H1781\nBI4142 6h"),
        ("OE19_BI4142_6h", "OE19\nBI4142 6h"),
        ("SK-BR-3_Lapatinib", "SK-BR-3\nLapa"),
        ("BT-474_Lapatinib_DTP9d", "BT-474\nDTP 9d"),
        ("BT-474_Lapatinib_Res9mo", "BT-474\nRes 9mo"),
        ("NCI-N87_TDXd", "NCI-N87\nT-DXd"),
        ("NCI-N87_Trastuzumab", "NCI-N87\nTrast"),
    ]
    cids = [c[0] for c in contrast_order]
    clbls = [c[1] for c in contrast_order]

    genes = [
        "ERBB2", "ERBB3", "DUSP6", "SPRY4", "ETV4", "ETV5", "FOSL1", "PHLDA1",
        "DUSP4", "MYC", "CCND1", "MKI67", "FASN", "SCD", "LDLR", "HK2",
        "BCL2L1", "CDKN1A", "ABCG2", "SLFN11", "DDIT4", "CRBN",
    ]
    piv = geo.pivot(index="gene", columns="contrast_id", values="log2fc").reindex(index=genes, columns=cids)
    piv_q = geo.pivot(index="gene", columns="contrast_id", values="q_panel").reindex(index=genes, columns=cids)

    norm = mcolors.TwoSlopeNorm(vmin=-4.2, vcenter=0.0, vmax=3.2)
    im = ax1.imshow(piv.to_numpy(dtype=float), cmap="RdBu_r", norm=norm, aspect="auto")

    for i in range(len(genes)):
        for j in range(len(cids)):
            val = piv.iloc[i, j]
            qv = piv_q.iloc[i, j]
            if pd.isna(val):
                continue
            star = "*" if (pd.notna(qv) and qv < 0.05) else ""
            txt_col = "white" if (val < -2.0 or val > 1.75) else "#0f172a"
            ax1.text(j, i, f"{val:+.1f}{star}", ha="center", va="center", fontsize=6.4, color=txt_col, fontweight="bold" if star else "normal")

    # Separate TKI acute vs Resistant vs ADC/mAb visually
    ax1.axvline(5.5, color="#0f172a", lw=1.2, linestyle="--")
    ax1.axvline(6.5, color="#0f172a", lw=1.2, linestyle="--")

    ax1.set_xticks(np.arange(len(clbls)))
    ax1.set_xticklabels(clbls, fontsize=7.2, fontweight="bold")
    ax1.set_yticks(np.arange(len(genes)))
    ax1.set_yticklabels(genes, fontsize=7.5, fontweight="bold")
    ax1.set_title("A. Five-Cohort Human ERBB2 Bulk RNA-Seq Atlas (log2FC; *q_panel < 0.05)")
    cbar = fig.colorbar(im, ax=ax1, fraction=0.032, pad=0.02)
    cbar.set_label("Empirical log2FC (TwoSlopeNorm, vcenter = 0)", fontsize=7.4)

    # Panel B: Tracked CellGemma e4b perturbation audit (Directional Precision vs Source-DEG Recall)
    matched_pairs = [
        ("zongertinib", "NCI-N87_Zongertinib_24h", "Zongertinib run\nvs NCI-N87 Zong"),
        ("zongertinib", "PC9-YVMA_Zongertinib_24h", "Zongertinib run\nvs PC9-YVMA Zong"),
        ("tucatinib", "SK-BR-3_Lapatinib", "Tucatinib run\nvs SK-BR-3 Lapa"),
        ("tucatinib", "BT-474_Lapatinib_DTP9d", "Tucatinib run\nvs BT-474 DTP9d"),
        ("trastuzumab deruxtecan", "NCI-N87_TDXd", "T-DXd run\nvs NCI-N87 T-DXd"),
        ("trastuzumab deruxtecan", "NCI-N87_Zongertinib_24h", "T-DXd run (cross)\nvs NCI-N87 Zong"),
        ("ERBB2 CRISPR KO", "NCI-N87_Zongertinib_24h", "CRISPR KO run\nvs NCI-N87 Zong"),
        ("ERBB2 PROTAC degrader", "NCI-N87_Zongertinib_24h", "PROTAC run\nvs NCI-N87 Zong"),
        ("ERBB2 PROTAC degrader", "BT-474_Lapatinib_Res9mo", "PROTAC run\nvs BT-474 Res9mo"),
    ]
    a_idx = audit.set_index(["cellgemma_run", "contrast_id"])
    lbls, prec, rec, notes = [], [], [], []
    for run, cid, lb in matched_pairs:
        r = a_idx.loc[(run, cid)]
        lbls.append(lb)
        prec.append(float(r["concordance_sig_pct"]) if pd.notna(r["concordance_sig_pct"]) else 0.0)
        rec.append(float(r["source_deg_directional_recall_pct"]) if pd.notna(r["source_deg_directional_recall_pct"]) else 0.0)
        notes.append(f"{int(r['n_concordant_sig_pred'])}/{int(r['n_eval_sig_pred'])}")

    y2 = np.arange(len(lbls))
    h2 = 0.36
    bars_p = ax2.barh(y2 - h2 / 2, prec, height=h2, color="#2563eb", alpha=0.88, label="Sig. Gene Directional Precision (%)")
    bars_r = ax2.barh(y2 + h2 / 2, rec, height=h2, color="#dc2626", alpha=0.86, label="Empirical Source-DEG Recall (%)")

    for i, (p_v, r_v, nt) in enumerate(zip(prec, rec, notes)):
        ax2.text(p_v + 1.5, i - h2 / 2, f"{p_v:.1f}% ({nt})", va="center", ha="left", fontsize=6.7, color="#1e3a8a", fontweight="bold")
        ax2.text(r_v + 1.5, i + h2 / 2, f"{r_v:.1f}%", va="center", ha="left", fontsize=6.7, color="#991b1b")

    ax2.axvline(50.0, color="#64748b", linestyle=":", lw=0.9)
    # Highlight T-DXd misclassification row
    ax2.axhspan(3.55, 4.45, color="#fee2e2", alpha=0.55, zorder=0)
    ax2.text(65.0, 4.12, "T-DXd DDR inverted\n(-CDKN1A vs +1.37*)", fontsize=6.5, color="#991b1b", va="center",
             bbox=dict(boxstyle="round,pad=0.18", fc="#fef2f2", ec="#ef4444", lw=0.6))

    ax2.set_yticks(y2)
    ax2.set_yticklabels(lbls, fontsize=7.0, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 114)
    ax2.set_xlabel("Percentage (%)")
    ax2.set_title("B. Zero-Shot CellGemma Audit: High Omission & −ERBB3/T-DXd Inversion")
    ax2.grid(axis="x", linestyle=":", alpha=0.45)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=6.8)

    plt.tight_layout(w_pad=2.0)
    fig.savefig(FIG_DIR / "fig2_erbb2_transcriptomics_cellgemma.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig2_erbb2_transcriptomics_cellgemma.png")


def make_fig3_faers() -> None:
    disp = pd.read_csv(BASE_DIR / "faers_erbb2_disproportionality.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_erbb2_ddi_summary.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.5), gridspec_kw={"width_ratios": [1.08, 1.0]})

    # Panel A: Stratified indication-restricted ROR (95% CI) for flagship class-defining toxicities
    specs = [
        ("Breast_Cancer_Only", "trastuzumab_deruxtecan", "ILD_Pneumonitis", "T-DXd (Breast): ILD/Pneumonitis"),
        ("NSCLC_Only", "trastuzumab_deruxtecan", "ILD_Pneumonitis", "T-DXd (NSCLC): ILD/Pneumonitis"),
        ("Gastric_GEJ_Only", "trastuzumab_deruxtecan", "ILD_Pneumonitis", "T-DXd (Gastric/GEJ): ILD"),
        ("NSCLC_Only", "zongertinib", "ILD_Pneumonitis", "Zongertinib (NSCLC): ILD"),
        ("Breast_Cancer_Only", "ado_trastuzumab_emtansine", "ILD_Pneumonitis", "T-DM1 (Breast): ILD"),
        ("Breast_Cancer_Only", "trastuzumab", "Cardiotoxicity_LVD", "Trastuzumab (Breast): LVD/CM"),
        ("Breast_Cancer_Only", "trastuzumab_deruxtecan", "Cardiotoxicity_LVD", "T-DXd (Breast): LVD/CM"),
        ("Breast_Cancer_Only", "tucatinib", "Cardiotoxicity_LVD", "Tucatinib (Breast): LVD/CM"),
        ("Breast_Cancer_Only", "ado_trastuzumab_emtansine", "Thrombocytopenia_Hemorrhage", "T-DM1 (Breast): Plt/Hem"),
        ("Breast_Cancer_Only", "ado_trastuzumab_emtansine", "Hepatotoxicity_DILI", "T-DM1 (Breast): DILI"),
        ("Breast_Cancer_Only", "tucatinib", "Hepatotoxicity_DILI", "Tucatinib (Breast): DILI"),
        ("NSCLC_Only", "zongertinib", "Hepatotoxicity_DILI", "Zongertinib (NSCLC): DILI"),
        ("Breast_Cancer_Only", "neratinib", "Severe_Diarrhea_GI", "Neratinib (Breast): Diarrhea"),
        ("Breast_Cancer_Only", "tucatinib", "Severe_Diarrhea_GI", "Tucatinib (Breast): Diarrhea"),
        ("NSCLC_Only", "zongertinib", "Severe_Diarrhea_GI", "Zongertinib (NSCLC): Diarrhea"),
    ]
    d_idx = disp.set_index(["stratum", "drug", "toxicity_cluster"])
    rows_a = []
    for st, dr, cl, lbl in specs:
        if (st, dr, cl) in d_idx.index:
            r = d_idx.loc[(st, dr, cl)]
            if pd.notna(r["ror"]) and r["ror"] > 0:
                rows_a.append((lbl, cl, float(r["ror"]), float(r["ci95_low"]), float(r["ci95_high"]), float(r["bh_fdr_q"]), int(r["a_events_ps"]), float(r["event_pct_ps"])))

    cl_colors = {
        "ILD_Pneumonitis": "#dc2626",
        "Cardiotoxicity_LVD": "#7c3aed",
        "Thrombocytopenia_Hemorrhage": "#d97706",
        "Hepatotoxicity_DILI": "#0d9488",
        "Severe_Diarrhea_GI": "#2563eb",
    }

    y1 = np.arange(len(rows_a))
    ax1.axvline(1.0, color="#0f172a", linestyle="--", lw=1.0)
    max_hi_a = max(r[4] for r in rows_a)
    for i, (lbl, cl, ror, lo, hi, qv, ev, pct) in enumerate(rows_a):
        col = cl_colors.get(cl, "#334155")
        ax1.errorbar(ror, i, xerr=[[ror - lo], [hi - ror]], fmt="o", color=col, ecolor=col, elinewidth=1.4, capsize=2.8, markersize=5.5, zorder=4)
        star = "*" if qv < 0.05 else ""
        x_pos = max(hi * 1.12, 1.12) if (0.72 <= hi <= 1.05) else hi * 1.10
        ax1.text(x_pos, i, f"{ror:.2f}{star} ({pct:.1f}%)", va="center", ha="left", fontsize=6.7, color="#0f172a",
                 fontweight="bold" if star else "normal", bbox=dict(fc="white", ec="none", alpha=0.82, pad=0.4), zorder=5)

    ax1.set_xscale("log")
    ax1.set_xlim(0.18, max_hi_a * 4.4)
    ax1.set_yticks(y1)
    ax1.set_yticklabels([r[0] for r in rows_a], fontsize=7.2, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlabel("Reporting Odds Ratio (ROR, 95% CI, log scale; *BH-FDR q < 0.05)")
    ax1.set_title("A. Indication-Stratified FAERS Disproportionality (2021Q1–2026Q3)")
    ax1.grid(axis="x", which="both", linestyle=":", alpha=0.4)

    # Panel B: Strictly Disjoint (0-Overlap) Real-World DDIs & Head-to-Head Comparisons
    ddi_specs = [
        ("H2H_Breast_TDXd_vs_TDM1_ILD_Pneumonitis", "T-DXd vs T-DM1 (Breast): ILD"),
        ("H2H_TDXd_NSCLC_vs_Breast_ILD", "T-DXd: NSCLC vs Breast ILD"),
        ("TDXd_plus_IO_ILD_Global", "T-DXd + Anti-PD-(L)1 (Global): ILD"),
        ("TDXd_plus_IO_ILD_NSCLC_Only", "T-DXd + Anti-PD-(L)1 (NSCLC): ILD"),
        ("H2H_NSCLC_Zongertinib_vs_TDXd_ILD_Pneumonitis", "Zongertinib vs T-DXd (NSCLC): ILD"),
        ("POSCTRL_Trastuzumab_plus_Anthracycline_LVD_Breast", "Trastuzumab + Anthracycline (Pos Ctrl): LVD"),
        ("H2H_Breast_Neratinib_vs_Tucatinib_Diarrhea", "Neratinib vs Tucatinib (Breast): Diarrhea"),
        ("DDI_Tucatinib_Capecitabine_vs_TrastOnly_Severe_Diarrhea_GI", "Tucatinib + Capecitabine vs Trast: Diarrhea"),
        ("DDI_Tucatinib_Capecitabine_vs_TrastOnly_Hepatotoxicity_DILI", "Tucatinib + Capecitabine vs Trast: DILI"),
        ("H2H_Breast_TDXd_vs_TDM1_Neutropenia_Myelosuppression", "T-DXd vs T-DM1 (Breast): Neutropenia"),
        ("H2H_Breast_TDXd_vs_TDM1_Hepatotoxicity_DILI", "T-DXd vs T-DM1 (Breast): DILI"),
        ("H2H_Breast_TDXd_vs_TDM1_Thrombocytopenia_Hemorrhage", "T-DXd vs T-DM1 (Breast): Plt/Hem"),
        ("NEGCTRL_TDXd_plus_PPI_ILD_Breast_Cancer_Only", "T-DXd + PPI (Breast Neg Ctrl): ILD"),
    ]
    dd_idx = ddi.set_index("test_id")
    rows_b = []
    for tid, lbl in ddi_specs:
        if tid in dd_idx.index:
            r = dd_idx.loc[tid]
            if pd.notna(r["odds_ratio"]) and r["odds_ratio"] > 0:
                rows_b.append((tid, lbl, float(r["odds_ratio"]), float(r["ci95_low"]), float(r["ci95_high"]), float(r["bh_fdr_q"])))

    y2 = np.arange(len(rows_b))
    ax2.axvline(1.0, color="#0f172a", linestyle="--", lw=1.0)
    max_hi_b = max(r[4] for r in rows_b)
    min_lo_b = min(r[3] for r in rows_b)
    for i, (tid, lbl, orv, lo, hi, qv) in enumerate(rows_b):
        if "NEGCTRL" in tid:
            col = "#64748b"
        elif "POSCTRL" in tid:
            col = "#7c3aed"
        elif orv > 1.0 and qv < 0.05:
            col = "#dc2626"
        elif orv < 1.0 and qv < 0.05:
            col = "#0d9488"
        else:
            col = "#475569"
        ax2.errorbar(orv, i, xerr=[[orv - lo], [hi - orv]], fmt="s", color=col, ecolor=col, elinewidth=1.4, capsize=2.8, markersize=5.2, zorder=4)
        star = "*" if qv < 0.05 else ""
        x_pos2 = max(hi * 1.12, 1.12) if (0.68 <= hi <= 1.05) else hi * 1.12
        ax2.text(x_pos2, i, f"OR {orv:.2f}{star}", va="center", ha="left", fontsize=6.8, color="#0f172a",
                 fontweight="bold" if star else "normal", bbox=dict(fc="white", ec="none", alpha=0.82, pad=0.4), zorder=5)

    ax2.set_xscale("log")
    ax2.set_xlim(max(0.05, min_lo_b * 0.65), max_hi_b * 4.5)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[1] for r in rows_b], fontsize=7.1, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlabel("Disjoint Odds Ratio (95% CI, log scale; *BH-FDR q < 0.05)")
    ax2.set_title("B. Strictly Disjoint (0-Overlap) Real-World DDIs & H2H Contrasts")
    ax2.grid(axis="x", which="both", linestyle=":", alpha=0.4)

    plt.tight_layout(w_pad=2.2)
    fig.savefig(FIG_DIR / "fig3_erbb2_faers_safety.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig3_erbb2_faers_safety.png")


def make_fig4_structure_protac() -> None:
    pdb = pd.read_csv(BASE_DIR / "erbb2_pdb_sasa_summary.csv")
    chem = pd.read_csv(BASE_DIR / "erbb2_protac_candidates.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.15), gridspec_kw={"width_ratios": [1.0, 1.1]})

    # Panel A: Ser783/Cys775 H-bond selectivity distance vs Cys805/Cys797 covalent proximity
    ax1.axvspan(2.35, 3.45, color="#dbeafe", alpha=0.45, zorder=0)
    ax1.axhspan(1.40, 2.20, color="#fee2e2", alpha=0.45, zorder=0)
    ax1.text(2.41, 6.46, "HER2-Selective Ser783:OG\nBack-Pocket H-Bond Zone", fontsize=6.9, color="#1e40af", fontweight="bold", va="top")
    ax1.text(3.75, 1.56, "Covalent Cys805:SG\nThioether (< 2.2 Å)", fontsize=6.9, color="#991b1b", fontweight="bold", va="center")

    offsets = {
        "8VB5": (0.20, 0.35, "8VB5 (1.48 Å)\nTucatinib (YVMA)"),
        "8U8X": (-0.12, 0.72, "8U8X (1.69 Å)\nBI-W9N (YVMA)"),
        "7PCD": (0.26, 0.62, "7PCD (1.77 Å)\n70I (Zong hinge)"),
        "7JXH": (0.45, -0.18, "7JXH (3.27 Å)\nVOY (Cov)"),
        "3RCD": (0.28, -0.05, "3RCD (3.21 Å)\nTAK-285"),
        "3PP0": (0.35, 0.08, "3PP0 (2.25 Å)\n03Q (WT)"),
        "9QXN": (-1.18, -0.82, "9QXN (2.14 Å, WT EGFR)\nSevabertinib (αC-in 2.95 Å)"),
    }
    for _, r in pdb.iterrows():
        pid = r["pdb_id"]
        x = float(r["lig_to_s783_or_c775_polar_A"])
        y = float(r["lig_to_c805_sg_A"])
        sasa = float(r["lig_total_sasa_bio1_A2"])
        cov = bool(r["covalent_c805_bound"])
        is_egfr = r["protein_state"] == "EGFR_WT"
        col = "#7c3aed" if is_egfr else ("#dc2626" if cov else "#1d4ed8")
        mk = "D" if is_egfr else ("s" if cov else "o")
        ax1.scatter(x, y, s=55 + sasa * 1.15, c=col, marker=mk, edgecolors="white", lw=0.8, alpha=0.92, zorder=4)
        dx, dy, lbl = offsets[pid]
        ax1.annotate(
            lbl, xy=(x, y), xytext=(x + dx, y + dy),
            fontsize=6.7, fontweight="bold", color="#0f172a",
            arrowprops=dict(arrowstyle="-", color="#475569", lw=0.65, shrinkA=1, shrinkB=4),
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#cbd5e1", alpha=0.94, lw=0.5),
            zorder=6,
        )

    ax1.set_xlim(2.30, 5.25)
    ax1.set_ylim(1.30, 6.60)
    ax1.set_xlabel("Min Distance to HER2 Ser783:OG or EGFR Cys775:SG (Å)")
    ax1.set_ylabel("Min Distance to HER2 Cys805:SG or EGFR Cys797:SG (Å)")
    ax1.set_title("A. Atomic Basis of HER2 Exon-20 vs. WT-EGFR Selectivity (1.48–3.27 Å)")
    ax1.grid(True, linestyle=":", alpha=0.4)

    # Panel B: RDKit TPSA vs Crippen cLogP design space (Clinical Benchmarks vs 8 PROTACs)
    ax2.add_patch(plt.Rectangle((2.8, 75), 2.7, 45, fc="#dcfce7", ec="#16a34a", lw=0.9, ls="--", alpha=0.45, zorder=0))
    ax2.text(2.90, 81, "CNS-Favorable Ro5\n(TUKYSA / HYRNUO)", fontsize=6.7, color="#166534", fontweight="bold")
    ax2.add_patch(plt.Rectangle((3.4, 178), 2.2, 24, fc="#dbeafe", ec="#2563eb", lw=0.9, ls="--", alpha=0.45, zorder=0))
    ax2.text(3.48, 181, "Oral-bRo5 CRBN Priority (TPSA ≤ 200 Å², BasN = 0)", fontsize=6.6, color="#1e40af", fontweight="bold")

    refs = chem[chem["category"] == "Clinical_Benchmark"]
    prots = chem[chem["category"] == "PROTAC"]
    crbn_p = prots[prots["e3_ligase"].str.contains("CRBN")]
    vhl_p = prots[prots["e3_ligase"].str.contains("VHL")]

    ref_b0 = refs[refs["basn_ph74"] == 0]
    ref_b1 = refs[refs["basn_ph74"] >= 1]
    ax2.scatter(ref_b0["clogp"], ref_b0["tpsa_A2"], s=65, marker="D", c="#0f766e", edgecolors="white", lw=0.7, zorder=4, label="Clinical Benchmarks (BasN = 0)")
    ax2.scatter(ref_b1["clogp"], ref_b1["tpsa_A2"], s=65, marker="D", c="#d97706", edgecolors="white", lw=0.7, zorder=4, label="Clinical Benchmarks (BasN = 1)")
    ax2.scatter(crbn_p["clogp"], crbn_p["tpsa_A2"], s=130, marker="*", c="#1d4ed8", edgecolors="white", lw=0.6, zorder=5, label="CRBN Oral-bRo5 PROTACs (BasN = 0)")
    ax2.scatter(vhl_p["clogp"], vhl_p["tpsa_A2"], s=72, marker="^", c="#dc2626", edgecolors="white", lw=0.7, zorder=5, label="Chiral VH032 VHL PROTACs (BasN = 0)")

    label_pos = {
        "REF-TUCATINIB": (5.09, 110.85, (5.20, 134)),
        "REF-ZONGERTINIB": (4.42, 122.98, (3.00, 138)),
        "REF-SEVABERTINIB": (3.56, 106.73, (2.82, 112)),
        "REF-LAPATINIB": (6.14, 106.35, (6.45, 92)),
        "REF-NERATINIB": (5.93, 112.40, (6.35, 128)),
        "ERBB2-PROTAC-1": (4.70, 193.12, (4.35, 160)),
        "ERBB2-PROTAC-3": (3.92, 193.12, (2.82, 208)),
        "ERBB2-PROTAC-5": (5.10, 198.69, (5.55, 206)),
        "ERBB2-PROTAC-7": (5.15, 192.70, (5.75, 173)),
        "ERBB2-PROTAC-2": (7.26, 217.96, (6.20, 215)),
        "ERBB2-PROTAC-4": (6.72, 238.27, (6.76, 246)),
        "ERBB2-PROTAC-6": (6.65, 234.61, (5.05, 232)),
        "ERBB2-PROTAC-8": (6.50, 254.92, (4.85, 258)),
    }
    short_lbl = {
        "REF-TUCATINIB": "Tucatinib",
        "REF-ZONGERTINIB": "Zongertinib",
        "REF-SEVABERTINIB": "Sevabertinib",
        "REF-LAPATINIB": "Lapatinib*",
        "REF-NERATINIB": "Neratinib*",
        "ERBB2-PROTAC-1": "PROTAC-1 (Tuc/CRBN)",
        "ERBB2-PROTAC-3": "PROTAC-3 (Tuc/CRBN)",
        "ERBB2-PROTAC-5": "PROTAC-5 (Zong/CRBN)",
        "ERBB2-PROTAC-7": "PROTAC-7 (β-F2/CRBN)",
        "ERBB2-PROTAC-2": "PROTAC-2 (Tuc/VHL)",
        "ERBB2-PROTAC-4": "PROTAC-4 (Tuc/VHL)",
        "ERBB2-PROTAC-6": "PROTAC-6 (Zong/VHL)",
        "ERBB2-PROTAC-8": "PROTAC-8 (Zong/VHL)",
    }
    for cid, (x0, y0, (tx, ty)) in label_pos.items():
        ax2.annotate(
            short_lbl[cid], xy=(x0, y0), xytext=(tx, ty),
            fontsize=6.5, fontweight="bold", color="#0f172a",
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.6, shrinkA=1, shrinkB=4),
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#cbd5e1", alpha=0.92, lw=0.45),
            zorder=6,
        )

    ax2.set_xlim(2.75, 7.85)
    ax2.set_ylim(72, 274)
    ax2.set_xlabel("Crippen cLogP")
    ax2.set_ylabel("Topological Polar Surface Area (TPSA, Å²)")
    ax2.set_title("B. RDKit Physicochemical Space: Clinical CNS-Ro5 vs. HER2 PROTACs")
    ax2.grid(True, linestyle=":", alpha=0.4)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.6)

    plt.tight_layout(w_pad=2.0)
    fig.savefig(FIG_DIR / "fig4_erbb2_structure_protac.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig4_erbb2_structure_protac.png")


def align_mol_horizontal(mol: Chem.Mol) -> Chem.Mol:
    m = Chem.Mol(mol)
    AllChem.Compute2DCoords(m)
    conf = m.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    pts_c = pts - pts.mean(axis=0)
    cov = np.cov(pts_c.T)
    vals, vecs = np.linalg.eigh(cov)
    principal = vecs[:, np.argmax(vals)]
    ang = -math.atan2(principal[1], principal[0])
    ca, sa = math.cos(ang), math.sin(ang)
    rot = np.array([[ca, -sa], [sa, ca]])
    pts_r = pts_c @ rot.T
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, (float(pts_r[i, 0]), float(pts_r[i, 1]), 0.0))
    return m


def render_mol_png(smiles: str, width: int, height: int, fixed_bond_len: float) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    mol = align_mol_horizontal(mol)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.fixedBondLength = fixed_bond_len
    opts.padding = 0.06
    opts.bondLineWidth = 1.65
    opts.minFontSize = 10
    opts.maxFontSize = 14
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText()))


def make_fig5_2d_structures() -> None:
    chem = pd.read_csv(BASE_DIR / "erbb2_protac_candidates.csv").set_index("id")

    fig = plt.figure(figsize=(13.2, 10.8))
    gs_top = fig.add_gridspec(1, 4, left=0.02, right=0.98, top=0.925, bottom=0.755, wspace=0.14)
    gs_bot = fig.add_gridspec(3, 2, left=0.02, right=0.98, top=0.675, bottom=0.015, hspace=0.28, wspace=0.12)

    # Panel A (Top Row): 4 Clinical Benchmarks at uniform fixed bond scale (28 px)
    refs = [
        ("REF-TUCATINIB", "Tucatinib (8VB5:A1AAC)\nMW 480.5 | TPSA 110.9 | BasN=0"),
        ("REF-ZONGERTINIB", "Zongertinib (HERNEXEOS)\nMW 535.6 | TPSA 123.0 | BasN=0"),
        ("REF-SEVABERTINIB", "Sevabertinib (9QXN:A1JBI)\nMW 484.9 | TPSA 106.7 | BasN=0"),
        ("REF-NERATINIB", "Neratinib (NERLYNX)\nMW 557.1 | TPSA 112.4 | BasN=1"),
    ]
    for col_i, (rid, title) in enumerate(refs):
        ax = fig.add_subplot(gs_top[0, col_i])
        img = render_mol_png(str(chem.loc[rid, "canonical_smiles"]), 760, 440, fixed_bond_len=28.0)
        ax.imshow(img)
        ax.set_title(title, fontsize=7.6, fontweight="bold", color="#0f172a", pad=3)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#cbd5e1")
            sp.set_linewidth(0.8)

    fig.text(0.02, 0.968, "A. RCSB CCD / PubChem-Verified Clinical HER2 Kinase Benchmarks", fontsize=10.0, fontweight="bold", color="#0f172a")
    fig.text(0.02, 0.718, "B. Crystal-Anchored, PAINS-Free, BasN = 0 HER2 PROTAC Blueprints (Uniform Scale)", fontsize=10.0, fontweight="bold", color="#1e3a8a")

    # Panel B (Rows 0-2, 2 wide columns x 3 rows = 6 Priority PROTACs at uniform fixed bond scale 21.5 px)
    prots = [
        ("ERBB2-PROTAC-1", "ERBB2-PROTAC-1 (8VB5 Tucatinib / CRBN Lead)\nMW 778.8 | cLogP 4.70 | TPSA 193.1 | HBD 3 | BasN 0"),
        ("ERBB2-PROTAC-2", "ERBB2-PROTAC-2 (8VB5 Tucatinib / Chiral VH032 VHL)\nMW 924.1 | cLogP 7.26 | TPSA 218.0 | Hyp(2S,4R)/tLeu(S)"),
        ("ERBB2-PROTAC-3", "ERBB2-PROTAC-3 (8VB5 Tucatinib Compact Azetidine / CRBN)\nMW 750.8 | cLogP 3.92 | TPSA 193.1 | HBD 3 | BasN 0"),
        ("ERBB2-PROTAC-5", "ERBB2-PROTAC-5 (7PCD/8U8X Zongertinib-Rev / CRBN Lead)\nMW 835.9 | cLogP 5.10 | TPSA 198.7 | HBD 3 | BasN 0"),
        ("ERBB2-PROTAC-6", "ERBB2-PROTAC-6 (7PCD/8U8X Zongertinib-Rev / Chiral VH032 VHL)\nMW 1008.2 | cLogP 6.65 | TPSA 234.6 | Hyp(2S,4R)/tLeu(S)"),
        ("ERBB2-PROTAC-7", "ERBB2-PROTAC-7 (Zongertinib-Rev beta-F2-Pip / CRBN pKa-Attenuated)\nMW 885.0 | cLogP 5.15 | TPSA 192.7 | rawN 1 -> BasN 0"),
    ]
    for idx, (pid, title) in enumerate(prots):
        ax = fig.add_subplot(gs_bot[idx // 2, idx % 2])
        img = render_mol_png(str(chem.loc[pid, "canonical_smiles"]), 1420, 480, fixed_bond_len=21.5)
        ax.imshow(img)
        ax.set_title(title, fontsize=7.8, fontweight="bold", color="#1e3a8a" if "CRBN" in title else "#991b1b", pad=3)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#93c5fd" if "CRBN" in title else "#fca5a5")
            sp.set_linewidth(0.95)

    fig.savefig(FIG_DIR / "fig5_erbb2_protac_2d_structures.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig5_erbb2_protac_2d_structures.png")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", nargs="*", choices=["1", "2", "3", "4", "5"], help="Optional subset of figures")
    args = parser.parse_args()
    targets = set(args.only) if args.only else {"1", "2", "3", "4", "5"}
    if "1" in targets:
        make_fig1_depmap()
    if "2" in targets:
        make_fig2_geo_cellgemma()
    if "3" in targets:
        make_fig3_faers()
    if "4" in targets:
        make_fig4_structure_protac()
    if "5" in targets:
        make_fig5_2d_structures()


if __name__ == "__main__":
    main()
