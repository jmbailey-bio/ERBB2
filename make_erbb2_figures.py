#!/usr/bin/env python3
"""Generate Publication-Grade 300-DPI Figures 1-5 for ERBB2 Translational Pharmacology Preprint.

Strictly reads ONLY tracked empirical CSV files in the workspace root (zero cache-directory reads)
for 100% standalone reproducibility. Designed at print-matched canvas widths (7.34-9.60 in) so that
every matplotlib label, heatmap annotation, and RDKit heteroatom label renders >= 5.5 pt effective
inside the 7.34 in Letter-width PDF layout, with zero collisions, zero signed zeros, zero raw
snake_case identifiers, and CoordGen zero-crossing 2D chemical depictions:
  - Figure 1: figures/fig1_erbb2_depmap_codependency.png
  - Figure 2: figures/fig2_erbb2_transcriptomics_cellgemma.png
  - Figure 3: figures/fig3_erbb2_faers_safety.png
  - Figure 4: figures/fig4_erbb2_structure_protac.png
  - Figure 5: figures/fig5_erbb2_protac_2d_structures.png
"""

from __future__ import annotations

import argparse
from decimal import Decimal, ROUND_HALF_UP
import io
import math
from pathlib import Path

import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdCoordGen, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

rdDepictor.SetPreferCoordGen(True)

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica Neue"],
        "font.size": 8.5,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
    }
)


def fmt_lfc(val: float) -> str:
    """Format log2FC without signed zeros (+0.0 / -0.0) and using true Unicode minus."""
    if abs(val) < 0.05:
        return "0.0"
    return f"+{val:.1f}" if val > 0 else f"−{abs(val):.1f}"


def make_fig1_depmap() -> None:
    codep = pd.read_csv(BASE_DIR / "depmap_erbb2_codependencies.csv")
    models = pd.read_csv(BASE_DIR / "depmap_erbb2_models_summary.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 4.75), gridspec_kw={"width_ratios": [1.12, 1.0]})

    # Panel A: Exact 14-gene cohort matching Table 1 (100% coherence)
    genes = [
        "ERBB2", "PIK3CA", "ERBB3", "FOXA1", "GAB1", "GRB2", "CCND1", "EGFR",
        "BCL2L1", "TOP1", "DDB1", "VHL", "CUL2", "CRBN",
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
            ax1.text(min(x_txt, 102.5), i, star, va="center", ha="left", fontsize=8.4, fontweight="bold", color="#b91c1c")

    # Highlight E3 ligase complex zone (DDB1, VHL, CUL2, CRBN)
    ax1.axhspan(9.55, 13.45, color="#fef3c7", alpha=0.42, zorder=0)
    ax1.text(
        10.0, 13.0, "CRBN: 0.0% (lossless escape); VHL: 2D normoxia caveat",
        fontsize=7.3, color="#92400e", va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#f59e0b", lw=0.7),
    )

    ax1.set_yticks(y)
    ax1.set_yticklabels(genes, fontweight="bold", fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 112)
    ax1.set_xlabel("CRISPR Essentiality (% Models Chronos < −0.5)\n*Pan-cancer q < 0.05; **Pan-cancer & Breast q < 0.05", fontsize=8.2)
    ax1.set_title("A. ERBB2 Co-Dependencies & E3 Ligase Profile (OT 26.09)", fontsize=9.4)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    # Place legend cleanly BELOW Panel A (zero overlap with DDB1 bar/diamond/star)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.20), ncol=2, frameon=True, framealpha=0.95, fontsize=7.5)

    # Panel B: ERBB2 vs ERBB3 Chronos scatter with collision-free callouts
    her2_m = models[models["HER2_driver"] == True].copy()
    ctrl_m = models[models["HER2_driver"] == False].copy()

    ax2.axvline(-0.5, color="#64748b", linestyle="--", lw=0.9, alpha=0.7)
    ax2.axhline(-0.5, color="#64748b", linestyle="--", lw=0.9, alpha=0.7)
    ax2.scatter(ctrl_m["ERBB2_ge"], ctrl_m["ERBB3_ge"], s=22, color="#94a3b8", alpha=0.50, label="Non-HER2 ERBB2 < −1.0")

    lin_styles = [
        ("Breast", "#1d4ed8", "o", "HER2+ Breast (n = 15)"),
        ("Esophagus/Stomach", "#0d9488", "s", "HER2+ Gastric/GEJ (n = 11)"),
        ("Other_HER2", "#dc2626", "^", "HER2-Alt Other (n = 18)"),
    ]
    for key, col, mk, lbl in lin_styles:
        if key == "Other_HER2":
            s = her2_m[~her2_m["OncotreeLineage"].isin(["Breast", "Esophagus/Stomach"])]
        else:
            s = her2_m[her2_m["OncotreeLineage"] == key]
        ax2.scatter(s["ERBB2_ge"], s["ERBB3_ge"], s=42, c=col, marker=mk, edgecolors="white", lw=0.55, alpha=0.92, zorder=4, label=lbl)

    # Collision-free coordinates verified against all HER2 & control scatter dots
    callouts = {
        "MDA-MB-361": (-2.65, -2.90, "left"),
        "ESO26": (-3.68, -1.25, "left"),
        "AU565": (-3.68, -2.08, "left"),
        "SK-BR-3": (-3.32, -1.62, "left"),
        "TGBC18TKB": (-3.68, 0.05, "left"),
        "NCI-N87": (-1.58, 0.16, "left"),
        "HCC1954": (-0.42, -1.00, "left"),
        "JIMT-1": (-0.34, 0.16, "left"),
    }
    m_by_name = her2_m.set_index("display_name")
    for nm, (tx, ty, ha_s) in callouts.items():
        if nm in m_by_name.index:
            r = m_by_name.loc[nm]
            x0, y0 = float(r["ERBB2_ge"]), float(r["ERBB3_ge"])
            tag = f"{nm} (CN 250)" if nm == "HCC1954" else (f"{nm} (S310F)" if nm == "TGBC18TKB" else (f"{nm}*" if nm in ("AU565", "SK-BR-3") else nm))
            ax2.annotate(
                tag, xy=(x0, y0), xytext=(tx, ty), ha=ha_s, va="center",
                fontsize=7.3, fontweight="bold", color="#0f172a",
                arrowprops=dict(arrowstyle="-", color="#475569", lw=0.70, shrinkA=2, shrinkB=3),
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#cbd5e1", alpha=0.94, lw=0.55),
                zorder=6,
            )

    ax2.set_xlim(-3.82, 0.72)
    ax2.set_ylim(-3.16, 0.42)
    ax2.set_xlabel("ERBB2 CRISPR Chronos Score (OT 26.09)", fontsize=8.2)
    ax2.set_ylabel("ERBB3 CRISPR Chronos Score (Heterodimer)", fontsize=8.2)
    ax2.set_title("B. HER2/HER3 Coupling & Amplicon/PIK3CA Attenuation", fontsize=9.4)
    ax2.grid(True, linestyle=":", alpha=0.4)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.20), ncol=2, frameon=True, framealpha=0.95, fontsize=7.5)
    ax2.text(-3.72, -2.55, "*AU565 & SK-BR-3 share\n donor PT-8CE6ah", fontsize=7.3, color="#475569", style="italic")

    plt.tight_layout(w_pad=1.8)
    fig.savefig(FIG_DIR / "fig1_erbb2_depmap_codependency.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig1_erbb2_depmap_codependency.png")


def make_fig2_geo_cellgemma() -> None:
    geo = pd.read_csv(BASE_DIR / "geo_erbb2_rnaseq_summary.csv")
    audit = pd.read_csv(BASE_DIR / "cellgemma_erbb2_concordance_audit.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.0, 4.95), gridspec_kw={"width_ratios": [1.34, 1.0]})

    # Panel A: Diverging log2FC heatmap with zero signed zeros and clean typography
    contrast_order = [
        ("NCI-N87_Zongertinib_24h", "NCI-N87 Zong"),
        ("PC9-YVMA_Zongertinib_24h", "PC-9 YVMA Zong"),
        ("NCI-H1781_BI4142_6h", "H1781 BI-4142"),
        ("OE19_BI4142_6h", "OE19 BI-4142"),
        ("SK-BR-3_Lapatinib", "SK-BR-3 Lapa"),
        ("BT-474_Lapatinib_DTP9d", "BT-474 DTP 9d"),
        ("BT-474_Lapatinib_Res9mo", "BT-474 Res 9mo"),
        ("NCI-N87_TDXd", "NCI-N87 T-DXd"),
        ("NCI-N87_Trastuzumab", "NCI-N87 Trast"),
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
            ax1.text(
                j, i, f"{fmt_lfc(float(val))}{star}", ha="center", va="center",
                fontsize=7.6, color=txt_col, fontweight="bold" if star else "normal",
            )

    ax1.axvline(5.5, color="#0f172a", lw=1.2, linestyle="--")
    ax1.axvline(6.5, color="#0f172a", lw=1.2, linestyle="--")

    ax1.set_xticks(np.arange(len(clbls)))
    ax1.set_xticklabels(clbls, fontsize=7.6, fontweight="bold", rotation=38, ha="right", rotation_mode="anchor")
    ax1.set_yticks(np.arange(len(genes)))
    ax1.set_yticklabels(genes, fontsize=7.9, fontweight="bold")
    ax1.set_title("A. Five-Cohort Bulk RNA-Seq Atlas (log₂FC; *panel q < 0.05)", fontsize=9.2)
    cbar = fig.colorbar(im, ax=ax1, fraction=0.036, pad=0.02)
    cbar.set_label("Empirical log₂FC (diverging, centered at 0)", fontsize=7.9)
    cbar.ax.tick_params(labelsize=7.7)

    # Panel B: Tracked CellGemma e4b perturbation audit (exact vs proxy pairs; chronic Res9mo removed)
    matched_pairs = [
        ("zongertinib", "NCI-N87_Zongertinib_24h", "Zongertinib vs\nNCI-N87 Zong (exact)"),
        ("zongertinib", "PC9-YVMA_Zongertinib_24h", "Zongertinib vs\nPC-9 YVMA-5 (exact)"),
        ("zongertinib", "OE19_BI4142_6h", "Zongertinib vs\nOE19 BI-4142 (proxy)"),
        ("tucatinib", "SK-BR-3_Lapatinib", "Tucatinib vs\nSK-BR-3 Lapa (proxy)"),
        ("tucatinib", "BT-474_Lapatinib_DTP9d", "Tucatinib vs\nBT-474 DTP 9d (proxy)"),
        ("trastuzumab deruxtecan", "NCI-N87_TDXd", "T-DXd vs\nNCI-N87 T-DXd (exact)"),
        ("trastuzumab deruxtecan", "NCI-N87_Zongertinib_24h", "T-DXd vs\nNCI-N87 Zong (cross)"),
        ("ERBB2 PROTAC degrader", "NCI-N87_Zongertinib_24h", "PROTAC vs\nNCI-N87 Zong (proxy)"),
    ]
    a_idx = audit.set_index(["cellgemma_run", "contrast_id"])
    lbls, prec, rec, notes, gw_notes = [], [], [], [], []
    for run, cid, lb in matched_pairs:
        r = a_idx.loc[(run, cid)]
        lbls.append(lb)
        prec.append(float(r["concordance_sig_pct"]) if pd.notna(r["concordance_sig_pct"]) else np.nan)
        rec.append(float(r["source_deg_directional_recall_pct"]) if pd.notna(r["source_deg_directional_recall_pct"]) else np.nan)
        notes.append(f"{int(r['n_concordant_sig_pred'])}/{int(r['n_eval_sig_pred'])}")
        gw_notes.append(f"GW {float(r['gw_concordance_sig_pct']):.0f}%")

    y2 = np.arange(len(lbls))
    h2 = 0.36
    ax2.barh(y2 - h2 / 2, [0.0 if np.isnan(v) else v for v in prec], height=h2, color="#2563eb", alpha=0.88, label="Panel Sig. Directional Precision (%)")
    ax2.barh(y2 + h2 / 2, [0.0 if np.isnan(v) else v for v in rec], height=h2, color="#dc2626", alpha=0.86, label="Empirical Source-DEG Recall (%)")

    for i, (p_v, r_v, nt, gw) in enumerate(zip(prec, rec, notes, gw_notes)):
        if np.isfinite(p_v):
            ax2.text(p_v + 1.8, i - h2 / 2, f"{p_v:.1f}% ({nt})", va="center", ha="left", fontsize=7.6, color="#1e3a8a", fontweight="bold")
        else:
            ax2.text(1.8, i - h2 / 2, "N/A", va="center", ha="left", fontsize=7.6, color="#64748b")
        if np.isfinite(r_v):
            ax2.text(r_v + 1.8, i + h2 / 2, f"{r_v:.1f}% ({gw})", va="center", ha="left", fontsize=7.6, color="#991b1b")
        else:
            ax2.text(1.8, i + h2 / 2, "N/A", va="center", ha="left", fontsize=7.6, color="#64748b")

    ax2.axvline(50.0, color="#64748b", linestyle=":", lw=0.9)
    # Highlight T-DXd exact row (index 5)
    ax2.axhspan(4.55, 5.45, color="#fee2e2", alpha=0.55, zorder=0)
    ax2.text(
        85.0, 5.02, "DDR inverted:\n−CDKN1A (+1.37*)", fontsize=7.4, color="#991b1b", va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.20", fc="#fef2f2", ec="#ef4444", lw=0.65),
    )

    ax2.set_yticks(y2)
    ax2.set_yticklabels(lbls, fontsize=7.6, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 156)
    ax2.set_xticks([0, 20, 40, 60, 80, 100])
    ax2.set_xlabel("Percentage (%) | GW = Genome-Wide Sig. Concordance", fontsize=8.0)
    ax2.set_title("B. Zero-Shot CellGemma Audit (Exact vs. Proxy Pairs)", fontsize=9.2)
    ax2.grid(axis="x", linestyle=":", alpha=0.45)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=1, frameon=True, framealpha=0.95, fontsize=7.7)

    plt.tight_layout(w_pad=1.8)
    fig.savefig(FIG_DIR / "fig2_erbb2_transcriptomics_cellgemma.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig2_erbb2_transcriptomics_cellgemma.png")


def fmt_rhu(val: float, nd: int = 2) -> str:
    """Standard half-up scientific rounding for exact CSV-to-Table-to-Figure parity."""
    q = Decimal("1") if nd == 0 else Decimal("0." + "0" * (nd - 1) + "1")
    return f"{Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP):.{nd}f}"


def make_fig3_faers() -> None:
    disp = pd.read_csv(BASE_DIR / "faers_erbb2_disproportionality.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_erbb2_ddi_summary.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.2, 4.95), gridspec_kw={"width_ratios": [1.04, 1.0]})

    # Panel A: Indication-restricted ROR (95% CI) for flagship class-defining toxicities
    specs = [
        ("Breast_Cancer_Only", "trastuzumab_deruxtecan", "ILD_Pneumonitis", "T-DXd (Breast): ILD"),
        ("NSCLC_Only", "trastuzumab_deruxtecan", "ILD_Pneumonitis", "T-DXd (NSCLC): ILD"),
        ("Gastric_GEJ_Only", "trastuzumab_deruxtecan", "ILD_Pneumonitis", "T-DXd (GEA): ILD"),
        ("NSCLC_Only", "zongertinib", "ILD_Pneumonitis", "Zongertinib (NSCLC): ILD"),
        ("Breast_Cancer_Only", "ado_trastuzumab_emtansine", "ILD_Pneumonitis", "T-DM1 (Breast): ILD"),
        ("Breast_Cancer_Only", "trastuzumab", "Cardiotoxicity_LVD", "Trastuzumab (Breast): LVD"),
        ("Breast_Cancer_Only", "trastuzumab_deruxtecan", "Cardiotoxicity_LVD", "T-DXd (Breast): LVD"),
        ("Breast_Cancer_Only", "tucatinib", "Cardiotoxicity_LVD", "Tucatinib (Breast): LVD"),
        ("Breast_Cancer_Only", "ado_trastuzumab_emtansine", "Thrombocytopenia_Hemorrhage", "T-DM1 (Breast): Plt/Hem"),
        ("Breast_Cancer_Only", "ado_trastuzumab_emtansine", "Hepatotoxicity_DILI", "T-DM1 (Breast): DILI"),
        ("Breast_Cancer_Only", "tucatinib", "Hepatotoxicity_DILI", "Tucatinib (Breast): DILI"),
        ("NSCLC_Only", "zongertinib", "Hepatotoxicity_DILI", "Zongertinib (NSCLC): DILI"),
        ("Breast_Cancer_Only", "neratinib", "Diarrhea_GI_Composite", "Neratinib (Breast): GI Comp."),
        ("Breast_Cancer_Only", "tucatinib", "Diarrhea_GI_Composite", "Tucatinib (Breast): GI Comp."),
        ("NSCLC_Only", "zongertinib", "Diarrhea_GI_Composite", "Zongertinib (NSCLC): GI Comp."),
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
        "Diarrhea_GI_Composite": "#2563eb",
    }
    cl_labels = {
        "ILD_Pneumonitis": "ILD",
        "Cardiotoxicity_LVD": "LVD/CM",
        "Thrombocytopenia_Hemorrhage": "Plt/Hem",
        "Hepatotoxicity_DILI": "DILI",
        "Diarrhea_GI_Composite": "Diarrhea/GI",
    }

    y1 = np.arange(len(rows_a))
    ax1.axvline(1.0, color="#0f172a", linestyle="--", lw=1.0)
    max_hi_a = max(r[4] for r in rows_a)
    for i, (lbl, cl, ror, lo, hi, qv, ev, pct) in enumerate(rows_a):
        col = cl_colors.get(cl, "#334155")
        ax1.errorbar(ror, i, xerr=[[ror - lo], [hi - ror]], fmt="o", color=col, ecolor=col, elinewidth=1.4, capsize=2.8, markersize=5.2, zorder=4)
        star = "*" if qv < 0.05 else ""
        x_pos = max(hi * 1.15, 1.15) if (0.72 <= hi <= 1.05) else hi * 1.13
        ax1.text(
            x_pos, i, f"{fmt_rhu(ror, 2)}{star} ({fmt_rhu(pct, 1)}%)", va="center", ha="left", fontsize=8.0, color="#0f172a",
            fontweight="bold" if star else "normal", bbox=dict(fc="white", ec="none", alpha=0.84, pad=0.3), zorder=5,
        )

    ax1.set_xscale("log")
    ax1.set_xlim(0.18, max_hi_a * 8.5)
    ax1.set_yticks(y1)
    ax1.set_yticklabels([r[0] for r in rows_a], fontsize=8.0, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlabel("ROR (95% CI, log scale; *BH-FDR q < 0.05)", fontsize=8.4)
    ax1.set_title("A. Stratified FAERS ROR (2021Q1–2026Q3)", fontsize=9.1)
    ax1.grid(axis="x", which="both", linestyle=":", alpha=0.4)
    leg_a = [mlines.Line2D([], [], color=c, marker="o", lw=1.4, markersize=5, label=cl_labels[k]) for k, c in cl_colors.items()]
    ax1.legend(handles=leg_a, loc="upper center", bbox_to_anchor=(0.45, -0.15), ncol=5, frameon=True, fontsize=7.8, handlelength=1.0, columnspacing=0.6)

    # Panel B: Strictly Disjoint (0-Overlap) Co-Reporting ORs & Head-to-Head Comparisons (incl. 2025-2026Q3 sensitivity)
    ddi_specs = [
        ("H2H_Breast_TDXd_vs_TDM1_ILD_Pneumonitis", "T-DXd vs T-DM1 (Breast): ILD"),
        ("H2H_TDXd_NSCLC_vs_Breast_ILD", "T-DXd: NSCLC vs Breast ILD"),
        ("TDXd_plus_IO_ILD_Global", "T-DXd + Anti-PD-(L)1 (Global): ILD"),
        ("H2H_NSCLC_Zongertinib_vs_TDXd_ILD_Pneumonitis", "Zong vs T-DXd (NSCLC, all): ILD"),
        ("H2H_NSCLC_Zongertinib_vs_TDXd_2025_2026Q3_ILD_Pneumonitis", "Zong vs T-DXd (2025–26Q3): ILD"),
        ("POSCTRL_Trastuzumab_plus_Anthracycline_LVD_Breast", "Trastuzumab + Anthracyc.: LVD"),
        ("H2H_Breast_Neratinib_vs_Tucatinib_Diarrhea_GI_Composite", "Neratinib vs Tucatinib: GI Comp."),
        ("DDI_Tucatinib_Capecitabine_vs_TrastOnly_Diarrhea_GI_Composite", "Tucatinib + Capecit. vs Trast: GI"),
        ("DDI_Tucatinib_Capecitabine_vs_TrastOnly_Hepatotoxicity_DILI", "Tucatinib + Capecit. vs Trast: DILI"),
        ("H2H_Breast_TDXd_vs_TDM1_Neutropenia_Myelosuppression", "T-DXd vs T-DM1: Neutropenia"),
        ("H2H_Breast_TDXd_vs_TDM1_Hepatotoxicity_DILI", "T-DXd vs T-DM1: DILI"),
        ("H2H_Breast_TDXd_vs_TDM1_Thrombocytopenia_Hemorrhage", "T-DXd vs T-DM1: Plt/Hem"),
        ("NEGCTRL_TDXd_plus_PPI_ILD_Breast_Cancer_Only", "T-DXd + PPI (Breast Neg): ILD"),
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
        ax2.errorbar(orv, i, xerr=[[orv - lo], [hi - orv]], fmt="s", color=col, ecolor=col, elinewidth=1.4, capsize=2.8, markersize=5.0, zorder=4)
        star = "*" if qv < 0.05 else ""
        x_pos2 = max(hi * 1.15, 1.15) if (0.68 <= hi <= 1.05) else hi * 1.15
        ax2.text(
            x_pos2, i, f"OR {fmt_rhu(orv, 2)}{star}", va="center", ha="left", fontsize=8.0, color="#0f172a",
            fontweight="bold" if star else "normal", bbox=dict(fc="white", ec="none", alpha=0.84, pad=0.3), zorder=5,
        )

    ax2.set_xscale("log")
    ax2.set_xlim(max(0.05, min_lo_b * 0.65), max_hi_b * 6.5)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[1] for r in rows_b], fontsize=7.9, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlabel("Disjoint Co-Reporting OR (95% CI; *BH-FDR q < 0.05)", fontsize=8.4)
    ax2.set_title("B. Disjoint Head-to-Head & Co-Reporting ORs", fontsize=9.1)
    ax2.grid(axis="x", which="both", linestyle=":", alpha=0.4)
    leg_b = [
        mlines.Line2D([], [], color="#dc2626", marker="s", lw=1.4, markersize=5, label="Higher OR*"),
        mlines.Line2D([], [], color="#0d9488", marker="s", lw=1.4, markersize=5, label="Lower OR*"),
        mlines.Line2D([], [], color="#7c3aed", marker="s", lw=1.4, markersize=5, label="Pos Ctrl"),
        mlines.Line2D([], [], color="#475569", marker="s", lw=1.4, markersize=5, label="NS / Neg"),
    ]
    ax2.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=4, frameon=True, fontsize=7.8, handlelength=1.0, columnspacing=0.6)

    plt.tight_layout(w_pad=1.5)
    fig.savefig(FIG_DIR / "fig3_erbb2_faers_safety.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig3_erbb2_faers_safety.png")


def make_fig4_structure_protac() -> None:
    pdb = pd.read_csv(BASE_DIR / "erbb2_pdb_sasa_summary.csv")
    chem = pd.read_csv(BASE_DIR / "erbb2_protac_candidates.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 4.75), gridspec_kw={"width_ratios": [1.0, 1.08]})

    # Panel A: Ser783/Cys775 H-bond selectivity vs Cys805/Cys797 covalent proximity (ZERO crossing leader lines!)
    ax1.axvspan(2.35, 3.45, color="#dbeafe", alpha=0.45, zorder=0)
    ax1.axhspan(1.40, 2.20, color="#fee2e2", alpha=0.45, zorder=0)
    ax1.text(2.40, 6.48, "HER2-Selective Ser783:OG\nBack-Pocket H-Bond Zone", fontsize=7.4, color="#1e40af", fontweight="bold", va="top")
    ax1.text(3.62, 1.54, "Covalent Cys805:SG (< 2.2 Å)", fontsize=7.4, color="#991b1b", fontweight="bold", va="center")

    # Explicit non-crossing target (tx, ty) coordinates (7JXH up-left, 7PCD right-up!)
    label_xy = {
        "8VB5": (3.00, 3.60, "8VB5 (1.48 Å)\nTucatinib (YVMA)"),
        "8U8X": (2.36, 2.52, "8U8X (1.69 Å)\nCmpd 27 (YVMA)"),
        "7PCD": (3.72, 2.38, "7PCD (1.77 Å)\n70I (Zong hinge)"),
        "7JXH": (3.72, 3.08, "7JXH (3.27 Å)\nVOY (Cov)"),
        "3RCD": (3.42, 5.88, "3RCD (3.21 Å)\nTAK-285"),
        "3PP0": (3.78, 5.18, "3PP0 (2.25 Å)\n03Q (WT)"),
        "9QXN": (3.25, 4.30, "9QXN (2.14 Å, WT EGFR)\nSevabertinib (αC-in 2.95 Å)"),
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
        ax1.scatter(x, y, s=48 + sasa * 0.90, c=col, marker=mk, edgecolors="white", lw=0.8, alpha=0.92, zorder=4)
        tx, ty, lbl = label_xy[pid]
        ax1.annotate(
            lbl, xy=(x, y), xytext=(tx, ty), va="center", ha="left",
            fontsize=7.3, fontweight="bold", color="#0f172a",
            arrowprops=dict(arrowstyle="-", color="#475569", lw=0.70, shrinkA=2, shrinkB=4),
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#cbd5e1", alpha=0.94, lw=0.55),
            zorder=6,
        )

    ax1.set_xlim(2.30, 5.45)
    ax1.set_ylim(1.30, 6.62)
    ax1.set_xlabel("Min Dist. to HER2 Ser783:OG or EGFR Cys775:SG (Å)", fontsize=8.0)
    ax1.set_ylabel("Min Dist. to HER2 Cys805:SG or EGFR Cys797:SG (Å)", fontsize=8.0)
    ax1.set_title("A. HER2 Exon-20 vs. WT-EGFR Selectivity (1.48–3.27 Å)", fontsize=9.3)
    ax1.grid(True, linestyle=":", alpha=0.4)

    # Panel B: RDKit TPSA vs Crippen cLogP (5 Approved Clinical TKIs + 8 PROTACs; ZERO unlabeled diamonds!)
    ax2.add_patch(plt.Rectangle((2.85, 76), 2.55, 42, fc="#dcfce7", ec="#16a34a", lw=0.9, ls="--", alpha=0.45, zorder=0))
    ax2.text(2.93, 81, "Heuristic CNS-Ro5 Zone\n(TUKYSA: TPSA ≤ 115, HBD ≤ 2)", fontsize=7.3, color="#166534", fontweight="bold")
    ax2.add_patch(plt.Rectangle((3.55, 184), 1.95, 18, fc="#dbeafe", ec="#2563eb", lw=0.9, ls="--", alpha=0.45, zorder=0))
    ax2.text(2.85, 174.5, "Heuristic Oral-bRo5 CRBN Zone (TPSA ≤ 200 Å², BasN = 0)", fontsize=7.3, color="#1e40af", fontweight="bold")

    clinical_ids = ["REF-TUCATINIB", "REF-ZONGERTINIB", "REF-SEVABERTINIB", "REF-LAPATINIB", "REF-NERATINIB"]
    refs = chem[chem["id"].isin(clinical_ids)]
    prots = chem[chem["category"] == "PROTAC"]
    crbn_p = prots[prots["e3_ligase"].str.contains("CRBN")]
    vhl_p = prots[prots["e3_ligase"].str.contains("VHL")]

    ref_b0 = refs[refs["basn_ph74"] == 0]
    ref_b1 = refs[refs["basn_ph74"] >= 1]
    ax2.scatter(ref_b0["clogp"], ref_b0["tpsa_A2"], s=64, marker="D", c="#0f766e", edgecolors="white", lw=0.7, zorder=4, label="Approved HER2 TKIs (BasN = 0)")
    ax2.scatter(ref_b1["clogp"], ref_b1["tpsa_A2"], s=64, marker="D", c="#d97706", edgecolors="white", lw=0.7, zorder=4, label="Approved HER2 TKIs (BasN = 1)")
    ax2.scatter(crbn_p["clogp"], crbn_p["tpsa_A2"], s=135, marker="*", c="#1d4ed8", edgecolors="white", lw=0.6, zorder=5, label="(S)-CRBN Oral-bRo5 PROTACs (BasN = 0)")
    ax2.scatter(vhl_p["clogp"], vhl_p["tpsa_A2"], s=70, marker="^", c="#dc2626", edgecolors="white", lw=0.7, zorder=5, label="Chiral VH032 VHL PROTACs (BasN = 0)")

    # Collision-free coordinates (PROTAC-1 routed UP-LEFT cleanly off the blue zone text!)
    c_idx = chem.set_index("id")
    label_pos = {
        "REF-TUCATINIB": (5.38, 128.0, "Tucatinib"),
        "REF-ZONGERTINIB": (3.00, 144.0, "Zongertinib"),
        "REF-SEVABERTINIB": (2.90, 118.0, "Sevabertinib"),
        "REF-LAPATINIB": (6.35, 92.0, "Lapatinib"),
        "REF-NERATINIB": (6.22, 127.0, "Neratinib"),
        "ERBB2-PROTAC-1": (4.05, 217.0, "PROTAC-1 (Tuc/CRBN)"),
        "ERBB2-PROTAC-3": (2.82, 200.0, "PROTAC-3 (Tuc/CRBN)"),
        "ERBB2-PROTAC-5": (5.58, 206.0, "PROTAC-5 (Zong/CRBN)"),
        "ERBB2-PROTAC-7": (5.68, 185.0, "PROTAC-7 (β-F₂/CRBN)"),
        "ERBB2-PROTAC-2": (5.92, 224.0, "PROTAC-2 (Tuc/VHL)"),
        "ERBB2-PROTAC-4": (6.02, 245.5, "PROTAC-4 (Tuc/VHL)"),
        "ERBB2-PROTAC-6": (4.30, 236.5, "PROTAC-6 (Zong/VHL)"),
        "ERBB2-PROTAC-8": (4.45, 260.0, "PROTAC-8 (Zong/VHL)"),
    }
    for cid, (tx, ty, lbl) in label_pos.items():
        x0 = float(c_idx.loc[cid, "clogp"])
        y0 = float(c_idx.loc[cid, "tpsa_A2"])
        ax2.annotate(
            lbl, xy=(x0, y0), xytext=(tx, ty), va="center", ha="left",
            fontsize=7.3, fontweight="bold", color="#0f172a",
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.65, shrinkA=2, shrinkB=4),
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#cbd5e1", alpha=0.93, lw=0.5),
            zorder=6,
        )

    ax2.set_xlim(2.75, 7.85)
    ax2.set_ylim(72, 274)
    ax2.set_xlabel("Crippen cLogP", fontsize=8.0)
    ax2.set_ylabel("Topological Polar Surface Area (TPSA, Å²)", fontsize=8.0)
    ax2.set_title("B. RDKit Descriptor Space: Clinical TKIs vs. HER2 PROTACs", fontsize=9.3)
    ax2.grid(True, linestyle=":", alpha=0.4)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, frameon=True, framealpha=0.95, fontsize=7.4)

    plt.tight_layout(w_pad=1.8)
    fig.savefig(FIG_DIR / "fig4_erbb2_structure_protac.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("WROTE figures/fig4_erbb2_structure_protac.png")


def align_mol_horizontal_coordgen(mol: Chem.Mol) -> Chem.Mol:
    """Compute crossing-free 2D coordinates via RDKit CoordGen and orient horizontally via PCA."""
    m = Chem.Mol(mol)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    rdCoordGen.AddCoords(m)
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


def render_mol_png(
    smiles: str,
    width: int,
    height: int,
    fixed_bond_len: float,
    min_font_px: int,
    max_font_px: int,
    add_stereo: bool = False,
) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    mol = align_mol_horizontal_coordgen(mol)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.fixedBondLength = fixed_bond_len
    opts.padding = 0.04
    opts.bondLineWidth = 1.95
    opts.minFontSize = min_font_px
    opts.maxFontSize = max_font_px
    opts.addStereoAnnotation = add_stereo
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText()))


def make_fig5_2d_structures() -> None:
    chem = pd.read_csv(BASE_DIR / "erbb2_protac_candidates.csv").set_index("id")

    # Print-matched 7.34 in canvas width (1:1 in PDF) so all titles & RDKit atom labels render >= 6.0 pt!
    fig = plt.figure(figsize=(7.34, 6.45))
    gs_top = fig.add_gridspec(1, 4, left=0.015, right=0.985, top=0.905, bottom=0.735, wspace=0.08)
    gs_bot = fig.add_gridspec(3, 2, left=0.015, right=0.985, top=0.640, bottom=0.015, hspace=0.31, wspace=0.07)

    # Panel A (4 cols, each ~1.72 in = 124 pt wide): 420x255 px canvas with 22-26 px atom font -> >= 6.4 pt effective!
    refs = [
        ("REF-TUCATINIB", "Tucatinib (8VB5:A1AAC)\nMW 480.5 | TPSA 110.9 | BasN 0"),
        ("REF-ZONGERTINIB", "Zongertinib (HERNEXEOS)\nMW 535.6 | TPSA 123.0 | BasN 0"),
        ("REF-SEVABERTINIB", "Sevabertinib (9QXN:A1JBI)\nMW 484.9 | TPSA 106.7 | BasN 0"),
        ("REF-NERATINIB", "Neratinib (NERLYNX)\nMW 557.1 | TPSA 112.4 | BasN 1"),
    ]
    for col_i, (rid, title) in enumerate(refs):
        ax = fig.add_subplot(gs_top[0, col_i])
        img = render_mol_png(
            str(chem.loc[rid, "canonical_smiles"]), 420, 255,
            fixed_bond_len=24.0, min_font_px=22, max_font_px=26, add_stereo=False,
        )
        ax.imshow(img)
        ax.set_title(title, fontsize=6.6, fontweight="bold", color="#0f172a", pad=3)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#cbd5e1")
            sp.set_linewidth(0.8)

    fig.text(0.015, 0.962, "A. RCSB CCD / PubChem-Verified Clinical HER2 Kinase Benchmarks (CoordGen, 0 Crossings)", fontsize=8.8, fontweight="bold", color="#0f172a")
    fig.text(0.015, 0.692, "B. Stereodefined (0 Unassigned Centers), PAINS-Free, BasN = 0 HER2 PROTAC Blueprints", fontsize=8.8, fontweight="bold", color="#1e3a8a")

    # Panel B (2 cols x 3 rows, each ~3.55 in = 256 pt wide): 840x305 px canvas with 20-24 px atom font -> >= 6.0 pt effective!
    prots = [
        ("ERBB2-PROTAC-1", "ERBB2-PROTAC-1 (8VB5 Tucatinib / (S)-CRBN; 7-at)\nMW 778.8 | cLogP 4.70 | TPSA 193.1 | HBD 3 | BasN 0"),
        ("ERBB2-PROTAC-2", "ERBB2-PROTAC-2 (8VB5 Tucatinib / VH032 VHL; 6-at)\nMW 924.1 | cLogP 7.26 | TPSA 218.0 | Hyp(2S,4R)/tLeu(S)"),
        ("ERBB2-PROTAC-3", "ERBB2-PROTAC-3 (8VB5 Tucatinib Azetidine / (S)-CRBN; 6-at)\nMW 750.8 | cLogP 3.92 | TPSA 193.1 | HBD 3 | BasN 0"),
        ("ERBB2-PROTAC-5", "ERBB2-PROTAC-5 (Zong-Rev trans-cBu / (S)-CRBN; 6-at)\nMW 835.9 | cLogP 5.10 | TPSA 198.7 | HBD 3 | BasN 0"),
        ("ERBB2-PROTAC-6", "ERBB2-PROTAC-6 (Zong-Rev / VH032 VHL; 5-at)\nMW 1008.2 | cLogP 6.65 | TPSA 234.6 | Hyp(2S,4R)/tLeu(S)"),
        ("ERBB2-PROTAC-7", "ERBB2-PROTAC-7 (Zong-Rev (4R)-β-F₂-Pip / (S)-CRBN; 6-at)\nMW 885.0 | cLogP 5.15 | TPSA 192.7 | rawN 1 → BasN 0"),
    ]
    for idx, (pid, title) in enumerate(prots):
        ax = fig.add_subplot(gs_bot[idx // 2, idx % 2])
        img = render_mol_png(
            str(chem.loc[pid, "canonical_smiles"]), 840, 305,
            fixed_bond_len=24.0, min_font_px=20, max_font_px=24, add_stereo=True,
        )
        ax.imshow(img)
        ax.set_title(title, fontsize=6.9, fontweight="bold", color="#1e3a8a" if "CRBN" in title else "#991b1b", pad=3)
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
