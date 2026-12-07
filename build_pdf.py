#!/usr/bin/env python3
"""Compile ERBB2_Translational_Pharmacology_Preprint.md into a publication-typeset 300-DPI PDF.

Enforces zero local file:/// or /Users/ link annotations or byte leaks, sets proper PDF metadata
title, runs headless Chrome with offline-safe flags, and executes post-build PyMuPDF assertions.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
from pathlib import Path

import markdown
import pymupdf

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "ERBB2_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "ERBB2_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

GITHUB_BLOB_BASE = "https://github.com/jmbailey-bio/ERBB2/blob/main/"
PDF_TITLE = (
    "Translational Pharmacology of ERBB2 (HER2) Across Breast, Gastroesophageal, "
    "and Exon-20 Mutant NSCLC"
)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/fig1_erbb2_depmap_codependency.png": (
        "Figure 1. Open Targets 26.09 (DepMap 2026Q1) / Broad DepMap 24Q4 ERBB2 Co-Dependency Architecture and E3-Ligase Escape Asymmetry. "
        "(A) CRISPR Chronos essentiality rates (% models < −0.5) across the 14 genes in Table 1 comparing Pan-Cancer HER2-Driver models "
        "(n = 44; 40 unique donors; blue) and HER2+ Breast models (n = 15; 12 unique donors; teal) against Non-HER2 Controls (n = 1,164; black diamonds), "
        "highlighting obligate PIK3CA (84.1% pan-cancer, 100.0% breast; persisting in PIK3CA hotspot-negative models [n = 30, q = 1.90 × 10⁻⁵] and strict "
        "any-protein-change-excluded PIK3CA-WT models excluding J82 p.P124L [n = 29 vs. 1,024, q = 2.30 × 10⁻⁵]), ERBB3 (within-Breast r = −0.754, "
        "q = 4.62 × 10⁻⁴), FOXA1, GAB1, GRB2, CCND1, CRL4 adaptor DDB1 (100.0% CommonEssential), CRBN (0.0% essential), VHL (84.1% 2D normoxic culture "
        "artifact), and CUL2 (45.5% vs. 64.7% controls, q = 0.0262). (B) ERBB2 vs. ERBB3 Chronos scatter confirming tight HER2/HER3 heterodimer coupling "
        "(MDA-MB-361, AU565/SK-BR-3 [shared donor PT-8CE6ah], ESO26, NCI-N87) and amplicon/PIK3CA attenuation in HCC1954 (CN = 250.3) and JIMT-1 (PIK3CA p.C420R)."
    ),
    "figures/fig2_erbb2_transcriptomics_cellgemma.png": (
        "Figure 2. Five-Cohort Human ERBB2 Bulk RNA-Seq Atlas (N = 48 Unique GSMs Across 6 Cell-Line Models, 9 Contrasts) and Zero-Shot CellGemma Audit. "
        "(A) Diverging log₂FC heatmap centered at 0 (*within-contrast BH-FDR panel q < 0.05) across gastric/GEJ (NCI-N87, OE19), HER2 exon-20 NSCLC "
        "(PC-9 YVMA-5, NCI-H1781), and HER2+ breast (SK-BR-3, BT-474) cohorts, revealing conserved acute MAPK/ETS collapse coupled to compensatory ERBB3 "
        "(+0.24 to +2.28; panel q < 0.05 in 5/6 acute/DTP TKI contrasts), variable CRBN induction (significant in 2/6 GI contrasts: NCI-N87 +1.03*, OE19 +0.48*), "
        "non-universal HK2 shifts (+0.64 in SK-BR-3), Month-9 resistant BT-474 MAPK/ERBB3 rebound, and orthogonal p53/DDR activation (+CDKN1A +1.37*, +ABCG2 +0.74*) "
        "without MAPK collapse under T-DXd in NCI-N87. (B) Tracked zero-shot CellGemma (e4b) panel precision, empirical source-DEG recall (0.0–30.0% across all 45 pairs), "
        "and genome-wide significant directional concordance (GW), highlighting exact T-DXd DDR inversion (37.5% panel precision, 0.0% recall, 38.3% GW)."
    ),
    "figures/fig3_erbb2_faers_safety.png": (
        "Figure 3. Indication-Stratified Primary FDA FAERS Pharmacovigilance (2021Q1–2026Q3, Dictionary v2.0) and Strictly Disjoint Co-Reporting Contrasts. "
        "(A) Indication-restricted ROR (95% CI, log scale; *within-stratum BH-FDR q < 0.05) across Breast-only (N = 142,741), NSCLC-only (N = 55,842), "
        "and GEA-only (N = 13,506) cohorts contrasting T-DXd ILD/pneumonitis (13.3% Breast ROR 6.74, 18.9% NSCLC ROR 2.98, 12.6% GEA ROR 4.20), "
        "null NSCLC zongertinib ILD (7.2%, ROR 0.99), trastuzumab LVD (8.9%, ROR 5.14), T-DM1 thrombocytopenia/hemorrhage (15.0%, ROR 3.71) and DILI "
        "(11.1%, ROR 1.98), tucatinib DILI (10.9%, ROR 1.93), and EGFR-WT-driven neratinib ungraded diarrhea/GI composite (58.3%, ROR 12.42). "
        "(B) Strictly disjoint (0-overlap) Fisher co-reporting ORs confirming T-DXd vs. T-DM1 polarity inversion (ILD OR 4.87 vs. Plt/Hem OR 0.20, DILI OR 0.38, "
        "neutropenia OR 2.22), T-DXd NSCLC vs. Breast ILD (OR 1.52), NSCLC zongertinib vs. pooled T-DXd ILD (OR 0.34, q = 0.0273) attenuating to non-significance "
        "under contemporaneous 2025–2026Q3 alignment (OR 0.43, p = 0.0936), trastuzumab + anthracycline LVD positive control (OR 3.41), neratinib vs. tucatinib "
        "diarrhea/GI composite (OR 2.98), and Breast T-DXd + PPI null negative-control calibration (OR 1.25, q = 0.325)."
    ),
    "figures/fig4_erbb2_structure_protac.png": (
        "Figure 4. 1.48–3.27 Å Experimental Human HER2/EGFR Kinase Selectivity Atlas and Heuristic RDKit Physicochemical Design Space. "
        "(A) Minimum heavy-atom distance to HER2 Ser783:OG or homologous WT EGFR Cys775:SG (x-axis) vs. Cys805:SG / Cys797:SG proximity (y-axis; "
        "marker area proportional to Biological Assembly 1 ligand SASA; full space-group lattice-packing occlusion equals 16.09 Å² in 8VB5, 6.04 Å² in 8U8X, "
        "58.22 Å² in 7PCD, and 0.00 Å² in 3PP0/3RCD/7JXH/9QXN), demonstrating 2.64–2.78 Å Ser783:OG back-pocket hydrogen bonds for EGFR-sparing tucatinib "
        "(8VB5, 1.48 Å) and compound 27 (8U8X, 1.69 Å) versus active αC-in WT-EGFR binding by clinical sevabertinib (9QXN, 2.14 Å; Lys745–Glu762 = 2.95 Å; "
        "4.87 Å from Cys775:SG). (B) Heuristic RDKit TPSA vs. Crippen cLogP contrasting CNS-favorable tucatinib (TUKYSA), CNS-limited clinical benchmarks "
        "(HERNEXEOS, HYRNUO), and BasN = 1 comparators (TYKERB, NERLYNX) against four heuristic oral-bRo5 BasN = 0 (S)-CRBN leads (stars; TPSA 192.7–198.7 Å²) "
        "and four chiral Hyp(2S,4R)/tLeu(S) VHL parenteral-bRo5 comparators (triangles)."
    ),
    "figures/fig5_erbb2_protac_2d_structures.png": (
        "Figure 5. CoordGen Zero-Crossing, Stereodefined 2D Chemical Depictions of Clinical HER2 Benchmarks and Six BasN = 0 ERBB2 PROTAC Blueprints. "
        "(A) Top row shows RCSB CCD / PubChem-verified clinical HER2 kinase benchmarks at uniform bond scale (tucatinib 8VB5:A1AAC, zongertinib HERNEXEOS, "
        "sevabertinib 9QXN:A1JBI, and BasN = 1 neratinib NERLYNX). (B) Rows 2–4 show horizontally PCA-aligned, PAINS-free, hemiaminal-free, 0-unassigned-stereocenter, "
        "heuristic BasN (pH 7.4) = 0 (S)-glutarimide CRBN (blue borders) and modern-CIP chiral Hyp(2S,4R)/tLeu(S) VHL (red borders) degraders anchored at "
        "8VB5 tucatinib C6-NH (ERBB2-PROTAC-1/2/3) and reversible des-acrylamide 7PCD/8U8X zongertinib piperidine-4-NH (ERBB2-PROTAC-5/6/7, including "
        "trans-1,3-cyclobutane ERBB2-PROTAC-5 and (4R)-3,3-difluoropiperidine β-F₂ pKa-attenuated ERBB2-PROTAC-7)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>fig1_erbb2_depmap_codependency\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig1_erbb2_depmap_codependency.png", 3.70),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>fig2_erbb2_transcriptomics_cellgemma\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig2_erbb2_transcriptomics_cellgemma.png", 3.80),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>fig3_erbb2_faers_safety\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig3_erbb2_faers_safety.png", 4.15),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>fig4_erbb2_structure_protac\.png</a>, and <strong>Figure 5</strong>, <a[^>]*>fig5_erbb2_protac_2d_structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig4_erbb2_structure_protac.png", 3.80),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"

    marker = "<h3>4.4 Limitations &amp; Causal Epistemology</h3>"
    assert marker in html, f"Missing Section 4.4 marker for Figure 5 placement: {marker}"
    fig5_html = make_figure_html("figures/fig5_erbb2_protac_2d_structures.png", 6.50)
    html = html.replace(marker, fig5_html + "\n" + marker, 1)
    return html


def rewrite_relative_links(html: str) -> str:
    """Rewrite all local relative hrefs to canonical GitHub blob URLs (prevents file:/// PDF leaks)."""
    def repl(m: re.Match[str]) -> str:
        href = m.group(1)
        if href.startswith(("http://", "https://", "mailto:", "#", "data:")):
            return m.group(0)
        clean = href.lstrip("./")
        return f'href="{GITHUB_BLOB_BASE}{clean}"'

    return re.sub(r'href="([^"]+)"', repl, html)


def postprocess_html(html: str) -> str:
    html = rewrite_relative_links(html)
    html = re.sub(
        r"<h1>",
        '<div class="article-kicker">ORIGINAL RESEARCH &middot; TRANSLATIONAL PHARMACOLOGY</div>\n<h1>',
        html,
        count=1,
    )
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*?Source:)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r'(<p class="left-p">.*?</p>\s*)<ul>', r'\1<ul class="data-list">', html, count=1, flags=re.DOTALL)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Keep units, CIs, exponents, and short code pills non-wrapping
    html = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM|ms|mo|h\b|yr\b)", r"\1&nbsp;\2", html)
    html = re.sub(r"\b(ROR|OR)\s+(<strong>)?(\d)", r"\1&nbsp;\2\3", html)
    html = re.sub(r"\((\d+\.\d+[–-]\d+\.\d+)\)", r'<span class="ci-nowrap">(\1)</span>', html)
    html = re.sub(r"(\d+(?:\.\d+)?\s*×\s*10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r'<span class="ci-nowrap">\1</span>', html)
    html = html.replace("&lt; 1 × 10⁻³⁰⁰", '<span class="ci-nowrap">&lt; 1 × 10⁻³⁰⁰</span>')
    html = html.replace("BBB-limited", '<span class="ci-nowrap">BBB-limited</span>')
    html = html.replace("CNS-Favorable", '<span class="ci-nowrap">CNS-Favorable</span>')
    html = html.replace("CNS-Limited", '<span class="ci-nowrap">CNS-Limited</span>')

    def wrap_short_code(m):
        inner = m.group(1)
        if len(inner) <= 34 and (
            " " not in inner.replace("\u00a0", "").replace("&nbsp;", "")
            or re.match(
                r"^(p\s*=|q\s*=|r\s*=|N\s*=|n\s*=|OR[\s&]|ROR[\s&]|PMID:|DOI:|NCT\d|MW\s|cLogP|TPSA|BasN|HBD|Rot|median|Δ|×|<|\d)",
                inner,
            )
        ):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.48in 0.50in 0.54in 0.50in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.45pt;
  line-height: 1.35;
  color: #111827;
  margin: 0;
  padding: 0;
}
.article-kicker {
  font-size: 7.1pt;
  font-weight: 700;
  letter-spacing: 0.9pt;
  color: #1d4ed8;
  text-transform: uppercase;
  margin: 0 0 3.0pt 0;
}
h1 {
  font-size: 11.9pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 7pt 0;
  padding-bottom: 5.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.2pt;
  color: #0f172a;
  margin: 10pt 0 4.2pt 0;
  padding-bottom: 2.2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.95pt;
  color: #1e3a8a;
  margin: 7.5pt 0 3.0pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5.0pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.42; font-size: 8.15pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 7.5pt 0 2.8pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; font-size: 8.15pt; }
p.table-footnote { font-size: 6.95pt; line-height: 1.28; color: #334155; text-align: left; hyphens: none; margin: -3.5pt 0 6.5pt 0; break-before: avoid; page-break-before: avoid; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 7pt 0; }
ul, ol { margin: 2.2pt 0 5.0pt 0; padding-left: 15pt; }
li { margin-bottom: 2.1pt; text-align: justify; hyphens: auto; }
ul.data-list li { text-align: left; hyphens: none; }
ol.refs-list { font-size: 6.55pt; line-height: 1.15; margin-top: 2pt; }
ol.refs-list li { margin-bottom: 0.85pt; text-align: left; hyphens: none; }
ol.refs-list code { font-size: 5.95pt; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.95pt;
  background: #f1f5f9;
  padding: 0.35pt 1.5pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
  -webkit-hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 3.0pt 0 7.0pt 0;
  font-size: 6.4pt;
  line-height: 1.20;
  break-inside: auto;
}
table.tbl thead { display: table-header-group; }
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl th {
  background: #0f172a;
  color: #ffffff;
  font-weight: 600;
  padding: 3.1pt 3.4pt;
  border: 0.5pt solid #334155;
  text-align: left;
  vertical-align: bottom;
}
table.tbl th code, table.tbl th code.nowrap {
  background: transparent;
  color: #ffffff;
  padding: 0;
  font-family: inherit;
  font-size: inherit;
}
table.tbl td {
  padding: 2.35pt 3.4pt;
  border: 0.45pt solid #cbd5e1;
  vertical-align: middle;
  hyphens: none;
}
table.tbl td em { white-space: nowrap; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl-1 td { padding: 1.75pt 2.6pt; }
table.tbl-5 td, table.tbl-6 td { padding: 2.05pt 2.9pt; }
table.tbl-6 td:last-child { white-space: nowrap; }
table.tbl code { font-size: 6.05pt; padding: 0.2pt 1.1pt; }
figure.pub-fig {
  margin: 6.5pt 0 8.0pt 0;
  padding: 4.5pt 5.5pt 5.0pt 5.5pt;
  border: 0.6pt solid #cbd5e1;
  border-radius: 3pt;
  background: #ffffff;
  break-inside: avoid;
  page-break-inside: avoid;
  text-align: center;
}
figure.pub-fig img {
  max-width: 100%;
  height: auto;
  display: block;
  margin: 0 auto 4.0pt auto;
}
figure.pub-fig figcaption {
  font-size: 7.05pt;
  line-height: 1.27;
  color: #1e293b;
  text-align: left;
  hyphens: none;
}
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise RuntimeError("Headless Chrome/Chromium binary not found for PDF compilation.")


def verify_compiled_pdf(pdf_path: Path) -> None:
    """Post-build binary, link, metadata, and prohibited-phrase assertions."""
    raw = pdf_path.read_bytes()
    assert b"file://" not in raw, "Raw PDF bytes contain leaked file:// URI"
    assert b"/Users/" not in raw, "Raw PDF bytes contain leaked /Users/ path"

    doc = pymupdf.open(str(pdf_path))
    try:
        meta_title = (doc.metadata or {}).get("title", "")
        assert meta_title and "manuscript_build" not in meta_title.lower(), f"Bad PDF title metadata: {meta_title!r}"

        bad_links = []
        full_text = []
        for pno in range(len(doc)):
            page = doc[pno]
            full_text.append(page.get_text("text"))
            for lk in page.get_links():
                uri = lk.get("uri", "") or ""
                if "file://" in uri.lower() or "/users/" in uri.lower():
                    bad_links.append((pno + 1, uri))
        assert not bad_links, f"PDF contains leaked local link annotations: {bad_links[:5]}"

        # Scan decompressed xref streams too
        for xref in range(1, doc.xref_length()):
            try:
                stream = doc.xref_stream(xref)
            except Exception:
                continue
            if stream:
                assert b"file://" not in stream, f"Decompressed xref {xref} contains file://"
                assert b"/Users/" not in stream, f"Decompressed xref {xref} contains /Users/"

        joined_text = "\n".join(full_text)
        for banned in ("verified " + "ai", "ai target-" + "triage"):
            assert banned not in joined_text.lower(), f"Banned phrase {banned!r} found in PDF text"

        print(
            f"[PASS] PDF QA verified: {len(doc)} pages | title={meta_title!r} | "
            "0 file:// or /Users/ links/streams | 0 prohibited phrases"
        )
    finally:
        doc.close()


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)

    full_html = (
        f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        f"<title>{PDF_TITLE}</title>"
        f"<style>{CSS}</style></head><body>{body}</body></html>"
    )
    TMP_HTML.write_text(full_html, encoding="utf-8")

    chrome = find_chrome()
    cmd = [
        chrome,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        "--disable-background-networking",
        "--disable-component-update",
        "--disable-default-apps",
        "--disable-sync",
        "--no-first-run",
        "--disable-extensions",
        "--metrics-recording-only",
        f"--print-to-pdf={PDF_PATH}",
        TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not PDF_PATH.exists():
        raise RuntimeError(f"Chrome PDF build failed ({res.returncode}): {res.stderr[:400]}")
    print(f"BUILT {PDF_PATH.name} ({PDF_PATH.stat().st_size / 1e6:.2f} MB)")
    verify_compiled_pdf(PDF_PATH)


if __name__ == "__main__":
    main()
