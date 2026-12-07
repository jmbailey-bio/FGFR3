#!/usr/bin/env python3
"""Compile FGFR3_Translational_Pharmacology_Preprint.md into a publication-grade 300-DPI PDF.
Rewrites all relative repository links to public GitHub HTTPS URLs and asserts ZERO
local filesystem (file:// or user-home) URIs remain in the compiled PDF.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "FGFR3_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "FGFR3_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

GITHUB_BLOB_BASE = "https://github.com/jmbailey-bio/FGFR3/blob/main/"
PAPER_TITLE = (
    "5'-Kinase Functional Genomics, Multi-Cohort Transcriptomics, "
    "Indication-Stratified Pharmacovigilance, and Structure-Guided "
    "Isoform-Selective PROTAC Design Hypotheses for Oncogenic FGFR3"
)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/fig1_fgfr3_depmap_architecture.png": (
        "Figure 1. 5'-Kinase Fusion sgRNA Architecture, Exact Donor Deduplication, Expression-Gated Addiction, and "
        "2D-Normoxia E3-Ligase Asymmetry for FGFR3 in Open Targets 26.12 (N = 1,361 Models; 1,160 Documented Broad "
        "DepMap 24Q4 PatientID Donors + 150 Post-24Q4 Model-ID Fallbacks = 1,310 Deduplicated Clusters). "
        "(A) GRCh38 exon map of canonical FGFR3 (ENST00000440486, Exons 1–18) showing that unlike 3'-kinase fusions "
        "(RET, ALK), 13/13 (100.0%) physical DepMap sgRNAs (Avana 4, Humagne 4 across 2 dual-guide constructs, KY 5) "
        "cut strictly upstream (−1,490 to −7,633 bp) of the Exon-17 FGFR3–TACC3 breakpoint (chr4:1,806,934) inside "
        "retained coding exons; 1/4 Humagne protospacer (Set C g2, chr4:1,803,694) maps to mesenchymal FGFR3-IIIc "
        "Exon 8c and spares urothelial FGFR3-IIIb (12/13). (B) FGFR3 Chronos score vs. log₂ expression across all 18 "
        "genomically FGFR3-altered models (within N = 1,361 Open Targets 26.12 screens), highlighting expression-gated "
        "addiction (Spearman ρ = −0.7523, p = 3.16 × 10⁻⁴), t(4;14) myeloma leadership (FGFR3-high N = 4: 75.0% "
        "essential, p = 5.16 × 10⁻⁴; 60.0% across N = 5 including FGFR3-low IGH–NSD2 line LP-1; KMS-11 −2.2019, "
        "OPM-2 −1.1308, KMS-34 −0.8509), exact duplicate-donor collapse of RT-112 (−0.9911) and RT112/84 (−0.8711, "
        "PatientID = PT-ESM25t), and a summary box noting pan-cancer 2D-normoxia E3-ligase asymmetry (CRBN 0.0% in "
        "altered/urothelial/myeloma vs. VHL 75.4% pan-cancer, paired Wilcoxon p = 1.70 × 10⁻²²⁰, caveated for "
        "normoxic HIF1α stabilization)."
    ),
    "figures/fig2_fgfr3_transcriptomics_cellgemma.png": (
        "Figure 2. Seven-Cohort Human FGFR3-Altered Urothelial Transcriptomic Atlas (12 Contrasts, 64 Unique Analyzed "
        "Profiles) and Verbatim Empirical Audit of Five Archived Zero-Shot CellGemma Runs. (A) Empirical log₂FC heatmap "
        "(TwoSlopeNorm vcenter = 0.0; 10 of 12 contrasts shown, omitting MGH-U3 COPA-KO and RT4 R1) across canonical "
        "acute FGFRi/siFGFR3 cohorts (GSE89127 RT112 BGJ398, GSE201395 RT112 PD173074, GSE125547 UM-UC-14 siFGFR3, "
        "GSE84732 RT112 siFGFR3), EGFR-bypass MGH-U3 erdafitinib (GSE278672; ERBB3 ‘–’ filtered below 0.5 FPKM at "
        "0.066 FPKM), THZ1/BGJ398 combination, chronic RT112 resistance (GSE92651 RT112; GSE201395 RT112 R1–R3), and "
        "S249C gain-of-function mirror (GSE157089 UM-UC-1), documenting conserved MAPK/PEA3 collapse (DUSP6 −2.44 to "
        "−6.05, ETV5 −1.25 to −5.59), luminal UPK2 induction (+1.14 to +3.38), and universal ERBB3 adaptive rebound "
        "(+1.23 to +2.03; blunted by THZ1 +1.70 → +0.58) vs. EGFR surge (+1.60) in ERBB3-low MGH-U3. (B) Directional "
        "DEG concordance of the 5 verbatim CellGemma-e4b runs (cellgemma_fgfr3_predictions.json), showing high "
        "concordance (79.9%–100.0%) on canonical cohorts driven by 100.0% E2F cell-cycle arrest concordance alongside "
        "0/10–2/10 MAPK/PEA3 recall, same-run opposing-sign conflicts on ERBB3 (erdafitinib rank 6 − / 477 +; PROTAC "
        "rank 2 − / 209 +), and collapse to 28.95%–47.37% in EGFR-bypass MGH-U3."
    ),
    "figures/fig3_fgfr3_faers_safety.png": (
        "Figure 3. 27-Quarter Primary-Source FDA FAERS Disproportionality (2020Q1–2026Q3, N = 9,779,939 Unique "
        "Deduplicated Cases; 60,429 Matched DELET Purged; DN Excluded), Disjoint Active-Comparator & DDI Contrasts, "
        "and Temporal Volume Audit. (A) Log-scale ROR (95% CI) across cancer-restricted Urothelial_Bladder_Only "
        "(N = 16,436; 97.5% erdafitinib PS-linked) and Cholangiocarcinoma_Biliary_Only (N = 7,207) strata separating "
        "BALVERSA (v14 Nov 2025) hyperphosphatemia (ROR 231.03), nail/onycholysis (ROR 125.84), and strict "
        "RPED/CSR/retinopathy (ROR 71.22) from PADCEV (v18 Aug 2026; *FDA Boxed Warning SCAR/SJS-TEN ROR 4.45; "
        "neuropathy/hyperglycemia ROR 3.28), and resolving 3.3× higher biliary hyperphosphatemia odds for covalent "
        "LYTGOBI vs. PEMAZYRE (OR 0.30, q = 4.04 × 10⁻⁵). (B) Strictly disjoint (0-overlap) head-to-head and DDI "
        "odds ratios highlighting Erda+CYP2C9/3A4i hospitalization (OR 8.09, p = 0.0031; 0/9 complete THER dates), "
        "Erda+EV skin/PPE (nominal OR 7.51, q = 0.112), and null acute Erda+Statin negative controls (OR 1.35/1.25; "
        "note chronic nail/stomatitis ascertainment bias in Table 4). (C) Annual Global FAERS PS volume (2020–2026Q3; "
        "2026 covers 9 months) capturing the 7.4× EV-302/perioperative PADCEV surge (231 → 1,700/yr), 65.4% global "
        "BALVERSA contraction (240 → 83/yr), and TRUSELTIQ extinction (0 in 2024–2026)."
    ),
    "figures/fig4_fgfr3_structure_protac.png": (
        "Figure 4. 16-Crystal Atomic-Resolution Human FGFR3 & FGFR1 Structural Atlas (1.40–2.94 Å) and RDKit-Validated "
        "Isoform-Selective PROTAC Design Hypotheses. (A) Kabsch-superposed minimum heavy-atom distances to experimental "
        "8UDV Met555 gatekeeper (x-axis) versus FGFR3 Ala559 / FGFR1 Ser565 hinge+2 (y-axis; circles FGFR3, squares "
        "FGFR1), showing universal Met555 clash (< 3.0 Å) for pan-FGFR TKIs (5EW8 erdafitinib 2.42 Å, 3TT0 "
        "infigratinib 2.56 Å, 6MZQ futibatinib reversible mode 2.60 Å, 7WCL pemigatinib 2.77 Å) versus Met555 clearance "
        "with tight Ala559 engagement (≤ 3.45 Å) for FGFR3-selective scaffolds (9CD7 TYRA-300 5.39 Å, 12WW LOXO-435 "
        "6.10 Å, 9VMB/9VM9 6.44–6.45 Å); full lattice-packing ablation via gemmi identifies solid-state burial on 9CD7 "
        "(−53.40 Å² NCS) and 12WW (−53.37 Å² symmetry mate) while preserving wide monomeric host-chain exit channels. "
        "(B) RDKit TPSA vs. Crippen cLogP colored by physiological BasN (pH 7.4) tier across 9 clinical/published "
        "benchmarks and 6 computational PROTAC design hypotheses (FGFR3-DEG-1..6; 0 PAINS, 0 unassigned stereocenters, "
        "13/13 unit tests passing; TPSA 182–225 Å² predicting peripheral restriction). (C1–C4) Horizontal PCA-aligned, "
        "uniform-scale rdCoordGen 2D structures (dark CPK heteroatoms over Warhead blue, Linker amber, and E3 emerald "
        "highlights) with explicit CIP stereo and verified 27-character InChIKeys for FGFR3-DEG-1 (9CD7 Pipz-CRBN), "
        "FGFR3-DEG-2 (9CD7 Azet-CRBN; BasN = 0), FGFR3-DEG-3 (9CD7 VHL pair), and FGFR3-DEG-4 (9VMB reversible CRBN)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    # Keep FGFR3-DEG-1..6 unbroken inside caption
    cap = cap.replace("FGFR3-DEG-1..6", '<span class="ci-nowrap">FGFR3&#8209;DEG&#8209;1..6</span>')
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="width:100%;max-height:{max_h_in}in;object-fit:contain;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    # Generous max-height matching native 7.44-inch figure aspect ratios so scale = 1.000 (every label >= 6.2 pt)!
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>fig1_fgfr3_depmap_architecture\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig1_fgfr3_depmap_architecture.png", 4.30),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>fig2_fgfr3_transcriptomics_cellgemma\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig2_fgfr3_transcriptomics_cellgemma.png", 5.05),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>fig3_fgfr3_faers_safety\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig3_fgfr3_faers_safety.png", 5.15),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>fig4_fgfr3_structure_protac\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig4_fgfr3_structure_protac.png", 6.45),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def rewrite_relative_links_to_github(html: str) -> str:
    """Convert all relative repository hrefs to public GitHub HTTPS URLs so Chrome never
    resolves links against the local .cache/ HTML build path.
    """
    def _repl(m: re.Match[str]) -> str:
        href = m.group(1).strip()
        if href.startswith(("http://", "https://", "mailto:", "#")):
            return f'href="{href}"'
        cleaned = href.lstrip("./")
        return f'href="{GITHUB_BLOB_BASE}{cleaned}"'

    return re.sub(r'href="([^"]+)"', _repl, html)


def postprocess_html(html: str) -> str:
    html = rewrite_relative_links_to_github(html)
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*?Source:|\*?Note:|\*2D-normoxia)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r'(<p class="left-p">.*?</p>\s*)<ul>', r'\1<ul class="data-list">', html, count=1, flags=re.DOTALL)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Keep numeric exponents, CIs, units, p/q expressions, and compound IDs cleanly non-wrapping
    html = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM|bp|h\b)", r"\1&nbsp;\2", html)
    html = re.sub(r"\b(ROR|OR)\s+(<strong>)?(\d)", r"\1&nbsp;\2\3", html)
    html = html.replace("× 10", "×&nbsp;10")
    html = re.sub(r"\(N = (\d[\d,]*)\)", r"(N&nbsp;=&nbsp;\1)", html)
    html = re.sub(r"<code>N = (\d[\d,]*)</code>", r'<code class="nowrap">N&nbsp;=&nbsp;\1</code>', html)
    html = re.sub(r"\(<em>p</em>\s*=\s*([^)]+)\)", r'<span class="ci-nowrap">(<em>p</em>&nbsp;=&nbsp;\1)</span>', html)
    html = re.sub(r"\(<em>q</em>\s*=\s*([^)]+)\)", r'<span class="ci-nowrap">(<em>q</em>&nbsp;=&nbsp;\1)</span>', html)
    html = re.sub(r"\b(panel|global)\s+q\s*&lt;\s*(0\.\d+)", r'<span class="ci-nowrap">\1&nbsp;q&nbsp;&lt;&nbsp;\2</span>', html)
    html = re.sub(r"(≥|≤|&lt;|&gt;)\s+(\d)", r"\1&nbsp;\2", html)
    html = re.sub(r"PatientID\s*=\s*", "PatientID&nbsp;=&nbsp;", html)
    html = re.sub(r"\(p &lt; (0\.\d+)\)", r"(p&nbsp;&lt;&nbsp;\1)", html)
    html = re.sub(r"\(q &lt; (0\.\d+)\)", r"(q&nbsp;&lt;&nbsp;\1)", html)
    html = re.sub(r"\[(\d+\.\d+[–-]\d+\.\d+)\]", r'<span class="ci-nowrap">[\1]</span>', html)
    html = re.sub(r"(\d+/\d+)\s+(≤30d)", r'<span class="ci-nowrap">\1&nbsp;\2</span>', html)
    html = re.sub(r"(\d+\.\d+)\s+\(<code>(N7|N|N5|C23)</code>\)", r'<span class="ci-nowrap">\1&nbsp;(<code>\2</code>)</span>', html)
    html = re.sub(r"(\d+)\s+\((\d+\.\d+%)\)", r'<span class="ci-nowrap">\1&nbsp;(\2)</span>', html)
    html = html.replace("FGFR3-DEG-1..6", '<span class="ci-nowrap">FGFR3&#8209;DEG&#8209;1..6</span>')
    html = html.replace("FGFR3-DEG-1..5", '<span class="ci-nowrap">FGFR3&#8209;DEG&#8209;1..5</span>')
    html = html.replace("N6–Pipz–CRBN", '<span class="ci-nowrap">N6–Pipz–CRBN</span>')
    html = html.replace("N6–Azet–CRBN", '<span class="ci-nowrap">N6–Azet–CRBN</span>')
    html = html.replace("N6–PEG–VHL", '<span class="ci-nowrap">N6–PEG–VHL</span>')

    # Exclude long filenames (.csv/.py/.json) from .nowrap so justified body lines never form whitespace rivers!
    def wrap_short_code(m):
        inner = m.group(1)
        if inner.endswith((".csv", ".py", ".json", ".pdf", ".png")):
            return f"<code>{inner}</code>"
        if len(inner) <= 22 and (
            " " not in inner.replace("\u00a0", "").replace("&nbsp;", "")
            or re.match(
                r"^(p\s*=|q\s*=|r\s*=|ρ\s*=|N\s*=|n\s*=|OR[\s&]|ROR[\s&]|PMID:|NCT|MW\s|cLogP|TPSA|BasN|HBD|Rot|DOI:|PDB:|Chronos|Spearman|log₂FC|\|log₂FC\||global\s+q|panel\s+q|PatientID)",
                inner,
            )
        ):
            inner_nb = inner.replace(" = ", "&nbsp;=&nbsp;").replace(" ≥ ", "&nbsp;≥&nbsp;").replace(" < ", "&nbsp;&lt;&nbsp;").replace(" &lt; ", "&nbsp;&lt;&nbsp;")
            return f'<code class="nowrap">{inner_nb}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.43in 0.46in 0.48in 0.46in;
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
  font-size: 7.85pt;
  line-height: 1.28;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 11.8pt;
  line-height: 1.22;
  color: #0f172a;
  margin: 0 0 5.5pt 0;
  padding-bottom: 4.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 9.9pt;
  color: #0f172a;
  margin: 8.2pt 0 3.4pt 0;
  padding-bottom: 1.8pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.8pt;
  color: #1e3a8a;
  margin: 6.5pt 0 2.5pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
h3 code, h2 code, h1 code {
  font-size: inherit;
  color: inherit;
  background: none;
  padding: 0;
  font-family: inherit;
  font-weight: inherit;
}
p { margin: 0 0 4.5pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.36; font-size: 8.0pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 6.0pt 0 2.2pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 6.75pt; line-height: 1.22; color: #334155; text-align: left; hyphens: none; margin: -3.5pt 0 6.0pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 5.5pt 0; }
ul, ol { margin: 2pt 0 4.2pt 0; padding-left: 14pt; }
li { margin-bottom: 1.8pt; text-align: justify; hyphens: auto; }
ul.data-list li { text-align: left; hyphens: none; font-size: 7.6pt; }
/* Balanced 2-column reference list prevents trailing half-empty final page! */
ol.refs-list {
  column-count: 2;
  column-gap: 13pt;
  font-size: 5.95pt;
  line-height: 1.15;
  margin-top: 2pt;
  padding-left: 13pt;
}
ol.refs-list li {
  margin-bottom: 1.1pt;
  text-align: left;
  hyphens: none;
  break-inside: avoid;
  page-break-inside: avoid;
}
ol.refs-list code { font-size: 5.65pt; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.75pt;
  background: #f1f5f9;
  padding: 0.2pt 1.2pt;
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
  margin: 2.5pt 0 5.5pt 0;
  font-size: 6.00pt;
  line-height: 1.19;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.2pt 2.0pt;
  border-top: 1.1pt solid #334155;
  border-bottom: 0.8pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; font-size: 5.75pt; }
table.tbl th code.nowrap { white-space: nowrap; }
table.tbl td {
  padding: 1.9pt 2.0pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }
table.tbl td code { font-size: 5.70pt; padding: 0.15pt 0.8pt; }

/* Table 1: DepMap 8 cols */
table.tbl-1 th:nth-child(1) { width: 21.0%; }
table.tbl-1 th:nth-child(2) { width: 7.0%; text-align: center; }
table.tbl-1 td:nth-child(2) { text-align: center; }
table.tbl-1 th:nth-child(3) { width: 12.0%; text-align: center; }
table.tbl-1 td:nth-child(3) { text-align: center; }
table.tbl-1 th:nth-child(4) { width: 13.0%; text-align: center; }
table.tbl-1 td:nth-child(4) { text-align: center; }
table.tbl-1 th:nth-child(5) { width: 13.5%; text-align: center; }
table.tbl-1 td:nth-child(5) { text-align: center; }
table.tbl-1 th:nth-child(6) { width: 8.5%; text-align: center; }
table.tbl-1 td:nth-child(6) { text-align: center; }
table.tbl-1 th:nth-child(7) { width: 9.0%; text-align: center; }
table.tbl-1 td:nth-child(7) { text-align: center; }
table.tbl-1 th:nth-child(8) { width: 16.0%; text-align: center; }
table.tbl-1 td:nth-child(8) { text-align: center; }

/* Table 2: CellGemma 8 cols (widened cols 3 & 5-6 so p = expressions and gene pairs NEVER wrap awkwardly!) */
table.tbl-2 th:nth-child(1) { width: 14.0%; }
table.tbl-2 th:nth-child(2) { width: 12.0%; }
table.tbl-2 th:nth-child(3) { width: 9.8%; text-align: center; }
table.tbl-2 td:nth-child(3) { text-align: center; }
table.tbl-2 th:nth-child(4) { width: 8.2%; text-align: center; }
table.tbl-2 td:nth-child(4) { text-align: center; }
table.tbl-2 th:nth-child(5) { width: 15.0%; text-align: center; }
table.tbl-2 td:nth-child(5) { text-align: center; }
table.tbl-2 th:nth-child(6) { width: 15.0%; text-align: center; }
table.tbl-2 td:nth-child(6) { text-align: center; }
table.tbl-2 th:nth-child(7) { width: 12.5%; text-align: center; }
table.tbl-2 td:nth-child(7) { text-align: center; }
table.tbl-2 th:nth-child(8) { width: 13.5%; text-align: center; }
table.tbl-2 td:nth-child(8) { text-align: center; }

/* Table 3: FAERS 6 cols */
table.tbl-3 { font-size: 5.80pt; }
table.tbl-3 th:nth-child(1) { width: 15.5%; }
table.tbl-3 th:nth-child(2) { width: 18.0%; }
table.tbl-3 th:nth-child(3) { width: 17.5%; }
table.tbl-3 th:nth-child(4) { width: 16.5%; }
table.tbl-3 th:nth-child(5) { width: 16.5%; }
table.tbl-3 th:nth-child(6) { width: 16.0%; }

/* Table 4: Disjoint H2H & DDI 8 cols */
table.tbl-4 { font-size: 5.75pt; }
table.tbl-4 th:nth-child(1) { width: 19.5%; }
table.tbl-4 th:nth-child(2) { width: 9.5%; }
table.tbl-4 th:nth-child(3) { width: 12.5%; }
table.tbl-4 th:nth-child(4) { width: 11.0%; }
table.tbl-4 th:nth-child(5) { width: 11.0%; }
table.tbl-4 th:nth-child(6) { width: 12.5%; }
table.tbl-4 th:nth-child(7) { width: 12.0%; }
table.tbl-4 th:nth-child(8) { width: 12.0%; }

/* Table 5: PDB 10 cols */
table.tbl-5 { font-size: 5.60pt; }
table.tbl-5 th, table.tbl-5 td { padding: 1.7pt 1.5pt; }
table.tbl-5 th:nth-child(1) { width: 8.4%; }
table.tbl-5 th:nth-child(2) { width: 16.6%; }
table.tbl-5 th:nth-child(3) { width: 4.5%; text-align: center; }
table.tbl-5 td:nth-child(3) { text-align: center; }
table.tbl-5 th:nth-child(4) { width: 9.0%; }
table.tbl-5 th:nth-child(5) { width: 7.5%; }
table.tbl-5 th:nth-child(6) { width: 7.5%; }
table.tbl-5 th:nth-child(7) { width: 10.5%; }
table.tbl-5 th:nth-child(8) { width: 9.5%; }
table.tbl-5 th:nth-child(9) { width: 10.5%; }
table.tbl-5 th:nth-child(10) { width: 16.0%; }

/* Table 6: RDKit 11 cols — every code cell & InChIKey >= 5.5 pt unwrapped! */
table.tbl-6 { font-size: 5.58pt; }
table.tbl-6 th, table.tbl-6 td { padding: 1.65pt 1.30pt; }
table.tbl-6 td code { font-size: 5.55pt; padding: 0.1pt 0.6pt; }
table.tbl-6 th:nth-child(1) { width: 11.0%; }
table.tbl-6 th:nth-child(2) { width: 18.2%; }
table.tbl-6 th:nth-child(3) { width: 5.3%; }
table.tbl-6 th:nth-child(4) { width: 4.2%; }
table.tbl-6 th:nth-child(5) { width: 5.2%; }
table.tbl-6 th:nth-child(6) { width: 5.4%; }
table.tbl-6 th:nth-child(7) { width: 3.9%; text-align: center; }
table.tbl-6 td:nth-child(7) { text-align: center; }
table.tbl-6 th:nth-child(8) { width: 8.5%; }
table.tbl-6 th:nth-child(9) { width: 9.2%; }
table.tbl-6 th:nth-child(10) { width: 4.9%; }
table.tbl-6 th:nth-child(11) { width: 24.2%; }
table.tbl-6 td:nth-child(11) code { white-space: nowrap; font-size: 5.50pt; letter-spacing: -0.14pt; }

figure.pub-fig {
  margin: 4.0pt 0 5.5pt 0;
  padding: 3.2pt 4.2pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { width: 100%; max-width: 100%; height: auto; display: block; margin: 0 auto 2.8pt auto; }
figure.pub-fig figcaption { font-size: 6.65pt; line-height: 1.22; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>FGFR3 Translational Pharmacology Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--disable-background-networking", "--disable-component-update",
        "--disable-default-apps", "--disable-sync", "--no-first-run",
        "--disable-extensions", "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)

    import pymupdf
    doc = pymupdf.open(PDF_PATH)
    # Mandatory link hygiene verification: assert ZERO file:// or local home URIs exist anywhere in PDF!
    bad_prefixes = ("file://", "/" + "Users/", "/" + "home/", "/.cache/")
    bad_links: list[str] = []
    total_links = 0
    for pno in range(len(doc)):
        for lnk in doc[pno].get_links():
            uri = lnk.get("uri", "")
            if uri:
                total_links += 1
                if any(bp in uri for bp in bad_prefixes):
                    bad_links.append(f"p.{pno+1}: {uri}")
    if bad_links:
        doc.close()
        raise RuntimeError(f"PDF link hygiene FAILED ({len(bad_links)} local URIs): {bad_links[:5]}")

    doc.set_metadata(
        {
            "title": PAPER_TITLE,
            "author": "Jacob M. Bailey (ORCID: 0009-0000-6433-5772)",
            "subject": "Translational Pharmacology of Oncogenic FGFR3 (ENSG00000068078)",
            "keywords": "FGFR3, erdafitinib, dabogratinib, TYRA-300, vepugratinib, LOXO-435, DepMap, GEO RNA-seq, FDA FAERS, PROTAC, V555M",
        }
    )
    n_pages = len(doc)
    tmp_out = PDF_PATH.with_suffix(".tmp.pdf")
    doc.save(tmp_out, deflate=True, garbage=3)
    doc.close()
    tmp_out.replace(PDF_PATH)
    print(f"Compiled {PDF_PATH.name} ({n_pages} pages, {PDF_PATH.stat().st_size:,} bytes; {total_links} HTTPS links, 0 local URIs)")


if __name__ == "__main__":
    main()
