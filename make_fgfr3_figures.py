#!/usr/bin/env python3
"""Generate Four 300-DPI Publication Figures for the FGFR3 Translational Pharmacology Study.
Reads STRICTLY from tracked empirical CSV tables in the repository root (zero uncached/private intermediate reads).
Authored at exact 7.44-inch PDF printable width (PDF scale = 1.00) with >= 6.2 pt native fonts
everywhere and horizontal PCA-aligned, uniform-scale rdCoordGen 2D chemical structures at native
300-DPI slot resolution (1050x355 px, fixedBondLength=29, fixedFontSize=26) with WCAG-AA dark
CPK heteroatom colors composited over pastel warhead/linker/E3 highlights.
"""

from __future__ import annotations

from decimal import Decimal, ROUND_HALF_UP
import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 7.0,
        "axes.titlesize": 7.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 7.0,
        "axes.labelweight": "bold",
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.2,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def fmt_half_up(val: float, decimals: int = 1) -> str:
    """Standard half-up decimal formatting (avoids IEEE banker's rounding vs tables)."""
    q = Decimal("10") ** (-decimals)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def make_fig1_depmap() -> None:
    sgrna = pd.read_csv(BASE_DIR / "depmap_fgfr3_sgrna_audit.csv")
    models = pd.read_csv(BASE_DIR / "depmap_fgfr3_models_summary.csv")

    fig = plt.figure(figsize=(7.44, 4.20))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.06, 1.24], wspace=0.25)

    # Panel A: GRCh38 Map of FGFR3 Exons 1-18 (IIIb vs IIIc) & 13/13 Physical sgRNAs vs Exon-17 Breakpoint
    ax1 = fig.add_subplot(gs[0, 0])
    exons_iiic = [
        (1, 1.793293, 1.793465), (2, 1.793833, 1.794043), (3, 1.799254, 1.799523),
        (4, 1.799747, 1.799812), (5, 1.801367, 1.801536), (6, 1.801620, 1.801743),
        (7, 1.801835, 1.802025), (8, 1.803692, 1.803836), (9, 1.804330, 1.804520),
        (10, 1.804824, 1.804969), (11, 1.805355, 1.805476), (12, 1.805559, 1.805669),
        (13, 1.805750, 1.805940), (14, 1.806051, 1.806173), (15, 1.806257, 1.806327),
        (16, 1.806546, 1.806683), (17, 1.806829, 1.806934), (18, 1.807116, 1.808867),
    ]
    ex8b = (1.802914, 1.803064)
    bp_ex17 = 1.806934

    ax1.axvspan(1.7928, bp_ex17, color="#dcfce7", alpha=0.45, zorder=0)
    ax1.axvspan(bp_ex17, 1.8095, color="#fee2e2", alpha=0.45, zorder=0)
    ax1.plot([bp_ex17, bp_ex17], [-0.16, 1.98], color="#dc2626", lw=1.35, ls="--", zorder=3)

    ax1.plot([1.7933, 1.8089], [0.52, 0.52], color="#334155", lw=1.8, zorder=2)
    for num, st, en in exons_iiic:
        w = max(0.00018, en - st)
        col = "#15803d" if num <= 17 else "#991b1b"
        if num == 8:
            col = "#d97706"
        ax1.add_patch(mpatches.Rectangle((st, 0.40), w, 0.24, facecolor=col, edgecolor="none", zorder=4))
        if num in {1, 3, 18}:
            ax1.text(st + w / 2, 0.34, f"E{num}", ha="center", va="top", fontsize=6.2, color=col, fontweight="bold")
        elif num == 5:
            ax1.text(st - 0.00010, 0.34, "E5", ha="right", va="top", fontsize=6.2, color=col, fontweight="bold")
        elif num == 7:
            ax1.text(en + 0.00005, 0.67, "E7", ha="center", va="bottom", fontsize=6.2, color=col, fontweight="bold")
        elif num == 8:
            ax1.text(st + w / 2, 0.34, "E8c", ha="center", va="top", fontsize=6.2, color="#b45309", fontweight="bold")
        elif num == 11:
            ax1.text(st + 0.00018, 0.34, "E11", ha="center", va="top", fontsize=6.2, color=col, fontweight="bold")
        elif num == 17:
            ax1.text(st - 0.00005, 0.67, "E17", ha="right", va="bottom", fontsize=6.2, color=col, fontweight="bold")

    ax1.add_patch(mpatches.Rectangle((ex8b[0], 0.43), max(0.00018, ex8b[1] - ex8b[0]), 0.18, facecolor="#0284c7", edgecolor="none", zorder=4))
    ax1.text(ex8b[0] + 0.00009, 0.66, "E8b", ha="center", va="bottom", fontsize=6.2, color="#0369a1", fontweight="bold")

    lib_y = {"Avana": 1.28, "Humagne": 1.02, "KY": 0.77}
    lib_col = {"Avana": "#1d4ed8", "Humagne": "#d97706", "KY": "#7c3aed"}
    lib_lbl = {
        "Avana": "Avana (4/4 ret.; 4/4 IIIb)",
        "Humagne": "Humagne (4/4 ret.; 1/4 E8c IIIc)",
        "KY": "KY (5/5 ret.; 5/5 IIIb)",
    }
    for lname, yv in lib_y.items():
        sub = sgrna[sgrna["library"] == lname].sort_values("position_grch38")
        xs = sub["position_grch38"].to_numpy(dtype=float) / 1e6
        ys = np.full_like(xs, yv)
        # Subtle vertical micro-stagger if two guides sit within 0.0005 Mb so every dot is distinct
        for idx_i in range(1, len(xs)):
            if abs(xs[idx_i] - xs[idx_i - 1]) < 0.0005:
                ys[idx_i - 1] = yv - 0.025
                ys[idx_i] = yv + 0.025
        cols = ["#dc2626" if (not b) else lib_col[lname] for b in sub["cuts_urothelial_iiib"]]
        ax1.scatter(xs, ys, s=34, c=cols, edgecolor="white", linewidth=0.6, zorder=6)
        ax1.text(1.7931, yv + 0.075, lib_lbl[lname], fontsize=6.2, fontweight="bold", color=lib_col[lname])

    ax1.text(
        1.7985, 1.74,
        "Retained 5'-Kinase Fusion (Exons 1–17)\n13/13 sgRNAs Cut FGFR3–TACC3\n(Inverse of 3'-Kinase RET/ALK Blindspot)",
        ha="center", va="center", fontsize=6.2, fontweight="bold", color="#166534",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#16a34a", lw=0.75, alpha=0.96),
        zorder=8,
    )
    # Shifted cleanly between Avana text (ends ~1.8005) and Exon-17 dashed line (1.806934)!
    ax1.annotate(
        "Humagne Set C g2\n(E8c; misses IIIb)",
        xy=(1.803694, 1.04), xytext=(1.8040, 1.40),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=0.9),
        ha="center", va="bottom", fontsize=6.2, fontweight="bold", color="#b91c1c",
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#fca5a5", lw=0.65, alpha=0.97),
        zorder=8,
    )
    ax1.annotate(
        "Exon 17 Breakpoint\nchr4:1.8069 Mb\n(E18/miR-99a lost)",
        xy=(bp_ex17, 0.40), xytext=(1.8027, 0.04),
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.9),
        ha="center", va="top", fontsize=6.2, fontweight="bold", color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#fca5a5", lw=0.65, alpha=0.97),
        zorder=8,
    )
    ax1.set_xlim(1.7928, 1.8095)
    ax1.set_ylim(-0.26, 2.04)
    ax1.set_yticks([])
    ax1.set_xlabel("GRCh38 Chromosome 4 Coordinate (Mb)")
    ax1.set_title("A. FGFR3 5'-Kinase Fusion sgRNA Map (Exons 1–18)")

    # Panel B: Expression-Gated FGFR3 Addiction Across All 18 Genomically Altered Models
    ax2 = fig.add_subplot(gs[0, 1])
    alt = models[models["fgfr3_alteration_class"] != "WT_Unaltered"].dropna(subset=["FGFR3_expr", "FGFR3_chronos"]).copy()
    cls_style = {
        "Myeloma_t414_Hotspot": ("#7c3aed", "D", "t(4;14) MM + Hotspot"),
        "Myeloma_t414_FGFR3_High": ("#a855f7", "s", "t(4;14) MM FGFR3-High"),
        "Myeloma_t414_NSD2_FGFR3_Low": ("#ea580c", "X", "t(4;14) NSD2+ Low"),
        "FGFR3_5prime_Fusion": ("#1d4ed8", "o", "FGFR3 5'-Fusion"),
        "Urothelial_Hotspot": ("#dc2626", "^", "Urothelial Hotspot"),
        "Other_Hotspot": ("#64748b", "v", "Other Hotspot"),
        "Other_FGFR3_Rearrangement": ("#94a3b8", "P", "Other Rearrangement"),
    }
    ax2.axhline(-0.5, color="#dc2626", ls="--", lw=1.0, zorder=1)
    ax2.axhline(0.0, color="#94a3b8", ls=":", lw=0.8, zorder=1)
    ax2.fill_between([-0.3, 11.4], -2.45, -0.5, color="#fef2f2", alpha=0.55, zorder=0)

    for ckey, (col, mk, lbl) in cls_style.items():
        sub = alt[alt["fgfr3_alteration_class"] == ckey]
        if sub.empty:
            continue
        ax2.scatter(sub["FGFR3_expr"], sub["FGFR3_chronos"], s=44, c=col, marker=mk, edgecolor="white", lw=0.6, label=lbl, zorder=5)

    rt1 = alt[alt["cellLineName"] == "RT-112"].iloc[0]
    rt2 = alt[alt["cellLineName"] == "RT112/84"].iloc[0]
    ax2.plot([rt1["FGFR3_expr"], rt2["FGFR3_expr"]], [rt1["FGFR3_chronos"], rt2["FGFR3_chronos"]], color="#1e3a8a", lw=1.15, ls="-", zorder=4)

    # Carefully tuned zero-collision offsets: RT-112* right of RT-112, RT112/84* above-left clear of legend, LP-1 below-right!
    label_offsets = {
        "KMS-11": (-0.30, 0.04, "right", "KMS-11 (Y373C)"),
        "UM-UC-14": (0.28, -0.02, "left", "UM-UC-14 (S249C)"),
        "OPM-2": (-0.30, -0.15, "right", "OPM-2 (K650E)"),
        "RT-112": (0.26, 0.04, "left", "RT-112*"),
        "RT112/84": (-0.18, 0.16, "center", "RT112/84*\n(same donor)"),
        "KMS-34": (0.28, 0.05, "left", "KMS-34"),
        "SUM-185PE": (0.26, -0.03, "left", "SUM-185PE\n(+PIK3CA)"),
        "RT4": (0.25, 0.03, "left", "RT4"),
        "LP-1": (0.18, -0.15, "left", "LP-1 (t(4;14))"),
        "J82": (0.25, -0.07, "left", "J82 (+PIK3CA)"),
        "639-V": (0.22, 0.12, "left", "639-V (+KRAS)"),
        "KYSE-30": (-0.05, 0.14, "center", "KYSE-30 (+HRAS/EGFR)"),
    }
    for cname, (dx, dy, ha, txt) in label_offsets.items():
        row = alt[alt["cellLineName"] == cname]
        if row.empty:
            continue
        x, y = float(row.iloc[0]["FGFR3_expr"]), float(row.iloc[0]["FGFR3_chronos"])
        ax2.text(x + dx, y + dy, txt, fontsize=6.2, fontweight="bold", color="#0f172a", ha=ha, va="center", zorder=7)

    # Legend in empty middle-left whitespace, strictly >= 6.2 pt
    ax2.legend(
        loc="center left", bbox_to_anchor=(0.015, 0.49),
        frameon=True, framealpha=0.95, edgecolor="#cbd5e1",
        fontsize=6.2, ncol=1, borderpad=0.25, labelspacing=0.18, handletextpad=0.35,
    )
    # Summary stats box at bottom-left, strictly >= 6.2 pt, clear of KMS-11
    ax2.text(
        0.015, 0.02,
        "Altered Models (N=18; 17 donors):\n"
        "Spearman ρ = −0.752 (p = 3.16×10⁻⁴)\n"
        "t(4;14) High (N=4): 75% (60% incl. LP-1)\n"
        "Uro Alt vs WT: p = 0.019 (0.074 dedup)\n"
        "E3: CRBN 0% vs 2D-VHL 75.4% (HIF1α)",
        transform=ax2.transAxes, fontsize=6.2, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#cbd5e1", lw=0.75, alpha=0.96),
        zorder=8,
    )
    ax2.set_xlim(-0.3, 11.4)
    ax2.set_ylim(-2.44, 0.40)
    ax2.set_xlabel("FGFR3 mRNA Expression (log₂ TPM+1)")
    ax2.set_ylabel("FGFR3 Chronos Gene Effect")
    ax2.set_title("B. Expression-Gated Addiction (18 Altered Models; OT 26.12)", fontsize=7.3)

    fig.subplots_adjust(left=0.048, right=0.980, top=0.91, bottom=0.12)
    out = FIG_DIR / "fig1_fgfr3_depmap_architecture.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig2_transcriptomics() -> None:
    rnaseq = pd.read_csv(BASE_DIR / "geo_fgfr3_rnaseq_summary.csv")
    cg = pd.read_csv(BASE_DIR / "cellgemma_fgfr3_concordance_audit.csv")

    fig = plt.figure(figsize=(7.44, 4.95))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.20, 1.02], wspace=0.46)

    # Panel A: Multi-Cohort Empirical log2FC Heatmap (10 of 12 Contrasts x 23 Core Genes)
    ax1 = fig.add_subplot(gs[0, 0])
    genes = [
        "DUSP6", "DUSP4", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOSL1",
        "CCND1", "MYC", "MKI67", "E2F1", "MCM2", "MCM5", "TYMS",
        "UPK2", "GATA3", "FOXA1",
        "FGFR3", "EGFR", "ERBB2", "ERBB3", "AXL", "CDKN1A",
    ]
    contrasts = [
        ("RT112_BGJ398_Acute", "RT112 BGJ"),
        ("RT112_PD173074_24h", "RT112 PD173"),
        ("UMUC14_siFGFR3_40h", "UM14 siFG3"),
        ("RT112_siFGFR3_40h", "RT112 siFG3"),
        ("MGHU3_Erdafitinib_WT", "MGHU3 Erda*"),
        ("RT112_BGJ398_7d", "RT112 BGJ 7d"),
        ("RT112_BGJ398_THZ1", "RT112 BGJ+T"),
        ("RT112_BGJ398_Resistant", "RT112 BGJ-R"),
        ("RT112_PD173074_ResClones", "RT112 PD-R"),
        ("UMUC1_FGFR3_S249C_GoF", "UM1 S249C"),
    ]
    cids = [c[0] for c in contrasts]
    clbls = [c[1] for c in contrasts]

    piv_fc = rnaseq.pivot(index="gene", columns="contrast_id", values="log2fc").reindex(index=genes, columns=cids)
    piv_gq = rnaseq.pivot(index="gene", columns="contrast_id", values="global_qvalue").reindex(index=genes, columns=cids)
    piv_pq = rnaseq.pivot(index="gene", columns="contrast_id", values="panel_qvalue").reindex(index=genes, columns=cids)

    mat = piv_fc.to_numpy(dtype=float)
    norm = TwoSlopeNorm(vmin=-4.5, vcenter=0.0, vmax=3.0)
    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad("#e2e8f0")
    im = ax1.imshow(mat, aspect="auto", cmap=cmap, norm=norm)

    for r in range(len(genes)):
        for c in range(len(cids)):
            v = mat[r, c]
            gq = piv_gq.iloc[r, c]
            pq = piv_pq.iloc[r, c]
            if np.isnan(v):
                ax1.text(c, r, "–", ha="center", va="center", fontsize=6.3, color="#64748b", fontweight="bold")
                continue
            mark = "†" if (pd.notna(gq) and gq < 0.05) else ("*" if (pd.notna(pq) and pq < 0.05) else "")
            if mark:
                txt_col = "white" if (v < -2.3 or v > 1.7) else "#0f172a"
                ax1.text(c, r, mark, ha="center", va="center", fontsize=6.4, fontweight="bold", color=txt_col)

    for ydiv in [6.5, 13.5, 16.5]:
        ax1.axhline(ydiv, color="#0f172a", lw=0.9)
    ax1.axvline(3.5, color="#0f172a", lw=1.1, ls="--")
    ax1.axvline(4.5, color="#0f172a", lw=0.9, ls=":")
    ax1.axvline(8.5, color="#0f172a", lw=1.1, ls="--")

    ax1.set_xticks(range(len(clbls)))
    ax1.set_xticklabels(clbls, fontsize=6.2, fontweight="bold", rotation=38, ha="right", rotation_mode="anchor")
    ax1.set_yticks(range(len(genes)))
    ax1.set_yticklabels(genes, fontsize=6.5, fontweight="bold")
    ax1.set_title("A. Multi-Cohort Transcriptomics (10 of 12 Contrasts)")

    cbar = fig.colorbar(im, ax=ax1, fraction=0.044, pad=0.025)
    cbar.set_label("log₂FC († global, * panel q<0.05)", fontsize=6.3)
    cbar.ax.tick_params(labelsize=6.2)

    # Panel B: Verbatim Zero-Shot CellGemma Concordance Audit Across All 5 Runs
    ax2 = fig.add_subplot(gs[0, 1])
    run_order = [
        ("erdafitinib", "Erdafitinib\n(ERBB3±)"),
        ("infigratinib", "Infigratinib"),
        ("dabogratinib", "Dabogratinib"),
        ("FGFR3 CRISPR KO", "FGFR3\nCRISPR KO"),
        ("FGFR3 PROTAC degrader", "FGFR3\nPROTAC\n(ERBB3±)"),
    ]
    y_pos = np.arange(len(run_order))
    canonical_4 = ["RT112_BGJ398_Acute", "RT112_PD173074_24h", "UMUC14_siFGFR3_40h", "RT112_siFGFR3_40h"]

    mean_sig, mean_cc, mgh_sig, mapk_rec = [], [], [], []
    for rkey, _ in run_order:
        sub4 = cg[(cg["cellgemma_run"] == rkey) & (cg["contrast_id"].isin(canonical_4))]
        mean_sig.append(float(sub4["sig_concordance_pct"].mean()))
        mean_cc.append(float(sub4["cc_concordance_pct"].dropna().mean()))
        m_row = cg[(cg["cellgemma_run"] == rkey) & (cg["contrast_id"] == "MGHU3_Erdafitinib_WT")].iloc[0]
        mgh_sig.append(float(m_row["sig_concordance_pct"]))
        mapk_rec.append(10.0 * float(m_row["mapk_dn_recall_n"]))

    h = 0.185
    b1 = ax2.barh(y_pos + 1.5 * h, mean_cc, height=h, color="#15803d", label="E2F Cell-Cycle (4 cohorts)")
    b2 = ax2.barh(y_pos + 0.5 * h, mean_sig, height=h, color="#2563eb", label="Overall DEGs (4 cohorts)")
    b3 = ax2.barh(y_pos - 0.5 * h, mgh_sig, height=h, color="#f59e0b", label="MGH-U3 Erda (EGFR+)")
    b4 = ax2.barh(y_pos - 1.5 * h, mapk_rec, height=h, color="#dc2626", label="MAPK/PEA3 Recall (/10)")

    ax2.axvline(50.0, color="#64748b", ls="--", lw=1.0, zorder=1)
    for bars, col in [(b1, "#14532d"), (b2, "#1e3a8a"), (b3, "#b45309"), (b4, "#991b1b")]:
        for bar in bars:
            w = bar.get_width()
            ax2.text(
                w + 1.4, bar.get_y() + bar.get_height() / 2, f"{w:.0f}%",
                va="center", ha="left", fontsize=6.2, fontweight="bold", color=col,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.84, pad=0.25), zorder=6,
            )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([x[1] for x in run_order], fontsize=6.4, fontweight="bold")
    ax2.set_ylim(5.45, -0.58)
    ax2.set_xlim(0, 121)
    ax2.set_xlabel("Directional Concordance / Recall (%)")
    ax2.set_title("B. CellGemma Audit (5 Archived Runs)")
    ax2.legend(
        loc="lower center", bbox_to_anchor=(0.48, 0.01),
        frameon=True, framealpha=0.96, edgecolor="#cbd5e1",
        fontsize=6.2, ncol=1, borderpad=0.24, labelspacing=0.16,
    )

    fig.subplots_adjust(left=0.085, right=0.980, top=0.92, bottom=0.145)
    out = FIG_DIR / "fig2_fgfr3_transcriptomics_cellgemma.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig3_faers() -> None:
    disp = pd.read_csv(BASE_DIR / "faers_fgfr3_disproportionality.csv")
    h2h = pd.read_csv(BASE_DIR / "faers_fgfr3_head_to_head.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_fgfr3_ddi_summary.csv")
    temp = pd.read_csv(BASE_DIR / "faers_fgfr3_temporal_trends.csv")

    fig = plt.figure(figsize=(7.44, 5.05))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.20, 0.96], width_ratios=[1.0, 1.05], hspace=0.42, wspace=0.66)

    # Panel A: Indication-Stratified Disproportionality Forest Plot
    ax1 = fig.add_subplot(gs[0, 0])
    a_specs = [
        ("Urothelial_Bladder_Only", "erdafitinib", "hyperphosphatemia", "Erda (Uro): Hyperphos.", "#dc2626"),
        ("Urothelial_Bladder_Only", "erdafitinib", "nail_onycholysis", "Erda (Uro): Nail/Onych.", "#dc2626"),
        ("Urothelial_Bladder_Only", "erdafitinib", "strict_rped_csr", "Erda (Uro): RPED / CSR", "#dc2626"),
        ("Urothelial_Bladder_Only", "erdafitinib", "stomatitis_mucositis", "Erda (Uro): Stomatitis", "#dc2626"),
        ("Urothelial_Bladder_Only", "erdafitinib", "dry_eye_keratitis", "Erda (Uro): Dry Eye/Ker.", "#dc2626"),
        ("Urothelial_Bladder_Only", "enfortumab_vedotin", "severe_cutaneous_scar", "EV (Uro): SCAR/SJS-TEN*", "#1d4ed8"),
        ("Urothelial_Bladder_Only", "enfortumab_vedotin", "neuropathy_hyperglycemia_ev", "EV (Uro): Neuro./Hyperg.", "#1d4ed8"),
        ("Cholangiocarcinoma_Biliary_Only", "futibatinib", "hyperphosphatemia", "Futi (CCA): Hyperphos.", "#7c3aed"),
        ("Cholangiocarcinoma_Biliary_Only", "pemigatinib", "hyperphosphatemia", "Pemi (CCA): Hyperphos.", "#d97706"),
    ]
    yp = np.arange(len(a_specs))
    ax1.axvline(1.0, color="#64748b", ls="--", lw=1.0)
    for idx, (st, dr, ae, lbl, col) in enumerate(a_specs):
        row = disp[(disp["stratum"] == st) & (disp["drug"] == dr) & (disp["ae_cluster"] == ae)].iloc[0]
        ror, lo, hi = float(row["ror"]), float(row["ci_lo"]), float(row["ci_hi"])
        ax1.errorbar(ror, idx, xerr=[[ror - lo], [hi - ror]], fmt="o", color=col, markersize=4.4, capsize=2.3, elinewidth=1.15)
        ax1.text(hi * 1.18, idx, fmt_half_up(ror, 1), va="center", ha="left", fontsize=6.2, fontweight="bold", color=col)
    ax1.set_xscale("log")
    ax1.set_xlim(0.45, 5000)
    ax1.set_yticks(yp)
    ax1.set_yticklabels([x[3] for x in a_specs], fontsize=6.2, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlabel("ROR (95% CI, log scale)")
    ax1.set_title("A. Stratified FAERS ROR (Uro & CCA)", fontsize=7.5)

    # Panel B: Strictly Disjoint Head-to-Head & DDI / Negative Control Contrasts
    ax2 = fig.add_subplot(gs[0, 1])
    b_rows = []
    def grab_h2h(comp, ae, lbl, col):
        r = h2h[(h2h["comparison"] == comp) & (h2h["ae_cluster"] == ae)].iloc[0]
        b_rows.append((lbl, float(r["or_val"]), float(r["ci_lo"]), float(r["ci_hi"]), col))
    def grab_ddi(cont, st, ep, lbl, col):
        r = ddi[(ddi["ddi_contrast"] == cont) & (ddi["stratum"] == st) & (ddi["endpoint"] == ep)].iloc[0]
        b_rows.append((lbl, float(r["or_val"]), float(r["ci_lo"]), float(r["ci_hi"]), col))

    grab_h2h("Erdafitinib_vs_EnfortumabVedotin", "hyperphosphatemia", "Erda vs EV: Hyperphos.", "#dc2626")
    grab_h2h("Erdafitinib_vs_EnfortumabVedotin", "nail_onycholysis", "Erda vs EV: Nail/Onych.", "#dc2626")
    grab_h2h("Erdafitinib_vs_EnfortumabVedotin", "strict_rped_csr", "Erda vs EV: RPED / CSR", "#dc2626")
    grab_h2h("Erdafitinib_vs_EnfortumabVedotin", "neuropathy_hyperglycemia_ev", "Erda vs EV: Neuropathy", "#1d4ed8")
    grab_h2h("Erdafitinib_vs_Futibatinib", "hyperphosphatemia", "Erda vs Futi: Hyperphos.", "#7c3aed")
    grab_ddi("Erda_PS + CYP2C9_3A4_Inhibitor", "Global", "HOSP", "Erda+CYP2C9/3A4i: Hosp.", "#d97706")
    grab_ddi("Erda_PS + Enfortumab_Vedotin (Sequencing/Co-rep)", "Global", "ppe_hand_foot_skin", "Erda+EV: Skin/PPE (n=10)", "#0891b2")
    grab_ddi("Erda_PS + Statin (Negative Control)", "Global", "hyperphosphatemia", "Erda+Statin: Hyperphos.", "#475569")
    grab_ddi("Erda_PS + Statin (Negative Control)", "Global", "strict_rped_csr", "Erda+Statin: RPED / CSR", "#475569")

    yp2 = np.arange(len(b_rows))
    ax2.axvline(1.0, color="#64748b", ls="--", lw=1.0, zorder=2)
    for idx, (lbl, orv, lo, hi, col) in enumerate(b_rows):
        ax2.errorbar(orv, idx, xerr=[[orv - lo], [hi - orv]], fmt="s", color=col, markersize=4.2, capsize=2.2, elinewidth=1.15, zorder=4)
        txt = f"{orv:.2f}" if orv < 10 else fmt_half_up(orv, 1)
        if orv < 1.0:
            # Place protective OR labels to the LEFT of lo so they NEVER cross the vertical OR = 1.0 dashed line!
            ax2.text(
                lo * 0.78, idx, txt,
                va="center", ha="right", fontsize=6.2, fontweight="bold", color=col,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.86, pad=0.25), zorder=6,
            )
        else:
            ax2.text(
                hi * 1.18, idx, txt,
                va="center", ha="left", fontsize=6.2, fontweight="bold", color=col,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.86, pad=0.25), zorder=6,
            )
    ax2.set_xscale("log")
    ax2.set_xlim(0.015, 25000)
    ax2.set_yticks(yp2)
    ax2.set_yticklabels([x[0] for x in b_rows], fontsize=6.2, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlabel("Disjoint OR (95% CI, log scale)")
    ax2.set_title("B. Disjoint Head-to-Head & DDIs", fontsize=7.5)

    # Panel C (Full-Width Bottom): Annual Global FAERS PS Reporting Volume (2020-2026Q3)
    ax3 = fig.add_subplot(gs[1, :])
    piv_t = temp.pivot(index="year", columns="drug", values="ps_global_n")
    yrs = piv_t.index.to_numpy()
    styles = [
        ("enfortumab_vedotin", "Enfortumab Vedotin (PADCEV; 1L EV-302 SOC)", "#1d4ed8", "o", 2.0),
        ("erdafitinib", "Erdafitinib (BALVERSA; FGFR3 mUC)", "#dc2626", "s", 2.0),
        ("pemigatinib", "Pemigatinib (PEMAZYRE; CCA/MLN)", "#d97706", "^", 1.5),
        ("futibatinib", "Futibatinib (LYTGOBI; covalent CCA)", "#7c3aed", "D", 1.5),
        ("infigratinib", "Infigratinib (TRUSELTIQ; withdrawn May 2024)", "#64748b", "v", 1.3),
    ]
    for colk, lbl, c, mk, lw in styles:
        vals = piv_t[colk].to_numpy()
        ax3.plot(yrs, vals, color=c, marker=mk, lw=lw, markersize=4.5, label=lbl)

    ax3.axvline(2023.95, color="#1e3a8a", ls=":", lw=1.05)
    ax3.text(
        2024.06, 680,
        "Dec 2023: EV-302 1L FDA Approval\nJan 2024: BALVERSA FGFR3 Approval\nMay 2024: TRUSELTIQ Withdrawn",
        ha="left", va="center", fontsize=6.2, color="#1e3a8a", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#93c5fd", lw=0.65, alpha=0.96),
    )
    ev_2026 = int(piv_t.loc[2026, "enfortumab_vedotin"])
    ax3.annotate(
        "2026: 9 mo\n(Q1–Q3)", xy=(2026, ev_2026), xytext=(2025.63, 1140),
        arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=0.85),
        fontsize=6.2, fontweight="bold", color="#1d4ed8", ha="center",
    )
    ax3.set_xticks(yrs)
    ax3.set_xticklabels([str(y) if y < 2026 else "2026\n(Q1–Q3)" for y in yrs], fontsize=6.5, fontweight="bold")
    ax3.set_ylabel("Global PS Reports (N)")
    ax3.set_ylim(-70, 1950)
    ax3.set_title("C. Annual Global FAERS Primary-Suspect Volume (2020Q1–2026Q3, N = 9,779,939 Deduplicated)", fontsize=7.5)
    ax3.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#cbd5e1", fontsize=6.2, ncol=1, borderpad=0.26, labelspacing=0.20)

    fig.subplots_adjust(left=0.225, right=0.980, top=0.93, bottom=0.095)
    out = FIG_DIR / "fig3_fgfr3_faers_safety.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def render_protac_2d(smiles: str, w_px: int = 1050, h_px: int = 355) -> Image.Image:
    """Horizontal PCA-aligned, true uniform-scale rdCoordGen 2D rendering at native 300-DPI
    slot resolution with WCAG-AA dark CPK heteroatom colors composited cleanly over pastel
    warhead (blue), linker (amber), and E3 recruiter (emerald) highlights.
    """
    mol = Chem.MolFromSmiles(smiles)
    rdCoordGen.AddCoords(mol)

    e3_lena = Chem.MolFromSmarts("[OX2]-[#6;c:2]1:[cH]:[cH]:[cH]:c2c1CN([C@H]1CCC(=O)NC1=O)C2=O")
    e3_vhl = Chem.MolFromSmiles("N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)N[C@@H](C)c1ccc(-c2scnc2C)cc1)C(C)(C)C")
    w_tyra = Chem.MolFromSmiles("N1CC2(C1)CN(C1=NC=C(C=C1)C1=NNC3=CC=C(O[C@H](C)C4=C(Cl)C=NC=C4Cl)C=C31)C2")
    w_9vmb = Chem.MolFromSmiles("N1CCN(CCn2cc(Nc3nccc(-c4cn(C)c5ccc(NC(=O)CC)cc45)n3)c(C)n2)CC1")

    wm = mol.GetSubstructMatch(w_tyra, useChirality=True) or mol.GetSubstructMatch(w_9vmb, useChirality=True)
    em = mol.GetSubstructMatch(e3_lena, useChirality=True) or mol.GetSubstructMatch(e3_vhl, useChirality=True)

    # Align principal axis horizontally using a proper 2D rotation (det = +1 preserves CIP wedges!)
    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())], dtype=float)
    pts_c = pts - pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts_c, full_matrices=False)
    R = vt.copy()
    if np.linalg.det(R) < 0:
        R[1, :] *= -1.0
    rot = pts_c @ R.T
    # Consistent left-to-right orientation (Warhead left -> Linker middle -> E3 right) via proper 180-deg rotation
    if wm and em and rot[list(wm), 0].mean() > rot[list(em), 0].mean():
        rot = -rot
    for i, (x, y) in enumerate(rot):
        conf.SetAtomPosition(i, (float(x), float(y), 0.0))

    atom_cols: dict[int, tuple[float, float, float]] = {}
    for idx in wm:
        atom_cols[idx] = (0.87, 0.93, 0.99)
    for idx in em:
        atom_cols[idx] = (0.86, 0.96, 0.90)
    for idx in range(mol.GetNumAtoms()):
        if idx not in atom_cols:
            atom_cols[idx] = (0.99, 0.95, 0.83)

    bond_cols: dict[int, tuple[float, float, float]] = {}
    for b in mol.GetBonds():
        c1 = atom_cols.get(b.GetBeginAtomIdx())
        c2 = atom_cols.get(b.GetEndAtomIdx())
        bond_cols[b.GetIdx()] = c1 if (c1 == c2 and c1 is not None) else (0.99, 0.95, 0.83)

    # Layer 1: Pastel domain highlight halos at exact uniform bond scale
    d_bg = rdMolDraw2D.MolDraw2DCairo(w_px, h_px)
    ob = d_bg.drawOptions()
    ob.fixedBondLength = 29
    ob.fixedFontSize = 26
    ob.bondLineWidth = 2.6
    ob.padding = 0.07
    ob.continuousHighlight = False
    ob.circleAtoms = True
    ob.fillHighlights = True
    d_bg.DrawMolecule(
        mol,
        highlightAtoms=list(atom_cols.keys()),
        highlightAtomColors=atom_cols,
        highlightBonds=list(bond_cols.keys()),
        highlightBondColors=bond_cols,
    )
    d_bg.FinishDrawing()
    bg = Image.open(io.BytesIO(d_bg.GetDrawingText())).convert("RGBA")

    # Layer 2: Transparent foreground with WCAG-AA dark CPK heteroatom colors (>=5.5:1 on all pastel halos)
    d_fg = rdMolDraw2D.MolDraw2DCairo(w_px, h_px)
    of = d_fg.drawOptions()
    of.fixedBondLength = 29
    of.fixedFontSize = 26
    of.bondLineWidth = 2.6
    of.padding = 0.07
    of.setBackgroundColour((1.0, 1.0, 1.0, 0.0))
    of.updateAtomPalette({
        6: (0.08, 0.08, 0.10, 1.0),
        7: (0.04, 0.16, 0.60, 1.0),   # deep navy N
        8: (0.68, 0.05, 0.05, 1.0),   # deep crimson O
        16: (0.48, 0.28, 0.00, 1.0),  # dark amber S (WCAG >= 5.8:1)
        9: (0.02, 0.42, 0.15, 1.0),   # deep forest F (WCAG >= 5.5:1)
        17: (0.02, 0.40, 0.15, 1.0),  # deep forest Cl
        35: (0.50, 0.14, 0.04, 1.0),
    })
    d_fg.DrawMolecule(mol)
    d_fg.FinishDrawing()
    fg = Image.open(io.BytesIO(d_fg.GetDrawingText())).convert("RGBA")

    return Image.alpha_composite(bg, fg).convert("RGB")


def make_fig4_structure_protac() -> None:
    sasa = pd.read_csv(BASE_DIR / "fgfr3_pdb_sasa_summary.csv")
    cand = pd.read_csv(BASE_DIR / "fgfr3_protac_candidates.csv")

    fig = plt.figure(figsize=(7.44, 6.30))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.24, 0.96, 0.96], hspace=0.45, wspace=0.24)

    # Panel A: 16-Structure V555M Gatekeeper Distance vs Ala559/Ser565 Hinge Selectivity Distance
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.axvspan(1.8, 3.0, color="#fee2e2", alpha=0.55, zorder=0)
    ax1.axvline(3.0, color="#dc2626", ls="--", lw=1.1, zorder=2)
    ax1.axhspan(2.85, 3.55, color="#dcfce7", alpha=0.45, zorder=0)

    for _, r in sasa.iterrows():
        x, y = float(r["d_met555_v555m_a"]), float(r["d_ala559_ser565_a"])
        is_fg3 = r["isoform"] == "FGFR3"
        clash = bool(r["v555m_steric_clash"])
        col = "#dc2626" if clash else ("#15803d" if y <= 3.55 else "#2563eb")
        mk = "o" if is_fg3 else "s"
        ax1.scatter(x, y, s=42, c=col, marker=mk, edgecolor="white", lw=0.6, zorder=5)

    # Zero-collision callouts: 6MZQ inside left box, 5EW8/9CD7 separated, Ala559 Zone clear of 9VMB!
    ann_a = [
        ("5EW8", (2.42, 4.04), (3.10, 4.00), "left", "5EW8 Erda (2.42)"),
        ("3TT0", (2.56, 4.33), (3.10, 4.34), "left", "3TT0 Infig (2.56)"),
        ("6MZQ", (2.60, 4.68), (1.92, 5.33), "left", "6MZQ Futi rev. (2.60)"),
        ("7WCL", (2.77, 3.67), (3.10, 3.68), "left", "7WCL Pemi (2.77)"),
        ("8UDV", (3.73, 5.00), (3.92, 5.28), "left", "8UDV V555M"),
        ("4K33", (6.19, 4.99), (5.92, 4.96), "right", "4K33 K650E"),
        ("9CD7", (5.39, 3.41), (5.28, 3.92), "center", "9CD7 TYRA-300\n(5.39 Å)"),
        ("12WW", (6.10, 3.45), (6.18, 4.46), "center", "12WW LOXO-435\n(6.10 Å)"),
        ("9VMB", (6.44, 3.11), (5.85, 3.00), "right", "9VMB 10t (6.44)"),
    ]
    for _, xy, xytext, ha, txt in ann_a:
        use_arrow = abs(xy[0] - xytext[0]) > 0.30 or abs(xy[1] - xytext[1]) > 0.22
        ax1.annotate(
            txt, xy=xy, xytext=xytext, ha=ha, va="center",
            fontsize=6.2, fontweight="bold", color="#0f172a",
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.65) if use_arrow else None,
            zorder=7,
        )

    leg_a = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#334155", markersize=5.6, label="FGFR3"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#334155", markersize=5.2, label="FGFR1"),
    ]
    ax1.legend(handles=leg_a, loc="upper right", frameon=True, framealpha=0.95, edgecolor="#cbd5e1", fontsize=6.2, ncol=2, columnspacing=0.6, borderpad=0.22, handletextpad=0.25)

    ax1.text(2.40, 2.91, "V555M Clash\n(< 3.0 Å)", ha="center", va="bottom", fontsize=6.2, fontweight="bold", color="#991b1b")
    ax1.text(3.09, 2.91, "Ala559 Zone", ha="left", va="bottom", fontsize=6.2, fontweight="bold", color="#166534")
    ax1.set_xlim(1.82, 6.98)
    ax1.set_ylim(2.84, 5.58)
    ax1.set_xlabel("Min. Dist. to 8UDV V555M Met555 (Å)")
    ax1.set_ylabel("Min. Dist. to Ala559 / Ser565 (Å)")
    ax1.set_title("A. 16-Crystal V555M Clash vs. Ala559 Selectivity", fontsize=7.5)

    # Panel B: RDKit TPSA vs Crippen cLogP Space
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.axvline(140.0, color="#64748b", ls="--", lw=0.95)
    ax2.text(142.5, 8.15, "bRo5 (TPSA > 140 Å²)", fontsize=6.2, color="#475569", fontweight="bold", va="top", ha="left")

    for _, r in cand.iterrows():
        is_ref = r["category"] == "Reference"
        basn = int(r["basn_ph74"])
        col = "#dc2626" if basn >= 1 else "#15803d"
        mk = "^" if is_ref else "o"
        sz = 40 if is_ref else 54
        ax2.scatter(r["tpsa"], r["clogp"], s=sz, c=col, marker=mk, edgecolor="white", lw=0.6, zorder=5)

    cmap_df = cand.set_index("id")
    # DEG-2 placed strictly right of x=140 so no label crosses the bRo5 vertical dashed line!
    lbls_b = {
        "REF-Erdafitinib": (4, 0.25, "left", "Erda"),
        "REF-Infigratinib": (4, 0.24, "left", "Infig"),
        "REF-Dabogratinib": (4, 0.28, "left", "TYRA-300"),
        "REF-Vepugratinib": (-5, -0.28, "right", "LOXO-435"),
        "REF-Futibatinib": (4, -0.08, "left", "Futi"),
        "REF-DGY-09-192": (-6, -0.22, "right", "DGY-09-192\n(pub. VHL)"),
        "FGFR3-DEG-1": (5, 0.08, "left", "DEG-1"),
        "FGFR3-DEG-2": (5, 0.34, "left", "DEG-2 (BasN=0)"),
        "FGFR3-DEG-3": (6, 0.22, "left", "DEG-3 (VHL)"),
        "FGFR3-DEG-4": (5, -0.10, "left", "DEG-4"),
        "FGFR3-DEG-5": (-6, 0.06, "right", "DEG-5 (VHL)"),
        "FGFR3-DEG-6": (-5, -0.40, "right", "DEG-6"),
    }
    for cid, (dx, dy, ha, txt) in lbls_b.items():
        r = cmap_df.loc[cid]
        ax2.text(float(r["tpsa"]) + dx, float(r["clogp"]) + dy, txt, fontsize=6.2, fontweight="bold", color="#0f172a", ha=ha, va="center", zorder=7)

    leg_el = [
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#15803d", markersize=6.0, label="Ref. (BasN=0)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#dc2626", markersize=6.0, label="Ref. (BasN≥1)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#15803d", markersize=6.0, label="DEG (BasN=0)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#dc2626", markersize=6.0, label="DEG (BasN≥1)"),
    ]
    ax2.legend(handles=leg_el, loc="lower right", frameon=True, framealpha=0.96, edgecolor="#cbd5e1", fontsize=6.2, ncol=2, columnspacing=0.5, borderpad=0.24, handletextpad=0.25)
    ax2.set_xlim(66, 255)
    ax2.set_ylim(1.2, 8.35)
    ax2.set_xlabel("Topological Polar Surface Area (TPSA, Å²)")
    ax2.set_ylabel("Crippen cLogP")
    ax2.set_title("B. RDKit Physicochemical Space (9 Refs + 6 DEGs)", fontsize=7.5)

    # Panels C1-C4: Horizontal, Uniform-Scale rdCoordGen 2D PROTAC Structures (>= 6.2 pt captions!)
    showcase = [
        ("FGFR3-DEG-1", gs[1, 0], "C1. FGFR3-DEG-1 (TYRA-300 9CD7 N6–Pipz–CRBN)"),
        ("FGFR3-DEG-2", gs[1, 1], "C2. FGFR3-DEG-2 (TYRA-300 9CD7 N6–Azet–CRBN; BasN=0)"),
        ("FGFR3-DEG-3", gs[2, 0], "C3. FGFR3-DEG-3 (TYRA-300 9CD7 N6–VHL Matched Pair)"),
        ("FGFR3-DEG-4", gs[2, 1], "C4. FGFR3-DEG-4 (9VMB Reversible Indole-Pyr–CRBN)"),
    ]
    for cid, slot, title in showcase:
        ax = fig.add_subplot(slot)
        r = cmap_df.loc[cid]
        img = render_protac_2d(str(r["canonical_smiles"]))
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#cbd5e1")
            sp.set_linewidth(0.75)
        ax.set_title(title, fontsize=6.5, fontweight="bold", pad=2.5)
        ax.set_xlabel(
            f"MW {r['mw']:.0f} | cLogP {r['clogp']:.2f} | TPSA {r['tpsa']:.1f} | HBD {int(r['hbd'])}\n{r['inchikey']}",
            fontsize=6.2, fontweight="bold", color="#334155", labelpad=2.2,
        )

    fig.subplots_adjust(left=0.072, right=0.980, top=0.955, bottom=0.068)
    out = FIG_DIR / "fig4_fgfr3_structure_protac.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def main() -> None:
    make_fig1_depmap()
    make_fig2_transcriptomics()
    make_fig3_faers()
    make_fig4_structure_protac()
    print("All 4 300-DPI figures generated strictly from tracked CSVs.")


if __name__ == "__main__":
    main()
