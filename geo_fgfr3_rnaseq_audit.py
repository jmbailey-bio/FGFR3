#!/usr/bin/env python3
"""Multi-Cohort Human FGFR3-Altered Urothelial Transcriptomic Re-Analysis
(7 Peer-Reviewed NCBI GEO Series: 4 Bulk RNA-Seq + 3 Orthogonal Expression Arrays,
12 Contrasts across 64 Unique Analyzed Profiles spanning FGFR3-TACC3, FGFR3-Y373C,
and FGFR3-S249C Models) and Verbatim Empirical Concordance Audit of Archived
Zero-Shot CellGemma Perturbation Predictions.
"""

from __future__ import annotations

import gzip
import io
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy.stats import binomtest, ttest_ind
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

GEO_FILES: dict[str, str] = {
    "GSE278672_FPKM.xls.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278672/suppl/GSE278672_FPKM.xls.gz",
    "GSE89127_merge.genes.expcounts.results.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89127/suppl/GSE89127_merge.genes.expcounts.results.txt.gz",
    "GSE92651_RT112_Control_RT112_Resistant_5uM_BGJ_CDT_differential_gene_exp.diff.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92651/suppl/GSE92651_RT112_Control_RT112_Resistant_5uM_BGJ_CDT_differential_gene_exp.diff.gz",
    "GSE157089_raw_counts_FGFR3exp_UTX_UMUC1.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157089/suppl/GSE157089_raw_counts_FGFR3exp_UTX_UMUC1.csv.gz",
    "GSE201395_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE201nnn/GSE201395/matrix/GSE201395_series_matrix.txt.gz",
    "GSE125547_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125547/matrix/GSE125547_series_matrix.txt.gz",
    "GSE84732_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84732/matrix/GSE84732_series_matrix.txt.gz",
    "Homo_sapiens.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "GPL17586_data.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17586&targ=self&form=text&view=data",
}

# Codified reproducible pathway gene sets for mechanistic & CellGemma auditing
MAPK_PEA3_SET: set[str] = {
    "DUSP4", "DUSP5", "DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOSL1", "ERRFI1", "PHLDA1",
}
LUMINAL_UROTHELIAL_SET: set[str] = {
    "UPK1B", "UPK2", "UPK3A", "GATA3", "FOXA1", "PPARG", "KRT20", "SNX31",
}
CELL_CYCLE_E2F_SET: set[str] = {
    "E2F1", "E2F2", "E2F7", "E2F8", "CCND1", "CCNE1", "CCNE2", "CCNA2", "CCNB1", "CCNB2",
    "CDK1", "CDK2", "CDK4", "CDK6", "MKI67", "MYC", "MYBL2", "MCM2", "MCM3", "MCM4",
    "MCM5", "MCM6", "MCM7", "MCM10", "MCMBP", "CDC6", "CDC7", "CDC20", "CDC25A", "CDC25C",
    "CDC45", "GINS1", "GINS2", "GINS3", "GINS4", "TYMS", "DHFR", "RRM1", "RRM2", "PCNA",
    "FEN1", "POLA1", "POLA2", "POLD1", "POLD2", "POLE", "POLE2", "PRIM1", "RFC2", "RFC3",
    "RFC4", "RFC5", "TOP2A", "AURKA", "AURKB", "PLK1", "PLK4", "BUB1", "BUB1B", "MAD2L1",
    "CENPA", "CENPE", "CENPF", "CENPM", "CENPN", "KIF2A", "KIF4A", "KIF11", "KIF14", "KIF15",
    "KIF18B", "KIF20A", "KIF23", "MELK", "FOXM1", "BIRC5", "UBE2C", "UBE2T", "UHRF1", "ASF1B",
    "PKMYT1", "WEE1", "RBL1", "RAD51", "RAD54L", "BRCA1", "BRCA2", "BLM", "FANCA", "FANCC",
    "XRCC2", "XRCC3", "HELLS", "KNTC1", "NCAPD3", "PBK", "TTK", "CDCA8", "DLGAP5", "NUSAP1",
    "PRC1", "TPX2", "H2AX", "CLSPN", "EXO1", "CHEK1", "CHEK2", "TK1", "CTPS1", "PAICS", "ATIC",
    "CAD", "MTHFD1", "PRPS2", "NME1",
}

# Curated 40-gene FGFR3 translational pharmacology, MAPK/PEA3, luminal urothelial, bypass RTK,
# cell-cycle/E2F, p53/ISR, and CellGemma-conflict panel
PANEL_GENES: list[tuple[str, str]] = [
    # Canonical FGFR3/MAPK/PEA3 transcriptional output
    ("DUSP6", "MAPK/ERK phosphatase"),
    ("DUSP4", "MAPK/ERK phosphatase"),
    ("DUSP5", "MAPK/ERK phosphatase"),
    ("SPRY2", "FGFR/MAPK feedback"),
    ("SPRY4", "FGFR/MAPK feedback"),
    ("ETV4", "PEA3 ETS TF"),
    ("ETV5", "PEA3 ETS TF"),
    ("FOSL1", "AP-1 MAPK TF"),
    ("ERRFI1", "ERBB/MAPK feedback"),
    ("PHLDA1", "ERK/AKT feedback"),
    # Cell-cycle / E2F / DNA replication (CellGemma shared arrest attractor)
    ("CCND1", "G1/S cyclin"),
    ("MYC", "Oncogenic TF"),
    ("MKI67", "Proliferation marker"),
    ("E2F1", "E2F cell-cycle TF"),
    ("MCM2", "DNA replication helicase"),
    ("MCM5", "DNA replication helicase"),
    ("MCM6", "DNA replication helicase"),
    ("TYMS", "Nucleotide synthesis"),
    ("CDC45", "Replication initiation"),
    ("GINS1", "Replication helicase"),
    ("AURKA", "Mitotic kinase"),
    ("TOP2A", "Mitotic topoisomerase"),
    # Luminal urothelial differentiation & basal/squamous plasticity
    ("UPK1B", "Uroplakin luminal marker"),
    ("UPK2", "Uroplakin luminal marker"),
    ("GATA3", "Luminal urothelial TF"),
    ("FOXA1", "Luminal pioneer TF"),
    ("PPARG", "Luminal papillary TF"),
    ("TP63", "FGFR3-GRN basal/luminal TF"),
    ("KRT5", "Basal urothelial keratin"),
    ("KRT14", "Basal urothelial keratin"),
    # FGFR3 target & adaptive bypass RTKs / PI3K-AKT / EMT
    ("FGFR3", "Primary RTK target"),
    ("TACC3", "FGFR3-TACC3 fusion partner"),
    ("FGFR1", "FGFR paralog / EMT switch"),
    ("FGFR2", "FGFR paralog"),
    ("EGFR", "Adaptive bypass RTK"),
    ("ERBB2", "Adaptive bypass RTK (HER2)"),
    ("ERBB3", "Adaptive bypass RTK (CellGemma conflict)"),
    ("MET", "Bypass RTK"),
    ("AXL", "EMT bypass RTK"),
    ("PIK3CA", "PI3K catalytic subunit"),
    ("AKT1", "PI3K/AKT survival kinase"),
    ("VIM", "EMT mesenchymal marker"),
    ("CDKN1A", "p21 G1 arrest"),
    ("BCL2L1", "Anti-apoptotic BCL-xL"),
    ("MCL1", "Anti-apoptotic MCL-1"),
]

HGNC_ALIAS_MAP = {"CYR61": "CCN1", "CTGF": "CCN2", "HIST1H2AC": "H2AC6", "H2AFX": "H2AX", "WHSC1": "NSD2"}


def canonicalize_symbol(sym: str) -> str:
    s = str(sym).strip()
    return HGNC_ALIAS_MAP.get(s, s)


def ensure_geo(fname: str) -> Path:
    p = CACHE_DIR / fname
    if p.exists() and p.stat().st_size > 1000:
        return p
    url = GEO_FILES[fname]
    print(f"Downloading {fname} ...")
    r = requests.get(url, timeout=120)
    r.raise_for_status()
    p.write_bytes(r.content)
    return p


def load_entrez_to_symbol() -> dict[str, str]:
    cache_json = CACHE_DIR / "entrez_to_symbol.json"
    if cache_json.exists():
        return json.loads(cache_json.read_text(encoding="utf-8"))
    p = ensure_geo("Homo_sapiens.gene_info.gz")
    mapping: dict[str, str] = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[0] == "9606":
                mapping[parts[1]] = canonicalize_symbol(parts[2])
    cache_json.write_text(json.dumps(mapping), encoding="utf-8")
    return mapping


def load_gpl17586_map() -> dict[str, str]:
    """Build compact cached probe->symbol map for GPL17586 (Affymetrix HTA 2.0)."""
    cache_json = CACHE_DIR / "gpl17586_probe_map.json"
    if cache_json.exists():
        return json.loads(cache_json.read_text(encoding="utf-8"))
    p = ensure_geo("GPL17586_data.txt")
    mapping: dict[str, str] = {}
    in_tbl = False
    id_idx = ga_idx = -1
    with p.open("rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = fh.readline().rstrip("\n").split("\t")
                id_idx = hdr.index("ID")
                ga_idx = hdr.index("gene_assignment")
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(id_idx, ga_idx):
                continue
            pid = parts[id_idx].strip()
            ga = parts[ga_idx].strip()
            if not ga or ga == "---":
                continue
            # Format: "NM_000142 // FGFR3 // fibroblast growth factor receptor 3 // ..."
            first_entry = ga.split("///")[0]
            fields = [x.strip() for x in first_entry.split("//")]
            if len(fields) >= 2 and fields[1] and fields[1] != "---":
                mapping[pid] = canonicalize_symbol(fields[1])
    cache_json.write_text(json.dumps(mapping), encoding="utf-8")
    return mapping


def parse_series_matrix(fname: str) -> tuple[list[str], pd.DataFrame]:
    p = ensure_geo(fname)
    titles: list[str] = []
    gsms: list[str] = []
    buf = io.StringIO()
    in_tbl = False
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                buf.write(line)
    buf.seek(0)
    df = pd.read_csv(buf, sep="\t", index_col=0)
    df.index = df.index.astype(str).str.strip('"')
    df.columns = [c.strip('"') for c in df.columns]
    # Rename columns to titles (unique)
    assert len(titles) == len(df.columns), f"Title mismatch in {fname}: {len(titles)} vs {len(df.columns)}"
    df.columns = titles
    return titles, df


def welch_de_matrix(
    df: pd.DataFrame,
    ctrl_cols: list[str],
    trt_cols: list[str],
    mode: str = "fpkm",  # "raw_counts", "fpkm", "log2_array"
) -> pd.DataFrame:
    """Genome-wide differential expression via two-sided Welch t-test + global BH-FDR.
    For raw counts: normalizes full library to CPM BEFORE any gene filtering/subsetting!
    """
    mat = df[ctrl_cols + trt_cols].apply(pd.to_numeric, errors="coerce").dropna()
    if mode == "raw_counts":
        lib = mat.sum(axis=0).replace(0, np.nan)
        mat = mat.div(lib, axis=1) * 1e6
        c_lin = mat[ctrl_cols].mean(axis=1)
        t_lin = mat[trt_cols].mean(axis=1)
        keep = (c_lin >= 1.0) | (t_lin >= 1.0)
        mat = mat.loc[keep]
        lmat = np.log2(mat + 1.0)
    elif mode == "fpkm":
        c_lin = mat[ctrl_cols].mean(axis=1)
        t_lin = mat[trt_cols].mean(axis=1)
        keep = (c_lin >= 0.5) | (t_lin >= 0.5)
        mat = mat.loc[keep]
        lmat = np.log2(mat + 1.0)
    elif mode == "log2_array":
        lmat = mat
    else:
        raise ValueError(f"Unknown mode {mode}")

    X = lmat[ctrl_cols].to_numpy(dtype=float)
    Y = lmat[trt_cols].to_numpy(dtype=float)
    mean_c = X.mean(axis=1)
    mean_t = Y.mean(axis=1)
    log2fc = mean_t - mean_c
    _, pvals = ttest_ind(Y, X, axis=1, equal_var=False)
    pvals = np.where(np.isfinite(pvals), pvals, 1.0)
    _, qvals, _, _ = multipletests(pvals, method="fdr_bh")
    out = pd.DataFrame(
        {
            "gene": lmat.index.astype(str),
            "ctrl_log2_mean": mean_c,
            "trt_log2_mean": mean_t,
            "log2fc": log2fc,
            "pvalue": pvals,
            "qvalue": qvals,
        }
    )
    return out


def collapse_by_gene(df: pd.DataFrame, gene_col: str, sample_cols: list[str], agg: str = "max_mean") -> pd.DataFrame:
    tmp = df[[gene_col] + sample_cols].copy()
    tmp[gene_col] = tmp[gene_col].astype(str).map(canonicalize_symbol)
    tmp = tmp[(tmp[gene_col] != "") & (tmp[gene_col] != "nan") & (tmp[gene_col] != "None")]
    for c in sample_cols:
        tmp[c] = pd.to_numeric(tmp[c], errors="coerce")
    tmp = tmp.dropna(subset=sample_cols)
    if agg == "sum":
        return tmp.groupby(gene_col, as_index=True)[sample_cols].sum()
    tmp["_mean"] = tmp[sample_cols].mean(axis=1)
    tmp = tmp.sort_values("_mean", ascending=False).drop_duplicates(subset=[gene_col], keep="first")
    return tmp.set_index(gene_col)[sample_cols]


def audit_cellgemma(
    cg_data: dict[str, Any],
    de_tables: dict[str, pd.DataFrame],
    cohort_meta: list[dict[str, Any]],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Audit all 5 verbatim archived CellGemma runs against every empirical contrast."""
    rows = []
    run_forensics: dict[str, Any] = {}

    for run_name, run_obj in cg_data["runs"].items():
        toks = run_obj["raw_output"].split()
        # Parse verbatim tokens cleanly to detect exact rank of every duplicate & conflict
        first_seen: dict[str, tuple[int, int]] = {}
        conflicts: list[dict[str, Any]] = []
        dupes: list[dict[str, Any]] = []
        parsed_last: dict[str, int] = {}
        for idx, tok in enumerate(toks, 1):
            sign = 1 if tok.startswith("+") else -1
            g = canonicalize_symbol(tok[1:])
            if g in first_seen:
                dupes.append({"gene": g, "first_rank": first_seen[g][0], "first_sign": first_seen[g][1], "second_rank": idx, "second_sign": sign})
                if first_seen[g][1] != sign:
                    conflicts.append({"gene": g, "first_rank": first_seen[g][0], "first_sign": first_seen[g][1], "second_rank": idx, "second_sign": sign})
            else:
                first_seen[g] = (idx, sign)
            parsed_last[g] = sign

        conflict_genes = {c["gene"] for c in conflicts}
        # Strict conflict-excluded direction map
        parsed_clean = {g: s for g, s in parsed_last.items() if g not in conflict_genes}

        # Pathway breakdown inside this CellGemma run
        mapk_dn = sorted(g for g in MAPK_PEA3_SET if parsed_clean.get(g) == -1)
        mapk_up = sorted(g for g in MAPK_PEA3_SET if parsed_clean.get(g) == 1)
        lum_dn = sorted(g for g in LUMINAL_UROTHELIAL_SET if parsed_clean.get(g) == -1)
        lum_up = sorted(g for g in LUMINAL_UROTHELIAL_SET if parsed_clean.get(g) == 1)
        cc_dn = sorted(g for g in CELL_CYCLE_E2F_SET if parsed_clean.get(g) == -1)
        cc_up = sorted(g for g in CELL_CYCLE_E2F_SET if parsed_clean.get(g) == 1)
        total_dn = sum(1 for s in parsed_clean.values() if s == -1)
        total_up = sum(1 for s in parsed_clean.values() if s == 1)

        run_forensics[run_name] = {
            "n_raw_tokens": len(toks),
            "n_unique_genes": len(parsed_last),
            "n_conflict_excluded": len(parsed_clean),
            "conflicts": conflicts,
            "n_duplicates": len(dupes),
            "mapk_dn_n": len(mapk_dn),
            "mapk_dn_genes": mapk_dn,
            "mapk_up_genes": mapk_up,
            "luminal_dn_genes": lum_dn,
            "luminal_up_genes": lum_up,
            "cell_cycle_dn_n": len(cc_dn),
            "cell_cycle_dn_pct_of_dn": round(100.0 * len(cc_dn) / max(1, total_dn), 2),
            "cell_cycle_up_n": len(cc_up),
            "total_up": total_up,
            "total_dn": total_dn,
            "erbb3_parsed_last": parsed_last.get("ERBB3"),
        }

        for cm in cohort_meta:
            cid = cm["contrast_id"]
            de = de_tables[cid].set_index("gene")
            # Overlap on significant genome-wide DEGs (q < 0.05 & |log2FC| >= 0.25); also track nominal p < 0.05
            sig_df = de[(de["qvalue"] < 0.05) & (de["log2fc"].abs() >= 0.25)]
            nom_df = de[(de["pvalue"] < 0.05) & (de["log2fc"].abs() >= 0.25)]

            def eval_overlap(sub_df: pd.DataFrame, pred_map: dict[str, int]) -> tuple[int, int, float, float]:
                common = [g for g in pred_map if g in sub_df.index]
                if not common:
                    return 0, 0, np.nan, np.nan
                emp_signs = np.sign(sub_df.loc[common, "log2fc"].to_numpy(dtype=float))
                pred_signs = np.array([pred_map[g] for g in common], dtype=float)
                n_match = int(np.sum(emp_signs == pred_signs))
                n_tot = len(common)
                pct = round(100.0 * n_match / n_tot, 2)
                pval = float(binomtest(n_match, n_tot, 0.5, alternative="two-sided").pvalue)
                return n_match, n_tot, pct, pval

            m_sig, n_sig, pct_sig, p_sig = eval_overlap(sig_df, parsed_clean)
            m_nom, n_nom, pct_nom, p_nom = eval_overlap(nom_df, parsed_clean)

            # Stratify concordance on cell-cycle vs non-cell-cycle DEGs (use sig if n_sig >= 20 else nom)
            use_df = sig_df if n_sig >= 20 else nom_df
            cc_map = {g: s for g, s in parsed_clean.items() if g in CELL_CYCLE_E2F_SET}
            noncc_map = {g: s for g, s in parsed_clean.items() if g not in CELL_CYCLE_E2F_SET}
            m_cc, n_cc, pct_cc, p_cc = eval_overlap(use_df, cc_map)
            m_ncc, n_ncc, pct_ncc, p_ncc = eval_overlap(use_df, noncc_map)

            # Also evaluate UP-predicted vs DOWN-predicted concordance
            up_map = {g: s for g, s in parsed_clean.items() if s == 1}
            dn_map = {g: s for g, s in parsed_clean.items() if s == -1}
            m_up, n_up, pct_up, _ = eval_overlap(use_df, up_map)
            m_dn, n_dn, pct_dn, _ = eval_overlap(use_df, dn_map)

            rows.append(
                {
                    "cellgemma_run": run_name,
                    "contrast_id": cid,
                    "gse": cm["gse"],
                    "contrast_category": cm["category"],
                    "cell_line": cm["cell_line"],
                    "n_sig_overlap": n_sig,
                    "n_sig_concordant": m_sig,
                    "sig_concordance_pct": pct_sig,
                    "sig_binom_p": p_sig,
                    "n_nom_overlap": n_nom,
                    "n_nom_concordant": m_nom,
                    "nom_concordance_pct": pct_nom,
                    "nom_binom_p": p_nom,
                    "cc_n_overlap": n_cc,
                    "cc_concordance_pct": pct_cc,
                    "noncc_n_overlap": n_ncc,
                    "noncc_concordance_pct": pct_ncc,
                    "noncc_binom_p": p_ncc,
                    "up_pred_n": n_up,
                    "up_concordance_pct": pct_up,
                    "dn_pred_n": n_dn,
                    "dn_concordance_pct": pct_dn,
                    "mapk_dn_recall_n": len(mapk_dn),
                    "cell_cycle_dn_n": len(cc_dn),
                    "opposing_sign_conflicts": ";".join(sorted(conflict_genes)),
                }
            )

    res_df = pd.DataFrame(rows)
    res_df.to_csv(BASE_DIR / "cellgemma_fgfr3_concordance_audit.csv", index=False)
    return res_df, run_forensics


def main() -> None:
    entrez_map = load_entrez_to_symbol()
    gpl17586_map = load_gpl17586_map()
    print(f"Loaded maps: Entrez={len(entrez_map):,}, GPL17586={len(gpl17586_map):,}")

    # Build Ensembl ID -> HGNC symbol map from GSE278672 + GSE157089 (for GSE89127)
    p_278 = ensure_geo("GSE278672_FPKM.xls.gz")
    df_278 = pd.read_csv(p_278, sep="\t")
    ens_to_sym: dict[str, str] = {}
    for eid, sym in zip(df_278["gene_id"].astype(str), df_278["gene_name"].astype(str)):
        base_id = eid.split(".")[0]
        if sym and sym != "nan":
            ens_to_sym[base_id] = canonicalize_symbol(sym)

    p_157 = ensure_geo("GSE157089_raw_counts_FGFR3exp_UTX_UMUC1.csv.gz")
    df_157 = pd.read_csv(p_157)
    eid_col_157 = df_157.columns[0]
    for eid, sym in zip(df_157[eid_col_157].astype(str), df_157["GeneName"].astype(str)):
        base_id = eid.split(".")[0]
        if base_id not in ens_to_sym and sym and sym != "nan":
            ens_to_sym[base_id] = canonicalize_symbol(sym)

    de_tables: dict[str, pd.DataFrame] = {}
    cohort_meta: list[dict[str, Any]] = []
    analyzed_profiles: set[tuple[str, str]] = set()

    def reg_cohort(
        cid: str, gse: str, pmid: str, platform: str, category: str, cell_line: str,
        fgfr3_alt: str, perturbation: str, n_ctrl: int, n_trt: int, de_df: pd.DataFrame,
        used_samples: list[str] | None = None,
    ) -> None:
        de_tables[cid] = de_df
        if used_samples is not None:
            for s in used_samples:
                analyzed_profiles.add((gse, s))
        n_tested = int(len(de_df))
        n_sig = int(((de_df["qvalue"] < 0.05) & (de_df["log2fc"].abs() >= 0.25)).sum())
        n_nom = int(((de_df["pvalue"] < 0.05) & (de_df["log2fc"].abs() >= 0.25)).sum())
        sub = de_df.set_index("gene")
        erbb3_fc = float(sub.loc["ERBB3", "log2fc"]) if "ERBB3" in sub.index else np.nan
        dusp6_fc = float(sub.loc["DUSP6", "log2fc"]) if "DUSP6" in sub.index else np.nan
        etv5_fc = float(sub.loc["ETV5", "log2fc"]) if "ETV5" in sub.index else np.nan
        cohort_meta.append(
            {
                "contrast_id": cid,
                "gse": gse,
                "pmid": pmid,
                "platform": platform,
                "category": category,
                "cell_line": cell_line,
                "fgfr3_alteration": fgfr3_alt,
                "perturbation": perturbation,
                "n_ctrl": n_ctrl,
                "n_trt": n_trt,
                "n_genes_tested": n_tested,
                "n_global_fdr05_degs": n_sig,
                "n_nominal_p05_degs": n_nom,
                "dusp6_log2fc": round(dusp6_fc, 3) if pd.notna(dusp6_fc) else np.nan,
                "etv5_log2fc": round(etv5_fc, 3) if pd.notna(etv5_fc) else np.nan,
                "erbb3_log2fc": round(erbb3_fc, 3) if pd.notna(erbb3_fc) else np.nan,
            }
        )

    # 1. GSE278672: MGH-U3 (FGFR3 Y373C) WT & COPA-KO Erdafitinib vs DMSO (Bulk RNA-seq FPKM, PMID 40112217)
    s278 = [c for c in df_278.columns if c.startswith(("WT", "KO"))]
    mat_278 = collapse_by_gene(df_278, "gene_name", s278, agg="max_mean")
    c278_wt_c = ["WT1_DMSO", "WT2_DMSO", "WT3_DMSO"]
    c278_wt_t = ["WT1_Erdafitinib", "WT2_Erdafitinib", "WT3_Erdafitinib"]
    de_278_wt = welch_de_matrix(mat_278, c278_wt_c, c278_wt_t, mode="fpkm")
    reg_cohort("MGHU3_Erdafitinib_WT", "GSE278672", "40112217", "Bulk RNA-seq (FPKM)", "Acute_FGFR_TKI", "MGH-U3", "FGFR3 Y373C", "Erdafitinib vs DMSO (WT)", 3, 3, de_278_wt, c278_wt_c + c278_wt_t)
    c278_ko_c = ["KO1_DMSO", "KO2_DMSO", "KO3_DMSO"]
    c278_ko_t = ["KO1_Erdafitinib", "KO2_Erdafitinib", "KO3_Erdafitinib"]
    de_278_ko = welch_de_matrix(mat_278, c278_ko_c, c278_ko_t, mode="fpkm")
    reg_cohort("MGHU3_Erdafitinib_COPAKO", "GSE278672", "40112217", "Bulk RNA-seq (FPKM)", "Acute_FGFR_TKI", "MGH-U3 (COPA-KO)", "FGFR3 Y373C", "Erdafitinib vs DMSO (COPA-KO)", 3, 3, de_278_ko, c278_ko_c + c278_ko_t)

    # 2. GSE89127: RT112 (FGFR3-TACC3) BGJ398 Acute, 7-Day Adaptive, and BGJ398+THZ1 Combo (Raw counts -> full-library CPM, PMID 29054992)
    p_891 = ensure_geo("GSE89127_merge.genes.expcounts.results.txt.gz")
    df_891 = pd.read_csv(p_891, sep="\t")
    rt_cols = ["RT112-D1", "RT112-D2", "RT112-D3", "RT112-B1", "RT112-B2", "RT112-B4", "RT112-R1", "RT112-R3", "RT112-R4", "RT112-C1", "RT112-C2", "RT112-C3"]
    # Normalize FULL library (all Ensembl rows) to CPM BEFORE mapping/filtering!
    raw_891 = df_891[rt_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    lib_891 = raw_891.sum(axis=0).replace(0, np.nan)
    cpm_891 = raw_891.div(lib_891, axis=1) * 1e6
    cpm_891["gene"] = df_891["gene_id"].astype(str).str.split(".").str[0].map(ens_to_sym)
    cpm_891 = cpm_891.dropna(subset=["gene"])
    mat_891 = collapse_by_gene(cpm_891, "gene", rt_cols, agg="sum")

    def welch_from_cpm(mat: pd.DataFrame, ctrl: list[str], trt: list[str]) -> pd.DataFrame:
        keep = (mat[ctrl].mean(axis=1) >= 1.0) | (mat[trt].mean(axis=1) >= 1.0)
        sub = mat.loc[keep]
        lmat = np.log2(sub + 1.0)
        X, Y = lmat[ctrl].to_numpy(dtype=float), lmat[trt].to_numpy(dtype=float)
        _, pvals = ttest_ind(Y, X, axis=1, equal_var=False)
        pvals = np.where(np.isfinite(pvals), pvals, 1.0)
        _, qvals, _, _ = multipletests(pvals, method="fdr_bh")
        return pd.DataFrame({
            "gene": lmat.index.astype(str),
            "ctrl_log2_mean": X.mean(axis=1),
            "trt_log2_mean": Y.mean(axis=1),
            "log2fc": Y.mean(axis=1) - X.mean(axis=1),
            "pvalue": pvals,
            "qvalue": qvals,
        })

    d891 = ["RT112-D1", "RT112-D2", "RT112-D3"]
    b891 = ["RT112-B1", "RT112-B2", "RT112-B4"]
    r891 = ["RT112-R1", "RT112-R3", "RT112-R4"]
    c891 = ["RT112-C1", "RT112-C2", "RT112-C3"]
    de_891_bgj = welch_from_cpm(mat_891, d891, b891)
    reg_cohort("RT112_BGJ398_Acute", "GSE89127", "29054992", "Bulk RNA-seq (Raw->CPM)", "Acute_FGFR_TKI", "RT112", "FGFR3-TACC3", "Infigratinib (BGJ398) Acute vs DMSO", 3, 3, de_891_bgj, d891 + b891)
    de_891_7d = welch_from_cpm(mat_891, d891, r891)
    reg_cohort("RT112_BGJ398_7d", "GSE89127", "29054992", "Bulk RNA-seq (Raw->CPM)", "Adaptive_Tolerance", "RT112", "FGFR3-TACC3", "Infigratinib (BGJ398) 7d Adaptive vs DMSO", 3, 3, de_891_7d, d891 + r891)
    de_891_cmb = welch_from_cpm(mat_891, d891, c891)
    reg_cohort("RT112_BGJ398_THZ1", "GSE89127", "29054992", "Bulk RNA-seq (Raw->CPM)", "Combo_Repression", "RT112", "FGFR3-TACC3", "Infigratinib + THZ1 vs DMSO", 3, 3, de_891_cmb, d891 + c891)

    # 3. GSE92651: RT112 5 uM BGJ398-Resistant vs Control (Bulk RNA-seq Cuffdiff, PMID 28255027)
    p_926 = ensure_geo("GSE92651_RT112_Control_RT112_Resistant_5uM_BGJ_CDT_differential_gene_exp.diff.gz")
    df_926 = pd.read_csv(p_926, sep="\t")
    df_926 = df_926[df_926["status"] == "OK"].copy()
    df_926["gene"] = df_926["gene"].astype(str).map(canonicalize_symbol)
    df_926["v1"] = pd.to_numeric(df_926["value_1"], errors="coerce")
    df_926["v2"] = pd.to_numeric(df_926["value_2"], errors="coerce")
    df_926["lfc"] = np.log2((df_926["v2"] + 0.5) / (df_926["v1"] + 0.5))
    df_926["pvalue"] = pd.to_numeric(df_926["p_value"], errors="coerce").fillna(1.0)
    df_926["qvalue"] = pd.to_numeric(df_926["q_value"], errors="coerce").fillna(1.0)
    df_926 = df_926.sort_values("pvalue").drop_duplicates("gene", keep="first")
    de_926 = pd.DataFrame({
        "gene": df_926["gene"].values,
        "ctrl_log2_mean": np.log2(df_926["v1"].values + 1.0),
        "trt_log2_mean": np.log2(df_926["v2"].values + 1.0),
        "log2fc": df_926["lfc"].values,
        "pvalue": df_926["pvalue"].values,
        "qvalue": df_926["qvalue"].values,
    })
    reg_cohort("RT112_BGJ398_Resistant", "GSE92651", "28255027", "Bulk RNA-seq (Cuffdiff)", "Acquired_Resistance", "RT112", "FGFR3-TACC3", "5 uM Infigratinib-Resistant vs Parental", 1, 1, de_926, ["RT112_Control_Cuffdiff", "RT112_Resistant_5uM_BGJ_Cuffdiff"])

    # 4. GSE157089: UM-UC-1 exogenous FGFR3-S249C vs FGFR3-WT (Raw counts -> full-library CPM, PMID 32989154)
    c157_ctrl = ["WTFGFR3_EV_Rep1_quant.sf", "WTFGFR3_EV_Rep2_quant.sf", "WTFGFR3_EV_Rep3_quant.sf"]
    c157_trt = ["S249C_EV_Rep1_quant.sf", "S249C_EV_Rep2_quant.sf", "S249C_EV_Rep3_quant.sf"]
    raw_157 = df_157[c157_ctrl + c157_trt].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    cpm_157 = raw_157.div(raw_157.sum(axis=0).replace(0, np.nan), axis=1) * 1e6
    cpm_157["gene"] = df_157["GeneName"].astype(str).map(canonicalize_symbol)
    mat_157 = collapse_by_gene(cpm_157, "gene", c157_ctrl + c157_trt, agg="sum")
    de_157 = welch_from_cpm(mat_157, c157_ctrl, c157_trt)
    reg_cohort("UMUC1_FGFR3_S249C_GoF", "GSE157089", "32989154", "Bulk RNA-seq (Raw->CPM)", "Gain_of_Function_Mirror", "UM-UC-1", "Exogenous FGFR3 S249C", "FGFR3 S249C vs FGFR3 WT (Mirror Control)", 3, 3, de_157, c157_ctrl + c157_trt)

    # 5. GSE125547: UM-UC-14 (FGFR3 S249C UTUC) siFGFR3 40h vs Lipofectamine (GPL22321 Brainarray Entrez, PMID 30975452)
    t125, m125 = parse_series_matrix("GSE125547_series_matrix.txt.gz")
    m125["gene"] = m125.index.str.replace("_at$", "", regex=True).map(entrez_map)
    m125 = m125.dropna(subset=["gene"])
    mat_125 = collapse_by_gene(m125, "gene", t125, agg="max_mean")
    ctrl_125 = [c for c in t125 if "lipo" in c.lower()]
    trt_125 = [c for c in t125 if "sifgfr3" in c.lower()]
    de_125 = welch_de_matrix(mat_125, ctrl_125, trt_125, mode="log2_array")
    reg_cohort("UMUC14_siFGFR3_40h", "GSE125547", "30975452", "Affymetrix U133+2 (Brainarray)", "Genetic_Knockdown", "UM-UC-14", "FGFR3 S249C", "FGFR3 siRNA (40h) vs Control", len(ctrl_125), len(trt_125), de_125, ctrl_125 + trt_125)

    # 6. GSE84732: RT112 (FGFR3-TACC3) siFGFR3 40h vs Lipofectamine (GPL19109 Brainarray Entrez, PMID 29463565)
    t847, m847 = parse_series_matrix("GSE84732_series_matrix.txt.gz")
    m847["gene"] = m847.index.str.replace("_at$", "", regex=True).map(entrez_map)
    m847 = m847.dropna(subset=["gene"])
    mat_847 = collapse_by_gene(m847, "gene", t847, agg="max_mean")
    ctrl_847 = [c for c in t847 if "lipo" in c.lower()]
    trt_847 = [c for c in t847 if "sifgfr3" in c.lower()]
    de_847 = welch_de_matrix(mat_847, ctrl_847, trt_847, mode="log2_array")
    reg_cohort("RT112_siFGFR3_40h", "GSE84732", "29463565", "Affymetrix U133+2 (Brainarray)", "Genetic_Knockdown", "RT112", "FGFR3-TACC3", "FGFR3 siRNA (40h) vs Control", len(ctrl_847), len(trt_847), de_847, ctrl_847 + trt_847)

    # 7. GSE201395: RT112 Acute 24h PD173074 + RT112/RT4 PD173074-Resistant Clones (HTA 2.0 GPL17586, PMID 36385700)
    t201, m201 = parse_series_matrix("GSE201395_series_matrix.txt.gz")
    m201["gene"] = m201.index.map(gpl17586_map)
    m201 = m201.dropna(subset=["gene"])
    mat_201 = collapse_by_gene(m201, "gene", t201, agg="max_mean")
    rt112_par = ["RT112 parental no PD (1)", "RT112 parental no PD (2)", "RT112 parental no PD (3)"]
    rt112_pd = ["RT112 parental PD (1)", "RT112 parental PD (2)", "RT112 parental PD (3)"]
    de_201_ac = welch_de_matrix(mat_201, rt112_par, rt112_pd, mode="log2_array")
    reg_cohort("RT112_PD173074_24h", "GSE201395", "36385700", "Affymetrix HTA 2.0 (GPL17586)", "Acute_FGFR_TKI", "RT112", "FGFR3-TACC3", "PD173074 (24h) vs Untreated", 3, 3, de_201_ac, rt112_par + rt112_pd)

    rt112_res_cols = [c for c in t201 if re.match(r"RT112 R[123] no PD", c)]
    de_201_r112 = welch_de_matrix(mat_201, rt112_par, rt112_res_cols, mode="log2_array")
    reg_cohort("RT112_PD173074_ResClones", "GSE201395", "36385700", "Affymetrix HTA 2.0 (GPL17586)", "Acquired_Resistance", "RT112 (R1-R3)", "FGFR3-TACC3", "PD173074-Resistant Clones vs Parental", 3, len(rt112_res_cols), de_201_r112, rt112_par + rt112_res_cols)

    rt4_par = ["RT4 parental no PD (1)", "RT4 parental no PD (2)", "RT4 parental no PD (3)"]
    rt4_res = ["RT4 R1 no PD (1)", "RT4 R1 no PD (2)", "RT4 R1 no PD (3)"]
    de_201_rt4 = welch_de_matrix(mat_201, rt4_par, rt4_res, mode="log2_array")
    reg_cohort("RT4_PD173074_ResClone", "GSE201395", "36385700", "Affymetrix HTA 2.0 (GPL17586)", "Acquired_Resistance", "RT4 (R1)", "FGFR3-TACC3", "PD173074-Resistant Clone vs Parental", 3, 3, de_201_rt4, rt4_par + rt4_res)

    # Assert exact sample count parity (12 contrasts, 64 unique analyzed profiles; 73 arm-slots with 9 shared-control reuses)
    assert len(cohort_meta) == 12, f"Expected 12 contrasts, got {len(cohort_meta)}"
    assert len(analyzed_profiles) == 64, f"Expected 64 unique analyzed profiles, got {len(analyzed_profiles)}"
    arm_slot_sum = sum(cm["n_ctrl"] + cm["n_trt"] for cm in cohort_meta)
    assert arm_slot_sum == 73, f"Expected 73 contrast arm-slots, got {arm_slot_sum}"
    print(f"Verified GEO parity: {len(cohort_meta)} contrasts, {len(analyzed_profiles)} unique analyzed profiles ({arm_slot_sum} arm-slots across 7 GEO series)")

    # Save cohort metadata CSV
    meta_df = pd.DataFrame(cohort_meta)
    meta_df.to_csv(BASE_DIR / "geo_fgfr3_cohort_metadata.csv", index=False)

    # Build curated 45-gene panel summary CSV with BOTH genome-wide qvalue AND panel-level BH-FDR qvalue!
    panel_rows = []
    panel_gene_names = [g for g, _ in PANEL_GENES]
    role_map = dict(PANEL_GENES)
    for cm in cohort_meta:
        cid = cm["contrast_id"]
        de = de_tables[cid].set_index("gene")
        # Extract panel rows present in this contrast for local panel BH-FDR
        present = [g for g in panel_gene_names if g in de.index]
        p_loc = de.loc[present, "pvalue"].to_numpy(dtype=float)
        _, q_loc, _, _ = multipletests(p_loc, method="fdr_bh") if len(p_loc) else (None, np.array([]), None, None)
        q_loc_map = dict(zip(present, q_loc))
        for g in panel_gene_names:
            if g in de.index:
                r = de.loc[g]
                panel_rows.append(
                    {
                        "contrast_id": cid,
                        "gse": cm["gse"],
                        "category": cm["category"],
                        "gene": g,
                        "pathway_role": role_map[g],
                        "ctrl_log2_mean": round(float(r["ctrl_log2_mean"]), 3),
                        "trt_log2_mean": round(float(r["trt_log2_mean"]), 3),
                        "log2fc": round(float(r["log2fc"]), 4),
                        "pvalue": float(r["pvalue"]),
                        "global_qvalue": float(r["qvalue"]),
                        "panel_qvalue": float(q_loc_map[g]),
                    }
                )
    panel_df = pd.DataFrame(panel_rows)
    panel_df.to_csv(BASE_DIR / "geo_fgfr3_rnaseq_summary.csv", index=False)

    # Audit archived CellGemma runs verbatim (NEVER re-run CellGemma)
    cg_data = json.loads((BASE_DIR / "cellgemma_fgfr3_predictions.json").read_text(encoding="utf-8"))
    cg_audit_df, run_forensics = audit_cellgemma(cg_data, de_tables, cohort_meta)
    (CACHE_DIR / "cellgemma_fgfr3_forensics.json").write_text(json.dumps(run_forensics, indent=2) + "\n", encoding="utf-8")

    print("\n=== COHORT METADATA ===")
    print(meta_df[["contrast_id", "gse", "category", "n_ctrl", "n_trt", "n_global_fdr05_degs", "dusp6_log2fc", "etv5_log2fc", "erbb3_log2fc"]].to_string(index=False))

    print("\n=== CELLGEMMA FORENSICS SUMMARY ===")
    for rn, rf in run_forensics.items():
        print(f"  {rn:22s}: conflicts={rf['conflicts']}, MAPK_DN={rf['mapk_dn_n']}/10 ({rf['mapk_dn_genes']}), LUM_DN={rf['luminal_dn_genes']}, CC_DN={rf['cell_cycle_dn_n']} ({rf['cell_cycle_dn_pct_of_dn']}% of DN)")

    print("\n=== CELLGEMMA CONCORDANCE ON ACUTE FGFR-TKI + GENETIC KNOCKDOWN CONTRASTS ===")
    key_c = ["MGHU3_Erdafitinib_WT", "RT112_BGJ398_Acute", "RT112_PD173074_24h", "UMUC14_siFGFR3_40h", "RT112_siFGFR3_40h", "UMUC1_FGFR3_S249C_GoF"]
    sub_cg = cg_audit_df[cg_audit_df["contrast_id"].isin(key_c)]
    print(sub_cg[["cellgemma_run", "contrast_id", "n_sig_overlap", "sig_concordance_pct", "sig_binom_p", "nom_concordance_pct", "cc_concordance_pct", "noncc_concordance_pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
