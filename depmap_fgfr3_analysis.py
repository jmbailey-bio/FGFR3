#!/usr/bin/env python3
"""Open Targets Platform 26.12 (N = 1,361 DepMap Models) & Broad DepMap 24Q4 CRISPR Essentiality,
5'-Kinase Exon-17 Fusion vs. 3'-Kinase Guide-Architecture Contrast, Isoform-Specific Exon-8c
Splicing Audit, Exact Donor Deduplication, Cellosaurus Curation, Co-Dependency Stratification,
and 2D-Normoxia-Caveated E3-Ligase (CRBN vs. VHL) Analysis for FGFR3 (ENSG00000068078, P22607).
"""

from __future__ import annotations

import json
import re
import time
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy.stats import mannwhitneyu, spearmanr, wilcoxon
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
ENSEMBL_FGFR3_URL = "https://rest.ensembl.org/lookup/id/ENSG00000068078?expand=1;content-type=application/json"
CELLOSAURUS_API = "https://api.cellosaurus.org/cell-line/{rrid}?format=json"

# Official Broad DepMap 24Q4 Figshare release (article 27993248)
DEPMAP_24Q4_FILES: dict[str, str] = {
    "Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "OmicsFusionFiltered.csv": "https://ndownloader.figshare.com/files/51065693",
    "OmicsSomaticMutationsMatrixHotspot.csv": "https://ndownloader.figshare.com/files/51065750",
    "AvanaGuideMap.csv": "https://ndownloader.figshare.com/files/51063575",
    "HumagneGuideMap.csv": "https://ndownloader.figshare.com/files/51065234",
    "KYGuideMap.csv": "https://ndownloader.figshare.com/files/51065258",
    "CRISPRInferredCommonEssentials.csv": "https://ndownloader.figshare.com/files/51064916",
    "CRISPRScreenMap.csv": "https://ndownloader.figshare.com/files/51065159",
}

# Verified Ensembl IDs on Open Targets Platform 26.12 (38 genes)
GENES: dict[str, str] = {
    "FGFR3": "ENSG00000068078",
    "TACC3": "ENSG00000013810",
    "FGFR1": "ENSG00000077782",
    "FGFR2": "ENSG00000066468",
    "FGFR4": "ENSG00000160867",
    "FRS2": "ENSG00000166225",
    "PTPN11": "ENSG00000179295",
    "GRB2": "ENSG00000177885",
    "SOS1": "ENSG00000115904",
    "GAB1": "ENSG00000109458",
    "SHC1": "ENSG00000160691",
    "HRAS": "ENSG00000174775",
    "KRAS": "ENSG00000133703",
    "BRAF": "ENSG00000157764",
    "MAP2K1": "ENSG00000169032",
    "MAPK1": "ENSG00000100030",
    "PIK3CA": "ENSG00000121879",
    "AKT1": "ENSG00000142208",
    "MTOR": "ENSG00000198793",
    "EGFR": "ENSG00000146648",
    "ERBB2": "ENSG00000141736",
    "ERBB3": "ENSG00000065361",
    "MET": "ENSG00000105976",
    "AXL": "ENSG00000167601",
    "CCND1": "ENSG00000110092",
    "CDK4": "ENSG00000135446",
    "MYC": "ENSG00000136997",
    "IRF4": "ENSG00000137265",
    "NSD2": "ENSG00000109685",
    "BCL2L1": "ENSG00000171552",
    "MCL1": "ENSG00000143384",
    "PPARG": "ENSG00000132170",
    "GATA3": "ENSG00000107485",
    "FOXA1": "ENSG00000129514",
    "TP63": "ENSG00000073282",
    "CRBN": "ENSG00000113851",
    "VHL": "ENSG00000134086",
    "MDM2": "ENSG00000135679",
}

GENE_ROLES: dict[str, str] = {
    "FGFR3": "Primary RTK oncogene (S249C/Y373C/K650E/TACC3/t(4;14))",
    "TACC3": "3' FGFR3-TACC3 fusion partner & mitotic spindle regulator",
    "FGFR1": "FGFR paralog (phosphate/FGF23 toxicity driver)",
    "FGFR2": "FGFR paralog (epithelial/biliary driver)",
    "FGFR4": "FGFR paralog (bile acid/hepatic axis)",
    "FRS2": "Canonical FGFR proximal docking adaptor",
    "PTPN11": "SHP2 phosphatase / FRS2-MAPK effector",
    "GRB2": "RTK-RAS docking adaptor",
    "SOS1": "RAS-GEF effector",
    "GAB1": "FRS2-PI3K docking scaffold",
    "SHC1": "RTK adaptor",
    "HRAS": "RAS isoform (urothelial co-driver / bypass)",
    "KRAS": "RAS GTPase / bypass",
    "BRAF": "RAF kinase",
    "MAP2K1": "MEK1 MAPK effector",
    "MAPK1": "ERK2 MAPK effector",
    "PIK3CA": "PI3K catalytic subunit (frequently co-mutated with FGFR3)",
    "AKT1": "PI3K/AKT survival kinase (BGJ398 bypass)",
    "MTOR": "Pan-essential PI3K/mTOR control",
    "EGFR": "Adaptive bypass RTK (urothelial FGFR-TKI resistance)",
    "ERBB2": "Adaptive bypass RTK (HER2; luminal urothelial)",
    "ERBB3": "Adaptive bypass RTK (HER3; rapid FGFRi rebound)",
    "MET": "Bypass RTK",
    "AXL": "EMT bypass RTK",
    "CCND1": "G1/S cyclin (myeloma/urothelial effector)",
    "CDK4": "G1/S cell-cycle kinase",
    "MYC": "Pan-essential oncogenic TF",
    "IRF4": "Multiple myeloma master lineage TF",
    "NSD2": "t(4;14) myeloma co-translocated H3K36me2 methyltransferase",
    "BCL2L1": "Anti-apoptotic BCL-xL (urothelial survival)",
    "MCL1": "Anti-apoptotic MCL-1 (myeloma/solid survival)",
    "PPARG": "Luminal papillary urothelial master TF",
    "GATA3": "Luminal urothelial lineage TF",
    "FOXA1": "Luminal urothelial pioneer TF",
    "TP63": "Basal/luminal urothelial FGFR3-GRN regulator",
    "CRBN": "PROTAC E3 ligase (cereblon; IMiD/myeloma & urothelial)",
    "VHL": "PROTAC E3 ligase (2D-normoxia HIF1a artifact caveat)",
    "MDM2": "PROTAC E3 ligase / p53 regulator",
}

OT_QUERY_2609 = """
query($id: String!) {
  target(ensemblId: $id) {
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

OT_META_QUERY = "{ meta { name dataVersion { year month } } }"


def ensure_depmap_file(filename: str) -> Path:
    path = CACHE_DIR / filename
    if path.exists() and path.stat().st_size > 100:
        return path
    url = DEPMAP_24Q4_FILES[filename]
    print(f"Downloading DepMap 24Q4 {filename} ...")
    urllib.request.urlretrieve(url, path)
    return path


def fetch_ot_release_meta() -> dict[str, Any]:
    cache_path = CACHE_DIR / "ot_release_meta.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))
    resp = requests.post(OT_GRAPHQL_URL, json={"query": OT_META_QUERY}, timeout=30)
    resp.raise_for_status()
    raw = resp.json()
    cache_path.write_text(json.dumps(raw, indent=2) + "\n", encoding="utf-8")
    return raw


def fetch_ot_gene(symbol: str, ensembl_id: str) -> pd.DataFrame:
    cache_path = CACHE_DIR / f"{symbol}_{ensembl_id}.json"
    if cache_path.exists():
        raw = json.loads(cache_path.read_text(encoding="utf-8"))
    else:
        for attempt in range(4):
            resp = requests.post(
                OT_GRAPHQL_URL,
                json={"query": OT_QUERY_2609, "variables": {"id": ensembl_id}},
                timeout=45,
            )
            if resp.status_code == 200:
                raw = resp.json()
                if raw.get("data", {}).get("target"):
                    cache_path.write_text(json.dumps(raw), encoding="utf-8")
                    break
            time.sleep(1.0 + attempt)
        else:
            raise RuntimeError(f"Failed Open Targets GraphQL fetch for {symbol} ({ensembl_id})")

    dme = raw["data"]["target"]["depMapEssentiality"]
    tissue_rows = dme["rows"] if isinstance(dme, dict) else dme
    recs = []
    for tis in tissue_rows or []:
        tname = tis.get("tissueName", "")
        for sc in tis.get("screens", []) or []:
            ge = sc.get("geneEffect")
            if ge is None:
                continue
            recs.append(
                {
                    "depmapId": sc["depmapId"],
                    "cellLineName": sc.get("cellLineName") or "",
                    "diseaseFromSource": sc.get("diseaseFromSource") or "",
                    "tissueName": tname,
                    "geneEffect": float(ge),
                    "expression": float(sc["expression"]) if sc.get("expression") is not None else np.nan,
                    "mutation": sc.get("mutation") or "",
                }
            )
    df = pd.DataFrame(recs)
    # Deduplicate by depmapId (multi-tissue screen entries share identical geneEffect; keep mean expression)
    if df.empty:
        return df
    df = (
        df.sort_values(["depmapId", "expression"], ascending=[True, False], na_position="last")
        .drop_duplicates(subset=["depmapId"], keep="first")
        .reset_index(drop=True)
    )
    return df


def fetch_ensembl_fgfr3() -> dict[str, Any]:
    cache_path = CACHE_DIR / "ensembl_fgfr3.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))
    resp = requests.get(ENSEMBL_FGFR3_URL, timeout=30)
    resp.raise_for_status()
    raw = resp.json()
    cache_path.write_text(json.dumps(raw, indent=2) + "\n", encoding="utf-8")
    return raw


def fetch_cellosaurus(rrid: str) -> dict[str, Any]:
    if not rrid or not isinstance(rrid, str) or not rrid.startswith("CVCL_"):
        return {}
    cache_path = CACHE_DIR / f"cellosaurus_{rrid}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))
    try:
        resp = requests.get(CELLOSAURUS_API.format(rrid=rrid), timeout=20)
        if resp.status_code == 200:
            raw = resp.json()
            cache_path.write_text(json.dumps(raw), encoding="utf-8")
            time.sleep(0.15)
            return raw
    except Exception:
        pass
    return {}


def parse_cellosaurus_fgfr3_notes(raw: dict[str, Any]) -> tuple[str, str, str]:
    """Return (parent_rrid_or_name, fgfr3_alteration_notes, disease_label) from Cellosaurus JSON."""
    if not raw:
        return "", "", ""
    cells = raw.get("Cellosaurus", {}).get("cell-line-list", [])
    if not cells:
        return "", "", ""
    cl = cells[0]
    parent = ""
    df_obj = cl.get("derived-from")
    if isinstance(df_obj, dict):
        parent = f"{df_obj.get('label', '')} ({df_obj.get('accession', '')})".strip()
    elif isinstance(df_obj, list) and df_obj:
        h = df_obj[0]
        parent = f"{h.get('label', '')} ({h.get('accession', '')})".strip()
    if not parent:
        soa = cl.get("same-origin-as") or []
        if isinstance(soa, list) and soa:
            parent = f"Same-origin: {soa[0].get('label', '')} ({soa[0].get('accession', '')})".strip()
    dis = ""
    dlist = cl.get("disease-list") or []
    if dlist:
        dis = dlist[0].get("label", "")
    notes = []
    for sv in cl.get("sequence-variation-list") or []:
        gl = [
            x.get("label", "")
            for x in (sv.get("xref-list") or [])
            if x.get("database") == "HGNC" and x.get("label")
        ]
        if any(g in {"FGFR3", "NSD2", "TACC3", "BAIAP2L1", "PIK3CA", "HRAS", "KRAS", "ERBB2", "ERBB3"} for g in gl):
            mut = sv.get("mutation-description", "") or ""
            vtype = sv.get("variation-type", "")
            zyg = sv.get("zygosity-type", "")
            notes.append(f"{'/'.join(gl)} {vtype} {mut} ({zyg})".replace("  ", " ").strip())
    for com in cl.get("comment-list") or []:
        txt = com.get("value", "") or ""
        if any(k in txt.upper() for k in ["FGFR3", "T(4;14)", "TACC3", "BAIAP2L1", "S249C", "Y373C", "K650E", "R248C"]):
            notes.append(f"{com.get('category', '')}: {txt}")
    return parent, "; ".join(dict.fromkeys(notes))[:280], dis


def parse_alignment(aln: str) -> tuple[str, int, str]:
    parts = str(aln).split("_")
    return parts[0], int(parts[1]), parts[2]


def run_sgrna_audit(ens: dict[str, Any]) -> pd.DataFrame:
    """Map all 13 physical DepMap CRISPR sgRNAs across 11 library rows (Avana/Humagne/KY) onto
    canonical FGFR3-IIIc (ENST00000440486.8) and urothelial FGFR3-IIIb (ENST00000340107) exons,
    and compare against the canonical Exon-17 FGFR3-TACC3 / FGFR3-BAIAP2L1 breakpoint (chr4:1,806,934).
    """
    tr_iiic = next(t for t in ens["Transcript"] if t["id"] == "ENST00000440486")
    tr_iiib = next(t for t in ens["Transcript"] if t["id"] == "ENST00000340107")
    ex_iiic = [(i, ex["start"], ex["end"]) for i, ex in enumerate(tr_iiic["Exon"], 1)]
    ex_iiib = [(i, ex["start"], ex["end"]) for i, ex in enumerate(tr_iiib["Exon"], 1)]
    breakpoint_ex17 = ex_iiic[16][2]  # chr4:1,806,934 (exact 3' end of Exon 17, verified in DepMap fusions)

    def find_exon(pos: int, exons: list[tuple[int, int, int]]) -> str:
        for idx, st, en in exons:
            if st - 15 <= pos <= en + 15:
                return f"Exon {idx}"
        return "Intronic/Absent"

    def domain_label(exon_iiic: str) -> str:
        if exon_iiic in {"Exon 3", "Exon 4", "Exon 5"}:
            return "Ig-I / Acid box / Ig-II (ECD)"
        if exon_iiic in {"Exon 7", "Exon 8"}:
            return "Ig-III (ECD; Exon 8c IIIc-specific)" if exon_iiic == "Exon 8" else "Ig-II/IIIa (ECD)"
        if exon_iiic == "Exon 9":
            return "Transmembrane / Juxtamembrane"
        if exon_iiic in {"Exon 10", "Exon 11", "Exon 12", "Exon 13", "Exon 14", "Exon 15", "Exon 16", "Exon 17"}:
            return "Tyrosine Kinase Domain (TKD)"
        return "C-terminal tail (Exon 18)"

    rows = []
    # Avana (4 single guides)
    av = pd.read_csv(ensure_depmap_file("AvanaGuideMap.csv"))
    for _, r in av[av["Gene"].astype(str).str.startswith("FGFR3 ")].iterrows():
        chrom, pos, strand = parse_alignment(r["GenomeAlignment"])
        e3c = find_exon(pos, ex_iiic)
        e3b = find_exon(pos, ex_iiib)
        rows.append(
            {
                "library": "Avana",
                "construct_type": "Single-guide",
                "sgrna_seq": r["sgRNA"],
                "chrom": chrom,
                "position_grch38": pos,
                "strand": strand,
                "used_by_chronos": bool(r["UsedByChronos"]),
                "exon_fgfr3_iiic": e3c,
                "exon_fgfr3_iiib": e3b,
                "protein_region": domain_label(e3c),
                "bp_relative_to_ex17_breakpoint": pos - breakpoint_ex17,
                "cuts_retained_fgfr3_tacc3": pos <= breakpoint_ex17,
                "cuts_urothelial_iiib": e3b != "Intronic/Absent",
                "cuts_mesenchymal_iiic": e3c != "Intronic/Absent",
            }
        )

    # Humagne (2 dual-guide constructs = 4 physical protospacers)
    hu = pd.read_csv(ensure_depmap_file("HumagneGuideMap.csv"))
    for _, r in hu[hu["Gene"].astype(str).str.startswith("FGFR3 ")].iterrows():
        cset = str(r.get("Set", ""))
        for slot, (scol, acol) in enumerate([("sgRNA", "GenomeAlignment"), ("sgRNA2", "GenomeAlignment2")], 1):
            chrom, pos, strand = parse_alignment(r[acol])
            e3c = find_exon(pos, ex_iiic)
            e3b = find_exon(pos, ex_iiib)
            rows.append(
                {
                    "library": "Humagne",
                    "construct_type": f"Dual-guide Set {cset} (g{slot})",
                    "sgrna_seq": r[scol],
                    "chrom": chrom,
                    "position_grch38": pos,
                    "strand": strand,
                    "used_by_chronos": bool(r["UsedByChronos"]),
                    "exon_fgfr3_iiic": e3c,
                    "exon_fgfr3_iiib": e3b,
                    "protein_region": domain_label(e3c),
                    "bp_relative_to_ex17_breakpoint": pos - breakpoint_ex17,
                    "cuts_retained_fgfr3_tacc3": pos <= breakpoint_ex17,
                    "cuts_urothelial_iiib": e3b != "Intronic/Absent",
                    "cuts_mesenchymal_iiic": e3c != "Intronic/Absent",
                }
            )

    # KY (5 single guides)
    ky = pd.read_csv(ensure_depmap_file("KYGuideMap.csv"))
    for _, r in ky[ky["Gene"].astype(str).str.startswith("FGFR3 ")].iterrows():
        chrom, pos, strand = parse_alignment(r["GenomeAlignment"])
        e3c = find_exon(pos, ex_iiic)
        e3b = find_exon(pos, ex_iiib)
        rows.append(
            {
                "library": "KY",
                "construct_type": "Single-guide",
                "sgrna_seq": r["sgRNA"],
                "chrom": chrom,
                "position_grch38": pos,
                "strand": strand,
                "used_by_chronos": bool(r["UsedByChronos"]),
                "exon_fgfr3_iiic": e3c,
                "exon_fgfr3_iiib": e3b,
                "protein_region": domain_label(e3c),
                "bp_relative_to_ex17_breakpoint": pos - breakpoint_ex17,
                "cuts_retained_fgfr3_tacc3": pos <= breakpoint_ex17,
                "cuts_urothelial_iiib": e3b != "Intronic/Absent",
                "cuts_mesenchymal_iiic": e3c != "Intronic/Absent",
            }
        )

    out = pd.DataFrame(rows).sort_values(["library", "position_grch38"]).reset_index(drop=True)
    out.to_csv(BASE_DIR / "depmap_fgfr3_sgrna_audit.csv", index=False)
    return out


def check_isoform_kinase_invariance(ens: dict[str, Any]) -> dict[str, Any]:
    """Verify Ensembl GRCh38 Exons 9-17 genomic coordinate identity between FGFR3-IIIb
    (ENST00000340107, 808 aa) and FGFR3-IIIc (ENST00000440486, 806 aa).
    """
    tr_iiic = next(t for t in ens["Transcript"] if t["id"] == "ENST00000440486")
    tr_iiib = next(t for t in ens["Transcript"] if t["id"] == "ENST00000340107")
    ex_c = [(ex["start"], ex["end"]) for ex in tr_iiic["Exon"]]
    ex_b = [(ex["start"], ex["end"]) for ex in tr_iiib["Exon"]]
    # Exons 9-17 (0-indexed 8..16) span transmembrane + complete intracellular kinase domain
    ex9_17_identical = ex_c[8:17] == ex_b[8:17]
    aa_c = int(tr_iiic.get("Translation", {}).get("length", 806))
    aa_b = int(tr_iiib.get("Translation", {}).get("length", 808))
    assert ex9_17_identical, "Expected 100% genomic identity across Exons 9-17 for IIIb vs IIIc"
    return {
        "iiic_transcript": tr_iiic["id"],
        "iiic_length_aa": aa_c,
        "iiib_transcript": tr_iiib["id"],
        "iiib_length_aa": aa_b,
        "kinase_aa_offset_iiib_minus_iiic": aa_b - aa_c,
        "exons_9_to_17_genomic_identical": ex9_17_identical,
    }


def main() -> None:
    meta = fetch_ot_release_meta()
    dv = meta.get("data", {}).get("meta", {}).get("dataVersion", {})
    ot_ver = f"{dv.get('year', '26')}.{dv.get('month', '12')}"
    print(f"Open Targets release metadata: {ot_ver}")

    ens = fetch_ensembl_fgfr3()
    iso_inv = check_isoform_kinase_invariance(ens)
    print(f"Isoform IIIb/IIIc Exons 9-17 identical: {iso_inv}")
    sgrna_df = run_sgrna_audit(ens)
    print(
        f"sgRNA audit: {len(sgrna_df)} physical protospacers (11 rows); "
        f"cuts_retained_fgfr3_tacc3={sgrna_df['cuts_retained_fgfr3_tacc3'].sum()}/{len(sgrna_df)}; "
        f"cuts_urothelial_iiib={sgrna_df['cuts_urothelial_iiib'].sum()}/{len(sgrna_df)}"
    )

    # Load Broad DepMap 24Q4 annotations
    models_24q4 = pd.read_csv(ensure_depmap_file("Model.csv"))
    fusions_24q4 = pd.read_csv(ensure_depmap_file("OmicsFusionFiltered.csv"))
    hotspots_24q4 = pd.read_csv(ensure_depmap_file("OmicsSomaticMutationsMatrixHotspot.csv"), index_col=0)
    ce_24q4 = pd.read_csv(ensure_depmap_file("CRISPRInferredCommonEssentials.csv"))
    common_ess_genes = {str(x).split(" ")[0] for x in ce_24q4.iloc[:, 0].dropna()}

    # Build FGFR3 fusion lookup & hotspot lookup
    fg3_fus = fusions_24q4[fusions_24q4["FusionName"].astype(str).str.contains("FGFR3", na=False)]
    fus_by_model: dict[str, list[str]] = {}
    for _, r in fg3_fus.iterrows():
        fus_by_model.setdefault(r["ModelID"], []).append(f"{r['FusionName']} ({r['LeftBreakpoint']})")
    fus_map = {k: "; ".join(dict.fromkeys(v)) for k, v in fus_by_model.items()}

    # Also detect t(4;14) myeloma translocation markers (IGH--NSD2 / NSD2--IGH or FGFR3-high myeloma)
    nsd2_fus = fusions_24q4[fusions_24q4["FusionName"].astype(str).str.contains("NSD2|WHSC1", na=False)]
    nsd2_fus_models = set(nsd2_fus["ModelID"])

    fg3_hs_col = [c for c in hotspots_24q4.columns if c.startswith("FGFR3 ")][0]
    pik3ca_hs_col = [c for c in hotspots_24q4.columns if c.startswith("PIK3CA ")][0]
    hras_hs_col = [c for c in hotspots_24q4.columns if c.startswith("HRAS ")][0]
    kras_hs_col = [c for c in hotspots_24q4.columns if c.startswith("KRAS ")][0]

    hs_fgfr3 = set(hotspots_24q4.index[hotspots_24q4[fg3_hs_col] > 0])
    hs_pik3ca = set(hotspots_24q4.index[hotspots_24q4[pik3ca_hs_col] > 0])
    hs_ras = set(hotspots_24q4.index[(hotspots_24q4[hras_hs_col] > 0) | (hotspots_24q4[kras_hs_col] > 0)])

    # Fetch all 38 genes on Open Targets 26.12
    gene_dfs: dict[str, pd.DataFrame] = {}
    for sym, eid in GENES.items():
        gene_dfs[sym] = fetch_ot_gene(sym, eid)

    base = gene_dfs["FGFR3"].copy()
    print(f"FGFR3 Open Targets {ot_ver} unique DepMap models: {len(base)}; Chronos < -0.5: {(base['geneEffect'] < -0.5).sum()}")

    # Merge Model.csv metadata
    m_cols = ["ModelID", "PatientID", "CellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype", "RRID"]
    base = base.merge(models_24q4[m_cols], left_on="depmapId", right_on="ModelID", how="left", suffixes=("", "_24q4"))
    base["cellLineName"] = base["cellLineName"].replace("", np.nan).fillna(base["CellLineName"]).fillna(base["depmapId"])
    base["has_documented_patient_id"] = base["PatientID"].notna()
    base["patientId"] = base["PatientID"].fillna(base["depmapId"])
    base["oncotreeLineage"] = base["OncotreeLineage"].fillna("")
    base["oncotreeDisease"] = base["OncotreePrimaryDisease"].fillna(base["diseaseFromSource"])

    # Attach key gene Chronos & expression
    for g in GENES:
        if g == "FGFR3":
            base["FGFR3_chronos"] = base["geneEffect"]
            base["FGFR3_expr"] = base["expression"]
            continue
        gdf = gene_dfs[g][["depmapId", "geneEffect", "expression"]].rename(
            columns={"geneEffect": f"{g}_chronos", "expression": f"{g}_expr"}
        )
        base = base.merge(gdf, on="depmapId", how="left")

    # Classify FGFR3 genomic alteration & lineage
    base["fgfr3_fusion"] = base["depmapId"].map(fus_map).fillna("")
    base["fgfr3_hotspot_24q4"] = base["depmapId"].isin(hs_fgfr3) | (base["mutation"].astype(str).str.lower() == "hotspot")
    base["pik3ca_hotspot"] = base["depmapId"].isin(hs_pik3ca)
    base["ras_hotspot"] = base["depmapId"].isin(hs_ras)
    base["is_urothelial"] = (
        base["oncotreeLineage"].str.contains("Bladder/Urinary Tract", case=False, na=False)
        | base["diseaseFromSource"].str.contains("Urothelial|Bladder|Urethral", case=False, na=False)
    )
    base["is_myeloma"] = (
        base["OncotreeSubtype"].fillna("").str.contains("Plasma Cell Myeloma", case=False, na=False)
        | base["cellLineName"].isin(["KMS-11", "OPM-2", "KMS-34", "KMS-26", "LP-1", "KMS-12-BM", "KMS-20", "KMS-27", "MM.1S", "MM1-S", "RPMI-8226", "U266B1", "AMO-1", "JJN-3", "L-363", "MOLP-8", "EJM", "INA-6", "SK-MM-2", "KMS-28BM", "NCI-H929", "KMS-18", "MOLP-2"])
    )
    # Separate all t(4;14)-associated myeloma (N=5, incl. FGFR3-low IGH-NSD2 line LP-1 phenocopying clinical der(14) loss)
    # from strictly FGFR3-high t(4;14) myeloma (N=4, log2 TPM+1 >= 6.0: KMS-11, OPM-2, KMS-34, KMS-26).
    base["is_t414_all_mm"] = base["is_myeloma"] & ((base["FGFR3_expr"] >= 6.0) | base["depmapId"].isin(nsd2_fus_models))
    base["is_t414_fgfr3_high_mm"] = base["is_myeloma"] & (base["FGFR3_expr"] >= 6.0)
    base["is_fgfr3_tacc3_fusion"] = base["fgfr3_fusion"].str.contains("FGFR3--TACC3|FGFR3--BAIAP2L1", na=False)

    def assign_alt_class(r) -> str:
        if r["is_fgfr3_tacc3_fusion"]:
            return "FGFR3_5prime_Fusion"
        if r["fgfr3_hotspot_24q4"] and r["is_myeloma"]:
            return "Myeloma_t414_Hotspot"
        if r["is_t414_fgfr3_high_mm"]:
            return "Myeloma_t414_FGFR3_High"
        if r["is_t414_all_mm"]:
            return "Myeloma_t414_NSD2_FGFR3_Low"
        if r["fgfr3_hotspot_24q4"] and r["is_urothelial"]:
            return "Urothelial_Hotspot"
        if r["fgfr3_hotspot_24q4"]:
            return "Other_Hotspot"
        if r["fgfr3_fusion"]:
            return "Other_FGFR3_Rearrangement"
        return "WT_Unaltered"

    base["fgfr3_alteration_class"] = base.apply(assign_alt_class, axis=1)

    # Donor-deduplicated dataset: explicitly separate documented 24Q4 PatientID donors (N=1,160 across 1,211 models)
    # from post-24Q4 model-ID fallbacks (N=150) yielding N=1,310 deduplicated model clusters!
    # Specifically catches RT-112 (ACH-000473) and RT112/84 (ACH-001183) sharing PatientID = PT-ESM25t.
    dup_patients = base[base.duplicated("patientId", keep=False)].sort_values(["patientId", "FGFR3_chronos"])
    n_doc_models = int(base["has_documented_patient_id"].sum())
    n_doc_donors = int(base.loc[base["has_documented_patient_id"], "PatientID"].nunique())
    n_fallback_models = int((~base["has_documented_patient_id"]).sum())
    n_dedup_clusters = int(base["patientId"].nunique())
    assert n_dedup_clusters == n_doc_donors + n_fallback_models
    n_ess_all = int((base["FGFR3_chronos"] < -0.5).sum())
    base_dedup = base.sort_values(["patientId", "FGFR3_chronos"]).drop_duplicates(subset=["patientId"], keep="first").reset_index(drop=True)
    base_doc_dedup = base_dedup[base_dedup["has_documented_patient_id"]].reset_index(drop=True)
    n_ess_dedup = int((base_dedup["FGFR3_chronos"] < -0.5).sum())
    n_ess_doc_dedup = int((base_doc_dedup["FGFR3_chronos"] < -0.5).sum())
    print(
        f"Donor deduplication: {len(base)} models -> {n_dedup_clusters} deduplicated model clusters "
        f"({n_doc_donors} documented 24Q4 PatientID donors from {n_doc_models} models + {n_fallback_models} post-24Q4 model-ID fallbacks); "
        f"FGFR3 essential (< -0.5): {n_ess_all} models -> {n_ess_dedup} clusters ({n_ess_doc_dedup} documented PatientIDs)"
    )

    # Query Cellosaurus for all FGFR3-altered, FGFR3-essential (< -0.5), and canonical FGFR3 benchmark models
    focal_mask = (
        (base["FGFR3_chronos"] < -0.45)
        | (base["fgfr3_alteration_class"] != "WT_Unaltered")
        | (base["is_urothelial"] & (base["FGFR3_expr"] >= 5.0))
        | (base["is_myeloma"] & (base["FGFR3_expr"] >= 2.5))
    )
    focal = base[focal_mask].sort_values("FGFR3_chronos").copy()
    parents, cnotes, cdiseases = [], [], []
    for _, r in focal.iterrows():
        rrid = str(r.get("RRID", "") or "")
        raw_c = fetch_cellosaurus(rrid) if rrid.startswith("CVCL_") else {}
        p_txt, n_txt, d_txt = parse_cellosaurus_fgfr3_notes(raw_c)
        parents.append(p_txt)
        cnotes.append(n_txt)
        cdiseases.append(d_txt)
    focal["cellosaurus_parent"] = parents
    focal["cellosaurus_fgfr3_notes"] = cnotes
    focal["cellosaurus_disease"] = cdiseases

    # Save curated models summary CSV
    model_cols = [
        "depmapId", "cellLineName", "patientId", "has_documented_patient_id", "RRID", "oncotreeLineage", "oncotreeDisease",
        "fgfr3_alteration_class", "fgfr3_fusion", "fgfr3_hotspot_24q4", "pik3ca_hotspot", "ras_hotspot",
        "FGFR3_chronos", "FGFR3_expr", "NSD2_chronos", "NSD2_expr", "FRS2_chronos", "PTPN11_chronos", "ERBB3_chronos", "EGFR_chronos",
        "BCL2L1_chronos", "MCL1_chronos", "IRF4_chronos", "PPARG_chronos", "CRBN_chronos", "VHL_chronos",
        "cellosaurus_parent", "cellosaurus_fgfr3_notes",
    ]
    focal[model_cols].to_csv(BASE_DIR / "depmap_fgfr3_models_summary.csv", index=False)

    # Build stratified lineage & alteration summary CSV
    strata_defs: list[tuple[str, pd.DataFrame]] = [
        ("Pan_Cancer_All_Models", base),
        ("Pan_Cancer_Dedup_Clusters", base_dedup),
        ("Pan_Cancer_Documented_PatientID_Dedup", base_doc_dedup),
        ("FGFR3_Altered_All_Models", base[base["fgfr3_alteration_class"] != "WT_Unaltered"]),
        ("FGFR3_Altered_Donor_Dedup", base_dedup[base_dedup["fgfr3_alteration_class"] != "WT_Unaltered"]),
        ("FGFR3_5prime_Fusion_All", base[base["is_fgfr3_tacc3_fusion"]]),
        ("FGFR3_5prime_Fusion_Dedup", base_dedup[base_dedup["is_fgfr3_tacc3_fusion"]]),
        ("Urothelial_All", base[base["is_urothelial"]]),
        ("Urothelial_FGFR3_Altered", base[base["is_urothelial"] & (base["fgfr3_alteration_class"] != "WT_Unaltered")]),
        ("Urothelial_FGFR3_Altered_Dedup", base_dedup[base_dedup["is_urothelial"] & (base_dedup["fgfr3_alteration_class"] != "WT_Unaltered")]),
        ("Urothelial_FGFR3_WT", base[base["is_urothelial"] & (base["fgfr3_alteration_class"] == "WT_Unaltered")]),
        ("Myeloma_All", base[base["is_myeloma"]]),
        ("Myeloma_t414_All_Incl_LP1", base[base["is_t414_all_mm"]]),
        ("Myeloma_t414_FGFR3_High_Only", base[base["is_t414_fgfr3_high_mm"]]),
        ("Myeloma_Non_t414_FGFR3_Low", base[base["is_myeloma"] & (~base["is_t414_all_mm"])]),
        ("Myeloma_FGFR3_Low_Incl_LP1", base[base["is_myeloma"] & (~base["is_t414_fgfr3_high_mm"])]),
    ]
    lin_rows = []
    for sname, sdf in strata_defs:
        ge = sdf["FGFR3_chronos"].dropna()
        ex = sdf["FGFR3_expr"].dropna()
        crbn = sdf["CRBN_chronos"].dropna()
        vhl = sdf["VHL_chronos"].dropna()
        frs2 = sdf["FRS2_chronos"].dropna()
        n_doc_p = int(sdf.loc[sdf["has_documented_patient_id"], "PatientID"].nunique())
        n_fb_p = int(sdf.loc[~sdf["has_documented_patient_id"], "depmapId"].nunique())
        lin_rows.append(
            {
                "stratum": sname,
                "n_models": int(len(sdf)),
                "n_dedup_clusters": int(sdf["patientId"].nunique()),
                "n_documented_patient_ids": n_doc_p,
                "n_model_id_fallbacks": n_fb_p,
                "fgfr3_median_chronos": round(float(ge.median()), 4) if len(ge) else np.nan,
                "fgfr3_iqr_chronos": round(float(ge.quantile(0.75) - ge.quantile(0.25)), 4) if len(ge) else np.nan,
                "fgfr3_essential_n": int((ge < -0.5).sum()),
                "fgfr3_essential_pct": round(100.0 * float((ge < -0.5).mean()), 2) if len(ge) else np.nan,
                "fgfr3_median_expr": round(float(ex.median()), 3) if len(ex) else np.nan,
                "frs2_essential_pct": round(100.0 * float((frs2 < -0.5).mean()), 2) if len(frs2) else np.nan,
                "crbn_essential_pct": round(100.0 * float((crbn < -0.5).mean()), 2) if len(crbn) else np.nan,
                "vhl_essential_pct_2d_normoxia": round(100.0 * float((vhl < -0.5).mean()), 2) if len(vhl) else np.nan,
                "crbn_median_chronos": round(float(crbn.median()), 4) if len(crbn) else np.nan,
                "vhl_median_chronos": round(float(vhl.median()), 4) if len(vhl) else np.nan,
            }
        )
    lin_df = pd.DataFrame(lin_rows)
    lin_df.to_csv(BASE_DIR / "depmap_fgfr3_lineage_summary.csv", index=False)

    # Co-dependency & lineage enrichment analysis across all 38 genes
    uro = base[base["is_urothelial"]].copy()
    uro_alt = uro[uro["fgfr3_alteration_class"] != "WT_Unaltered"]
    uro_wt = uro[uro["fgfr3_alteration_class"] == "WT_Unaltered"]
    mm = base[base["is_myeloma"]].copy()
    mm_t414 = mm[mm["is_t414_all_mm"]]
    mm_t414_high = mm[mm["is_t414_fgfr3_high_mm"]]
    fg3_ess = base[base["FGFR3_chronos"] < -0.5]
    fg3_non = base[base["FGFR3_chronos"] >= -0.5]

    codep_rows = []
    for g in GENES:
        col = f"{g}_chronos"
        # Pan-cancer Spearman correlation with FGFR3 Chronos (all models & donor-dedup)
        sub_pan = base[["FGFR3_chronos", col]].dropna()
        rho_pan, p_pan = spearmanr(sub_pan["FGFR3_chronos"], sub_pan[col]) if g != "FGFR3" else (1.0, 0.0)
        sub_ded = base_dedup[["FGFR3_chronos", col]].dropna()
        rho_ded, p_ded = spearmanr(sub_ded["FGFR3_chronos"], sub_ded[col]) if g != "FGFR3" else (1.0, 0.0)

        # Urothelial Spearman correlation with FGFR3 Chronos
        sub_uro = uro[["FGFR3_chronos", col]].dropna()
        rho_uro, p_uro = spearmanr(sub_uro["FGFR3_chronos"], sub_uro[col]) if (g != "FGFR3" and len(sub_uro) >= 5) else (1.0 if g == "FGFR3" else np.nan, 0.0 if g == "FGFR3" else np.nan)

        # Mann-Whitney U: FGFR3-essential (< -0.5, N=10) vs non-essential (N=1,351)
        x_ess = fg3_ess[col].dropna()
        x_non = fg3_non[col].dropna()
        mwu_p_ess = float(mannwhitneyu(x_ess, x_non, alternative="two-sided").pvalue) if (len(x_ess) >= 3 and len(x_non) >= 3) else np.nan

        # Mann-Whitney U: Urothelial vs Non-Urothelial lineage enrichment
        x_u = uro[col].dropna()
        x_nu = base[~base["is_urothelial"]][col].dropna()
        mwu_p_uro_lin = float(mannwhitneyu(x_u, x_nu, alternative="two-sided").pvalue) if (len(x_u) >= 3 and len(x_nu) >= 3) else np.nan

        # Mann-Whitney U: Myeloma vs Non-Myeloma lineage enrichment
        x_m = mm[col].dropna()
        x_nm = base[~base["is_myeloma"]][col].dropna()
        mwu_p_mm_lin = float(mannwhitneyu(x_m, x_nm, alternative="two-sided").pvalue) if (len(x_m) >= 3 and len(x_nm) >= 3) else np.nan

        codep_rows.append(
            {
                "gene": g,
                "ensembl_id": GENES[g],
                "role": GENE_ROLES[g],
                "common_essential_24q4": g in common_ess_genes,
                "pan_n": int(base[col].notna().sum()),
                "pan_median": round(float(base[col].median()), 4),
                "pan_ess_pct": round(100.0 * float((base[col].dropna() < -0.5).mean()), 2),
                "fgfr3_ess_median": round(float(x_ess.median()), 4) if len(x_ess) else np.nan,
                "fgfr3_ess_pct": round(100.0 * float((x_ess < -0.5).mean()), 2) if len(x_ess) else np.nan,
                "urothelial_n": int(len(x_u)),
                "urothelial_median": round(float(x_u.median()), 4) if len(x_u) else np.nan,
                "urothelial_ess_pct": round(100.0 * float((x_u < -0.5).mean()), 2) if len(x_u) else np.nan,
                "uro_alt_median": round(float(uro_alt[col].dropna().median()), 4) if uro_alt[col].notna().any() else np.nan,
                "uro_alt_ess_pct": round(100.0 * float((uro_alt[col].dropna() < -0.5).mean()), 2) if uro_alt[col].notna().any() else np.nan,
                "uro_wt_ess_pct": round(100.0 * float((uro_wt[col].dropna() < -0.5).mean()), 2) if uro_wt[col].notna().any() else np.nan,
                "myeloma_n": int(len(x_m)),
                "myeloma_median": round(float(x_m.median()), 4) if len(x_m) else np.nan,
                "myeloma_ess_pct": round(100.0 * float((x_m < -0.5).mean()), 2) if len(x_m) else np.nan,
                "mm_t414_median": round(float(mm_t414[col].dropna().median()), 4) if mm_t414[col].notna().any() else np.nan,
                "mm_t414_ess_pct": round(100.0 * float((mm_t414[col].dropna() < -0.5).mean()), 2) if mm_t414[col].notna().any() else np.nan,
                "spearman_rho_pan": round(float(rho_pan), 4),
                "spearman_p_pan": float(p_pan),
                "spearman_rho_dedup": round(float(rho_ded), 4),
                "spearman_rho_uro": round(float(rho_uro), 4) if pd.notna(rho_uro) else np.nan,
                "spearman_p_uro": float(p_uro) if pd.notna(p_uro) else np.nan,
                "mwu_p_fgfr3_ess_vs_non": mwu_p_ess,
                "mwu_p_uro_vs_other": mwu_p_uro_lin,
                "mwu_p_mm_vs_other": mwu_p_mm_lin,
            }
        )

    cdf = pd.DataFrame(codep_rows)
    # Benjamini-Hochberg FDR across all 37 non-self co-dependencies
    non_self = cdf["gene"] != "FGFR3"
    for pcol, qcol in [
        ("spearman_p_pan", "spearman_q_pan"),
        ("spearman_p_uro", "spearman_q_uro"),
        ("mwu_p_fgfr3_ess_vs_non", "mwu_q_fgfr3_ess_vs_non"),
        ("mwu_p_uro_vs_other", "mwu_q_uro_vs_other"),
        ("mwu_p_mm_vs_other", "mwu_q_mm_vs_other"),
    ]:
        cdf[qcol] = np.nan
        mask = non_self & cdf[pcol].notna()
        if mask.any():
            _, qvals, _, _ = multipletests(cdf.loc[mask, pcol].to_numpy(dtype=float), method="fdr_bh")
            cdf.loc[mask, qcol] = qvals
        if pcol in {"spearman_p_pan", "spearman_p_uro"}:
            cdf.loc[~non_self, qcol] = 0.0

    cdf.to_csv(BASE_DIR / "depmap_fgfr3_codependencies.csv", index=False)

    # Paired Wilcoxon CRBN vs VHL across Pan-Cancer, Urothelial, Myeloma, and Donor-Dedup
    pair_pan = base[["CRBN_chronos", "VHL_chronos"]].dropna()
    w_pan = wilcoxon(pair_pan["CRBN_chronos"], pair_pan["VHL_chronos"])
    pair_ded = base_dedup[["CRBN_chronos", "VHL_chronos"]].dropna()
    w_ded = wilcoxon(pair_ded["CRBN_chronos"], pair_ded["VHL_chronos"])
    pair_uro = uro[["CRBN_chronos", "VHL_chronos"]].dropna()
    w_uro = wilcoxon(pair_uro["CRBN_chronos"], pair_uro["VHL_chronos"])
    pair_mm = mm[["CRBN_chronos", "VHL_chronos"]].dropna()
    w_mm = wilcoxon(pair_mm["CRBN_chronos"], pair_mm["VHL_chronos"])

    # FGFR3-altered vs WT within Urothelial & Myeloma exact tests
    mwu_uro_alt_wt = mannwhitneyu(
        uro_alt["FGFR3_chronos"].dropna(), uro_wt["FGFR3_chronos"].dropna(), alternative="two-sided"
    )
    uro_alt_ded = base_dedup[base_dedup["is_urothelial"] & (base_dedup["fgfr3_alteration_class"] != "WT_Unaltered")]
    uro_wt_ded = base_dedup[base_dedup["is_urothelial"] & (base_dedup["fgfr3_alteration_class"] == "WT_Unaltered")]
    mwu_uro_ded = mannwhitneyu(
        uro_alt_ded["FGFR3_chronos"].dropna(), uro_wt_ded["FGFR3_chronos"].dropna(), alternative="two-sided"
    )
    mwu_mm_t414 = mannwhitneyu(
        mm_t414["FGFR3_chronos"].dropna(),
        mm[~mm["is_t414_all_mm"]]["FGFR3_chronos"].dropna(),
        alternative="two-sided",
    )
    mwu_mm_t414_high = mannwhitneyu(
        mm_t414_high["FGFR3_chronos"].dropna(),
        mm[~mm["is_t414_fgfr3_high_mm"]]["FGFR3_chronos"].dropna(),
        alternative="two-sided",
    )
    # Expression-dependency correlation within FGFR3-altered models (all N=18 and excluding FGFR3-low LP-1 N=17)
    alt_all = base[base["fgfr3_alteration_class"] != "WT_Unaltered"][["FGFR3_chronos", "FGFR3_expr"]].dropna()
    rho_alt_expr, p_alt_expr = spearmanr(alt_all["FGFR3_expr"], alt_all["FGFR3_chronos"])
    alt_no_lp1 = base[(base["fgfr3_alteration_class"] != "WT_Unaltered") & (base["cellLineName"] != "LP-1")][["FGFR3_chronos", "FGFR3_expr"]].dropna()
    rho_alt_nolp1, p_alt_nolp1 = spearmanr(alt_no_lp1["FGFR3_expr"], alt_no_lp1["FGFR3_chronos"])
    pan_expr = base[["FGFR3_chronos", "FGFR3_expr"]].dropna()
    rho_pan_expr, p_pan_expr = spearmanr(pan_expr["FGFR3_expr"], pan_expr["FGFR3_chronos"])

    summary = {
        "open_targets_release": ot_ver,
        "isoform_kinase_invariance": iso_inv,
        "n_models": int(len(base)),
        "n_dedup_clusters": n_dedup_clusters,
        "n_documented_24q4_models": n_doc_models,
        "n_documented_patient_ids": n_doc_donors,
        "n_post_24q4_model_id_fallbacks": n_fallback_models,
        "n_fgfr3_essential_all": n_ess_all,
        "n_fgfr3_essential_dedup_clusters": n_ess_dedup,
        "n_fgfr3_essential_documented_patient_ids": n_ess_doc_dedup,
        "duplicate_donor_pairs_in_essential": dup_patients[dup_patients["FGFR3_chronos"] < -0.5][
            ["depmapId", "cellLineName", "patientId", "FGFR3_chronos"]
        ].to_dict(orient="records"),
        "fallback_essential_models": base[(~base["has_documented_patient_id"]) & (base["FGFR3_chronos"] < -0.5)][
            ["depmapId", "cellLineName", "FGFR3_chronos", "FGFR3_expr"]
        ].to_dict(orient="records"),
        "sgrna_total": int(len(sgrna_df)),
        "sgrna_cuts_fgfr3_tacc3": int(sgrna_df["cuts_retained_fgfr3_tacc3"].sum()),
        "sgrna_cuts_iiib": int(sgrna_df["cuts_urothelial_iiib"].sum()),
        "sgrna_cuts_iiic": int(sgrna_df["cuts_mesenchymal_iiic"].sum()),
        "urothelial_alt_vs_wt_mwu_p": float(mwu_uro_alt_wt.pvalue),
        "urothelial_alt_vs_wt_dedup_mwu_p": float(mwu_uro_ded.pvalue),
        "myeloma_t414_all_vs_non_t414_mwu_p": float(mwu_mm_t414.pvalue),
        "myeloma_t414_fgfr3_high_only_vs_low_incl_lp1_mwu_p": float(mwu_mm_t414_high.pvalue),
        "fgfr3_expr_vs_chronos_alt_spearman": {"n": int(len(alt_all)), "rho": float(rho_alt_expr), "p": float(p_alt_expr)},
        "fgfr3_expr_vs_chronos_alt_excl_lp1_spearman": {"n": int(len(alt_no_lp1)), "rho": float(rho_alt_nolp1), "p": float(p_alt_nolp1)},
        "fgfr3_expr_vs_chronos_pan_spearman": {"n": int(len(pan_expr)), "rho": float(rho_pan_expr), "p": float(p_pan_expr)},
        "t414_nsd2_summary": {
            "n": int(len(mm_t414)),
            "nsd2_essential_n": int((mm_t414["NSD2_chronos"].dropna() < -0.5).sum()),
            "nsd2_median_chronos": round(float(mm_t414["NSD2_chronos"].dropna().median()), 4),
            "nsd2_expr_min": round(float(mm_t414["NSD2_expr"].dropna().min()), 2),
            "nsd2_expr_max": round(float(mm_t414["NSD2_expr"].dropna().max()), 2),
        },
        "crbn_vs_vhl_wilcoxon": {
            "pan_n": int(len(pair_pan)),
            "pan_p": float(w_pan.pvalue),
            "dedup_n": int(len(pair_ded)),
            "dedup_p": float(w_ded.pvalue),
            "uro_n": int(len(pair_uro)),
            "uro_p": float(w_uro.pvalue),
            "mm_n": int(len(pair_mm)),
            "mm_p": float(w_mm.pvalue),
        },
    }
    (CACHE_DIR / "depmap_fgfr3_audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("\n=== SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print("\n=== TOP CO-DEPENDENCIES (Pan-Cancer Spearman vs FGFR3) ===")
    print(cdf.sort_values("spearman_rho_pan", ascending=False)[["gene", "pan_ess_pct", "fgfr3_ess_pct", "urothelial_ess_pct", "myeloma_ess_pct", "spearman_rho_pan", "spearman_q_pan", "mwu_q_fgfr3_ess_vs_non"]].head(15).to_string(index=False))
    print("\n=== LINEAGE SUMMARY ===")
    print(lin_df.to_string(index=False))


if __name__ == "__main__":
    main()
