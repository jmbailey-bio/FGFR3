#!/usr/bin/env python3
"""Primary-Source FDA FAERS Quarterly ASCII (2020Q1-2026Q3, 27 Quarters) Pharmacovigilance,
Indication-Stratified Disproportionality (Global, Strictly Urothelial_Bladder_Only, and
Strictly Cholangiocarcinoma_Biliary_Only), INDI_DRUG_SEQ-to-PS Linkage & Competing-Cancer
Adjudication Audit, Strictly Disjoint Head-to-Head & DDI Contrasts with THER Overlap
Verification (All-Endpoints & Start-Only Denominators), Temporal Weber/Notoriety Trends,
and Verbatim 2025-2026 NIH DailyMed SPL XML Label Audit (with <versionNumber> Verification)
for FGFR3-Targeted Oncology Therapy (Erdafitinib vs. Pemigatinib, Futibatinib, Infigratinib,
and Enfortumab Vedotin).
"""

from __future__ import annotations

import datetime as dt
import json
import math
import os
import re
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
QDE_DIR = Path(os.environ.get("FAERS_CACHE_DIR", str(CACHE_DIR / "qde")))
LABEL_DIR = CACHE_DIR / "labels"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
QDE_DIR.mkdir(parents=True, exist_ok=True)
LABEL_DIR.mkdir(parents=True, exist_ok=True)

QUARTERS: list[str] = [
    f"{yr}q{q}"
    for yr in range(2020, 2027)
    for q in range(1, 5)
    if not (yr == 2026 and q == 4)
]

# Five focal clinical drugs (matched against uppercase DRUGNAME / PROD_AI; Primary Suspect ROLE_COD == 'PS')
DRUG_PATTERNS: dict[str, re.Pattern[str]] = {
    "erdafitinib": re.compile(r"\b(ERDAFITINIB|BALVERSA|JNJ-?42756493)\b"),
    "pemigatinib": re.compile(r"\b(PEMIGATINIB|PEMAZYRE|INCB-?0?54828)\b"),
    "futibatinib": re.compile(r"\b(FUTIBATINIB|LYTGOBI|TAS-?120)\b"),
    "infigratinib": re.compile(r"\b(INFIGRATINIB|TRUSELTIQ|BGJ-?398|NVP-?BGJ398)\b"),
    "enfortumab_vedotin": re.compile(r"\b(ENFORTUMAB|PADCEV|ASG-?22ME)\b"),
}

# Pre-approval FGFR3-selective investigational tracers (for transparency count only)
INVESTIGATIONAL_PATTERNS: dict[str, re.Pattern[str]] = {
    "dabogratinib_tyra300": re.compile(r"\b(DABOGRATINIB|TYRA-?300)\b"),
    "vepugratinib_loxo435": re.compile(r"\b(VEPUGRATINIB|LOXO-?435|LY-?3866288)\b"),
}

# Co-medications for strictly disjoint DDI & sequencing contrasts (any role: PS/SS/C/I)
COMED_PATTERNS: dict[str, re.Pattern[str]] = {
    # FDA Table 3-2 Strong & Moderate CYP2C9 and CYP3A4 Inhibitors (per BALVERSA Section 7)
    "cyp2c9_3a4_inhibitor": re.compile(
        r"\b(FLUCONAZOLE|DIFLUCAN|AMIODARONE|MICONAZOLE|VORICONAZOLE|VFEND|"
        r"ITRACONAZOLE|SPORANOX|KETOCONAZOLE|POSACONAZOLE|NOXAFIL|"
        r"CLARITHROMYCIN|BIAXIN|RITONAVIR|NORVIR|PAXLOVID|NIRMATRELVIR|COBICISTAT|"
        r"DILTIAZEM|CARDIZEM|VERAPAMIL|ERYTHROMYCIN|APREPITANT|EMEND|"
        r"CIPROFLOXACIN|CYCLOSPORINE|CICLOSPORIN|ISAVUCONAZOLE|FLUVOXAMINE|SULFAMETHOXAZOLE)\b"
    ),
    # Strict CYP2C9 moderate/strong inhibitors subset (fluconazole, amiodarone, miconazole, voriconazole, sulfamethoxazole)
    "cyp2c9_inhibitor": re.compile(
        r"\b(FLUCONAZOLE|DIFLUCAN|AMIODARONE|MICONAZOLE|VORICONAZOLE|VFEND|SULFAMETHOXAZOLE|FLUVOXAMINE)\b"
    ),
    # Phosphate binders (protopathic / confounding-by-indication co-reporting positive control!)
    "phosphate_binder": re.compile(
        r"\b(SEVELAMER|RENVELA|RENAGEL|LANTHANUM CARBONATE|FOSRENOL|"
        r"CALCIUM ACETATE|PHOSLO|PHOSLYRA|SUCROFERRIC OXYHYDROXIDE|VELPHORO|"
        r"FERRIC CITRATE|AURYXIA|ALUMINIUM HYDROXIDE|ALUMINUM HYDROXIDE)\b"
    ),
    # Enfortumab vedotin co-reporting / sequencing
    "ev_comed": re.compile(r"\b(ENFORTUMAB|PADCEV|ASG-?22ME)\b"),
    # Immune checkpoint inhibitors (1L EV+Pembro or post-ICI sequencing per EV-302 / THOR)
    "ici": re.compile(
        r"\b(PEMBROLIZUMAB|KEYTRUDA|NIVOLUMAB|OPDIVO|ATEZOLIZUMAB|TECENTRIQ|"
        r"AVELUMAB|BAVENCIO|DURVALUMAB|IMFINZI|IPILIMUMAB|YERVOY)\b"
    ),
    # Negative control co-medication (statins — no FGFR1/phosphate/RPED pharmacological interaction)
    "statin_negctrl": re.compile(
        r"\b(ATORVASTATIN|LIPITOR|ROSUVASTATIN|CRESTOR|SIMVASTATIN|ZOCOR|"
        r"PRAVASTATIN|PITAVASTATIN|LOVASTATIN)\b"
    ),
}

# Strictly Mutually Disjoint Cancer-Only Indication Strata (zero overlap; excludes non-malignant/procedure/generic hepatobiliary terms!)
UROTHELIAL_INCLUDE_RE = re.compile(
    r"(UROTHELIAL (CARCINOMA|CANCER|NEOPLASM|TUMOUR|TUMOR|MALIGNANCY)|"
    r"\bBLADDER CANCER|\bBLADDER CARCINOMA|\bBLADDER NEOPLASM|"
    r"\bBLADDER TRANSITIONAL CELL|TRANSITIONAL CELL CARCINOMA|TRANSITIONAL CELL CANCER|"
    r"CARCINOMA OF BLADDER|MALIGNANT NEOPLASM OF (BLADDER|URINARY BLADDER|RENAL PELVIS|URETER|URETHRA)|"
    r"URETERIC CANCER|URETER CANCER|URETHRAL CANCER|RENAL PELVIS CANCER|RENAL PELVIS CARCINOMA|"
    r"UPPER TRACT UROTHELIAL|MUSCLE INVASIVE BLADDER|NON-MUSCLE INVASIVE BLADDER|"
    r"METASTATIC BLADDER|URINARY BLADDER (CANCER|CARCINOMA|NEOPLASM|TUMOUR|TUMOR))"
)
UROTHELIAL_EXCLUDE_RE = re.compile(
    r"(CHOLANGIOCARCINOMA|BILE DUCT|BILIARY|GALLBLADDER|HEPATOCELLULAR|LIVER CANCER|"
    r"NON[- ]?SMALL CELL LUNG|LUNG CANCER|LUNG ADENOCARCINOMA|\bNSCLC\b|\bSCLC\b|"
    r"RENAL CELL|KIDNEY CANCER|PROSTATE CANCER|BREAST CANCER|COLORECTAL|COLON CANCER|RECTAL CANCER|"
    r"GASTRIC CANCER|PANCREATIC|MELANOMA|OVARIAN|ENDOMETRIAL|CERVICAL CANCER|THYROID CANCER|"
    r"LEUKAEMIA|LEUKEMIA|LYMPHOMA|MYELOMA|GLIOBLASTOMA|GLIOMA|SARCOMA|MESOTHELIOMA|"
    r"HEAD AND NECK|BENIGN|CYSTITIS|OVERACTIVE BLADDER|BLADDER PAIN|URINARY INCONTINENCE|"
    r"NEUROGENIC BLADDER|BLADDER OUTLET|INTERSTITIAL CYSTITIS|TOXICITY ATTENUATION|"
    r"HAEMORRHAGE|HEMORRHAGE|SUSPENSION|ATONIC|HYPOTONIC|RUPTURE|POLYP|PROLAPSE|DIVERTICULUM|"
    r"CALCULUS|FISTULA|ATROPHY|ABSCESS|VARICES|OPERATION|PROCEDURE|SURGERY|METASTASES TO (BLADDER|URINARY BLADDER))"
)

BILIARY_INCLUDE_RE = re.compile(
    r"(CHOLANGIOCARCINOMA|BILE DUCT (CANCER|CARCINOMA|NEOPLASM|ADENOCARCINOMA)|"
    r"BILIARY TRACT (CANCER|CARCINOMA|NEOPLASM|ADENOCARCINOMA|MALIGNANCY)|"
    r"\bBILIARY (CANCER|CARCINOMA|NEOPLASM|ADENOCARCINOMA)|"
    r"GALLBLADDER (CANCER|CARCINOMA|NEOPLASM|ADENOCARCINOMA)|"
    r"AMPULLARY (CANCER|CARCINOMA|ADENOCARCINOMA|NEOPLASM)|KLATSKIN)"
)
BILIARY_EXCLUDE_RE = re.compile(
    r"(UROTHELIAL|\bBLADDER CANCER|\bBLADDER CARCINOMA|URETERIC CANCER|TRANSITIONAL CELL|"
    r"HEPATOCELLULAR|HEPATOBILIARY|NON[- ]?SMALL CELL LUNG|LUNG CANCER|\bNSCLC\b|\bSCLC\b|"
    r"RENAL CELL|PROSTATE CANCER|BREAST CANCER|COLORECTAL|COLON CANCER|RECTAL CANCER|"
    r"GASTRIC CANCER|PANCREATIC|MELANOMA|OVARIAN|ENDOMETRIAL|THYROID CANCER|"
    r"LEUKAEMIA|LEUKEMIA|LYMPHOMA|MYELOMA|GLIOBLASTOMA|SARCOMA|BENIGN|"
    r"CHOLECYSTITIS|CHOLELITHIASIS|CHOLANGITIS|PRIMARY BILIARY|"
    r"BILIARY TRACT (DISORDER|INFECTION|OPERATION|DILATION|PROCEDURE|OBSTRUCTION|STENOSIS|INJURY)|"
    r"METASTASES TO BILIARY|POLYP|CHOLESTASIS|BILE DUCT (STONE|OBSTRUCTION|STENOSIS|INJURY|DILATION))"
)

# Mechanistically defined MedDRA Preferred Term (PT) clusters
AE_CLUSTERS: dict[str, set[str]] = {
    "hyperphosphatemia": {
        "HYPERPHOSPHATAEMIA", "BLOOD PHOSPHORUS INCREASED", "PHOSPHATE METABOLISM DISORDER",
    },
    "soft_tissue_calcification": {
        "CALCINOSIS", "CALCIPHYLAXIS", "CALCIFICATION", "VASCULAR CALCIFICATION",
        "CORNEAL DEPOSITS", "NEPHROCALCINOSIS", "METASTATIC CALCIFICATION",
        "SOFT TISSUE CALCIFICATION", "CALCINOSIS CUTIS", "TUMORAL CALCINOSIS",
        "ECTOPIC CALCIFICATION", "CALCIFICATION METASTATIC",
    },
    "strict_rped_csr": {
        "CENTRAL SEROUS CHORIORETINOPATHY", "DETACHMENT OF RETINAL PIGMENT EPITHELIUM",
        "RETINAL DETACHMENT", "RETINAL PIGMENT EPITHELIOPATHY", "CHORIORETINOPATHY",
        "SEROUS RETINOPATHY", "SUBRETINAL FLUID", "MACULAR OEDEMA", "MACULOPATHY",
        "RETINAL OEDEMA", "RETINOPATHY", "SEROUS RETINAL DETACHMENT",
    },
    "broad_ocular_visual": {
        "CENTRAL SEROUS CHORIORETINOPATHY", "DETACHMENT OF RETINAL PIGMENT EPITHELIUM",
        "RETINAL DETACHMENT", "RETINAL PIGMENT EPITHELIOPATHY", "CHORIORETINOPATHY",
        "SEROUS RETINOPATHY", "SUBRETINAL FLUID", "MACULAR OEDEMA", "MACULOPATHY",
        "RETINAL OEDEMA", "RETINOPATHY", "SEROUS RETINAL DETACHMENT",
        "VISION BLURRED", "VISUAL IMPAIRMENT", "VISUAL ACUITY REDUCED", "METAMORPHOPSIA",
        "SCOTOMA", "DRY EYE", "KERATITIS", "CORNEAL DISORDER", "CORNEAL EROSION",
        "ULCERATIVE KERATITIS", "CONJUNCTIVITIS", "BLEPHARITIS", "LACRIMATION INCREASED",
        "TRICHIASIS", "OCULAR TOXICITY",
    },
    "dry_eye_keratitis": {
        "DRY EYE", "KERATITIS", "CORNEAL DISORDER", "CORNEAL EROSION",
        "ULCERATIVE KERATITIS", "CONJUNCTIVITIS", "BLEPHARITIS", "LACRIMATION INCREASED",
        "TRICHIASIS", "EYE IRRITATION", "OCULAR TOXICITY", "PUNCTATE KERATITIS",
    },
    "nail_onycholysis": {
        "ONYCHOLYSIS", "NAIL DISORDER", "PARONYCHIA", "NAIL DISCOLOURATION",
        "NAIL DYSTROPHY", "ONYCHOMADESIS", "NAIL BED DISORDER", "NAIL TOXICITY",
        "ONYCHOCLASIS", "NAIL INFECTION", "NAIL RIDGING", "NAIL GROWTH ABNORMAL",
    },
    "stomatitis_mucositis": {
        "STOMATITIS", "MUCOSAL INFLAMMATION", "MOUTH ULCERATION", "DRY MOUTH",
        "DYSGEUSIA", "APHTHOUS ULCER", "ORAL PAIN", "GLOSSODYNIA", "DYSPHONIA",
    },
    "ppe_hand_foot_skin": {
        "PALMAR-PLANTAR ERYTHRODYSAESTHESIA SYNDROME", "DRY SKIN", "SKIN FISSURES",
        "HYPERKERATOSIS", "SKIN EXFOLIATION", "ALOPECIA", "RASH", "RASH MACULO-PAPULAR",
        "PRURITUS", "STEVENS-JOHNSON SYNDROME", "TOXIC EPIDERMAL NECROLYSIS",
        "DRUG REACTION WITH EOSINOPHILIA AND SYSTEMIC SYMPTOMS", "DERMATITIS",
    },
    "strict_ppe_hand_foot": {
        "PALMAR-PLANTAR ERYTHRODYSAESTHESIA SYNDROME", "SKIN FISSURES", "HYPERKERATOSIS", "DRY SKIN",
    },
    "severe_cutaneous_scar": {
        "STEVENS-JOHNSON SYNDROME", "TOXIC EPIDERMAL NECROLYSIS",
        "DRUG REACTION WITH EOSINOPHILIA AND SYSTEMIC SYMPTOMS", "BULLOUS DERMATITIS",
        "SKIN NECROSIS", "ERYTHEMA MULTIFORME", "DERMATITIS EXFOLIATIVE",
    },
    "electrolyte_hyponatremia": {
        "HYPONATRAEMIA", "BLOOD SODIUM DECREASED", "HYPOPHOSPHATAEMIA",
        "BLOOD PHOSPHORUS DECREASED", "HYPOMAGNESAEMIA", "HYPOCALCAEMIA",
    },
    "renal_aki": {
        "ACUTE KIDNEY INJURY", "RENAL FAILURE", "RENAL IMPAIRMENT",
        "BLOOD CREATININE INCREASED", "CHRONIC KIDNEY DISEASE", "NEPHROTOXICITY",
        "GLOMERULAR FILTRATION RATE DECREASED",
    },
    "hepatotoxicity_dili": {
        "ALANINE AMINOTRANSFERASE INCREASED", "ASPARTATE AMINOTRANSFERASE INCREASED",
        "HEPATOTOXICITY", "DRUG-INDUCED LIVER INJURY", "HEPATITIS", "HEPATIC FUNCTION ABNORMAL",
        "TRANSAMINASES INCREASED", "HYPERBILIRUBINAEMIA", "BLOOD BILIRUBIN INCREASED",
        "HEPATIC FAILURE", "ACUTE HEPATIC FAILURE", "CHOLESTASIS", "LIVER INJURY",
        "HEPATIC ENZYME INCREASED",
    },
    "neuropathy_hyperglycemia_ev": {
        "PERIPHERAL SENSORY NEUROPATHY", "NEUROPATHY PERIPHERAL", "PERIPHERAL MOTOR NEUROPATHY",
        "POLYNEUROPATHY", "PARAESTHESIA", "HYPERGLYCAEMIA", "DIABETIC KETOACIDOSIS",
        "BLOOD GLUCOSE INCREASED",
    },
    "peripheral_neuropathy_only": {
        "PERIPHERAL SENSORY NEUROPATHY", "NEUROPATHY PERIPHERAL", "PERIPHERAL MOTOR NEUROPATHY",
        "POLYNEUROPATHY", "PARAESTHESIA",
    },
    "hyperglycemia_dka_only": {
        "HYPERGLYCAEMIA", "DIABETIC KETOACIDOSIS", "BLOOD GLUCOSE INCREASED",
    },
    "ild_pneumonitis": {
        "INTERSTITIAL LUNG DISEASE", "PNEUMONITIS", "PULMONARY FIBROSIS",
        "LUNG INFILTRATION", "ACUTE RESPIRATORY DISTRESS SYNDROME", "ORGANISING PNEUMONIA",
    },
    "efficacy_loss_progression": {
        "DRUG INEFFECTIVE", "DISEASE PROGRESSION", "MALIGNANT NEOPLASM PROGRESSION",
        "THERAPEUTIC RESPONSE DECREASED", "THERAPEUTIC PRODUCT EFFECT DECREASED",
        "NEOPLASM PROGRESSION",
    },
}


def openfda_count_fallback(search_expr: str) -> int:
    """OpenFDA count helper explicitly separating NOT_FOUND->0 from real API/endpoint failures."""
    r = requests.get(
        "https://api.fda.gov/drug/event.json",
        params={"search": search_expr, "limit": 1},
        timeout=20,
    )
    if r.status_code == 404:
        payload = r.json()
        code = (payload.get("error") or {}).get("code", "")
        if code == "NOT_FOUND":
            return 0
        raise RuntimeError(f"OpenFDA 404 non-NOT_FOUND error: {payload}")
    if r.status_code != 200:
        raise RuntimeError(f"OpenFDA HTTP {r.status_code}: {r.text[:200]}")
    return int(r.json().get("meta", {}).get("results", {}).get("total", 0))


def ensure_qde_zips() -> list[Path]:
    paths: list[Path] = []
    for q in QUARTERS:
        zp = QDE_DIR / f"faers_ascii_{q}.zip"
        if not zp.exists() or zp.stat().st_size < 1_000_000:
            url = f"https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"
            print(f"Downloading official FDA FAERS ASCII {q}...")
            with requests.get(url, stream=True, timeout=180) as r:
                r.raise_for_status()
                with zp.open("wb") as fh:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            fh.write(chunk)
        paths.append(zp)
    return paths


def parse_age_years(age_str: str, unit_str: str) -> float | None:
    if not age_str:
        return None
    try:
        val = float(age_str)
    except ValueError:
        return None
    u = unit_str.strip().upper()
    if u in {"YR", ""}:
        yrs = val
    elif u == "DEC":
        yrs = val * 10.0
    elif u == "MON":
        yrs = val / 12.0
    elif u == "WK":
        yrs = val / 52.1775
    elif u == "DY":
        yrs = val / 365.25
    elif u == "HR":
        yrs = val / 8766.0
    else:
        return None
    return yrs if 0.0 <= yrs <= 120.0 else None


def parse_date_int(dt_str: str) -> int | None:
    s = dt_str.strip()
    if len(s) != 8 or not s.isdigit():
        return None
    try:
        dt.date(int(s[:4]), int(s[4:6]), int(s[6:8]))
    except ValueError:
        return None
    return int(s)


def compute_ror_fisher(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Exact 2x2 ROR (95% CI), IC025 normal approximation, and two-sided Fisher's exact p.
    Suppresses Haldane a=0/c=0 inflation by returning None when any cell is 0.
    """
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    n_drug = a + b
    rate_pct = round(100.0 * a / n_drug, 2) if n_drug > 0 else 0.0
    n_total = a + b + c + d
    exp_a = ((a + b) * (a + c)) / n_total if n_total > 0 else 0.0
    ic = math.log2((a + 0.5) / (exp_a + 0.5)) if exp_a >= 0 else 0.0
    ic_sd = math.sqrt(1.0 / (a + 0.5) + 1.0 / (exp_a + 0.5)) / math.log(2.0)
    ic025 = round(ic - 1.96 * ic_sd, 3)

    if a == 0 or b == 0 or c == 0 or d == 0:
        return {
            "a": a, "b": b, "c": c, "d": d,
            "n_drug": n_drug, "rate_pct": rate_pct,
            "ror": None, "ci_lo": None, "ci_hi": None,
            "ic025": ic025, "fisher_p": float(pval),
        }
    ror = (a * d) / (b * c)
    se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    ci_lo = math.exp(math.log(ror) - 1.96 * se)
    ci_hi = math.exp(math.log(ror) + 1.96 * se)
    return {
        "a": a, "b": b, "c": c, "d": d,
        "n_drug": n_drug, "rate_pct": rate_pct,
        "ror": round(ror, 2), "ci_lo": round(ci_lo, 2), "ci_hi": round(ci_hi, 2),
        "ic025": ic025, "fisher_p": float(pval),
    }


def find_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    for n in zf.namelist():
        bn = n.split("/")[-1].upper()
        if bn.startswith(prefix) and bn.endswith(".TXT"):
            return n
    return None


def fetch_dailymed_labels() -> pd.DataFrame:
    """Download verbatim latest 2025-2026 NIH DailyMed SPL XML labels with strict <versionNumber>
    verification on cache reuse.
    """
    targets = [
        ("erdafitinib", "BALVERSA", "BALVERSA"),
        ("pemigatinib", "PEMAZYRE", "PEMAZYRE"),
        ("futibatinib", "LYTGOBI", "LYTGOBI"),
        ("enfortumab_vedotin", "PADCEV", "PADCEV"),
    ]
    ns = {"hl7": "urn:hl7-org:v3"}
    rows = []

    for drug_key, brand, qterm in targets:
        meta_file = LABEL_DIR / f"{drug_key}_meta.json"
        xml_file = LABEL_DIR / f"{drug_key}.xml"

        need_fetch = True
        if xml_file.exists() and meta_file.exists():
            # Strict <versionNumber> integrity verification on cache reuse!
            try:
                cached_meta = json.loads(meta_file.read_text(encoding="utf-8"))
                cached_root = ET.fromstring(xml_file.read_bytes())
                vn_el = cached_root.find("hl7:versionNumber", ns)
                xml_ver = str(vn_el.attrib.get("value", "")) if vn_el is not None else ""
                meta_ver = str(cached_meta.get("spl_version", ""))
                if xml_ver and meta_ver and xml_ver == meta_ver:
                    need_fetch = False
            except Exception:
                need_fetch = True

        if need_fetch:
            r = requests.get(
                "https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json",
                params={"drug_name": qterm, "pagesize": 10},
                timeout=30,
            )
            r.raise_for_status()
            hits = r.json().get("data", [])
            chosen = None
            for h in hits:
                t = (h.get("title") or "").upper()
                if brand in t:
                    chosen = h
                    break
            if not chosen and hits:
                chosen = hits[0]
            if not chosen:
                rows.append({"drug": drug_key, "brand": brand, "setid": "", "spl_version": "", "published_date": "", "has_boxed_warning": False})
                continue
            setid = chosen["setid"]
            xr = requests.get(f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml", timeout=45)
            xr.raise_for_status()
            root_dl = ET.fromstring(xr.content)
            vn_el = root_dl.find("hl7:versionNumber", ns)
            xml_ver = str(vn_el.attrib.get("value", "")) if vn_el is not None else ""
            if xml_ver and str(chosen.get("spl_version", "")) != xml_ver:
                chosen["spl_version"] = xml_ver
            meta_file.write_text(json.dumps(chosen, indent=2), encoding="utf-8")
            xml_file.write_bytes(xr.content)
            time.sleep(0.25)

        meta = json.loads(meta_file.read_text(encoding="utf-8"))
        root = ET.fromstring(xml_file.read_bytes())
        vn_el = root.find("hl7:versionNumber", ns)
        xml_ver = str(vn_el.attrib.get("value", "")) if vn_el is not None else ""
        assert xml_ver == str(meta.get("spl_version", "")), f"SPL <versionNumber> mismatch for {brand}: {xml_ver} vs {meta.get('spl_version')}"

        def get_sec_text(loinc_code: str) -> str:
            for sec in root.findall(".//hl7:section", ns):
                code = sec.find("hl7:code", ns)
                if code is not None and code.attrib.get("code") == loinc_code:
                    titles = ["".join(t.itertext()).strip() for t in sec.findall(".//hl7:title", ns)]
                    txt = " ".join(" ".join(sec.itertext()).split())
                    return (" | ".join(t for t in titles if t)[:400] + " || " + txt[:1400]).strip()
            return ""

        boxed = get_sec_text("34066-1")
        sec1 = get_sec_text("34067-9")
        sec5 = get_sec_text("43685-7")
        sec7 = get_sec_text("34073-7")
        sec14 = get_sec_text("34092-7")
        eff = ""
        et_el = root.find("hl7:effectiveTime", ns)
        if et_el is not None:
            eff = et_el.attrib.get("value", "")

        rows.append(
            {
                "drug": drug_key,
                "brand": brand,
                "setid": meta.get("setid", ""),
                "spl_version": xml_ver,
                "published_date": meta.get("published_date", ""),
                "effective_time": eff,
                "title": meta.get("title", ""),
                "has_boxed_warning": bool(boxed),
                "boxed_warning_excerpt": boxed[:600],
                "section_1_indications": sec1[:700],
                "section_5_warnings": sec5[:900],
                "section_7_ddis": sec7[:900],
                "section_14_clinical": sec14[:500],
            }
        )
    ldf = pd.DataFrame(rows)
    ldf.to_csv(BASE_DIR / "faers_fgfr3_label_audit.csv", index=False)
    return ldf


def main() -> None:
    zips = ensure_qde_zips()
    print(f"=== Module 3: Scanning {len(zips)} Official FDA FAERS ASCII Quarters ({QUARTERS[0]}..{QUARTERS[-1]}) ===")

    # PASS 1: Global latest-version caseid deduplication + FDA DELET purge
    deleted_cases: set[str] = set()
    # caseid -> (caseversion, fda_dt, primaryid, quarter_idx, year, age_yrs, sex, country)
    latest_case: dict[str, tuple[int, int, int, int, int, float | None, str, str]] = {}

    for qi, zp in enumerate(zips):
        yr_q = int(QUARTERS[qi][:4])
        with zipfile.ZipFile(zp) as zf:
            for n in zf.namelist():
                if "DELET" in n.upper() and n.lower().endswith(".txt"):
                    with zf.open(n) as fh:
                        for raw in fh:
                            cid = raw.decode("utf-8", errors="ignore").strip()
                            if cid and cid.isdigit():
                                deleted_cases.add(cid)
            demo_name = find_member(zf, "DEMO")
            if not demo_name:
                continue
            with zf.open(demo_name) as fh:
                hdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").lower().split("$")
                idx_pid = hdr.index("primaryid")
                idx_cid = hdr.index("caseid")
                idx_ver = hdr.index("caseversion")
                idx_fdt = hdr.index("fda_dt")
                idx_age = hdr.index("age") if "age" in hdr else -1
                idx_ageu = hdr.index("age_cod") if "age_cod" in hdr else -1
                idx_sex = hdr.index("sex") if "sex" in hdr else -1
                idx_cty = hdr.index("reporter_country") if "reporter_country" in hdr else -1

                for raw in fh:
                    parts = raw.decode("utf-8", errors="ignore").rstrip("\r\n").split("$")
                    if len(parts) <= max(idx_pid, idx_cid, idx_ver, idx_fdt):
                        continue
                    cid = parts[idx_cid]
                    try:
                        pid = int(parts[idx_pid])
                        ver = int(parts[idx_ver]) if parts[idx_ver].isdigit() else 0
                        fdt = int(parts[idx_fdt]) if parts[idx_fdt].isdigit() else 0
                    except ValueError:
                        continue
                    prev = latest_case.get(cid)
                    if prev is None or (ver, fdt, pid) > (prev[0], prev[1], prev[2]):
                        age_v = parse_age_years(parts[idx_age], parts[idx_ageu]) if (idx_age >= 0 and idx_ageu >= 0 and len(parts) > max(idx_age, idx_ageu)) else None
                        sex_v = parts[idx_sex].strip().upper() if (idx_sex >= 0 and len(parts) > idx_sex) else ""
                        cty_v = parts[idx_cty].strip().upper() if (idx_cty >= 0 and len(parts) > idx_cty) else ""
                        latest_case[cid] = (ver, fdt, pid, qi, yr_q, age_v, sex_v, cty_v)

    n_before_delet = len(latest_case)
    n_delet_matched = 0
    for cid in deleted_cases:
        if latest_case.pop(cid, None) is not None:
            n_delet_matched += 1

    valid_pids: dict[int, tuple[int, int, float | None, str, str]] = {}
    for cid, (ver, fdt, pid, qi, yr_q, age_v, sex_v, cty_v) in latest_case.items():
        valid_pids[pid] = (qi, yr_q, age_v, sex_v, cty_v)

    n_global = len(valid_pids)
    print(
        f"Pass 1 complete: {n_global:,} unique deduplicated cases "
        f"({n_delet_matched:,} matched cases purged from {len(deleted_cases):,} FDA DELET IDs; pre-purge {n_before_delet:,})"
    )
    del latest_case

    # PASS 2: Stream DRUG, INDI, REAC, OUTC, THER per quarter for valid_pids only!
    # Track:
    # - focal drug PS cases & exact PS drug_seq sets (for INDI_DRUG_SEQ linkage & THER overlap!)
    # - co-med exposure & exact co-med drug_seq sets (for focal drug cases only!)
    # - urothelial & biliary mutually disjoint strata (with competing-cancer adjudication counters!)
    # - AE cluster membership per case (all cases for Global/Urothelial/Biliary RORs!)
    # - outcomes (DE, HO) for focal drug cases & strata
    drug_ps_cases: dict[str, set[int]] = {d: set() for d in DRUG_PATTERNS}
    drug_ps_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    inv_any_cases: dict[str, set[int]] = {d: set() for d in INVESTIGATIONAL_PATTERNS}

    # For DDI + THER audit: store co-med seqs for cases where erdafitinib (or any focal drug) is PS or SS
    erda_any_cases: set[int] = set()
    comed_cases: dict[str, set[int]] = {k: set() for k in COMED_PATTERNS}
    comed_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))

    # Indication classification
    uro_cases: set[int] = set()
    biliary_cases: set[int] = set()
    # Audit competing-cancer exclusions & INDI_DRUG_SEQ linkage for focal PS drugs
    indi_audit: dict[str, Counter] = {d: Counter() for d in DRUG_PATTERNS}
    focal_indi_terms: dict[str, Counter] = {d: Counter() for d in DRUG_PATTERNS}

    # AE cluster hits per stratum
    ae_global_counts: Counter = Counter()
    ae_uro_counts: Counter = Counter()
    ae_biliary_counts: Counter = Counter()
    # Store per-case AE cluster bitmask or sets ONLY for focal drug PS/SS cases!
    focal_case_aes: dict[int, set[str]] = defaultdict(set)
    focal_case_outc: dict[int, set[str]] = defaultdict(set)
    # THER dates for focal erdafitinib cases: pid -> dsg_drug_seq -> (start_dt, end_dt)
    focal_ther: dict[int, dict[str, tuple[int | None, int | None]]] = defaultdict(dict)

    # Pre-build PT -> cluster list lookup for ultra-fast O(1) REAC scanning
    pt_to_clusters: dict[str, list[str]] = defaultdict(list)
    for cname, pts in AE_CLUSTERS.items():
        for pt in pts:
            pt_to_clusters[pt].append(cname)

    # Audit ROLE_COD == 'DN' (Drug Not Administered) rows excluded across all scanned & valid deduplicated rows
    dn_rows_all_scanned = 0
    dn_rows_valid_excluded = 0

    for qi, zp in enumerate(zips):
        with zipfile.ZipFile(zp) as zf:
            # 1) DRUG table
            drug_name = find_member(zf, "DRUG")
            q_focal_pids: set[int] = set()
            q_pid_ps_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
            q_pid_comeds: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))

            if drug_name:
                with zf.open(drug_name) as fh:
                    hdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_seq = hdr.index("drug_seq")
                    i_role = hdr.index("role_cod")
                    i_dn = hdr.index("drugname")
                    i_ai = hdr.index("prod_ai") if "prod_ai" in hdr else -1
                    max_i = max(i_pid, i_seq, i_role, i_dn, i_ai)

                    for raw in fh:
                        parts = raw.decode("utf-8", errors="ignore").rstrip("\r\n").split("$")
                        if len(parts) <= max_i:
                            continue
                        role = parts[i_role].strip().upper()
                        if role == "DN":
                            dn_rows_all_scanned += 1
                        try:
                            pid = int(parts[i_pid])
                        except ValueError:
                            continue
                        vinfo = valid_pids.get(pid)
                        if vinfo is None or vinfo[0] != qi:
                            continue
                        # Strictly exclude FDA ROLE_COD == 'DN' (Drug Not Administered) from focal & comedication matching!
                        if role == "DN":
                            dn_rows_valid_excluded += 1
                            continue
                        seq = parts[i_seq].strip()
                        dn_txt = parts[i_dn].upper()
                        if i_ai >= 0 and parts[i_ai]:
                            dn_txt = dn_txt + " " + parts[i_ai].upper()

                        for dk, pat in DRUG_PATTERNS.items():
                            if pat.search(dn_txt):
                                if role == "PS":
                                    drug_ps_cases[dk].add(pid)
                                    q_pid_ps_seqs[pid][dk].add(seq)
                                    drug_ps_seqs[pid][dk].add(seq)
                                    q_focal_pids.add(pid)
                                if dk == "erdafitinib":
                                    erda_any_cases.add(pid)

                        for ik, ipat in INVESTIGATIONAL_PATTERNS.items():
                            if ipat.search(dn_txt):
                                inv_any_cases[ik].add(pid)

                        for ck, cpat in COMED_PATTERNS.items():
                            if cpat.search(dn_txt):
                                q_pid_comeds[pid][ck].add(seq)

            # Retain co-med records only for focal PS/erdafitinib cases (keeps memory tiny!)
            for pid, cdict in q_pid_comeds.items():
                if pid in q_focal_pids or pid in erda_any_cases:
                    for ck, seqs in cdict.items():
                        comed_cases[ck].add(pid)
                        comed_seqs[pid][ck].update(seqs)

            # 2) INDI table (strictly mutually disjoint Urothelial_Bladder_Only vs Cholangiocarcinoma_Biliary_Only + INDI_DRUG_SEQ audit)
            indi_name = find_member(zf, "INDI")
            q_uro_inc: set[int] = set()
            q_uro_exc: set[int] = set()
            q_bil_inc: set[int] = set()
            q_bil_exc: set[int] = set()
            q_focal_indi_rows: dict[int, list[tuple[str, str]]] = defaultdict(list)

            if indi_name:
                with zf.open(indi_name) as fh:
                    hdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_dseq = hdr.index("indi_drug_seq")
                    i_pt = hdr.index("indi_pt")
                    max_i = max(i_pid, i_dseq, i_pt)

                    for raw in fh:
                        parts = raw.decode("utf-8", errors="ignore").rstrip("\r\n").split("$")
                        if len(parts) <= max_i:
                            continue
                        try:
                            pid = int(parts[i_pid])
                        except ValueError:
                            continue
                        vinfo = valid_pids.get(pid)
                        if vinfo is None or vinfo[0] != qi:
                            continue
                        pt = parts[i_pt].strip().upper()
                        if not pt:
                            continue
                        if UROTHELIAL_INCLUDE_RE.search(pt):
                            q_uro_inc.add(pid)
                        if UROTHELIAL_EXCLUDE_RE.search(pt):
                            q_uro_exc.add(pid)
                        if BILIARY_INCLUDE_RE.search(pt):
                            q_bil_inc.add(pid)
                        if BILIARY_EXCLUDE_RE.search(pt):
                            q_bil_exc.add(pid)
                        if pid in q_focal_pids:
                            q_focal_indi_rows[pid].append((parts[i_dseq].strip(), pt))

            q_uro_pure = q_uro_inc - q_uro_exc
            q_bil_pure = (q_bil_inc - q_bil_exc) - q_uro_pure
            uro_cases.update(q_uro_pure)
            biliary_cases.update(q_bil_pure)

            # Audit INDI_DRUG_SEQ-to-PS linkage & competing-cancer exclusions for focal PS drugs
            for pid in q_focal_pids:
                rows_i = q_focal_indi_rows.get(pid, [])
                for dk, pseqs in q_pid_ps_seqs[pid].items():
                    for _, pt in rows_i:
                        focal_indi_terms[dk][pt] += 1
                    has_uro_any = pid in q_uro_inc
                    has_uro_pure = pid in q_uro_pure
                    has_bil_any = pid in q_bil_inc
                    has_bil_pure = pid in q_bil_pure
                    if has_uro_any and not has_uro_pure:
                        indi_audit[dk]["uro_excluded_competing_or_benign"] += 1
                    if has_bil_any and not has_bil_pure:
                        indi_audit[dk]["bil_excluded_competing_or_benign"] += 1
                    if has_uro_pure:
                        indi_audit[dk]["uro_pure_total"] += 1
                        linked_ps = any((dseq in pseqs) and bool(UROTHELIAL_INCLUDE_RE.search(pt)) for dseq, pt in rows_i)
                        if linked_ps:
                            indi_audit[dk]["uro_pure_ps_seq_linked"] += 1
                    if has_bil_pure:
                        indi_audit[dk]["bil_pure_total"] += 1
                        linked_ps = any((dseq in pseqs) and bool(BILIARY_INCLUDE_RE.search(pt)) for dseq, pt in rows_i)
                        if linked_ps:
                            indi_audit[dk]["bil_pure_ps_seq_linked"] += 1

            # 3) REAC table
            reac_name = find_member(zf, "REAC")
            if reac_name:
                q_case_clusters: dict[int, set[str]] = defaultdict(set)
                with zf.open(reac_name) as fh:
                    hdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_pt = hdr.index("pt")
                    max_i = max(i_pid, i_pt)
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="ignore").rstrip("\r\n").split("$")
                        if len(parts) <= max_i:
                            continue
                        try:
                            pid = int(parts[i_pid])
                        except ValueError:
                            continue
                        vinfo = valid_pids.get(pid)
                        if vinfo is None or vinfo[0] != qi:
                            continue
                        pt = parts[i_pt].strip().upper()
                        cl_list = pt_to_clusters.get(pt)
                        if cl_list:
                            q_case_clusters[pid].update(cl_list)

                for pid, clset in q_case_clusters.items():
                    is_u = pid in q_uro_pure
                    is_b = pid in q_bil_pure
                    is_f = (pid in q_focal_pids) or (pid in erda_any_cases)
                    for cname in clset:
                        ae_global_counts[cname] += 1
                        if is_u:
                            ae_uro_counts[cname] += 1
                        if is_b:
                            ae_biliary_counts[cname] += 1
                    if is_f:
                        focal_case_aes[pid].update(clset)

            # 4) OUTC table (focal cases only)
            outc_name = find_member(zf, "OUTC")
            if outc_name:
                with zf.open(outc_name) as fh:
                    hdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_oc = hdr.index("outc_cod")
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="ignore").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_oc):
                            continue
                        try:
                            pid = int(parts[i_pid])
                        except ValueError:
                            continue
                        if pid not in q_focal_pids and pid not in erda_any_cases:
                            continue
                        vinfo = valid_pids.get(pid)
                        if vinfo is None or vinfo[0] != qi:
                            continue
                        oc = parts[i_oc].strip().upper()
                        if oc:
                            focal_case_outc[pid].add(oc)

            # 5) THER table (erdafitinib focal cases for temporal overlap audit!)
            ther_name = find_member(zf, "THER")
            if ther_name:
                with zf.open(ther_name) as fh:
                    hdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_seq = hdr.index("dsg_drug_seq")
                    i_st = hdr.index("start_dt") if "start_dt" in hdr else -1
                    i_en = hdr.index("end_dt") if "end_dt" in hdr else -1
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="ignore").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_seq):
                            continue
                        try:
                            pid = int(parts[i_pid])
                        except ValueError:
                            continue
                        if pid not in q_focal_pids and pid not in erda_any_cases:
                            continue
                        vinfo = valid_pids.get(pid)
                        if vinfo is None or vinfo[0] != qi:
                            continue
                        seq = parts[i_seq].strip()
                        sdt = parse_date_int(parts[i_st]) if (i_st >= 0 and len(parts) > i_st) else None
                        edt = parse_date_int(parts[i_en]) if (i_en >= 0 and len(parts) > i_en) else None
                        if sdt is not None or edt is not None:
                            focal_ther[pid][seq] = (sdt, edt)

    assert len(uro_cases & biliary_cases) == 0, "Strata overlap violation!"
    n_uro = len(uro_cases)
    n_bil = len(biliary_cases)
    print(f"Pass 2 complete: Urothelial_Bladder_Only={n_uro:,}, Cholangiocarcinoma_Biliary_Only={n_bil:,} (0 overlap)")
    for dk in DRUG_PATTERNS:
        print(
            f"  PS {dk:18s}: Global={len(drug_ps_cases[dk]):5,d} | "
            f"Uro={len(drug_ps_cases[dk] & uro_cases):5,d} | "
            f"Biliary={len(drug_ps_cases[dk] & biliary_cases):4,d}"
        )
    print(f"  Investigational pre-approval tracers (any role): { {k: len(v) for k, v in inv_any_cases.items()} }")

    # 1. Cohort Demographics & Outcomes CSV
    demo_rows = []
    for dk in DRUG_PATTERNS:
        for sname, sset in [
            ("Global", None),
            ("Urothelial_Bladder_Only", uro_cases),
            ("Cholangiocarcinoma_Biliary_Only", biliary_cases),
        ]:
            pids = drug_ps_cases[dk] if sset is None else (drug_ps_cases[dk] & sset)
            if len(pids) == 0:
                continue
            ages = [valid_pids[p][2] for p in pids if valid_pids[p][2] is not None]
            sexes = Counter(valid_pids[p][3] for p in pids)
            ctys = Counter(valid_pids[p][4] for p in pids)
            n_de = sum(1 for p in pids if "DE" in focal_case_outc[p])
            n_ho = sum(1 for p in pids if "HO" in focal_case_outc[p])
            n_lt = sum(1 for p in pids if "LT" in focal_case_outc[p])
            demo_rows.append(
                {
                    "drug": dk,
                    "stratum": sname,
                    "n_ps_cases": len(pids),
                    "age_n": len(ages),
                    "age_median": round(float(np.median(ages)), 1) if ages else np.nan,
                    "age_iqr": round(float(np.percentile(ages, 75) - np.percentile(ages, 25)), 1) if ages else np.nan,
                    "male_n": sexes.get("M", 0),
                    "female_n": sexes.get("F", 0),
                    "male_pct_known": round(100.0 * sexes.get("M", 0) / max(1, sexes.get("M", 0) + sexes.get("F", 0)), 1),
                    "us_pct": round(100.0 * ctys.get("US", 0) / len(pids), 1),
                    "death_n": n_de,
                    "death_pct": round(100.0 * n_de / len(pids), 2),
                    "hosp_n": n_ho,
                    "hosp_pct": round(100.0 * n_ho / len(pids), 2),
                    "life_threatening_n": n_lt,
                }
            )
    pd.DataFrame(demo_rows).to_csv(BASE_DIR / "faers_fgfr3_cohort_demographics.csv", index=False)

    # 2. Temporal Trends CSV (Weber / Notoriety / Jan 2024 BALVERSA Full Approval / May 2024 TRUSELTIQ Withdrawal / EV-302)
    temp_rows = []
    for dk in DRUG_PATTERNS:
        yr_g = Counter(valid_pids[p][1] for p in drug_ps_cases[dk])
        yr_u = Counter(valid_pids[p][1] for p in (drug_ps_cases[dk] & uro_cases))
        yr_b = Counter(valid_pids[p][1] for p in (drug_ps_cases[dk] & biliary_cases))
        for yr in range(2020, 2027):
            temp_rows.append(
                {
                    "drug": dk,
                    "year": yr,
                    "months_covered": 9 if yr == 2026 else 12,
                    "ps_global_n": yr_g.get(yr, 0),
                    "ps_urothelial_n": yr_u.get(yr, 0),
                    "ps_biliary_n": yr_b.get(yr, 0),
                }
            )
    pd.DataFrame(temp_rows).to_csv(BASE_DIR / "faers_fgfr3_temporal_trends.csv", index=False)

    # 3. Indication-Stratified Disproportionality CSV (Global, Urothelial_Bladder_Only, Cholangiocarcinoma_Biliary_Only)
    disp_rows = []
    strata_specs = [
        ("Global", None, n_global, ae_global_counts, list(DRUG_PATTERNS.keys())),
        ("Urothelial_Bladder_Only", uro_cases, n_uro, ae_uro_counts, ["erdafitinib", "enfortumab_vedotin", "pemigatinib", "infigratinib", "futibatinib"]),
        ("Cholangiocarcinoma_Biliary_Only", biliary_cases, n_bil, ae_biliary_counts, ["pemigatinib", "futibatinib", "infigratinib", "erdafitinib"]),
    ]
    for sname, sset, n_tot, ae_tot_map, drugs in strata_specs:
        for dk in drugs:
            dpids = drug_ps_cases[dk] if sset is None else (drug_ps_cases[dk] & sset)
            n_d = len(dpids)
            if n_d < 5:
                continue
            for cname in AE_CLUSTERS:
                a = sum(1 for p in dpids if cname in focal_case_aes[p])
                b = n_d - a
                tot_ae = ae_tot_map[cname]
                c = max(0, tot_ae - a)
                d = max(0, (n_tot - n_d) - c)
                st = compute_ror_fisher(a, b, c, d)
                disp_rows.append({"stratum": sname, "stratum_n": n_tot, "drug": dk, "ae_cluster": cname, **st})

    disp_df = pd.DataFrame(disp_rows)
    # Stratum-level BH-FDR q-value across all drug x AE tests within each stratum
    disp_df["bh_q"] = np.nan
    for sname in disp_df["stratum"].unique():
        mask = disp_df["stratum"] == sname
        _, qv, _, _ = multipletests(disp_df.loc[mask, "fisher_p"].to_numpy(dtype=float), method="fdr_bh")
        disp_df.loc[mask, "bh_q"] = qv
    disp_df.to_csv(BASE_DIR / "faers_fgfr3_disproportionality.csv", index=False)

    # 4. Strictly Disjoint Head-to-Head Active-Comparator Contrasts (0 overlap between drug A and drug B!)
    h2h_specs = [
        ("Erdafitinib_vs_EnfortumabVedotin", "Urothelial_Bladder_Only", "erdafitinib", "enfortumab_vedotin", uro_cases,
         ["hyperphosphatemia", "strict_rped_csr", "broad_ocular_visual", "nail_onycholysis", "stomatitis_mucositis",
          "strict_ppe_hand_foot", "severe_cutaneous_scar", "electrolyte_hyponatremia", "renal_aki", "neuropathy_hyperglycemia_ev", "ild_pneumonitis"]),
        ("Erdafitinib_vs_Pemigatinib", "Global", "erdafitinib", "pemigatinib", None,
         ["hyperphosphatemia", "soft_tissue_calcification", "strict_rped_csr", "dry_eye_keratitis", "nail_onycholysis",
          "stomatitis_mucositis", "strict_ppe_hand_foot", "electrolyte_hyponatremia", "renal_aki", "hepatotoxicity_dili"]),
        ("Erdafitinib_vs_Futibatinib", "Global", "erdafitinib", "futibatinib", None,
         ["hyperphosphatemia", "strict_rped_csr", "nail_onycholysis", "stomatitis_mucositis", "strict_ppe_hand_foot", "electrolyte_hyponatremia", "hepatotoxicity_dili"]),
        ("Pemigatinib_vs_Futibatinib", "Cholangiocarcinoma_Biliary_Only", "pemigatinib", "futibatinib", biliary_cases,
         ["hyperphosphatemia", "strict_rped_csr", "nail_onycholysis", "stomatitis_mucositis", "electrolyte_hyponatremia", "hepatotoxicity_dili"]),
    ]
    h2h_rows = []
    for label, sname, d1, d2, sset, clusters in h2h_specs:
        p1_raw = drug_ps_cases[d1] if sset is None else (drug_ps_cases[d1] & sset)
        p2_raw = drug_ps_cases[d2] if sset is None else (drug_ps_cases[d2] & sset)
        # Enforce STRICT 0-overlap disjointness!
        overlap = p1_raw & p2_raw
        p1 = p1_raw - overlap
        p2 = p2_raw - overlap
        assert len(p1 & p2) == 0
        for cname in clusters:
            a = sum(1 for p in p1 if cname in focal_case_aes[p])
            b = len(p1) - a
            c = sum(1 for p in p2 if cname in focal_case_aes[p])
            d = len(p2) - c
            st = compute_ror_fisher(a, b, c, d)
            h2h_rows.append(
                {
                    "comparison": label,
                    "stratum": sname,
                    "drug_a": d1,
                    "drug_b": d2,
                    "ae_cluster": cname,
                    "overlap_removed": len(overlap),
                    "n_a": len(p1),
                    "n_b": len(p2),
                    "a_events": a,
                    "a_rate_pct": round(100.0 * a / max(1, len(p1)), 2),
                    "b_events": c,
                    "b_rate_pct": round(100.0 * c / max(1, len(p2)), 2),
                    "or_val": st["ror"],
                    "ci_lo": st["ci_lo"],
                    "ci_hi": st["ci_hi"],
                    "fisher_p": st["fisher_p"],
                }
            )
    h2h_df = pd.DataFrame(h2h_rows)
    _, h2h_df["bh_q"], _, _ = multipletests(h2h_df["fisher_p"].to_numpy(dtype=float), method="fdr_bh")
    h2h_df.to_csv(BASE_DIR / "faers_fgfr3_head_to_head.csv", index=False)

    # 5. Strictly Disjoint Erdafitinib DDI & Sequencing Contrasts + THER Overlap Verification (All-Endpoints & Start-Only!)
    def audit_ther_overlap(pids: set[int], comed_key: str) -> dict[str, int]:
        """Verify temporal overlap between erdafitinib PS drug_seq and co-medication drug_seq."""
        n_total = len(pids)
        n_both_complete = 0
        n_overlap_complete = 0
        n_both_start_only = 0
        n_start_within_30d = 0
        n_comed_prior_gt30d = 0
        n_comed_after_gt30d = 0
        for p in pids:
            tmap = focal_ther.get(p, {})
            eseqs = drug_ps_seqs[p].get("erdafitinib", set())
            cseqs = comed_seqs[p].get(comed_key, set())
            e_dates = [tmap[s] for s in eseqs if s in tmap]
            c_dates = [tmap[s] for s in cseqs if s in tmap]
            # Complete endpoints (both start & end present)
            e_comp = [(s, e) for s, e in e_dates if s is not None and e is not None and e >= s]
            c_comp = [(s, e) for s, e in c_dates if s is not None and e is not None and e >= s]
            if e_comp and c_comp:
                n_both_complete += 1
                if any(max(es, cs) <= min(ee, ce) for es, ee in e_comp for cs, ce in c_comp):
                    n_overlap_complete += 1
            # Start-only denominator (both drugs have start_dt) — signed delta = comed_start - erda_start
            e_st = [s for s, _ in e_dates if s is not None]
            c_st = [s for s, _ in c_dates if s is not None]
            if e_st and c_st:
                n_both_start_only += 1
                deltas = []
                for es in e_st:
                    d_erda = dt.date(es // 10000, (es // 100) % 100, es % 100)
                    for cs in c_st:
                        d_comed = dt.date(cs // 10000, (cs // 100) % 100, cs % 100)
                        deltas.append((d_comed - d_erda).days)
                min_abs_delta = min(deltas, key=abs)
                if abs(min_abs_delta) <= 30:
                    n_start_within_30d += 1
                elif min_abs_delta < -30:
                    n_comed_prior_gt30d += 1
                else:
                    n_comed_after_gt30d += 1
        return {
            "n_co_cases": n_total,
            "ther_both_complete_n": n_both_complete,
            "ther_overlap_complete_n": n_overlap_complete,
            "ther_both_start_only_n": n_both_start_only,
            "ther_start_within_30d_n": n_start_within_30d,
            "ther_comed_prior_gt30d_n": n_comed_prior_gt30d,
            "ther_comed_after_gt30d_n": n_comed_after_gt30d,
        }

    ddi_rows = []
    erda_ps_global = drug_ps_cases["erdafitinib"]
    erda_ps_uro = drug_ps_cases["erdafitinib"] & uro_cases

    ddi_specs = [
        ("Erda_PS + CYP2C9_3A4_Inhibitor", "Global", erda_ps_global, "cyp2c9_3a4_inhibitor",
         ["hyperphosphatemia", "strict_rped_csr", "nail_onycholysis", "stomatitis_mucositis", "strict_ppe_hand_foot", "renal_aki", "electrolyte_hyponatremia", "DEATH", "HOSP"]),
        ("Erda_PS + CYP2C9_Inhibitor_Strict", "Global", erda_ps_global, "cyp2c9_inhibitor",
         ["hyperphosphatemia", "strict_rped_csr", "nail_onycholysis", "stomatitis_mucositis", "renal_aki", "DEATH"]),
        ("Erda_PS + CYP2C9_3A4_Inhibitor", "Urothelial_Bladder_Only", erda_ps_uro, "cyp2c9_3a4_inhibitor",
         ["hyperphosphatemia", "strict_rped_csr", "nail_onycholysis", "stomatitis_mucositis", "renal_aki", "DEATH"]),
        ("Erda_PS + Phosphate_Binder (Protopathic PosCtrl)", "Global", erda_ps_global, "phosphate_binder",
         ["hyperphosphatemia", "soft_tissue_calcification", "strict_rped_csr", "nail_onycholysis", "stomatitis_mucositis", "renal_aki"]),
        ("Erda_PS + Phosphate_Binder (Protopathic PosCtrl)", "Urothelial_Bladder_Only", erda_ps_uro, "phosphate_binder",
         ["hyperphosphatemia", "strict_rped_csr", "nail_onycholysis", "stomatitis_mucositis"]),
        ("Erda_PS + Enfortumab_Vedotin (Sequencing/Co-rep)", "Global", erda_ps_global, "ev_comed",
         ["ppe_hand_foot_skin", "severe_cutaneous_scar", "broad_ocular_visual", "neuropathy_hyperglycemia_ev", "hyperphosphatemia", "renal_aki", "DEATH"]),
        ("Erda_PS + ICI (Sequencing/Co-rep)", "Global", erda_ps_global, "ici",
         ["ild_pneumonitis", "hepatotoxicity_dili", "ppe_hand_foot_skin", "hyperphosphatemia", "strict_rped_csr", "DEATH"]),
        ("Erda_PS + Statin (Negative Control)", "Global", erda_ps_global, "statin_negctrl",
         ["hyperphosphatemia", "strict_rped_csr", "nail_onycholysis", "stomatitis_mucositis", "renal_aki", "DEATH"]),
    ]

    ther_audit_summary: dict[str, Any] = {}
    for label, sname, base_pids, ckey, endpoints in ddi_specs:
        exp = base_pids & comed_cases[ckey]
        unexp = base_pids - exp
        assert len(exp & unexp) == 0
        th = audit_ther_overlap(exp, ckey)
        ther_audit_summary[f"{label} [{sname}]"] = th
        for ep in endpoints:
            if ep == "DEATH":
                a = sum(1 for p in exp if "DE" in focal_case_outc[p])
                c = sum(1 for p in unexp if "DE" in focal_case_outc[p])
            elif ep == "HOSP":
                a = sum(1 for p in exp if "HO" in focal_case_outc[p])
                c = sum(1 for p in unexp if "HO" in focal_case_outc[p])
            else:
                a = sum(1 for p in exp if ep in focal_case_aes[p])
                c = sum(1 for p in unexp if ep in focal_case_aes[p])
            b = len(exp) - a
            d = len(unexp) - c
            st = compute_ror_fisher(a, b, c, d)
            ddi_rows.append(
                {
                    "ddi_contrast": label,
                    "stratum": sname,
                    "comed_key": ckey,
                    "endpoint": ep,
                    "n_exposed": len(exp),
                    "n_unexposed": len(unexp),
                    "exp_events": a,
                    "exp_rate_pct": round(100.0 * a / max(1, len(exp)), 2),
                    "unexp_events": c,
                    "unexp_rate_pct": round(100.0 * c / max(1, len(unexp)), 2),
                    "or_val": st["ror"],
                    "ci_lo": st["ci_lo"],
                    "ci_hi": st["ci_hi"],
                    "fisher_p": st["fisher_p"],
                    "ther_both_complete_n": th["ther_both_complete_n"],
                    "ther_overlap_complete_n": th["ther_overlap_complete_n"],
                    "ther_both_start_only_n": th["ther_both_start_only_n"],
                    "ther_start_within_30d_n": th["ther_start_within_30d_n"],
                    "ther_comed_prior_gt30d_n": th["ther_comed_prior_gt30d_n"],
                    "ther_comed_after_gt30d_n": th["ther_comed_after_gt30d_n"],
                }
            )
    ddi_df = pd.DataFrame(ddi_rows)
    _, ddi_df["bh_q"], _, _ = multipletests(ddi_df["fisher_p"].to_numpy(dtype=float), method="fdr_bh")
    ddi_df.to_csv(BASE_DIR / "faers_fgfr3_ddi_summary.csv", index=False)

    # 6. Fetch & verify verbatim 2025-2026 NIH DailyMed SPL XML labels
    label_df = fetch_dailymed_labels()

    # Save audit metadata JSON (INDI_DRUG_SEQ linkage, competing cancer counts, DELET/DN purge, THER summary)
    audit_meta = {
        "quarters": f"{QUARTERS[0]}-{QUARTERS[-1]}",
        "n_quarters": len(QUARTERS),
        "n_global_pre_delet": n_before_delet,
        "n_global_dedup": n_global,
        "n_fda_delet_ids_total": len(deleted_cases),
        "n_fda_delet_matched_purged": n_delet_matched,
        "dn_role_rows_all_scanned_excluded": dn_rows_all_scanned,
        "dn_role_rows_valid_cases_excluded": dn_rows_valid_excluded,
        "n_urothelial_bladder_only": n_uro,
        "n_cholangiocarcinoma_biliary_only": n_bil,
        "strata_overlap": len(uro_cases & biliary_cases),
        "ps_counts_global": {k: len(v) for k, v in drug_ps_cases.items()},
        "ps_counts_urothelial": {k: len(v & uro_cases) for k, v in drug_ps_cases.items()},
        "ps_counts_biliary": {k: len(v & biliary_cases) for k, v in drug_ps_cases.items()},
        "investigational_any_role_counts": {k: len(v) for k, v in inv_any_cases.items()},
        "indi_drug_seq_linkage_and_exclusions": {k: dict(v) for k, v in indi_audit.items()},
        "top_indications_erdafitinib": focal_indi_terms["erdafitinib"].most_common(12),
        "ther_overlap_audit": ther_audit_summary,
    }
    (CACHE_DIR / "faers_fgfr3_audit_meta.json").write_text(json.dumps(audit_meta, indent=2) + "\n", encoding="utf-8")

    print("\n=== KEY UROTHELIAL_BLADDER_ONLY DISPROPORTIONALITY (ERDAFITINIB vs ENFORTUMAB VEDOTIN) ===")
    sub_u = disp_df[(disp_df["stratum"] == "Urothelial_Bladder_Only") & (disp_df["drug"].isin(["erdafitinib", "enfortumab_vedotin"]))]
    print(sub_u[["drug", "ae_cluster", "a", "n_drug", "rate_pct", "ror", "ci_lo", "ci_hi", "ic025", "bh_q"]].to_string(index=False))

    print("\n=== KEY HEAD-TO-HEAD DISJOINT CONTRASTS ===")
    print(h2h_df[["comparison", "ae_cluster", "a_events", "a_rate_pct", "b_events", "b_rate_pct", "or_val", "ci_lo", "ci_hi", "bh_q"]].head(22).to_string(index=False))

    print("\n=== KEY DDI CONTRASTS ===")
    print(ddi_df[["ddi_contrast", "stratum", "endpoint", "exp_events", "n_exposed", "exp_rate_pct", "unexp_rate_pct", "or_val", "ci_lo", "ci_hi", "fisher_p", "ther_both_complete_n", "ther_overlap_complete_n", "ther_both_start_only_n"]].to_string(index=False))

    print("\n=== DAILYMED LABELS ===")
    print(label_df[["drug", "brand", "spl_version", "published_date", "effective_time", "has_boxed_warning"]].to_string(index=False))


if __name__ == "__main__":
    main()
