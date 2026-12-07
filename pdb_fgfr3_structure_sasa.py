#!/usr/bin/env python3
"""Atomic-Resolution 3D Structural Biology (16 X-Ray Crystal Structures, 1.40-2.94 A),
Kabsch C-alpha Superposition onto Human FGFR3 V555M (8UDV), Direct FGFR3 vs. FGFR1
Isoform-Selectivity Geometry (Ala559/Ser565, Leu554/Ile560, Val523/Ile529) & Asn540
Molecular-Brake Distance Audit, 160-Point Golden-Spiral Shrake-Rupley SASA with BOTH
Monomer-vs-Biological-Assembly1 AND Full Crystallographic Lattice (NCS + Symmetry-Mate
via gemmi) Packing Burial Ablation, Dual Centroid & Bond-Vector Exit-Vector Clearance
(+2/+4/+6 A), and Resolved-NZ Surface Lysine Ubiquitination Mapping for Human FGFR3
Kinase (UniProt P22607).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd
import requests
from Bio.PDB.MMCIFParser import MMCIFParser

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# 16 curated atomic-resolution (1.40-2.94 A) human FGFR3 (11) & FGFR1 comparator (5) X-ray crystal structures
# Exact kinase-domain residue offset: FGFR1_resnum = FGFR3_resnum + 6 (verified from sequence alignment).
STRUCTURES: list[dict[str, Any]] = [
    {"pdb": "9CD7", "lig": "A1AV2", "isoform": "FGFR3", "offset": 0, "drug_label": "Dabogratinib (TYRA-300)", "genotype": "K650E/C482A/C582S", "res": 2.53, "pmid": "39258897", "mode": "FGFR3-selective Type-I (clinical)"},
    {"pdb": "9CD5", "lig": "A1AV2", "isoform": "FGFR1", "offset": 6, "drug_label": "Dabogratinib (FGFR1 soak)", "genotype": "C488A/C584S", "res": 2.94, "pmid": "39258897", "mode": "FGFR1 selectivity comparator"},
    {"pdb": "12WW", "lig": "A1DC5", "isoform": "FGFR3", "offset": 0, "drug_label": "Vepugratinib (LOXO-435)", "genotype": "K650E/C482A (WT Cys582; 1.766 A Cys582 SG-A1DC5 C21 cov. adduct)", "res": 2.04, "pmid": "43018585", "mode": "FGFR3-selective Type-I (clinical; Cys582 cov. adduct in crystal)"},
    {"pdb": "8UDV", "lig": "WIQ",   "isoform": "FGFR3", "offset": 0, "drug_label": "Compound 17 (FGFR3 V555M)", "genotype": "V555M (del572-585->SG)", "res": 2.35, "pmid": "38267212", "mode": "Covalent Cys482 V555M-active"},
    {"pdb": "8UDU", "lig": "WIQ",   "isoform": "FGFR3", "offset": 0, "drug_label": "Compound 17 (FGFR3 WT)", "genotype": "WT (del572-585->SG)", "res": 1.74, "pmid": "38267212", "mode": "Covalent Cys482 WT comparator"},
    {"pdb": "8UDT", "lig": "WGF",   "isoform": "FGFR3", "offset": 0, "drug_label": "KIN-3248 / Resigratinib", "genotype": "WT (del572-585->SG)", "res": 2.83, "pmid": "38267212", "mode": "Covalent Cys482 pan-FGFR (clinical)"},
    {"pdb": "9VMB", "lig": "A1ESX", "isoform": "FGFR3", "offset": 0, "drug_label": "Compound 10t (2026 cov.)", "genotype": "WT", "res": 1.97, "pmid": "41648938", "mode": "Covalent Cys482 FGFR3-selective"},
    {"pdb": "9VM9", "lig": "A1ESW", "isoform": "FGFR3", "offset": 0, "drug_label": "Compound 10s (2026 cov.)", "genotype": "WT", "res": 2.65, "pmid": "41648938", "mode": "Covalent Cys482 FGFR3-selective"},
    {"pdb": "9KFU", "lig": "A1L5T", "isoform": "FGFR3", "offset": 0, "drug_label": "Inhibitor F1 (1.40 A, RCSB 2025)", "genotype": "C482A", "res": 1.40, "pmid": "To_be_published", "mode": "Ultra-high-res Type-I fragment (direct PDB deposition)"},
    {"pdb": "9D1X", "lig": "A1A6M", "isoform": "FGFR3", "offset": 0, "drug_label": "Indazole A1A6M (1.60 A, RCSB 2025)", "genotype": "P572S/P573G", "res": 1.60, "pmid": "To_be_published", "mode": "High-res indazole Type-I (direct PDB deposition)"},
    {"pdb": "6LVM", "lig": "EVR",   "isoform": "FGFR3", "offset": 0, "drug_label": "Pyrimidine EVR", "genotype": "WT", "res": 2.53, "pmid": "32278710", "mode": "Type-I pyrimidine"},
    {"pdb": "4K33", "lig": "ACP",   "isoform": "FGFR3", "offset": 0, "drug_label": "AMP-PCP (FGFR3 K650E)", "genotype": "K650E/C482A/C582S", "res": 2.34, "pmid": "23972473", "mode": "Active A-loop K650E mutant ref."},
    {"pdb": "5EW8", "lig": "5SF",   "isoform": "FGFR1", "offset": 6, "drug_label": "Erdafitinib (FGFR1 ref.)", "genotype": "C488A/C584S", "res": 1.63, "pmid": "26992226", "mode": "Approved pan-FGFR TKI (BALVERSA)"},
    {"pdb": "3TT0", "lig": "07J",   "isoform": "FGFR1", "offset": 6, "drug_label": "Infigratinib (FGFR1 ref.)", "genotype": "C584S", "res": 2.80, "pmid": "21936542", "mode": "Pan-FGFR TKI / DGY-09-192 parent"},
    {"pdb": "7WCL", "lig": "8ZF",   "isoform": "FGFR1", "offset": 6, "drug_label": "Pemigatinib (FGFR1 ref.)", "genotype": "C584S", "res": 2.50, "pmid": "36698015", "mode": "Approved pan-FGFR TKI (PEMAZYRE)"},
    {"pdb": "6MZQ", "lig": "TZ0",   "isoform": "FGFR1", "offset": 6, "drug_label": "Futibatinib (FGFR1 rev. mode)", "genotype": "WT (P-loop 487-489 disord.)", "res": 2.00, "pmid": "30600916", "mode": "Pre-covalent reversible mode of cov. pan-FGFR LYTGOBI (cov. adduct is 6MZW)"},
]

# Eight crystallographic PROTAC exit-vector anchors with verified (anchor_atom, outward_bonded_atom) pairs
EXIT_VECTOR_SPECS: list[dict[str, Any]] = [
    {"pdb": "9CD7", "lig": "A1AV2", "scaffold": "Dabogratinib (TYRA-300)", "anchor": "N6", "outward": "S1", "replaces": "Methylsulfonyl (-SO2Me) on spiro-azetidine"},
    {"pdb": "9VMB", "lig": "A1ESX", "scaffold": "Compound 10t (2026 FGFR3-sel.)", "anchor": "N8", "outward": "C21", "replaces": "Morpholine tail (converted to piperazine)"},
    {"pdb": "12WW", "lig": "A1DC5", "scaffold": "Vepugratinib (LOXO-435, C23-C22)", "anchor": "C18", "outward": "C23", "replaces": "Lateral piperidine C3 face (avoids P-loop)"},
    {"pdb": "12WW", "lig": "A1DC5", "scaffold": "Vepugratinib (LOXO-435, N7-CN)", "anchor": "N7", "outward": "C21", "replaces": "Linear N-carbonitrile vector (tight P-loop)"},
    {"pdb": "5EW8", "lig": "5SF",   "scaffold": "Erdafitinib (Pyrazole N5)", "anchor": "N5", "outward": "C16", "replaces": "N-methyl on solvent-exposed pyrazole"},
    {"pdb": "5EW8", "lig": "5SF",   "scaffold": "Erdafitinib (Amine N)", "anchor": "N",  "outward": "C1",  "replaces": "Isopropyl tail on ethylenediamine (tight)"},
    {"pdb": "3TT0", "lig": "07J",   "scaffold": "Infigratinib (DGY-09-192 site)", "anchor": "N34", "outward": "C35", "replaces": "N-ethyl on piperazine (published DGY-09-192)"},
    {"pdb": "8UDV", "lig": "WIQ",   "scaffold": "Compound 17 (V555M)", "anchor": "C22", "outward": "O3", "replaces": "Methoxymethyl on pyrrolidine"},
]

VDW_RADII: dict[str, float] = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80,
    "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98,
}
PROBE_RADIUS = 1.40
N_FIB_POINTS = 160


def is_polymer_aa(res) -> bool:
    if res.id[0] == " ":
        return True
    if res.id[0].startswith("H_") and "CA" in res and "N" in res and "C" in res:
        return True
    return False


def fibonacci_sphere(n: int = N_FIB_POINTS) -> np.ndarray:
    """Deterministic 160-point Golden-Spiral Fibonacci sphere on S^2."""
    i = np.arange(n, dtype=float)
    phi = np.pi * (3.0 - math.sqrt(5.0))
    y = 1.0 - (2.0 * (i + 0.5) / n)
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = phi * i
    return np.column_stack([np.cos(theta) * r, y, np.sin(theta) * r])


FIB_UNIT = fibonacci_sphere(N_FIB_POINTS)


def compute_sasa_points(coords: np.ndarray, radii: np.ndarray, target_indices: list[int]) -> np.ndarray:
    """Exact 160-point Shrake-Rupley SASA (A^2) for target_indices within full heavy-atom set."""
    ext_r = radii + PROBE_RADIUS
    ext_r2 = ext_r * ext_r
    out = np.zeros(len(target_indices), dtype=float)
    for out_i, idx in enumerate(target_indices):
        c_i = coords[idx]
        r_i = ext_r[idx]
        diff = coords - c_i
        d2 = np.einsum("ij,ij->i", diff, diff)
        max_d = r_i + ext_r
        nbrs = np.where((d2 > 1e-8) & (d2 < max_d * max_d))[0]
        pts = c_i + r_i * FIB_UNIT
        if len(nbrs) == 0:
            exposed_frac = 1.0
        else:
            nc = coords[nbrs]
            nr2 = ext_r2[nbrs]
            pd2 = np.sum((pts[:, None, :] - nc[None, :, :]) ** 2, axis=2)
            buried = np.any(pd2 < nr2[None, :], axis=1)
            exposed_frac = float(np.mean(~buried))
        out[out_i] = 4.0 * math.pi * (r_i * r_i) * exposed_frac
    return out


def ensure_cif(pdb_id: str, assembly: bool = False) -> Path:
    if assembly:
        p = CACHE_DIR / f"{pdb_id.lower()}-assembly1.cif"
        url = f"https://files.rcsb.org/download/{pdb_id.upper()}-assembly1.cif"
    else:
        p = CACHE_DIR / f"{pdb_id.lower()}.cif"
        url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif"
    if p.exists() and p.stat().st_size > 2000:
        return p
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    p.write_bytes(r.content)
    return p


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    P0 = P - cP
    Q0 = Q - cQ
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    S = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    R = Vt.T @ S @ U.T
    t = cQ - cP @ R.T
    P_al = P @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((P_al - Q) ** 2, axis=1))))
    return R, t, rmsd


def get_primary_chain_and_ligand(structure, lig_ccd: str):
    model = next(structure.get_models())
    prot_chains = [ch for ch in model if sum(1 for res in ch if is_polymer_aa(res)) >= 150]
    lig_res_list = [(ch, res) for ch in model for res in ch if res.resname.strip().upper() == lig_ccd.upper()]
    assert prot_chains, "No protein chain found"
    assert lig_res_list, f"Ligand {lig_ccd} not found"
    best_pair = None
    best_dist = 1e9
    for _, lres in lig_res_list:
        l_coords = np.array([a.get_coord() for a in lres if a.element.upper() != "H"], dtype=float)
        if len(l_coords) == 0:
            continue
        for pch in prot_chains:
            ca_coords = np.array([res["CA"].get_coord() for res in pch if is_polymer_aa(res) and "CA" in res], dtype=float)
            dmin = float(np.min(np.linalg.norm(l_coords[:, None, :] - ca_coords[None, :, :], axis=2)))
            if dmin < best_dist:
                best_dist = dmin
                best_pair = (pch, lres)
    return best_pair


def collect_assembly_atoms(asm_structure):
    """Collect all polymer protein heavy atoms across all chains in biological assembly 1."""
    model = next(asm_structure.get_models())
    n_prot_chains = 0
    atoms = []
    for ch in model:
        aa_res = [res for res in ch if is_polymer_aa(res)]
        if len(aa_res) >= 100:
            n_prot_chains += 1
            for res in aa_res:
                for a in res:
                    if a.element.upper() != "H":
                        atoms.append(a)
    return n_prot_chains, atoms


def collect_crystal_lattice_neighbors(
    cif_path: Path,
    host_chain_id: str,
    lig_coords: np.ndarray,
    radius: float = 8.0,
) -> dict[str, Any]:
    """Use gemmi space-group symmetry operations and neighboring unit-cell shifts (plus all
    non-host ASU/NCS chains) to find every polymer heavy atom within `radius` A of any focal
    ligand atom. Returns exact Cartesian coordinates, VDW radii, spacegroup, and contact audit.
    """
    doc = gemmi.cif.read(str(cif_path))
    blk = doc.sole_block()
    raw_title = (blk.find_value("_struct.title") or "").strip().strip("'\"")
    sc = blk.find("_struct_conn.", ["conn_type_id", "ptnr1_label_comp_id", "ptnr2_label_comp_id"])
    has_cys_cov = any(
        "covale" in str(row[0]).lower() and ("CYS" in str(row[1]).upper() or "CYS" in str(row[2]).upper())
        for row in sc
    )

    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    ns = gemmi.NeighborSearch(model, st.cell, radius + 0.5).populate()

    def is_gemmi_poly_aa(r) -> bool:
        return (
            r.find_atom("CA", "*") is not None
            and r.find_atom("N", "*") is not None
            and r.find_atom("C", "*") is not None
        )

    extra_coords: list[list[float]] = []
    extra_radii: list[float] = []
    seen_pts: set[tuple[float, float, float]] = set()
    min_ncs_d = 999.0
    min_sym_d = 999.0
    nearest_desc = "None"
    nearest_d = 999.0
    nearest_type = "None"

    for pt in lig_coords:
        qpos = gemmi.Position(float(pt[0]), float(pt[1]), float(pt[2]))
        for mk in ns.find_atoms(qpos, "\0", radius=radius):
            cra = mk.to_cra(model)
            if cra.atom.element.name == "H":
                continue
            if not is_gemmi_poly_aa(cra.residue):
                continue
            if mk.image_idx == 0 and cra.chain.name == host_chain_id:
                continue
            # Keep primary altloc (empty or 'A') to avoid double-counting altloc conformers
            if cra.atom.altloc not in ("\x00", " ", "A"):
                continue
            cpos = st.cell.find_nearest_pbc_position(qpos, cra.atom.pos, mk.image_idx)
            d = float(qpos.dist(cpos))
            if d > radius:
                continue
            key = (round(cpos.x, 3), round(cpos.y, 3), round(cpos.z, 3))
            if key not in seen_pts:
                seen_pts.add(key)
                extra_coords.append([cpos.x, cpos.y, cpos.z])
                extra_radii.append(VDW_RADII.get(cra.atom.element.name.upper(), 1.70))
            if mk.image_idx == 0:
                if d < min_ncs_d:
                    min_ncs_d = d
            else:
                if d < min_sym_d:
                    min_sym_d = d
            if d < nearest_d:
                nearest_d = d
                nearest_type = "NCS" if mk.image_idx == 0 else "Symmetry_Mate"
                nearest_desc = f"{cra.chain.name}:{cra.residue.name}{cra.residue.seqid}:{cra.atom.name}"

    return {
        "cif_title": raw_title,
        "spacegroup": st.spacegroup_hm,
        "struct_conn_cys_covalent": has_cys_cov,
        "extra_coords": np.array(extra_coords, dtype=float) if extra_coords else np.empty((0, 3), dtype=float),
        "extra_radii": np.array(extra_radii, dtype=float) if extra_radii else np.empty((0,), dtype=float),
        "min_ncs_contact_a": round(min_ncs_d, 2) if min_ncs_d < 900 else np.nan,
        "min_sym_contact_a": round(min_sym_d, 2) if min_sym_d < 900 else np.nan,
        "nearest_lattice_contact_a": round(nearest_d, 2) if nearest_d < 900 else np.nan,
        "nearest_lattice_type": nearest_type,
        "nearest_lattice_atom": nearest_desc,
    }


def count_missing_kinase_residues(chain, offset: int) -> tuple[int, str, float]:
    """Count unresolved residues in core kinase domain (FGFR3 470-740) and mean ligand/pocket B-factor."""
    present = {res.id[1] - offset for res in chain if is_polymer_aa(res)}
    missing = sorted(r for r in range(470, 741) if r not in present)
    # Summarize contiguous missing loops
    ranges = []
    if missing:
        st = prev = missing[0]
        for r in missing[1:]:
            if r == prev + 1:
                prev = r
            else:
                ranges.append(f"{st}-{prev}" if st != prev else str(st))
                st = prev = r
        ranges.append(f"{st}-{prev}" if st != prev else str(st))
    bs = [a.get_bfactor() for res in chain if is_polymer_aa(res) for a in res if a.element.upper() != "H"]
    mean_b = float(np.mean(bs)) if bs else np.nan
    return len(missing), ";".join(ranges[:6]), round(mean_b, 1)


def main() -> None:
    parser = MMCIFParser(QUIET=True)

    # Load reference FGFR3 V555M structure (8UDV) and FGFR3 WT+TYRA-300 (9CD7)
    st_8udv = parser.get_structure("8UDV", str(ensure_cif("8UDV")))
    ch_8udv, _ = get_primary_chain_and_ligand(st_8udv, "WIQ")
    ca_8udv = {res.id[1]: res["CA"].get_coord() for res in ch_8udv if is_polymer_aa(res) and "CA" in res}
    res_8udv = {res.id[1]: res for res in ch_8udv if is_polymer_aa(res)}
    met555_sc = np.array(
        [a.get_coord() for a in res_8udv[555] if a.get_name() in {"CB", "CG", "SD", "CE"}],
        dtype=float,
    )
    met555_tip = np.array(
        [a.get_coord() for a in res_8udv[555] if a.get_name() in {"CG", "SD", "CE"}],
        dtype=float,
    )

    st_8udu = parser.get_structure("8UDU", str(ensure_cif("8UDU")))
    ch_8udu, _ = get_primary_chain_and_ligand(st_8udu, "WIQ")
    ca_8udu = {res.id[1]: res["CA"].get_coord() for res in ch_8udu if is_polymer_aa(res) and "CA" in res}
    res_8udu = {res.id[1]: res for res in ch_8udu if is_polymer_aa(res)}
    # Align 8UDU Val555 into 8UDV frame for direct WT vs V555M comparison
    sh_u = sorted(set(ca_8udu) & set(ca_8udv) & set(range(475, 745)))
    R_u, t_u, _ = kabsch_align(np.array([ca_8udu[k] for k in sh_u]), np.array([ca_8udv[k] for k in sh_u]))
    val555_sc_in_8udv = np.array([a.get_coord() for a in res_8udu[555] if a.get_name() in {"CB", "CG1", "CG2"}], dtype=float) @ R_u.T + t_u

    sasa_rows = []
    aligned_cache: dict[str, tuple[Any, Any, np.ndarray, np.ndarray, list[Any], np.ndarray]] = {}

    for spec in STRUCTURES:
        pid = spec["pdb"]
        lig_ccd = spec["lig"]
        off = spec["offset"]
        cif_p = ensure_cif(pid, assembly=False)
        asm_p = ensure_cif(pid, assembly=True)

        # Evaluate BOTH monomer (single host chain) AND full biological assembly 1 on the EXACT SAME
        # ligand & host-chain coordinate copy inside assembly1.cif so delta_sasa_asm1 <= 0.0 ALWAYS!
        st_asm = parser.get_structure(f"{pid}_asm", str(asm_p))
        n_asm_chains, asm_patoms = collect_assembly_atoms(st_asm)
        pch, lres = get_primary_chain_and_ligand(st_asm, lig_ccd)

        # Monomer SASA (host protein chain + focal ligand)
        patoms = [a for res in pch if is_polymer_aa(res) for a in res if a.element.upper() != "H"]
        latoms = [a for a in lres if a.element.upper() != "H"]
        m_all = patoms + latoms
        m_coords = np.array([a.get_coord() for a in m_all], dtype=float)
        m_radii = np.array([VDW_RADII.get(a.element.upper(), 1.70) for a in m_all], dtype=float)
        l_idxs = list(range(len(patoms), len(m_all)))
        lsasa_mono = compute_sasa_points(m_coords, m_radii, l_idxs)
        tot_mono = float(lsasa_mono.sum())

        # Full Biological Assembly 1 SASA (all polymer chains in assembly1 + exact same ligand copy)
        a_all = asm_patoms + latoms
        a_coords = np.array([a.get_coord() for a in a_all], dtype=float)
        a_radii = np.array([VDW_RADII.get(a.element.upper(), 1.70) for a in a_all], dtype=float)
        a_lidxs = list(range(len(asm_patoms), len(a_all)))
        lsasa_asm = compute_sasa_points(a_coords, a_radii, a_lidxs)
        tot_asm = float(lsasa_asm.sum())
        delta_asm = tot_asm - tot_mono
        assert delta_asm <= 1e-6, f"Assembly SASA exceeded monomer SASA for {pid}: {delta_asm}"
        latoms_asm = latoms

        # True Crystallographic Lattice Packing SASA (NCS + crystallographic symmetry mates via gemmi!)
        l_coords_raw = np.array([a.get_coord() for a in latoms], dtype=float)
        lat_info = collect_crystal_lattice_neighbors(cif_p, pch.id, l_coords_raw, radius=8.0)
        if len(lat_info["extra_coords"]) > 0:
            lat_all_c = np.vstack([m_coords[:len(patoms)], lat_info["extra_coords"], l_coords_raw])
            lat_all_r = np.concatenate([m_radii[:len(patoms)], lat_info["extra_radii"], m_radii[len(patoms):]])
            lat_lidxs = list(range(len(lat_all_c) - len(latoms), len(lat_all_c)))
            lsasa_lat = compute_sasa_points(lat_all_c, lat_all_r, lat_lidxs)
        else:
            lat_all_c = m_coords[:len(patoms)]
            lsasa_lat = lsasa_mono.copy()
        tot_lat = float(lsasa_lat.sum())
        delta_lat = tot_lat - tot_mono
        assert delta_lat <= 1e-6, f"Lattice SASA exceeded monomer SASA for {pid}: {delta_lat}"
        lat_diffs = lsasa_lat - lsasa_mono
        worst_idx = int(np.argmin(lat_diffs))
        most_buried_atom = latoms[worst_idx].get_name() if lat_diffs[worst_idx] < -0.5 else "None"
        most_buried_delta = round(float(lat_diffs[worst_idx]), 2) if lat_diffs[worst_idx] < -0.5 else 0.0

        # Kabsch superposition onto human FGFR3 V555M (8UDV)
        ca_this = {res.id[1] - off: res["CA"].get_coord() for res in pch if is_polymer_aa(res) and "CA" in res}
        shared_res = sorted(k for k in (set(ca_this) & set(ca_8udv)) if 475 <= k <= 745)
        P_ca = np.array([ca_this[k] for k in shared_res], dtype=float)
        Q_ca = np.array([ca_8udv[k] for k in shared_res], dtype=float)
        R_al, t_al, ca_rmsd = kabsch_align(P_ca, Q_ca)

        l_coords_al = l_coords_raw @ R_al.T + t_al

        # Gatekeeper distances in 8UDV V555M frame
        d_met555_all = float(np.min(np.linalg.norm(l_coords_al[:, None, :] - met555_sc[None, :, :], axis=2)))
        d_met555_tip = float(np.min(np.linalg.norm(l_coords_al[:, None, :] - met555_tip[None, :, :], axis=2)))
        d_val555_wt = float(np.min(np.linalg.norm(l_coords_al[:, None, :] - val555_sc_in_8udv[None, :, :], axis=2)))

        # Native pocket distances: hinge Ala558, isoform-selectivity Ala559/Ser565, Leu554/Ile560, Val523/Ile529, Asn540 molecular brake, Cys482/488
        resmap = {res.id[1] - off: res for res in pch if is_polymer_aa(res)}

        def native_min_d(fg3_resnum: int, atom_filter: set[str] | None = None) -> float:
            if fg3_resnum not in resmap:
                return np.nan
            rc = [
                a.get_coord()
                for a in resmap[fg3_resnum]
                if a.element.upper() != "H" and (atom_filter is None or a.get_name() in atom_filter)
            ]
            if not rc:
                return np.nan
            return float(np.min(np.linalg.norm(l_coords_raw[:, None, :] - np.array(rc)[None, :, :], axis=2)))

        d_hinge_558 = native_min_d(558, {"N", "O"})
        d_sel_559 = native_min_d(559)  # FGFR3 Ala559 vs FGFR1 Ser565!
        d_sel_554 = native_min_d(554)  # FGFR3 Leu554 vs FGFR1 Ile560!
        d_sel_523 = native_min_d(523)  # FGFR3 Val523 vs FGFR1 Ile529!
        d_asn_540 = native_min_d(540)  # Molecular-brake triad Asn540 (FGFR1 Asn546) — allosteric N540K/S resistance!
        d_cys_482 = native_min_d(482, {"SG"}) if (482 in resmap and "SG" in resmap[482]) else native_min_d(482)
        covalent_c482 = bool(482 in resmap and "SG" in resmap[482] and pd.notna(d_cys_482) and d_cys_482 < 2.2)

        top_idx = int(np.argmax(lsasa_mono))
        top_atom = latoms[top_idx].get_name()
        top_sasa_mono = float(lsasa_mono[top_idx])
        top_sasa_lat = float(lsasa_lat[top_idx])
        asm_name_map = {a.get_name(): float(s) for a, s in zip(latoms_asm, lsasa_asm)}
        top_sasa_asm = asm_name_map.get(top_atom, np.nan)

        n_miss, miss_loops, mean_b = count_missing_kinase_residues(pch, off)
        lig_b = float(np.mean([a.get_bfactor() for a in latoms]))

        sasa_rows.append(
            {
                "pdb": pid,
                "isoform": spec["isoform"],
                "lig_ccd": lig_ccd,
                "drug_label": spec["drug_label"],
                "genotype": spec["genotype"],
                "resolution_a": spec["res"],
                "pmid": spec["pmid"],
                "chain": pch.id,
                "spacegroup": lat_info["spacegroup"],
                "asm1_chains": n_asm_chains,
                "n_aligned_ca": len(shared_res),
                "kabsch_rmsd_vs_8udv": round(ca_rmsd, 3),
                "d_met555_v555m_a": round(d_met555_tip, 2),
                "d_val555_wt_a": round(d_val555_wt, 2),
                "v555m_steric_clash": d_met555_tip < 3.0,
                "d_hinge_ala558_a": round(d_hinge_558, 2) if pd.notna(d_hinge_558) else np.nan,
                "d_ala559_ser565_a": round(d_sel_559, 2) if pd.notna(d_sel_559) else np.nan,
                "d_leu554_ile560_a": round(d_sel_554, 2) if pd.notna(d_sel_554) else np.nan,
                "d_val523_ile529_a": round(d_sel_523, 2) if pd.notna(d_sel_523) else np.nan,
                "d_asn540_brake_a": round(d_asn_540, 2) if pd.notna(d_asn_540) else np.nan,
                "d_cys482_a": round(d_cys_482, 2) if pd.notna(d_cys_482) else np.nan,
                "covalent_cys482": covalent_c482,
                "struct_conn_cys_covalent": lat_info["struct_conn_cys_covalent"],
                "lig_sasa_mono_a2": round(tot_mono, 2),
                "lig_sasa_asm1_a2": round(tot_asm, 2),
                "delta_sasa_asm1_a2": round(delta_asm, 2),
                "lig_sasa_lattice_a2": round(tot_lat, 2),
                "delta_sasa_lattice_a2": round(delta_lat, 2),
                "lattice_contact_type": lat_info["nearest_lattice_type"],
                "min_lattice_contact_a": lat_info["nearest_lattice_contact_a"],
                "nearest_lattice_atom": lat_info["nearest_lattice_atom"],
                "most_buried_atom": most_buried_atom,
                "most_buried_atom_delta_a2": most_buried_delta,
                "top_exit_atom": top_atom,
                "top_exit_sasa_mono_a2": round(top_sasa_mono, 2),
                "top_exit_sasa_asm1_a2": round(top_sasa_asm, 2) if pd.notna(top_sasa_asm) else np.nan,
                "top_exit_sasa_lattice_a2": round(top_sasa_lat, 2),
                "missing_kd_res_n": n_miss,
                "missing_kd_loops": miss_loops,
                "mean_prot_bfactor": mean_b,
                "mean_lig_bfactor": round(lig_b, 1),
                "cif_title": lat_info["cif_title"],
                "mode": spec["mode"],
            }
        )
        lat_prot_c = np.vstack([m_coords[:len(patoms)], lat_info["extra_coords"]]) if len(lat_info["extra_coords"]) > 0 else m_coords[:len(patoms)]
        aligned_cache[pid] = (pch, lres, m_coords[:len(patoms)], a_coords[:len(asm_patoms)], lat_prot_c, latoms, lsasa_mono, lsasa_lat)

    sasa_df = pd.DataFrame(sasa_rows)
    sasa_df.to_csv(BASE_DIR / "fgfr3_pdb_sasa_summary.csv", index=False)

    # Dual Exit-Vector Clearance Audit (+2 / +4 / +6 A probes: BOTH centroid-outward AND exact bond-vector, plus lattice check!)
    ev_rows = []
    for espec in EXIT_VECTOR_SPECS:
        pid = espec["pdb"]
        pch, lres, prot_mono_c, prot_asm_c, prot_lat_c, latoms, lsasa_mono, lsasa_lat = aligned_cache[pid]
        amap = {a.get_name(): (idx, a) for idx, a in enumerate(latoms)}
        anc_idx, anc_atom = amap[espec["anchor"]]
        out_idx, out_atom = amap[espec["outward"]]

        p_anc = anc_atom.get_coord().astype(float)
        p_out = out_atom.get_coord().astype(float)
        l_cent = np.mean([a.get_coord() for a in latoms], axis=0)

        v_bond = p_out - p_anc
        v_bond = v_bond / np.linalg.norm(v_bond)
        v_cent = p_out - l_cent
        v_cent = v_cent / np.linalg.norm(v_cent)
        angle_deg = float(math.degrees(math.acos(np.clip(np.dot(v_bond, v_cent), -1.0, 1.0))))

        def min_prot_dist(pt: np.ndarray, pcoords: np.ndarray) -> float:
            return float(np.min(np.linalg.norm(pcoords - pt[None, :], axis=1)))

        b2 = min_prot_dist(p_out + 2.0 * v_bond, prot_mono_c)
        b4 = min_prot_dist(p_out + 4.0 * v_bond, prot_mono_c)
        b6 = min_prot_dist(p_out + 6.0 * v_bond, prot_mono_c)
        b6_asm = min_prot_dist(p_out + 6.0 * v_bond, prot_asm_c)
        b6_lat = min_prot_dist(p_out + 6.0 * v_bond, prot_lat_c)
        c2 = min_prot_dist(p_out + 2.0 * v_cent, prot_mono_c)
        c4 = min_prot_dist(p_out + 4.0 * v_cent, prot_mono_c)
        c6 = min_prot_dist(p_out + 6.0 * v_cent, prot_mono_c)
        c6_asm = min_prot_dist(p_out + 6.0 * v_cent, prot_asm_c)

        ev_rows.append(
            {
                "pdb": pid,
                "lig_ccd": espec["lig"],
                "scaffold": espec["scaffold"],
                "anchor_atom": espec["anchor"],
                "outward_atom": espec["outward"],
                "replaces_group": espec["replaces"],
                "anchor_sasa_mono_a2": round(float(lsasa_mono[anc_idx]), 2),
                "anchor_sasa_lattice_a2": round(float(lsasa_lat[anc_idx]), 2),
                "outward_sasa_mono_a2": round(float(lsasa_mono[out_idx]), 2),
                "outward_sasa_lattice_a2": round(float(lsasa_lat[out_idx]), 2),
                "bond_vs_centroid_angle_deg": round(angle_deg, 1),
                "bond_clear_2a": round(b2, 2),
                "bond_clear_4a": round(b4, 2),
                "bond_clear_6a_mono": round(b6, 2),
                "bond_clear_6a_asm1": round(b6_asm, 2),
                "bond_clear_6a_lattice": round(b6_lat, 2),
                "cent_clear_2a": round(c2, 2),
                "cent_clear_4a": round(c4, 2),
                "cent_clear_6a_mono": round(c6, 2),
                "cent_clear_6a_asm1": round(c6_asm, 2),
            }
        )
    ev_df = pd.DataFrame(ev_rows)
    ev_df.to_csv(BASE_DIR / "fgfr3_pdb_exit_vectors.csv", index=False)

    # Resolved-NZ Surface Lysine Ubiquitination Map (SC SASA >= 40 A^2, <= 30 A from exit anchor)
    # Evaluated on the exact same assembly1 host chain copy for monomer vs assembly1 burial ablation!
    lys_rows = []
    for pid, ccd, anc_name in [("9CD7", "A1AV2", "N6"), ("12WW", "A1DC5", "C23"), ("9VMB", "A1ESX", "N8"), ("8UDV", "WIQ", "C22")]:
        st_a = parser.get_structure(f"{pid}_a", str(ensure_cif(pid, assembly=True)))
        _, asm_patoms = collect_assembly_atoms(st_a)
        pch, lres = get_primary_chain_and_ligand(st_a, ccd)

        patoms = [a for res in pch if is_polymer_aa(res) for a in res if a.element.upper() != "H"]
        latoms = [a for a in lres if a.element.upper() != "H"]
        anc_pt = next(a.get_coord() for a in latoms if a.get_name() == anc_name).astype(float)

        # Compute full protein+ligand monomer SASA for all Lysine side-chain atoms
        all_m = patoms + latoms
        m_c = np.array([a.get_coord() for a in all_m], dtype=float)
        m_r = np.array([VDW_RADII.get(a.element.upper(), 1.70) for a in all_m], dtype=float)

        # Also map assembly atoms for monomer-vs-assembly lysine burial check
        all_a = asm_patoms + latoms
        a_c = np.array([a.get_coord() for a in all_a], dtype=float)
        a_r = np.array([VDW_RADII.get(a.element.upper(), 1.70) for a in all_a], dtype=float)

        # Index each residue's side-chain atoms in patoms
        atom_idx_map = {id(a): idx for idx, a in enumerate(patoms)}
        for res in pch:
            if not is_polymer_aa(res) or res.resname.strip().upper() != "LYS":
                continue
            has_nz = "NZ" in res
            sc_atoms = [a for a in res if a.element.upper() != "H" and a.get_name() not in {"N", "CA", "C", "O", "OXT"}]
            if not sc_atoms:
                continue
            sc_idxs = [atom_idx_map[id(a)] for a in sc_atoms]
            sc_sasa_m = float(compute_sasa_points(m_c, m_r, sc_idxs).sum())
            # Match same chain+resnum in assembly 1 for assembly SASA
            asm_sc_idxs = [
                idx for idx, a in enumerate(asm_patoms)
                if a.get_parent().id[1] == res.id[1]
                and a.get_parent().get_parent().id == pch.id
                and a.get_name() not in {"N", "CA", "C", "O", "OXT"}
            ]
            sc_sasa_a = float(compute_sasa_points(a_c, a_r, asm_sc_idxs).sum()) if asm_sc_idxs else sc_sasa_m
            ref_pt = res["NZ"].get_coord().astype(float) if has_nz else res["CA"].get_coord().astype(float)
            dist_exit = float(np.linalg.norm(ref_pt - anc_pt))
            nz_b = float(res["NZ"].get_bfactor()) if has_nz else np.nan
            if has_nz and sc_sasa_m >= 40.0 and dist_exit <= 30.0:
                lys_rows.append(
                    {
                        "pdb": pid,
                        "lig_ccd": ccd,
                        "exit_anchor": anc_name,
                        "chain": pch.id,
                        "lys_resnum_fgfr3": int(res.id[1]),
                        "resolved_nz": has_nz,
                        "sc_sasa_mono_a2": round(sc_sasa_m, 2),
                        "sc_sasa_asm1_a2": round(sc_sasa_a, 2),
                        "delta_sc_sasa_asm1_a2": round(sc_sasa_a - sc_sasa_m, 2),
                        "dist_nz_to_exit_a": round(dist_exit, 2),
                        "nz_bfactor": round(nz_b, 1) if pd.notna(nz_b) else np.nan,
                        "zone": "Proximal (<15 A)" if dist_exit < 15.0 else ("Optimal (15-22 A)" if dist_exit <= 22.0 else "Distal (22-30 A)"),
                    }
                )
    lys_df = pd.DataFrame(lys_rows).sort_values(["pdb", "dist_nz_to_exit_a"]).reset_index(drop=True)
    lys_df.to_csv(BASE_DIR / "fgfr3_pdb_lysines.csv", index=False)

    print("=== 16-STRUCTURE FGFR3/FGFR1 SASA, LATTICE PACKING & V555M/SELECTIVITY SUMMARY ===")
    print(sasa_df[["pdb", "isoform", "drug_label", "resolution_a", "d_met555_v555m_a", "d_ala559_ser565_a", "d_asn540_brake_a", "lig_sasa_mono_a2", "delta_sasa_lattice_a2", "lattice_contact_type", "min_lattice_contact_a", "most_buried_atom"]].to_string(index=False))
    print("\n=== EXIT VECTOR CLEARANCE (HOST MONOMER BOND vs CENTROID vs LATTICE) ===")
    print(ev_df[["pdb", "scaffold", "anchor_atom", "outward_atom", "outward_sasa_mono_a2", "outward_sasa_lattice_a2", "bond_clear_2a", "bond_clear_4a", "bond_clear_6a_mono", "bond_clear_6a_lattice", "cent_clear_6a_mono"]].to_string(index=False))
    print(f"\n=== RESOLVED-NZ SURFACE LYSINES (SC SASA >= 40 A^2, <= 30 A): {len(lys_df)} total ===")
    for pid, grp in lys_df.groupby("pdb"):
        print(f"  {pid}: {len(grp)} lysines -> {list(zip(grp['lys_resnum_fgfr3'], grp['dist_nz_to_exit_a'], grp['sc_sasa_mono_a2']))[:10]}")


if __name__ == "__main__":
    main()
