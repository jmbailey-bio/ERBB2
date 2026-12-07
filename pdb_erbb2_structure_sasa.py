#!/usr/bin/env python3
"""3D Structural Biology, Biological-Assembly & Crystallographic-Lattice Shrake-Rupley SASA & Exit-Vector Audit for Human ERBB2 (P04626).

Analyzes 14 experimental RCSB PDB structures (1.48-7.50 A):
  - 6 Human HER2 kinase domain complexes:
      8VB5 (1.48 A, YVMA exon-20 + clinical tucatinib A1AAC)
      8U8X (1.69 A, YVMA exon-20 + covalent Cys805 compound 27 W9N sharing zongertinib's benzimidazole headgroup)
      7PCD (1.77 A, WT HER2 + covalent Cys805 pyrimido[5,4-d]pyrimidine 70I sharing zongertinib's hinge + tucatinib's headgroup)
      3PP0 (2.25 A, WT HER2 + reversible SYR127063 03Q; ASU dimer vs BioAssembly 1 monomer ablation)
      3RCD (3.21 A, WT HER2 + TAK-285 03P)
      7JXH (3.27 A, WT HER2 + covalent JBJ-08-178-01 VOY)
  - 1 Human WT EGFR kinase selectivity comparator:
      9QXN (2.14 A, WT EGFR + clinical reversible sevabertinib A1JBI / BAY 2927088)
  - 7 Human HER2 extracellular domain (ECD) / antibody / heterodimer complexes (strictly selecting UniProt P04626 HER2 chains):
      1N8Z (2.52 A, trastuzumab Domain IV), 8VQE (2.67 A, S310F homodimer),
      9L1S (3.00 A, S310F + engineered pertuzumab T30S/D31A Fab), 8PWH (3.17 A, trastuzumab + pertuzumab ternary),
      1S78 (3.25 A, pertuzumab Domain II), 7MN8 (3.45 A, HER2 chain B / HER3 chain A / NRG1b + trastuzumab Fab),
      8FFJ (7.50 A, zanidatamab biparatopic ECD II + IV; low-resolution caveat disclosed).

Maps crystal residue indices explicitly to canonical UniProt P04626 numbering; builds BOTH deposited
Biological Assembly 1 AND full crystallographic space-group + neighboring unit-cell lattice symmetry mates;
computes 160-point Fibonacci Shrake-Rupley SASA (1.40 A water probe), Kabsch Ca RMSD and C-lobe-aligned
per-residue activation-loop/alpha-C displacement, charged-atom vs. CA salt-bridge distances, BOTH centroid-ray
and chemically grounded bond-axis outward exit-vector point-to-center distances, and surface lysine SASA.

Outputs:
  - erbb2_pdb_sasa_summary.csv
  - erbb2_pdb_exit_vectors.csv
  - erbb2_pdb_lysines.csv
  - erbb2_pdb_ecd_interfaces.csv
"""

from __future__ import annotations

import math
import re
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
PDB_DIR = BASE_DIR / ".cache" / "pdb"
PDB_DIR.mkdir(parents=True, exist_ok=True)

VDW_RADII: dict[str, float] = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
    "P": 1.80, "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98,
    "B": 1.92, "SE": 1.90,
}

SOLVENT_IONS = {
    "HOH", "SO4", "PO4", "GOL", "EDO", "NAG", "MAN", "BMA", "FUC", "CL", "NA",
    "MG", "ZN", "DMS", "ACT", "PEG", "MES", "TRS", "CIT", "FMT", "MPD", "CA", "K",
}

KINASE_SPECS = [
    ("8VB5", "A1AAC", "HER2_YVMA", "Tucatinib (clinical, reversible)", 0),
    ("8U8X", "W9N", "HER2_YVMA", "Compound 27 / BI-W9N (covalent Cys805, zongertinib headgroup)", 4),
    ("7PCD", "70I", "HER2_WT", "70I (covalent Cys805, zongertinib hinge + tucatinib headgroup)", 0),
    ("3PP0", "03Q", "HER2_WT", "SYR127063 (reversible ATP-competitive)", 0),
    ("3RCD", "03P", "HER2_WT", "TAK-285 (reversible dual HER2/EGFR)", 0),
    ("7JXH", "VOY", "HER2_WT", "JBJ-08-178-01 (covalent Cys805)", 0),
    ("9QXN", "A1JBI", "EGFR_WT", "Sevabertinib (clinical BAY 2927088, WT EGFR comparator)", 0),
]

ECD_SPECS = [
    ("1N8Z", "HER2 ECD + Trastuzumab Fab (Domain IV)", "X-RAY", 2.52, "Fab (A,B)"),
    ("8VQE", "HER2 S310F ECD Homodimer (activating mutant)", "CRYO-EM", 2.67, "HER2-S310F dimer mate (B)"),
    ("9L1S", "HER2 S310F ECD + Engineered Pertuzumab T30S/D31A Fab (Domain II)", "CRYO-EM", 3.00, "Pertuzumab-T30S/D31A Fab (B,C)"),
    ("8PWH", "HER2 ECD + Trastuzumab + Pertuzumab Ternary", "CRYO-EM", 3.17, "Trastuzumab + Pertuzumab Fabs (A,B,C,D)"),
    ("1S78", "HER2 ECD + Pertuzumab Fab (Domain II)", "X-RAY", 3.25, "Pertuzumab Fab (C,D)"),
    ("7MN8", "HER2 (chain B, P04626) / HER3 (chain A, P21860) / NRG1b + Trastuzumab Fab", "CRYO-EM", 3.45, "HER3 chain A (P21860)"),
    ("8FFJ", "HER2 ECD + Zanidatamab (biparatopic ECD II+IV; 7.50 A low-res)", "CRYO-EM", 7.50, "Zanidatamab (I,J,Q)"),
]

# Exact International Tables space-group fractional symmetry operators (R, t) for all 7 kinase crystal systems
SPACE_GROUP_OPS: dict[str, list[tuple[np.ndarray, np.ndarray]]] = {
    "P 1": [
        (np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float), np.array([0.0, 0.0, 0.0])),
    ],
    "P 1 21 1": [
        (np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float), np.array([0.0, 0.0, 0.0])),
        (np.array([[-1, 0, 0], [0, 1, 0], [0, 0, -1]], dtype=float), np.array([0.0, 0.5, 0.0])),
    ],
    "P 21 21 21": [
        (np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float), np.array([0.0, 0.0, 0.0])),
        (np.array([[1, 0, 0], [0, -1, 0], [0, 0, -1]], dtype=float), np.array([0.5, 0.5, 0.0])),
        (np.array([[-1, 0, 0], [0, 1, 0], [0, 0, -1]], dtype=float), np.array([0.0, 0.5, 0.5])),
        (np.array([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], dtype=float), np.array([0.5, 0.0, 0.5])),
    ],
    "P 31": [
        (np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float), np.array([0.0, 0.0, 0.0])),
        (np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]], dtype=float), np.array([0.0, 0.0, 1.0 / 3.0])),
        (np.array([[-1, 1, 0], [-1, 0, 0], [0, 0, 1]], dtype=float), np.array([0.0, 0.0, 2.0 / 3.0])),
    ],
}
# Construct I 2 3 (IT #197): 12 tetrahedral rotations x 2 body-centering translations
_I23_ROTS = [
    np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float),
    np.array([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], dtype=float),
    np.array([[-1, 0, 0], [0, 1, 0], [0, 0, -1]], dtype=float),
    np.array([[1, 0, 0], [0, -1, 0], [0, 0, -1]], dtype=float),
    np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=float),
    np.array([[0, 0, 1], [-1, 0, 0], [0, -1, 0]], dtype=float),
    np.array([[0, 0, -1], [-1, 0, 0], [0, 1, 0]], dtype=float),
    np.array([[0, 0, -1], [1, 0, 0], [0, -1, 0]], dtype=float),
    np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=float),
    np.array([[0, -1, 0], [0, 0, 1], [-1, 0, 0]], dtype=float),
    np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0]], dtype=float),
    np.array([[0, -1, 0], [0, 0, -1], [1, 0, 0]], dtype=float),
]
SPACE_GROUP_OPS["I 2 3"] = [
    (R, shift)
    for shift in (np.array([0.0, 0.0, 0.0]), np.array([0.5, 0.5, 0.5]))
    for R in _I23_ROTS
]


def parse_cell_and_space_group(text: str) -> tuple[dict[str, float] | None, str]:
    """Parse unit-cell constants and Hermann-Mauguin space-group name from mmCIF."""
    sg = (parse_cif_kv(text, "_symmetry.space_group_name_H-M") or "").strip()
    cell: dict[str, float] = {}
    for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"):
        v = parse_cif_kv(text, f"_cell.{k}")
        if v and v not in (".", "?"):
            cell[k] = float(v)
    return (cell if len(cell) == 6 else None), sg


def frac_to_cart_matrix(cell: dict[str, float]) -> np.ndarray:
    """Standard PDB/mmCIF crystallographic fractional-to-Cartesian orthogonalization matrix."""
    a, b, c = cell["length_a"], cell["length_b"], cell["length_c"]
    al = math.radians(cell["angle_alpha"])
    be = math.radians(cell["angle_beta"])
    ga = math.radians(cell["angle_gamma"])
    cos_a, cos_b, cos_g = math.cos(al), math.cos(be), math.cos(ga)
    sin_g = math.sin(ga)
    vol = a * b * c * math.sqrt(max(0.0, 1.0 - cos_a**2 - cos_b**2 - cos_g**2 + 2.0 * cos_a * cos_b * cos_g))
    return np.array(
        [
            [a, b * cos_g, c * cos_b],
            [0.0, b * sin_g, c * (cos_a - cos_b * cos_g) / sin_g],
            [0.0, 0.0, vol / (a * b * sin_g)],
        ],
        dtype=np.float64,
    )


def expand_crystal_lattice_neighbors(
    asu_xyz: np.ndarray,
    asu_elements: list[str],
    lig_xyz: np.ndarray,
    cell: dict[str, float] | None,
    space_group: str,
    cutoff: float = 8.0,
) -> tuple[np.ndarray, list[str], int]:
    """Expand crystallographic space-group symmetry mates + neighboring unit-cell translations near ligand."""
    if not cell or space_group not in SPACE_GROUP_OPS:
        return asu_xyz, asu_elements, 0
    M_f2c = frac_to_cart_matrix(cell)
    M_c2f = np.linalg.inv(M_f2c)
    asu_frac = (M_c2f @ asu_xyz.T).T
    lig_min = lig_xyz.min(axis=0) - cutoff
    lig_max = lig_xyz.max(axis=0) + cutoff

    extra_xyz_list = []
    extra_el_list: list[str] = []
    ops = SPACE_GROUP_OPS[space_group]
    for op_i, (R, t) in enumerate(ops):
        sym_frac = (asu_frac @ R.T) + t[None, :]
        # Shift center near ligand fractional centroid so we cover all neighboring unit cells (-1..+1 around nearest image)
        lig_center_frac = M_c2f @ lig_xyz.mean(axis=0)
        base_shift = np.round(lig_center_frac - sym_frac.mean(axis=0)).astype(int)
        for dx in range(base_shift[0] - 1, base_shift[0] + 2):
            for dy in range(base_shift[1] - 1, base_shift[1] + 2):
                for dz in range(base_shift[2] - 1, base_shift[2] + 2):
                    if op_i == 0 and dx == 0 and dy == 0 and dz == 0:
                        continue  # Skip original ASU copy (already included)
                    shifted_frac = sym_frac + np.array([dx, dy, dz], dtype=np.float64)
                    cart = (M_f2c @ shifted_frac.T).T
                    in_box = (
                        (cart[:, 0] >= lig_min[0]) & (cart[:, 0] <= lig_max[0])
                        & (cart[:, 1] >= lig_min[1]) & (cart[:, 1] <= lig_max[1])
                        & (cart[:, 2] >= lig_min[2]) & (cart[:, 2] <= lig_max[2])
                    )
                    if np.any(in_box):
                        idxs = np.where(in_box)[0]
                        extra_xyz_list.append(cart[idxs])
                        extra_el_list.extend(asu_elements[k] for k in idxs)
    if not extra_xyz_list:
        return asu_xyz, asu_elements, 0
    extra_xyz = np.vstack(extra_xyz_list)
    comb_xyz = np.vstack([asu_xyz, extra_xyz])
    comb_el = asu_elements + extra_el_list
    return comb_xyz, comb_el, len(extra_xyz)


def parse_uniprot_chains(text: str, target_uniprot: str = "P04626") -> dict[str, set[str]]:
    """Map UniProt accession -> set of auth_asym strand IDs directly from _struct_ref_seq."""
    acc_to_chains: dict[str, set[str]] = {}
    cols, rows = parse_cif_loop(text, "_struct_ref_seq.")
    if cols and "_struct_ref_seq.pdbx_strand_id" in cols and "_struct_ref_seq.pdbx_db_accession" in cols:
        i_ch = cols.index("_struct_ref_seq.pdbx_strand_id")
        i_acc = cols.index("_struct_ref_seq.pdbx_db_accession")
        for r in rows:
            if len(r) > max(i_ch, i_acc):
                acc_to_chains.setdefault(r[i_acc].strip(), set()).add(r[i_ch].strip())
    else:
        ch = parse_cif_kv(text, "_struct_ref_seq.pdbx_strand_id")
        acc = parse_cif_kv(text, "_struct_ref_seq.pdbx_db_accession")
        if ch and acc:
            acc_to_chains.setdefault(acc.strip(), set()).add(ch.strip())
    return acc_to_chains


def ensure_cif(pdb_id: str) -> Path:
    fp = PDB_DIR / f"{pdb_id}.cif"
    if not fp.exists():
        req = urllib.request.Request(
            f"https://files.rcsb.org/download/{pdb_id}.cif",
            headers={"User-Agent": "ERBB2-Translational-Pharmacology/1.0"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            fp.write_bytes(resp.read())
    return fp


def fibonacci_sphere(n_points: int = 160) -> np.ndarray:
    golden = math.pi * (3.0 - math.sqrt(5.0))
    pts = np.empty((n_points, 3), dtype=np.float64)
    for i in range(n_points):
        y = 1.0 - (i / float(n_points - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = golden * i
        pts[i] = (math.cos(th) * r, y, math.sin(th) * r)
    return pts


UNIT_SPHERE_160 = fibonacci_sphere(160)


def compute_sasa_160(
    target_indices: list[int],
    coords: np.ndarray,
    elements: list[str],
    probe: float = 1.40,
) -> dict[int, float]:
    """Exact 160-point Fibonacci Shrake-Rupley SASA (A^2) using vectorized neighbor pruning."""
    radii = np.array([VDW_RADII.get(e.strip().upper(), 1.70) + probe for e in elements], dtype=np.float64)
    out: dict[int, float] = {}
    for idx in target_indices:
        c0 = coords[idx]
        r0 = radii[idx]
        diffs = coords - c0
        dist2 = np.einsum("ij,ij->i", diffs, diffs)
        max_d = r0 + radii
        nbr_mask = (dist2 > 1e-9) & (dist2 < max_d * max_d)
        nbr_coords = coords[nbr_mask]
        nbr_r2 = (radii[nbr_mask]) ** 2
        if len(nbr_coords) == 0:
            out[idx] = round(4.0 * math.pi * r0 * r0, 3)
            continue
        test_pts = c0 + r0 * UNIT_SPHERE_160  # (160, 3)
        # (160, n_nbr) squared distances
        d2 = np.sum((test_pts[:, None, :] - nbr_coords[None, :, :]) ** 2, axis=2)
        buried = np.any(d2 < nbr_r2[None, :], axis=1)
        exposed = int(np.sum(~buried))
        out[idx] = round(4.0 * math.pi * r0 * r0 * (exposed / 160.0), 3)
    return out


def parse_cif_kv(text: str, key: str) -> str | None:
    m = re.search(rf"^{re.escape(key)}\s+('[^']*'|\"[^\"]*\"|\S+)", text, re.M)
    return m.group(1).strip("'\"") if m else None


def parse_cif_loop(text: str, prefix: str) -> tuple[list[str], list[list[str]]]:
    lines = text.splitlines()
    n = len(lines)
    i = 0
    while i < n:
        if lines[i].strip() == "loop_":
            cols = []
            j = i + 1
            while j < n and lines[j].strip().startswith("_"):
                cols.append(lines[j].strip())
                j += 1
            if any(c.startswith(prefix) for c in cols):
                rows = []
                while j < n:
                    s = lines[j].strip()
                    if not s or s == "#" or s == "loop_" or s.startswith("_") or s.startswith("data_"):
                        break
                    toks = re.findall(r"'[^']*'|\"[^\"]*\"|\S+", s)
                    rows.append([t.strip("'\"") for t in toks])
                    j += 1
                return cols, rows
            i = j
        else:
            i += 1
    return [], []


def parse_bioassembly1(text: str) -> tuple[set[str], list[tuple[np.ndarray, np.ndarray]]]:
    """Parse _pdbx_struct_assembly_gen (assembly_id=1) & _pdbx_struct_oper_list."""
    asym_ids: set[str] = set()
    op_ids: list[str] = []

    acols, arows = parse_cif_loop(text, "_pdbx_struct_assembly_gen.")
    if acols:
        i_id = acols.index("_pdbx_struct_assembly_gen.assembly_id")
        i_op = acols.index("_pdbx_struct_assembly_gen.oper_expression")
        i_as = acols.index("_pdbx_struct_assembly_gen.asym_id_list")
        for r in arows:
            if len(r) > max(i_id, i_op, i_as) and r[i_id] == "1":
                asym_ids.update(x.strip() for x in r[i_as].split(",") if x.strip())
                op_ids.extend(re.findall(r"[A-Za-z0-9]+", r[i_op]))
    else:
        aid = parse_cif_kv(text, "_pdbx_struct_assembly_gen.assembly_id")
        aop = parse_cif_kv(text, "_pdbx_struct_assembly_gen.oper_expression")
        aas = parse_cif_kv(text, "_pdbx_struct_assembly_gen.asym_id_list")
        if aid == "1" and aas:
            asym_ids.update(x.strip() for x in aas.split(",") if x.strip())
            if aop:
                op_ids.extend(re.findall(r"[A-Za-z0-9]+", aop))

    # Parse operators
    ops_map: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    ocols, orows = parse_cif_loop(text, "_pdbx_struct_oper_list.")
    if ocols and "_pdbx_struct_oper_list.id" in ocols:
        cid = ocols.index("_pdbx_struct_oper_list.id")
        for r in orows:
            if len(r) < len(ocols):
                continue
            oid = r[cid]
            try:
                M = np.array(
                    [
                        [float(r[ocols.index(f"_pdbx_struct_oper_list.matrix[{a}][{b}]")]) for b in (1, 2, 3)]
                        for a in (1, 2, 3)
                    ],
                    dtype=np.float64,
                )
                V = np.array(
                    [float(r[ocols.index(f"_pdbx_struct_oper_list.vector[{a}]")]) for a in (1, 2, 3)],
                    dtype=np.float64,
                )
                ops_map[oid] = (M, V)
            except (ValueError, KeyError):
                continue
    else:
        oid = parse_cif_kv(text, "_pdbx_struct_oper_list.id")
        if oid:
            try:
                M = np.array(
                    [
                        [float(parse_cif_kv(text, f"_pdbx_struct_oper_list.matrix[{a}][{b}]") or (1.0 if a == b else 0.0)) for b in (1, 2, 3)]
                        for a in (1, 2, 3)
                    ],
                    dtype=np.float64,
                )
                V = np.array(
                    [float(parse_cif_kv(text, f"_pdbx_struct_oper_list.vector[{a}]") or 0.0) for a in (1, 2, 3)],
                    dtype=np.float64,
                )
                ops_map[oid] = (M, V)
            except ValueError:
                pass

    transforms = [ops_map[o] for o in op_ids if o in ops_map]
    if not transforms:
        transforms = [(np.eye(3, dtype=np.float64), np.zeros(3, dtype=np.float64))]
    return asym_ids, transforms


def load_cif_atoms(pdb_id: str) -> tuple[pd.DataFrame, str, float | None, set[str], list[tuple[np.ndarray, np.ndarray]], str]:
    fp = ensure_cif(pdb_id)
    text = fp.read_text(encoding="utf-8", errors="ignore")
    meth = parse_cif_kv(text, "_exptl.method") or "UNKNOWN"
    res_s = parse_cif_kv(text, "_refine.ls_d_res_high") or parse_cif_kv(text, "_em_3d_reconstruction.resolution")
    res_val = float(res_s) if res_s and res_s not in (".", "?") else None
    bio_asyms, bio_ops = parse_bioassembly1(text)

    cols, rows = [], []
    in_a = False
    for ln in text.splitlines():
        if ln.startswith("_atom_site."):
            cols.append(ln.strip())
            in_a = True
            continue
        if in_a and (ln.startswith("#") or ln.startswith("_") or ln.startswith("loop_")):
            break
        if in_a and (ln.startswith("ATOM") or ln.startswith("HETATM")):
            p = ln.split()
            if len(p) >= len(cols):
                rows.append(p)
    c = {k: i for i, k in enumerate(cols)}
    recs = []
    for p in rows:
        alt = p[c["_atom_site.label_alt_id"]] if "_atom_site.label_alt_id" in c else "."
        if alt not in (".", "?", "A", "1"):
            continue
        el = p[c["_atom_site.type_symbol"]].upper()
        if el == "H":
            continue
        model = p[c["_atom_site.pdbx_PDB_model_num"]] if "_atom_site.pdbx_PDB_model_num" in c else "1"
        if model != "1":
            continue
        recs.append(
            {
                "group": p[c["_atom_site.group_PDB"]],
                "atom_id": p[c["_atom_site.label_atom_id"]].strip('"'),
                "comp_id": p[c["_atom_site.label_comp_id"]],
                "label_asym": p[c["_atom_site.label_asym_id"]],
                "auth_asym": p[c["_atom_site.auth_asym_id"]],
                "auth_seq": p[c["_atom_site.auth_seq_id"]],
                "ins_code": "" if p[c["_atom_site.pdbx_PDB_ins_code"]] in (".", "?") else p[c["_atom_site.pdbx_PDB_ins_code"]],
                "x": float(p[c["_atom_site.Cartn_x"]]),
                "y": float(p[c["_atom_site.Cartn_y"]]),
                "z": float(p[c["_atom_site.Cartn_z"]]),
                "bfactor": float(p[c["_atom_site.B_iso_or_equiv"]]) if p[c["_atom_site.B_iso_or_equiv"]] not in (".", "?") else np.nan,
                "element": el,
            }
        )
    return pd.DataFrame(recs), meth, res_val, bio_asyms, bio_ops, text


def kabsch_transform(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Return (R, P_mean, Q_mean, rmsd) superposing P onto Q."""
    Pm = P.mean(axis=0)
    Qm = Q.mean(axis=0)
    Pc = P - Pm
    Qc = Q - Qm
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    R = Vt.T @ D @ U.T
    P_rot = Pc @ R.T
    rmsd = float(np.sqrt(np.mean(np.sum((P_rot - Qc) ** 2, axis=1))))
    return R, Pm, Qm, rmsd


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    """Exact Kabsch superposition RMSD between paired (N, 3) coordinate arrays."""
    return kabsch_transform(P, Q)[3]


def canonical_resnum(auth_seq: str, ins_code: str, shift_after_775: int) -> int | None:
    if ins_code:
        return None  # YVMA insertion residues 775A-775D in 8VB5
    try:
        num = int(auth_seq)
    except ValueError:
        return None
    if shift_after_775 > 0:
        if 776 <= num <= 779:
            return None  # YVMA insertion residues 776-779 in 8U8X
        if num >= 780:
            return num - shift_after_775
    return num


def min_dist(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    d2 = np.sum((a[:, None, :] - b[None, :, :]) ** 2, axis=2)
    return float(np.sqrt(np.min(d2)))


def main() -> None:
    # Load 3PP0 reference CA coordinates for Kabsch alignment (canonical P04626 numbering)
    ref_df, _, _, _, _, _ = load_cif_atoms("3PP0")
    ref_prot_a = ref_df[(ref_df["group"] == "ATOM") & (ref_df["auth_asym"] == "A") & (ref_df["atom_id"] == "CA")].copy()
    ref_prot_a["can_res"] = [canonical_resnum(s, ic, 0) for s, ic in zip(ref_prot_a["auth_seq"], ref_prot_a["ins_code"])]
    ref_ca = {int(r["can_res"]): np.array([r["x"], r["y"], r["z"]]) for _, r in ref_prot_a.dropna(subset=["can_res"]).iterrows()}

    summary_rows = []
    exit_rows = []
    lysine_rows = []

    for pdb_id, lig_code, protein_state, lig_desc, shift_after_775 in KINASE_SPECS:
        df, meth, res_val, bio_asyms, bio_ops, cif_text = load_cif_atoms(pdb_id)
        cell, space_group = parse_cell_and_space_group(cif_text)
        # Filter non-solvent atoms
        non_sol = df[~df["comp_id"].isin(SOLVENT_IONS)].copy()
        prot_chains = sorted(non_sol.loc[non_sol["group"] == "ATOM", "auth_asym"].unique())
        ch0 = prot_chains[0]

        # Build BioAssembly 1 coordinate frame (strictly honoring _pdbx_struct_assembly_gen & oper_list)
        bio_base = non_sol[non_sol["label_asym"].isin(bio_asyms)].copy() if bio_asyms else non_sol.copy()
        bio_parts = []
        for op_idx, (M, V) in enumerate(bio_ops):
            part = bio_base.copy()
            xyz = part[["x", "y", "z"]].to_numpy(dtype=np.float64)
            xyz_t = (xyz @ M.T) + V[None, :]
            part["x"], part["y"], part["z"] = xyz_t[:, 0], xyz_t[:, 1], xyz_t[:, 2]
            part["bio_copy"] = op_idx
            bio_parts.append(part)
        bio_df = pd.concat(bio_parts, ignore_index=True)

        # Pick the primary protein chain inside BioAssembly 1 and its closest bound ligand instance
        bio_prot_chains = sorted(bio_base.loc[bio_base["group"] == "ATOM", "auth_asym"].unique())
        ch0 = bio_prot_chains[0] if bio_prot_chains else prot_chains[0]
        bio_lig_cands = bio_base[bio_base["comp_id"] == lig_code]
        if len(bio_lig_cands):
            lig_lasym = bio_lig_cands["label_asym"].iloc[0]
            lig_auth_asym = bio_lig_cands["auth_asym"].iloc[0]
        else:
            all_lig = non_sol[non_sol["comp_id"] == lig_code]
            lig_lasym = all_lig["label_asym"].iloc[0]
            lig_auth_asym = all_lig["auth_asym"].iloc[0]

        # Primary chain + its bound ligand in ASU vs BioAssembly 1
        asu_df = non_sol.reset_index(drop=True)
        monomer_df = non_sol[
            ((non_sol["group"] == "ATOM") & (non_sol["auth_asym"] == ch0))
            | ((non_sol["comp_id"] == lig_code) & (non_sol["label_asym"] == lig_lasym))
        ].reset_index(drop=True)

        # Map canonical residue numbers on primary protein chain
        prot0 = monomer_df[monomer_df["group"] == "ATOM"].copy()
        if protein_state == "EGFR_WT":
            # Map EGFR P00533 -> equivalent HER2 P04626 (+8 offset in catalytic domain: K745->K753, E762->E770, C775->S783, T790->T798, M793->M801, C797->C805, D855->D863)
            prot0["can_res"] = [int(s) + 8 if s.isdigit() else None for s in prot0["auth_seq"]]
        else:
            prot0["can_res"] = [canonical_resnum(s, ic, shift_after_775) for s, ic in zip(prot0["auth_seq"], prot0["ins_code"])]

        lig0 = monomer_df[monomer_df["comp_id"] == lig_code].copy()
        lig_xyz = lig0[["x", "y", "z"]].to_numpy(dtype=np.float64)

        # Kabsch Ca RMSD to 3PP0 over all shared Ca AND conserved C-lobe helical core (810-855, 900-960)
        ca0 = prot0[prot0["atom_id"] == "CA"].dropna(subset=["can_res"])
        ca_map = {int(r["can_res"]): np.array([r["x"], r["y"], r["z"]]) for _, r in ca0.iterrows()}
        shared_res = sorted(set(ref_ca.keys()) & set(ca_map.keys()))
        P = np.array([ca_map[r] for r in shared_res])
        Q = np.array([ref_ca[r] for r in shared_res])
        rmsd_3pp0 = kabsch_rmsd(P, Q) if len(shared_res) >= 100 else np.nan
        core_res = [r for r in shared_res if (810 <= r <= 855) or (900 <= r <= 960)]
        max_disp_A = np.nan
        max_disp_res = None
        if len(core_res) >= 60:
            P_core = np.array([ca_map[r] for r in core_res])
            Q_core = np.array([ref_ca[r] for r in core_res])
            R_c, Pm_c, Qm_c, rmsd_core = kabsch_transform(P_core, Q_core)
            # Compute per-residue Ca displacement across all shared residues after C-lobe helical core fit
            P_all_rot = ((P - Pm_c) @ R_c.T) + Qm_c
            disps = np.linalg.norm(P_all_rot - Q, axis=1)
            imax = int(np.argmax(disps))
            max_disp_A = float(disps[imax])
            max_disp_res = int(shared_res[imax])
        else:
            rmsd_core = np.nan

        # Exact charged-atom vs CA salt-bridge geometry: Lys753 (K745 EGFR) -- Glu770 (E762 EGFR)
        def get_atom_xyz(can_r: int, atom_names: list[str] | None = None) -> np.ndarray:
            sub = prot0[prot0["can_res"] == can_r]
            if atom_names is not None:
                sub = sub[sub["atom_id"].isin(atom_names)]
            return sub[["x", "y", "z"]].to_numpy(dtype=np.float64)

        k753_nz = get_atom_xyz(753, ["NZ"])
        e770_oe = get_atom_xyz(770, ["OE1", "OE2"])
        k753_ca = get_atom_xyz(753, ["CA"])
        e770_ca = get_atom_xyz(770, ["CA"])
        sb_charged = min_dist(k753_nz, e770_oe)
        sb_ca = min_dist(k753_ca, e770_ca)

        # Key selectivity & covalent distances:
        # Ser783 (HER2) vs Cys775 (EGFR) [can_res=783]: polar OG/SG and all heavy atoms
        s783_polar = get_atom_xyz(783, ["OG", "SG"])
        s783_all = get_atom_xyz(783)
        d_s783_polar = min_dist(lig_xyz, s783_polar)
        d_s783_heavy = min_dist(lig_xyz, s783_all)

        # Gatekeeper Thr798 (EGFR Thr790) [can_res=798]
        d_t798_og1 = min_dist(lig_xyz, get_atom_xyz(798, ["OG1"]))
        d_t798_heavy = min_dist(lig_xyz, get_atom_xyz(798))

        # Hinge Met801 (EGFR Met793) backbone N [can_res=801]
        d_m801_n = min_dist(lig_xyz, get_atom_xyz(801, ["N"]))

        # Covalent Cys805:SG (EGFR Cys797:SG) [can_res=805]
        c805_sg = get_atom_xyz(805, ["SG"])
        d_c805_sg = min_dist(lig_xyz, c805_sg)
        covalent_bound = bool(np.isfinite(d_c805_sg) and d_c805_sg < 2.20)

        # DFG Asp863 (EGFR Asp855) [can_res=863]
        d_d863_heavy = min_dist(lig_xyz, get_atom_xyz(863))

        # Compute 160-point Fibonacci SASA on Monomer, BioAssembly 1, AND full ASU for ligand atoms
        lig_mon_idx = monomer_df.index[monomer_df["comp_id"] == lig_code].tolist()
        sasa_mon = compute_sasa_160(
            lig_mon_idx,
            monomer_df[["x", "y", "z"]].to_numpy(dtype=np.float64),
            monomer_df["element"].tolist(),
        )
        # BioAssembly 1 copy 0 ligand indices
        lig_bio_idx = bio_df.index[(bio_df["comp_id"] == lig_code) & (bio_df["label_asym"] == lig_lasym) & (bio_df["bio_copy"] == 0)].tolist()
        sasa_bio = compute_sasa_160(
            lig_bio_idx,
            bio_df[["x", "y", "z"]].to_numpy(dtype=np.float64),
            bio_df["element"].tolist(),
        )
        # Full ASU ligand indices
        lig_asu_idx = asu_df.index[(asu_df["comp_id"] == lig_code) & (asu_df["label_asym"] == lig_lasym)].tolist()
        asu_xyz = asu_df[["x", "y", "z"]].to_numpy(dtype=np.float64)
        asu_el = asu_df["element"].tolist()
        sasa_asu = compute_sasa_160(lig_asu_idx, asu_xyz, asu_el)

        # Full crystallographic lattice expansion (space-group symmetry mates + neighboring unit-cell translations)
        lat_xyz, lat_el, n_lat_nbr = expand_crystal_lattice_neighbors(
            asu_xyz, asu_el, lig_xyz, cell, space_group, cutoff=8.0
        )
        sasa_lat = compute_sasa_160(lig_asu_idx, lat_xyz, lat_el)

        # Map atom_id -> SASA across monomer / bio1 / asu / crystal lattice
        mon_by_atom = {monomer_df.loc[i, "atom_id"]: sasa_mon[i] for i in lig_mon_idx}
        bio_by_atom = {bio_df.loc[i, "atom_id"]: sasa_bio[i] for i in lig_bio_idx}
        asu_by_atom = {asu_df.loc[i, "atom_id"]: sasa_asu[i] for i in lig_asu_idx}
        lat_by_atom = {asu_df.loc[i, "atom_id"]: sasa_lat[i] for i in lig_asu_idx}

        tot_sasa_mon = sum(mon_by_atom.values())
        tot_sasa_bio = sum(bio_by_atom.values())
        tot_sasa_asu = sum(asu_by_atom.values())
        tot_sasa_lat = sum(lat_by_atom.values())
        delta_bio_mon = tot_sasa_mon - tot_sasa_bio
        delta_asu_bio = tot_sasa_bio - tot_sasa_asu
        delta_lat_occlusion = tot_sasa_asu - tot_sasa_lat

        # Rank top exit-vector atoms & compute BOTH centroid-ray AND chemically grounded bond-axis clearances
        lig_centroid = lig_xyz.mean(axis=0)
        prot_xyz_bio = bio_df[bio_df["group"] == "ATOM"][["x", "y", "z"]].to_numpy(dtype=np.float64)
        lig_atom_xyz = {
            r["atom_id"]: np.array([r["x"], r["y"], r["z"]], dtype=np.float64)
            for _, r in lig0.iterrows()
        }
        ranked_atoms = sorted(bio_by_atom.items(), key=lambda kv: kv[1], reverse=True)
        top_exit_atom, top_exit_sasa = ranked_atoms[0]

        def compute_ray_clearances(origin: np.ndarray, direction: np.ndarray) -> dict[float, float]:
            dn = np.linalg.norm(direction)
            uv = direction / dn if dn > 1e-6 else np.array([1.0, 0.0, 0.0])
            res_c: dict[float, float] = {}
            for step in (2.0, 4.0, 6.0):
                pt = origin + step * uv
                res_c[step] = round(float(np.min(np.linalg.norm(prot_xyz_bio - pt[None, :], axis=1))), 2)
            return res_c

        # Explicit valence-bond exit axes for 8VB5 tucatinib (replaced oxazoline N2->C5 and retained anilide C6->N2)
        explicit_bond_axes: list[tuple[str, str, str, str]] = []
        if pdb_id == "8VB5":
            explicit_bond_axes = [
                ("N2->C5 (replaced oxazoline bond)", "N2", "C5", "C5"),
                ("C6->N2 (retained C6-anilide bond)", "C6", "N2", "N2"),
                ("C1->C2 (oxazoline methylene bond)", "C1", "C2", "C2"),
            ]

        for rank_k, (aid, bio_a) in enumerate(ranked_atoms[:5], 1):
            row_a = lig0[lig0["atom_id"] == aid].iloc[0]
            a_xyz = lig_atom_xyz[aid]
            clr_cent = compute_ray_clearances(a_xyz, a_xyz - lig_centroid)
            # Find bonded heavy-atom neighbor (< 1.95 A) most collinear with outward direction for valence-bond ray
            nbrs = [
                (oid, oxyz, float(np.linalg.norm(a_xyz - oxyz)))
                for oid, oxyz in lig_atom_xyz.items()
                if oid != aid and 0.9 < float(np.linalg.norm(a_xyz - oxyz)) < 1.95
            ]
            if nbrs:
                # Choose bonded neighbor yielding maximum outward dot product with (a_xyz - centroid)
                c_uv = (a_xyz - lig_centroid) / max(1e-6, float(np.linalg.norm(a_xyz - lig_centroid)))
                best_nbr = max(
                    nbrs,
                    key=lambda t: float(np.dot((a_xyz - t[1]) / max(1e-6, t[2]), c_uv)),
                )
                b_lbl = f"{best_nbr[0]}->{aid}"
                clr_bond = compute_ray_clearances(a_xyz, a_xyz - best_nbr[1])
            else:
                b_lbl = "centroid_only"
                clr_bond = {2.0: np.nan, 4.0: np.nan, 6.0: np.nan}

            exit_rows.append(
                {
                    "pdb_id": pdb_id,
                    "protein_state": protein_state,
                    "ligand_ccd": lig_code,
                    "rank": rank_k,
                    "atom_id": aid,
                    "element": row_a["element"],
                    "sasa_bio1_A2": round(bio_a, 2),
                    "sasa_monomer_A2": round(mon_by_atom.get(aid, np.nan), 2),
                    "sasa_asu_A2": round(asu_by_atom.get(aid, np.nan), 2),
                    "sasa_lattice_A2": round(lat_by_atom.get(aid, np.nan), 2),
                    "bfactor": round(float(row_a["bfactor"]), 1) if np.isfinite(row_a["bfactor"]) else np.nan,
                    "clearance_plus2A": clr_cent[2.0],
                    "clearance_plus4A": clr_cent[4.0],
                    "clearance_plus6A": clr_cent[6.0],
                    "bond_axis_label": b_lbl,
                    "bond_clearance_plus2A": clr_bond[2.0],
                    "bond_clearance_plus4A": clr_bond[4.0],
                    "bond_clearance_plus6A": clr_bond[6.0],
                }
            )

        # Also export explicit chemical attachment bond axes for 8VB5 (N2->C5 and C6->N2)
        for ax_lbl, a_from, a_to, origin_atom in explicit_bond_axes:
            if a_from in lig_atom_xyz and a_to in lig_atom_xyz:
                o_xyz = lig_atom_xyz[origin_atom]
                clr_ax = compute_ray_clearances(o_xyz, lig_atom_xyz[a_to] - lig_atom_xyz[a_from])
                clr_c = compute_ray_clearances(o_xyz, o_xyz - lig_centroid)
                r_o = lig0[lig0["atom_id"] == origin_atom].iloc[0]
                exit_rows.append(
                    {
                        "pdb_id": pdb_id,
                        "protein_state": protein_state,
                        "ligand_ccd": lig_code,
                        "rank": 0,
                        "atom_id": origin_atom,
                        "element": r_o["element"],
                        "sasa_bio1_A2": round(bio_by_atom.get(origin_atom, np.nan), 2),
                        "sasa_monomer_A2": round(mon_by_atom.get(origin_atom, np.nan), 2),
                        "sasa_asu_A2": round(asu_by_atom.get(origin_atom, np.nan), 2),
                        "sasa_lattice_A2": round(lat_by_atom.get(origin_atom, np.nan), 2),
                        "bfactor": round(float(r_o["bfactor"]), 1) if np.isfinite(r_o["bfactor"]) else np.nan,
                        "clearance_plus2A": clr_c[2.0],
                        "clearance_plus4A": clr_c[4.0],
                        "clearance_plus6A": clr_c[6.0],
                        "bond_axis_label": ax_lbl,
                        "bond_clearance_plus2A": clr_ax[2.0],
                        "bond_clearance_plus4A": clr_ax[4.0],
                        "bond_clearance_plus6A": clr_ax[6.0],
                    }
                )

        # Disordered activation loop / missing residues check (canonical 863-890)
        resolved_aloop = sum(1 for r in range(863, 891) if r in ca_map)
        missing_aloop = 28 - resolved_aloop

        summary_rows.append(
            {
                "pdb_id": pdb_id,
                "protein_state": protein_state,
                "ligand_ccd": lig_code,
                "ligand_description": lig_desc,
                "method": meth,
                "space_group": space_group,
                "resolution_A": round(res_val, 2) if res_val else np.nan,
                "n_asu_protein_chains": len(prot_chains),
                "bioassembly1_n_ops": len(bio_ops),
                "kabsch_ca_rmsd_vs_3PP0_A": round(rmsd_3pp0, 3) if np.isfinite(rmsd_3pp0) else np.nan,
                "core_clobe_rmsd_vs_3PP0_A": round(rmsd_core, 3) if np.isfinite(rmsd_core) else np.nan,
                "max_ca_disp_clobe_fit_A": round(max_disp_A, 2) if np.isfinite(max_disp_A) else np.nan,
                "max_ca_disp_resnum": max_disp_res if max_disp_res is not None else np.nan,
                "n_aligned_ca": len(shared_res),
                "k753_e770_charged_nz_oe_A": round(sb_charged, 2) if np.isfinite(sb_charged) else np.nan,
                "k753_e770_ca_ca_A": round(sb_ca, 2) if np.isfinite(sb_ca) else np.nan,
                "lig_to_s783_or_c775_polar_A": round(d_s783_polar, 2) if np.isfinite(d_s783_polar) else np.nan,
                "lig_to_s783_or_c775_heavy_A": round(d_s783_heavy, 2) if np.isfinite(d_s783_heavy) else np.nan,
                "lig_to_t798_og1_A": round(d_t798_og1, 2) if np.isfinite(d_t798_og1) else np.nan,
                "lig_to_m801_hinge_N_A": round(d_m801_n, 2) if np.isfinite(d_m801_n) else np.nan,
                "lig_to_c805_sg_A": round(d_c805_sg, 2) if np.isfinite(d_c805_sg) else np.nan,
                "covalent_c805_bound": covalent_bound,
                "lig_to_d863_heavy_A": round(d_d863_heavy, 2) if np.isfinite(d_d863_heavy) else np.nan,
                "lig_total_sasa_bio1_A2": round(tot_sasa_bio, 2),
                "lig_total_sasa_monomer_A2": round(tot_sasa_mon, 2),
                "lig_total_sasa_asu_A2": round(tot_sasa_asu, 2),
                "lig_total_sasa_crystal_lattice_A2": round(tot_sasa_lat, 2),
                "delta_sasa_bio1_vs_monomer_A2": round(delta_bio_mon, 2),
                "delta_sasa_asu_vs_bio1_A2": round(delta_asu_bio, 2),
                "delta_sasa_crystal_lattice_occlusion_A2": round(delta_lat_occlusion, 2),
                "n_crystal_lattice_neighbor_atoms": n_lat_nbr,
                "top_exit_atom": top_exit_atom,
                "top_exit_sasa_bio1_A2": round(top_exit_sasa, 2),
                "missing_aloop_residues_863_890": missing_aloop,
            }
        )

        # Surface lysine SASA audit on primary HER2 crystal scaffolds (8VB5 tucatinib, 8U8X W9N, 7PCD 70I, 3PP0 WT)
        if pdb_id in ("8VB5", "8U8X", "7PCD", "3PP0"):
            top_row = lig0[lig0["atom_id"] == top_exit_atom].iloc[0]
            exit_pt = np.array([top_row["x"], top_row["y"], top_row["z"]], dtype=np.float64)
            # Compute SASA for all LYS side-chain atoms in BioAssembly 1 copy 0
            lys_mask = (bio_df["group"] == "ATOM") & (bio_df["auth_asym"] == ch0) & (bio_df["bio_copy"] == 0) & (bio_df["comp_id"] == "LYS")
            lys_sc_idx = bio_df.index[lys_mask & (~bio_df["atom_id"].isin(["N", "CA", "C", "O"]))].tolist()
            lys_sasa = compute_sasa_160(
                lys_sc_idx,
                bio_df[["x", "y", "z"]].to_numpy(dtype=np.float64),
                bio_df["element"].tolist(),
            )
            bio_lys = bio_df[lys_mask].copy()
            for (aseq, icode), grp in bio_lys.groupby(["auth_seq", "ins_code"]):
                can_r = canonical_resnum(aseq, icode, shift_after_775)
                sc_rows = grp[~grp["atom_id"].isin(["N", "CA", "C", "O"])]
                sc_sasa = sum(lys_sasa.get(i, 0.0) for i in sc_rows.index)
                nz_rows = grp[grp["atom_id"] == "NZ"]
                ca_rows = grp[grp["atom_id"] == "CA"]
                nz_resolved = len(nz_rows) > 0
                if nz_resolved:
                    pt = nz_rows.iloc[0][["x", "y", "z"]].to_numpy(dtype=np.float64)
                    dist_type = "NZ"
                elif len(ca_rows) > 0:
                    pt = ca_rows.iloc[0][["x", "y", "z"]].to_numpy(dtype=np.float64)
                    dist_type = "CA_fallback"
                else:
                    continue
                dist_exit = float(np.linalg.norm(pt - exit_pt))
                if sc_sasa >= 40.0 or (not nz_resolved and dist_exit <= 30.0):
                    lysine_rows.append(
                        {
                            "pdb_id": pdb_id,
                            "ligand_ccd": lig_code,
                            "exit_atom": top_exit_atom,
                            "crystal_resnum": f"{aseq}{icode}",
                            "canonical_P04626_resnum": can_r,
                            "nz_resolved": nz_resolved,
                            "distance_anchor": dist_type,
                            "dist_to_exit_A": round(dist_exit, 2),
                            "sidechain_sasa_A2": round(sc_sasa, 2),
                            "within_30A": dist_exit <= 30.0,
                        }
                    )

    # ---------- ECD / Antibody / Heterodimer Interface Burial Audit (Strict UniProt P04626 Chain Selection) ----------
    def compute_one_sided_burial(prot_df: pd.DataFrame, target_ch: str, partner_chs: set[str]) -> tuple[float, int]:
        sub_df = prot_df[prot_df["auth_asym"].isin({target_ch} | partner_chs)].reset_index(drop=True)
        h_idx = sub_df.index[sub_df["auth_asym"] == target_ch].tolist()
        o_idx = sub_df.index[sub_df["auth_asym"].isin(partner_chs)].tolist()
        if not h_idx or not o_idx:
            return np.nan, 0
        all_xyz = sub_df[["x", "y", "z"]].to_numpy(dtype=np.float64)
        all_el = sub_df["element"].tolist()
        h_xyz = all_xyz[h_idx]
        o_xyz = all_xyz[o_idx]
        near_h_local = [
            li for li in range(len(h_idx))
            if float(np.min(np.sum((o_xyz - h_xyz[li]) ** 2, axis=1))) < 8.5 * 8.5
        ]
        if not near_h_local:
            return 0.0, 0
        near_h_global = [h_idx[li] for li in near_h_local]
        s_cplx = compute_sasa_160(near_h_global, all_xyz, all_el)
        h_only_df = sub_df[sub_df["auth_asym"] == target_ch].reset_index(drop=True)
        s_mono = compute_sasa_160(
            near_h_local,
            h_only_df[["x", "y", "z"]].to_numpy(dtype=np.float64),
            h_only_df["element"].tolist(),
        )
        buried = sum(max(0.0, s_mono[li] - s_cplx[h_idx[li]]) for li in near_h_local)
        iface_seqs = {
            h_only_df.loc[li, "auth_seq"]
            for li in near_h_local
            if s_mono[li] - s_cplx[h_idx[li]] > 1.0
        }
        return float(buried), len(iface_seqs)

    ecd_rows = []
    for pdb_id, desc, meth_lbl, exp_res, primary_partner_desc in ECD_SPECS:
        df, meth, res_val, bio_asyms, bio_ops, cif_text = load_cif_atoms(pdb_id)
        prot = df[(df["group"] == "ATOM") & (df["label_asym"].isin(bio_asyms) if bio_asyms else True)].reset_index(drop=True)
        chains = sorted(prot["auth_asym"].unique())
        ch_lens = {ch: int(prot[prot["auth_asym"] == ch]["auth_seq"].nunique()) for ch in chains}

        # Select HER2 strictly via UniProt P04626 annotation from _struct_ref_seq (NEVER longest-chain heuristic!)
        uniprot_map = parse_uniprot_chains(cif_text, "P04626")
        her2_annotated = sorted(c for c in uniprot_map.get("P04626", set()) if c in chains)
        assert her2_annotated, f"No UniProt P04626 chain found in {pdb_id} BioAssembly 1!"
        her2_ch = her2_annotated[0]
        all_partners = {c for c in chains if c != her2_ch}

        buried_all, n_res_all = compute_one_sided_burial(prot, her2_ch, all_partners)

        # Pairwise HER2-vs-HER3 burial for 7MN8 (selecting HER3 strictly via UniProt P21860); else primary partner set
        if pdb_id == "7MN8":
            her3_chs = {c for c in uniprot_map.get("P21860", set()) if c in chains}
            assert her3_chs == {"A"}, f"Expected 7MN8 HER3 P21860 on chain A, got {her3_chs}"
            buried_pair, n_res_pair = compute_one_sided_burial(prot, her2_ch, her3_chs)
            pair_chs_str = ",".join(sorted(her3_chs))
        else:
            buried_pair, n_res_pair = buried_all, n_res_all
            pair_chs_str = ",".join(sorted(all_partners))

        ecd_rows.append(
            {
                "pdb_id": pdb_id,
                "complex_description": desc,
                "method": meth_lbl,
                "resolution_A": round(res_val, 2) if res_val else exp_res,
                "n_bioassembly1_chains": len(chains),
                "primary_her2_chain": her2_ch,
                "primary_her2_uniprot": "P04626",
                "primary_her2_residues": ch_lens[her2_ch],
                "all_partner_chains": ",".join(sorted(all_partners)),
                "her2_buried_all_partners_sasa_A2": round(buried_all, 1) if np.isfinite(buried_all) else np.nan,
                "her2_interface_res_all_partners": n_res_all,
                "primary_partner_label": primary_partner_desc,
                "primary_partner_chains": pair_chs_str,
                "her2_buried_primary_partner_sasa_A2": round(buried_pair, 1) if np.isfinite(buried_pair) else np.nan,
                "her2_interface_res_primary_partner": n_res_pair,
            }
        )

    sum_df = pd.DataFrame(summary_rows)
    exit_df = pd.DataFrame(exit_rows)
    lys_df = pd.DataFrame(lysine_rows).sort_values(["pdb_id", "dist_to_exit_A"]).reset_index(drop=True)
    ecd_df = pd.DataFrame(ecd_rows)

    sum_df.to_csv(BASE_DIR / "erbb2_pdb_sasa_summary.csv", index=False)
    exit_df.to_csv(BASE_DIR / "erbb2_pdb_exit_vectors.csv", index=False)
    lys_df.to_csv(BASE_DIR / "erbb2_pdb_lysines.csv", index=False)
    ecd_df.to_csv(BASE_DIR / "erbb2_pdb_ecd_interfaces.csv", index=False)

    print("=== KINASE DOMAIN 3D STRUCTURE, CRYSTAL-LATTICE PACKING & SASA SUMMARY ===")
    print(sum_df[["pdb_id","protein_state","ligand_ccd","space_group","resolution_A","core_clobe_rmsd_vs_3PP0_A","max_ca_disp_clobe_fit_A","k753_e770_charged_nz_oe_A","lig_to_s783_or_c775_polar_A","lig_to_c805_sg_A","lig_total_sasa_asu_A2","lig_total_sasa_crystal_lattice_A2","delta_sasa_crystal_lattice_occlusion_A2","top_exit_atom","top_exit_sasa_bio1_A2"]].to_string(index=False))
    print("\n=== TOP EXIT VECTORS (RANK 0-2 PER KINASE: CENTROID VS BOND AXIS) ===")
    print(exit_df[exit_df["rank"] <= 2][["pdb_id","rank","atom_id","sasa_bio1_A2","clearance_plus2A","clearance_plus4A","clearance_plus6A","bond_axis_label","bond_clearance_plus2A","bond_clearance_plus4A","bond_clearance_plus6A"]].to_string(index=False))
    print("\n=== SOLVENT-EXPOSED LYSINES ON 8VB5 (TUCATINIB) & 8U8X (W9N) ===")
    print(lys_df[lys_df["pdb_id"].isin(["8VB5", "8U8X"])].head(24).to_string(index=False))
    print("\n=== HER2 (UNIPROT P04626) ECD / ANTIBODY / HETERODIMER INTERFACES ===")
    print(ecd_df[["pdb_id","primary_her2_chain","primary_her2_residues","all_partner_chains","her2_buried_all_partners_sasa_A2","her2_interface_res_all_partners","primary_partner_chains","her2_buried_primary_partner_sasa_A2","her2_interface_res_primary_partner"]].to_string(index=False))


if __name__ == "__main__":
    main()
