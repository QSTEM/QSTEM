"""Atomic models: reading .cfg (AtomEye extended CFG, the QSTEM model format), .cif and .xyz files, writing .cfg.

A :class:`Structure` stores fractional coordinates and the cell matrix ``M`` whose *columns* are the lattice
vectors a, b, c (as ``Mm`` in the MATLAB GUI: ``cartesian = M @ fractional``).
"""
from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np

ELEMENTS = ["", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
            "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
            "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
            "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf",
            "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
            "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf"]
Z_OF = {e: z for z, e in enumerate(ELEMENTS) if e}
# standard atomic weights (for the .cfg mass lines)
MASSES = [0, 1.008, 4.003, 6.94, 9.012, 10.81, 12.011, 14.007, 15.999, 18.998, 20.18, 22.99, 24.305, 26.982, 28.085,
          30.974, 32.06, 35.45, 39.948, 39.098, 40.078, 44.956, 47.867, 50.942, 51.996, 54.938, 55.845, 58.933,
          58.693, 63.546, 65.38, 69.723, 72.63, 74.922, 78.971, 79.904, 83.798, 85.468, 87.62, 88.906, 91.224,
          92.906, 95.95, 97.0, 101.07, 102.91, 106.42, 107.87, 112.41, 114.82, 118.71, 121.76, 127.6, 126.9, 131.29,
          132.91, 137.33, 138.91, 140.12, 140.91, 144.24, 145.0, 150.36, 151.96, 157.25, 158.93, 162.5, 164.93,
          167.26, 168.93, 173.05, 174.97, 178.49, 180.95, 183.84, 186.21, 190.23, 192.22, 195.08, 196.97, 200.59,
          204.38, 207.2, 208.98, 209.0, 210.0, 222.0, 223.0, 226.0, 227.0, 232.04, 231.04, 238.03, 237.0, 244.0,
          243.0, 247.0, 247.0, 251.0]


def element_of(symbol: str):
    """(Z, charge) from a type symbol or label such as 'Sr', 'Ti4+', 'O2-', 'O1', 'FE'."""
    m = re.match(r"([A-Za-z]+)", symbol.strip())
    if not m:
        return 0, 0.0
    s = m.group(1)
    for n in (2, 1):
        e = s[:n].capitalize()
        if len(e) == n and e in Z_OF:
            rest = symbol.strip()[m.end():]
            q = 0.0
            mq = re.search(r"(\d*)([+-])\s*$", rest)
            if mq:
                q = float(mq.group(1) or 1) * (1 if mq.group(2) == "+" else -1)
            return Z_OF[e], q
    return 0, 0.0


def cell_matrix(a, b, c, alpha, beta, gamma) -> np.ndarray:
    """Columns: lattice vectors (a along x, b in the xy plane)."""
    ca, cb, cg = (math.cos(math.radians(x)) for x in (alpha, beta, gamma))
    sg = math.sin(math.radians(gamma))
    v1 = [a, 0, 0]
    v2 = [b * cg, b * sg, 0]
    cx = c * cb
    cy = c * (ca - cb * cg) / sg
    cz = math.sqrt(max(c * c - cx * cx - cy * cy, 0))
    return np.array([v1, v2, [cx, cy, cz]]).T


@dataclass
class Structure:
    M: np.ndarray                              # 3x3, columns a, b, c in angstrom
    frac: np.ndarray                           # N x 3 fractional coordinates
    Z: np.ndarray                              # N atomic numbers
    B: np.ndarray                              # N Debye-Waller factors B = 8 pi^2 <u^2> (A^2)
    occ: np.ndarray                            # N occupancies
    q: np.ndarray                              # N charges
    name: str = ""
    source: str = ""                           # file name or database reference
    notes: List[str] = field(default_factory=list)

    @property
    def natoms(self) -> int:
        return len(self.Z)

    @property
    def cart(self) -> np.ndarray:
        return self.frac @ self.M.T

    @property
    def cell_parameters(self):
        a, b, c = (np.linalg.norm(self.M[:, i]) for i in range(3))
        al = math.degrees(math.acos(np.dot(self.M[:, 1], self.M[:, 2]) / (b * c)))
        be = math.degrees(math.acos(np.dot(self.M[:, 0], self.M[:, 2]) / (a * c)))
        ga = math.degrees(math.acos(np.dot(self.M[:, 0], self.M[:, 1]) / (a * b)))
        return a, b, c, al, be, ga

    @property
    def formula(self) -> str:
        zs, n = np.unique(self.Z, return_counts=True)
        w = [(ELEMENTS[z], c * o) for z, c, o in zip(zs, n, [self.occ[self.Z == z].mean() for z in zs])]
        return " ".join(f"{e}{('%g' % round(c, 3)) if abs(c - 1) > 1e-6 else ''}" for e, c in sorted(w))

    def atom_pos(self) -> np.ndarray:
        """[Z x y z B occ q] with fractional x, y, z (handles.atomPos of the MATLAB GUI)."""
        return np.column_stack([self.Z, self.frac, self.B, self.occ, self.q])

    def supercell(self, nx: int, ny: int, nz: int) -> "Structure":
        n = self.natoms
        shifts = np.array([[i, j, k] for k in range(nz) for i in range(nx) for j in range(ny)], float)
        frac = (self.frac[None, :, :] + shifts[:, None, :]).reshape(-1, 3) / np.array([nx, ny, nz])
        rep = len(shifts)
        return Structure(self.M @ np.diag([nx, ny, nz]), frac, np.tile(self.Z, rep), np.tile(self.B, rep),
                         np.tile(self.occ, rep), np.tile(self.q, rep), self.name, self.source, list(self.notes))


# ---------------------------------------------------------------------------------------------- .cfg
def read_cfg(file_name: str) -> Structure:
    """AtomEye extended CFG as written by QSTEM (readCFG_qstem.m): reduced coordinates, DW factor, occupancy,
    charge."""
    with open(file_name, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    H = np.zeros((3, 3))
    scale = 1.0
    n = 0
    entry = 3
    no_velocity = False
    body = 0
    for i, line in enumerate(lines):
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        m = re.match(r"Number of particles\s*=\s*(\d+)", s)
        if m:
            n = int(m.group(1))
            continue
        m = re.match(r"A\s*=\s*([-+0-9.eE]+)", s)
        if m:
            scale = float(m.group(1))
            continue
        m = re.match(r"H0\((\d),(\d)\)\s*=\s*([-+0-9.eE]+)", s)
        if m:
            H[int(m.group(1)) - 1, int(m.group(2)) - 1] = float(m.group(3))
            continue
        if s.startswith(".NO_VELOCITY."):
            no_velocity = True
            continue
        m = re.match(r"entry_count\s*=\s*(\d+)", s)
        if m:
            entry = int(m.group(1))
            continue
        if s.startswith("auxiliary") or s.startswith("R =") or s.startswith("Transform") or s.startswith("eta"):
            continue
        body = i
        break
    if not no_velocity:
        entry += 3
    Z, pos, B, occ, q = [], [], [], [], []
    z, mass = 1, 28.0
    i = body
    while i < len(lines) and len(Z) < n:
        s = lines[i].split("#", 1)[0].strip()
        i += 1
        if not s:
            continue
        parts = s.split()
        if len(parts) == 1:
            # mass line followed by the element symbol
            try:
                mass = float(parts[0])
                sym = lines[i].split("#", 1)[0].strip()
                i += 1
                z = element_of(sym)[0]
                continue
            except ValueError:
                z = element_of(parts[0])[0]
                continue
        vals = [float(x) for x in parts[:entry]]
        pos.append(vals[:3])
        off = 0 if no_velocity else 3
        B.append(vals[3 + off] if len(vals) > 3 + off else 0.45 * 28.0 / mass)
        occ.append(vals[4 + off] if len(vals) > 4 + off else 1.0)
        q.append(vals[5 + off] if len(vals) > 5 + off else 0.0)
        Z.append(z)
    M = (H * scale).T  # H0 rows are the lattice vectors
    return Structure(M, np.array(pos, float).reshape(-1, 3), np.array(Z, int), np.array(B, float),
                     np.array(occ, float), np.array(q, float), os.path.splitext(os.path.basename(file_name))[0],
                     file_name)


def write_cfg(st: Structure, file_name: str) -> None:
    """Write the model in the QSTEM .cfg format (writeCFG.m)."""
    H = st.M.T
    L = [f"Number of particles = {st.natoms}", "A = 1.0 Angstrom (basic length-scale)"]
    for i in range(3):
        for j in range(3):
            L.append(f"H0({i + 1},{j + 1}) = {H[i, j]:.6f} A")
    L += [".NO_VELOCITY.", "entry_count = 6"]
    order = np.argsort(st.Z, kind="stable")
    last = None
    for k in order:
        z = int(st.Z[k])
        if z != last:
            L.append(f"{MASSES[z]:g}")
            L.append(ELEMENTS[z])
            last = z
        x, y, zz = st.frac[k]
        L.append(f"{x:.6f} {y:.6f} {zz:.6f} {st.B[k]:.4f} {st.occ[k]:.4f} {st.q[k]:.4f}")
    with open(file_name, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")


# ---------------------------------------------------------------------------------------------- .cif
def _cif_tokens(text: str):
    tok = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            buf = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            tok.append("\n".join(buf))
            i += 1
            continue
        j = 0
        while j < len(line):
            ch = line[j]
            if ch.isspace():
                j += 1
                continue
            if ch == "#":
                break
            if ch in "'\"":
                k = j + 1
                while k < len(line) and not (line[k] == ch and (k + 1 == len(line) or line[k + 1].isspace())):
                    k += 1
                tok.append(line[j + 1:k])
                j = k + 1
                continue
            k = j
            while k < len(line) and not line[k].isspace():
                k += 1
            tok.append(line[j:k])
            j = k
        i += 1
    return tok


def _cif_num(s: str) -> float:
    if s in (".", "?", ""):
        return float("nan")
    try:
        return float(s.split("(")[0])
    except ValueError:
        return float("nan")


def _parse_symop(op: str):
    R = np.zeros((3, 3))
    t = np.zeros(3)
    parts = op.replace(" ", "").lower().split(",")
    if len(parts) != 3:
        raise ValueError(op)
    for r, p in enumerate(parts):
        for sign, num, var in re.findall(r"([+-]?)(\d*\.?\d*(?:/\d+)?)\*?([xyz]?)", p):
            if not num and not var:
                continue
            s = -1.0 if sign == "-" else 1.0
            if var:
                v = 1.0
                if num:
                    v = float(num.split("/")[0]) / float(num.split("/")[1]) if "/" in num else float(num)
                R[r, "xyz".index(var)] += s * v
            else:
                v = float(num.split("/")[0]) / float(num.split("/")[1]) if "/" in num else float(num)
                t[r] += s * v
    return R, t


def parse_cif(text: str, source: str = "") -> Structure:
    """First data block of a CIF, expanded with its symmetry operations to the full unit cell (the same
    algorithm as stem3's cif_reader.cpp)."""
    tok = _cif_tokens(text)
    items, loops = {}, {}
    name = ""
    seen = False
    i = 0
    while i < len(tok):
        t = tok[i]
        lt = t.lower()
        if lt.startswith("data_"):
            if seen:
                break
            seen, name = True, t[5:]
            i += 1
        elif lt == "loop_":
            tags = []
            i += 1
            while i < len(tok) and tok[i].startswith("_"):
                tags.append(tok[i].lower())
                i += 1
            vals = []
            while i < len(tok) and not tok[i].startswith("_") and tok[i].lower() != "loop_" \
                    and not tok[i].lower().startswith("data_"):
                vals.append(tok[i])
                i += 1
            for c, tag in enumerate(tags):
                loops[tag] = vals[c::len(tags)] if tags else []
        elif t.startswith("_"):
            items[lt] = tok[i + 1] if i + 1 < len(tok) else ""
            i += 2
        else:
            i += 1
    if not seen and not items:
        raise ValueError("not a CIF file (no data block)")
    par = [_cif_num(items.get(k, "")) for k in ("_cell_length_a", "_cell_length_b", "_cell_length_c",
                                                "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")]
    if any(math.isnan(x) for x in par[:3]):
        raise ValueError("cell lengths (_cell_length_a/b/c) missing")
    par[3:] = [90.0 if math.isnan(x) else x for x in par[3:]]
    M = cell_matrix(*par)
    ops = []
    for tag in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz", "_space_group_symop.operation_xyz"):
        for op in loops.get(tag, []) + ([items[tag]] if tag in items else []):
            try:
                ops.append(_parse_symop(op))
            except (ValueError, ZeroDivisionError):
                pass
        if ops:
            break
    notes = []
    if not ops:
        ops = [(np.eye(3), np.zeros(3))]
        sg = items.get("_symmetry_space_group_name_h-m") or items.get("_space_group_name_h-m_alt")
        if sg and sg.replace(" ", "") not in ("P1",):
            notes.append(f"no symmetry operations in the file (space group {sg}): only the listed atoms are used")

    def col(*tags):
        for t in tags:
            if t in loops:
                return loops[t]
        return None

    X = col("_atom_site_fract_x", "_atom_site.fract_x")
    Y = col("_atom_site_fract_y", "_atom_site.fract_y")
    Zc = col("_atom_site_fract_z", "_atom_site.fract_z")
    typ = col("_atom_site_type_symbol", "_atom_site.type_symbol")
    lab = col("_atom_site_label", "_atom_site.label")
    occ = col("_atom_site_occupancy", "_atom_site.occupancy")
    uiso = col("_atom_site_u_iso_or_equiv", "_atom_site.u_iso_or_equiv")
    biso = col("_atom_site_b_iso_or_equiv", "_atom_site.b_iso_or_equiv")
    if X is None or Y is None or Zc is None or (typ is None and lab is None):
        raise ValueError("no atom sites with fractional coordinates")
    uan = {}
    al, u11, u22, u33 = (col(t) for t in ("_atom_site_aniso_label", "_atom_site_aniso_u_11", "_atom_site_aniso_u_22",
                                          "_atom_site_aniso_u_33"))
    if al and u11 and u22 and u33:
        for k in range(min(len(al), len(u11), len(u22), len(u33))):
            uan[al[k]] = (_cif_num(u11[k]) + _cif_num(u22[k]) + _cif_num(u33[k])) / 3
    e8 = 8 * math.pi ** 2
    out = {"frac": [], "Z": [], "B": [], "occ": [], "q": []}
    for k in range(len(X)):
        label = lab[k] if lab and k < len(lab) else ""
        sym = typ[k] if typ and k < len(typ) else label
        z, q = element_of(sym)
        if z == 0 and label:
            z, q = element_of(label)
        if z == 0:
            raise ValueError(f"unknown element in atom site {sym!r}")
        f0 = np.array([_cif_num(X[k]), _cif_num(Y[k]), _cif_num(Zc[k])])
        if np.isnan(f0).any():
            continue
        o = _cif_num(occ[k]) if occ and k < len(occ) else float("nan")
        o = 1.0 if math.isnan(o) else o
        B = e8 * _cif_num(uiso[k]) if uiso and k < len(uiso) else float("nan")
        if math.isnan(B) and biso and k < len(biso):
            B = _cif_num(biso[k])
        if math.isnan(B) and label in uan:
            B = e8 * uan[label]
        B = 0.5 if (math.isnan(B) or B <= 0) else B
        mine = []
        for R, t in ops:
            f = (R @ f0 + t) % 1.0
            f[f >= 1 - 1e-9] = 0.0
            if any(np.all(np.abs((f - g) - np.round(f - g)) < 1e-3) for g in mine):
                continue
            mine.append(f)
        for f in mine:
            out["frac"].append(f)
            out["Z"].append(z)
            out["B"].append(B)
            out["occ"].append(o)
            out["q"].append(q)
    if not out["Z"]:
        raise ValueError("no atoms found")
    nm = items.get("_chemical_formula_sum") or name
    return Structure(M, np.array(out["frac"]), np.array(out["Z"], int), np.array(out["B"]), np.array(out["occ"]),
                     np.array(out["q"]), nm, source, notes)


def read_cif(file_name: str) -> Structure:
    with open(file_name, encoding="utf-8", errors="replace") as f:
        return parse_cif(f.read(), file_name)


# ---------------------------------------------------------------------------------------------- .xyz
def read_xyz(file_name: str) -> Structure:
    """XYZ file (cartesian coordinates in angstrom); extended XYZ 'Lattice="..."' defines the cell, otherwise the
    bounding box plus 2 A is used."""
    with open(file_name, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    n = int(lines[0].split()[0])
    comment = lines[1] if len(lines) > 1 else ""
    Z, xyz = [], []
    for line in lines[2:2 + n]:
        p = line.split()
        z = int(p[0]) if p[0].isdigit() else element_of(p[0])[0]
        Z.append(z)
        xyz.append([float(v) for v in p[1:4]])
    xyz = np.array(xyz)
    m = re.search(r'Lattice="([^"]+)"', comment)
    if m:
        M = np.array([float(v) for v in m.group(1).split()]).reshape(3, 3).T
    else:
        lo, hi = xyz.min(0) - 1, xyz.max(0) + 1
        xyz = xyz - lo
        M = np.diag(hi - lo)
    frac = xyz @ np.linalg.inv(M).T
    nat = len(Z)
    return Structure(M, frac, np.array(Z, int), np.full(nat, 0.5), np.ones(nat), np.zeros(nat),
                     os.path.splitext(os.path.basename(file_name))[0], file_name)


def read_structure(file_name: str) -> Structure:
    ext = os.path.splitext(file_name)[1].lower()
    if ext == ".cfg":
        return read_cfg(file_name)
    if ext == ".cif":
        return read_cif(file_name)
    if ext == ".xyz":
        return read_xyz(file_name)
    raise ValueError(f"cannot read {ext} files (supported: .cfg, .cif, .xyz)")


def structure_from_text(text: str, fmt: str, source: str = "") -> Structure:
    if fmt == "cif":
        return parse_cif(text, source)
    raise ValueError(fmt)
