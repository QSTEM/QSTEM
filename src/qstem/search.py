"""Search crystal structures in NOMAD, the Crystallography Open Database (COD) and the Materials Project.

All three return :class:`Hit` objects; :func:`load_hit` turns a hit into a :class:`~qstem.structure.Structure`
(and the CIF text where the database provides one).  Only the Python standard library is used for HTTP.

* COD: https://www.crystallography.net/cod/result (no account needed)
* Materials Project: https://api.materialsproject.org (API key from https://next-gen.materialsproject.org/api,
  or the environment variable ``MP_API_KEY``)
* NOMAD: the API v1 of a NOMAD installation (default: the central NOMAD); structures of entries found by their
  elements, and CIF files in the user's own uploads (needs an access token)
"""
from __future__ import annotations

import json
import os
import re
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional

import numpy as np

from .structure import ELEMENTS, Structure, element_of, parse_cif

COD_URL = "https://www.crystallography.net/cod"
MP_URL = "https://api.materialsproject.org"
NOMAD_URL = "https://nomad-lab.eu/prod/v1/api/v1"
USER_AGENT = "qstem (https://github.com/christophys/QSTEM)"


@dataclass
class Hit:
    source: str                 # "COD", "Materials Project", "NOMAD", "NOMAD upload"
    ident: str                  # COD id, mp id, NOMAD entry id, or upload_id/path
    formula: str
    spacegroup: str = ""
    cell: str = ""
    info: str = ""              # further information shown in the list (authors, method, energy above hull ...)
    url: str = ""               # page to open in a browser
    extra: Dict = field(default_factory=dict)

    def label(self) -> str:
        parts = [self.source, self.ident, self.formula]
        if self.spacegroup:
            parts.append(self.spacegroup)
        if self.cell:
            parts.append(self.cell)
        if self.info:
            parts.append(self.info)
        return " | ".join(parts)


# ---------------------------------------------------------------------------------------------- HTTP
def http(url: str, data: Optional[dict] = None, headers: Optional[dict] = None, timeout: float = 30,
         raw: bool = False):
    """GET (or POST with JSON data); returns the decoded JSON, or the text if raw."""
    h = {"User-Agent": USER_AGENT, "Accept": "application/json" if not raw else "*/*"}
    h.update(headers or {})
    body = None
    if data is not None:
        body = json.dumps(data).encode()
        h["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=body, headers=h)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            text = r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        msg = e.read().decode("utf-8", "replace")[:300]
        raise RuntimeError(f"{e.code} {e.reason}: {msg}") from None
    except urllib.error.URLError as e:
        raise RuntimeError(f"cannot reach {urllib.parse.urlsplit(url).netloc}: {e.reason}") from None
    return text if raw else json.loads(text)


def parse_elements(text: str) -> List[str]:
    """'Sr Ti O', 'Sr,Ti,O' or a formula 'SrTiO3' -> ['Sr', 'Ti', 'O']."""
    syms = re.findall(r"[A-Z][a-z]?", text)
    out = []
    for s in syms:
        if s in ELEMENTS and s not in out:
            out.append(s)
    return out


def _cell_text(a, b, c, al=None, be=None, ga=None) -> str:
    try:
        s = f"a={float(a):.3f} b={float(b):.3f} c={float(c):.3f}"
        if al is not None:
            s += f" {float(al):g}/{float(be):g}/{float(ga):g}"
        return s
    except (TypeError, ValueError):
        return ""


# ---------------------------------------------------------------------------------------------- COD
def search_cod(elements: List[str], exact: bool = True, text: str = "", spacegroup: str = "", limit: int = 200,
               get: Callable = http) -> List[Hit]:
    """COD entries that contain the elements (exact: only these elements)."""
    q = {"format": "json"}
    for i, e in enumerate(elements[:8], start=1):
        q[f"el{i}"] = e
    if exact and elements:
        q["strictmin"] = q["strictmax"] = str(len(elements))
    if text:
        q["text"] = text
    if spacegroup:
        q["spacegroup"] = spacegroup
    rows = get(f"{COD_URL}/result?" + urllib.parse.urlencode(q))
    hits = []
    for r in rows[:limit]:
        cid = str(r.get("file", ""))
        who = (r.get("authors") or "").split(";")[0].strip()
        year = r.get("year") or ""
        name = r.get("mineral") or r.get("commonname") or r.get("chemname") or ""
        info = ", ".join(x for x in (name, f"{who} {year}".strip()) if x)
        hits.append(Hit("COD", cid, (r.get("formula") or "").strip("- ").strip(), r.get("sg") or "",
                        _cell_text(r.get("a"), r.get("b"), r.get("c"), r.get("alpha"), r.get("beta"), r.get("gamma")),
                        info, f"{COD_URL}/{cid}.html"))
    return hits


def load_cod(hit: Hit, get: Callable = http):
    text = get(f"{COD_URL}/{hit.ident}.cif", raw=True)
    st = parse_cif(text, f"COD {hit.ident}")
    return st, text


# ---------------------------------------------------------------------------------------------- Materials Project
def mp_key(key: str = "") -> str:
    return key or os.environ.get("MP_API_KEY", "")


def search_mp(elements: List[str], formula: str = "", key: str = "", exact: bool = True, limit: int = 100,
              get: Callable = http) -> List[Hit]:
    key = mp_key(key)
    if not key:
        raise RuntimeError("The Materials Project needs an API key (https://next-gen.materialsproject.org/api)")
    q = {"_fields": "material_id,formula_pretty,symmetry,energy_above_hull,nsites,theoretical",
         "_limit": str(limit)}
    if formula:
        q["formula"] = formula
    elif exact and elements:
        q["chemsys"] = "-".join(elements)
    elif elements:
        q["elements"] = ",".join(elements)
    r = get(f"{MP_URL}/materials/summary/?" + urllib.parse.urlencode(q), headers={"X-API-KEY": key})
    hits = []
    for d in r.get("data", []):
        sym = d.get("symmetry") or {}
        e = d.get("energy_above_hull")
        info = f"E above hull {e:.3f} eV/atom" if isinstance(e, (int, float)) else ""
        if d.get("theoretical"):
            info += (", " if info else "") + "theoretical"
        mid = d.get("material_id", "")
        hits.append(Hit("Materials Project", mid, d.get("formula_pretty", ""), sym.get("symbol", ""),
                        f"{d.get('nsites', '')} sites", info, f"https://next-gen.materialsproject.org/materials/{mid}",
                        {"key": key}))
    return hits


def structure_from_pymatgen_dict(d: dict, source: str = "") -> Structure:
    """pymatgen Structure as dict (Materials Project API) -> Structure (partial occupancies are kept)."""
    M = np.array(d["lattice"]["matrix"], float).T
    frac, Z, occ, q = [], [], [], []
    for s in d["sites"]:
        for sp in s["species"]:
            z, charge = element_of(sp["element"])
            frac.append(s["abc"])
            Z.append(z)
            occ.append(float(sp.get("occu", 1.0)))
            q.append(float(sp.get("oxidation_state", charge) or 0.0))
    n = len(Z)
    return Structure(M, np.array(frac, float) % 1.0, np.array(Z, int), np.full(n, 0.5), np.array(occ), np.array(q),
                     "", source, ["Debye-Waller factors are not provided by the Materials Project: B = 0.5 A^2 is used"])


def load_mp(hit: Hit, conventional: bool = True, get: Callable = http):
    key = hit.extra.get("key") or mp_key()
    r = get(f"{MP_URL}/materials/summary/?" + urllib.parse.urlencode({"material_ids": hit.ident,
                                                                        "_fields": "structure,formula_pretty"}),
            headers={"X-API-KEY": key})
    doc = r["data"][0]
    sd = doc["structure"]
    st = None
    if conventional:
        try:  # optional: conventional standard cell with pymatgen (the API returns the primitive cell)
            from pymatgen.core import Structure as PmgStructure
            from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
            conv = SpacegroupAnalyzer(PmgStructure.from_dict(sd)).get_conventional_standard_structure()
            st = structure_from_pymatgen_dict(conv.as_dict(), f"Materials Project {hit.ident}")
        except Exception:  # noqa: BLE001
            st = None
    if st is None:
        st = structure_from_pymatgen_dict(sd, f"Materials Project {hit.ident}")
        st.notes.append("primitive cell of the Materials Project (install pymatgen for the conventional cell)")
    st.name = doc.get("formula_pretty", hit.formula)
    return st, None


# ---------------------------------------------------------------------------------------------- NOMAD
def _nomad_headers(token: str = ""):
    return {"Authorization": f"Bearer {token}"} if token else {}


def search_nomad(elements: List[str], exact: bool = True, base: str = NOMAD_URL, token: str = "",
                 limit: int = 50, get: Callable = http) -> List[Hit]:
    """NOMAD entries with these elements that contain a structure (e.g. parsed CIF files or calculations)."""
    query = {"results.material.elements": {"all": elements}} if elements else {}
    if exact and elements:
        query["results.material.n_elements"] = len(elements)
    query["quantities"] = {"all": ["results.properties.structures"]}
    body = {"owner": "visible" if token else "public", "query": query, "pagination": {"page_size": limit},
            "required": {"include": ["entry_id", "upload_id", "mainfile", "entry_name",
                                     "results.material.chemical_formula_reduced",
                                     "results.material.chemical_formula_hill",
                                     "results.material.symmetry.space_group_symbol",
                                     "results.method.method_name"]}}
    r = get(base.rstrip("/") + "/entries/query", data=body, headers=_nomad_headers(token))
    hits = []
    for d in r.get("data", []):
        mat = (d.get("results") or {}).get("material") or {}
        meth = ((d.get("results") or {}).get("method") or {}).get("method_name", "")
        formula = mat.get("chemical_formula_hill") or mat.get("chemical_formula_reduced") or ""
        sg = (mat.get("symmetry") or {}).get("space_group_symbol", "")
        info = ", ".join(x for x in (meth, os.path.basename(d.get("mainfile", ""))) if x)
        gui = base.rstrip("/").replace("/api/v1", "/gui")
        hits.append(Hit("NOMAD", d["entry_id"], formula, sg, "", info,
                        f"{gui}/entry/id/{d['entry_id']}", {"base": base, "token": token,
                                                            "upload_id": d.get("upload_id", ""),
                                                            "mainfile": d.get("mainfile", "")}))
    return hits


def structure_from_nomad(s: dict, source: str = "") -> Structure:
    """results.properties.structures.structure_* of a NOMAD archive (SI units) -> Structure."""
    M = np.array(s["lattice_vectors"], float).T * 1e10
    xyz = np.array(s["cartesian_site_positions"], float) * 1e10
    species = s.get("species_at_sites", [])
    Z = np.array([element_of(x)[0] for x in species], int)
    frac = (xyz @ np.linalg.inv(M).T) % 1.0
    n = len(Z)
    return Structure(M, frac, Z, np.full(n, 0.5), np.ones(n), np.zeros(n), "", source)


def load_nomad(hit: Hit, get: Callable = http):
    base, token = hit.extra.get("base", NOMAD_URL), hit.extra.get("token", "")
    mainfile = hit.extra.get("mainfile", "")
    # a CIF file as main file: use the file itself (keeps occupancies and displacement parameters)
    if mainfile.lower().endswith(".cif") and hit.extra.get("upload_id"):
        try:
            text = get(f"{base.rstrip('/')}/uploads/{hit.extra['upload_id']}/raw/{urllib.parse.quote(mainfile)}",
                       headers=_nomad_headers(token), raw=True)
            return parse_cif(text, f"NOMAD {hit.ident}"), text
        except Exception:  # noqa: BLE001 - fall back to the structure in the archive
            pass
    body = {"required": {"results": {"material": "*", "properties": {"structures": "*"}}}}
    r = get(f"{base.rstrip('/')}/entries/{hit.ident}/archive/query", data=body, headers=_nomad_headers(token))
    arch = r["data"]["archive"]
    structs = arch["results"]["properties"]["structures"]
    for k in ("structure_conventional", "structure_original", "structure_primitive"):
        if k in structs:
            st = structure_from_nomad(structs[k], f"NOMAD {hit.ident} ({k})")
            st.name = hit.formula
            st.notes.append("Debye-Waller factors are not stored in NOMAD structures: B = 0.5 A^2 is used")
            return st, None
    raise RuntimeError("this NOMAD entry has no structure")


def search_nomad_uploads(base: str = NOMAD_URL, token: str = "", name_filter: str = "",
                         get: Callable = http) -> List[Hit]:
    """CIF files in the user's own NOMAD uploads."""
    if not token:
        raise RuntimeError("searching your NOMAD uploads needs an access token (or the NOMAD dashboard login)")
    hdr = _nomad_headers(token)
    r = get(f"{base.rstrip('/')}/uploads?page_size=100&roles=main_author", headers=hdr)
    hits = []
    for u in r.get("data", []):
        uid = u["upload_id"]
        uname = u.get("upload_name") or uid

        def walk(path):
            lst = get(f"{base.rstrip('/')}/uploads/{uid}/rawdir/{urllib.parse.quote(path)}?page_size=500", headers=hdr)
            for c in lst.get("directory_metadata", {}).get("content", []):
                p = f"{path}/{c['name']}".strip("/")
                if c.get("is_file"):
                    if p.lower().endswith(".cif") and name_filter.lower() in p.lower():
                        hits.append(Hit("NOMAD upload", f"{uid}/{p}", os.path.basename(p)[:-4], "", "", uname,
                                        "", {"base": base, "token": token, "upload_id": uid, "path": p}))
                elif p.count("/") < 4:
                    walk(p)
        try:
            walk("")
        except RuntimeError:
            continue
    return hits


def load_nomad_upload(hit: Hit, get: Callable = http):
    base, token = hit.extra["base"], hit.extra["token"]
    text = get(f"{base.rstrip('/')}/uploads/{hit.extra['upload_id']}/raw/{urllib.parse.quote(hit.extra['path'])}",
               headers=_nomad_headers(token), raw=True)
    return parse_cif(text, f"NOMAD upload {hit.ident}"), text


def load_hit(hit: Hit, get: Callable = http):
    """(Structure, CIF text or None) for a search hit."""
    if hit.source == "COD":
        return load_cod(hit, get)
    if hit.source == "Materials Project":
        return load_mp(hit, get=get)
    if hit.source == "NOMAD upload":
        return load_nomad_upload(hit, get)
    if hit.source == "NOMAD":
        return load_nomad(hit, get)
    raise ValueError(hit.source)


def write_cif(st: Structure, file_name: str, title: str = "") -> None:
    """Write a P1 CIF file of the structure (all atoms of the cell)."""
    a, b, c, al, be, ga = st.cell_parameters
    L = [f"# {title or st.name} (written by QSTEM)", f"data_{re.sub(r'[^A-Za-z0-9_]', '_', st.name or 'model')}",
         f"_chemical_formula_sum '{st.formula}'", f"_cell_length_a {a:.6f}", f"_cell_length_b {b:.6f}",
         f"_cell_length_c {c:.6f}", f"_cell_angle_alpha {al:.4f}", f"_cell_angle_beta {be:.4f}",
         f"_cell_angle_gamma {ga:.4f}", "_symmetry_space_group_name_H-M 'P 1'", "loop_",
         "_space_group_symop_operation_xyz", "'x, y, z'", "loop_", "_atom_site_label", "_atom_site_type_symbol",
         "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_occupancy",
         "_atom_site_B_iso_or_equiv"]
    for k in range(st.natoms):
        e = ELEMENTS[int(st.Z[k])]
        L.append(f"{e}{k + 1} {e} {st.frac[k, 0]:.6f} {st.frac[k, 1]:.6f} {st.frac[k, 2]:.6f} {st.occ[k]:.4f} "
                 f"{st.B[k]:.4f}")
    with open(file_name, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
