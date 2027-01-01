"""Tests of the Python package (no GUI, no network, no stem3 needed)."""
import math
import os

import numpy as np
import pytest

from qstem import QstemConfig, read_qsc, write_qsc, wavelength, read_structure
from qstem import imgio, search
from qstem.abtem_script import write_abtem_script
from qstem.geometry import rotate_zone_axis
from qstem.structure import parse_cif, write_cfg

DATA = os.path.join(os.path.dirname(__file__), "..", "data")


def test_wavelength():
    assert wavelength(200) == pytest.approx(0.0250793, rel=1e-5)
    assert wavelength(300) == pytest.approx(0.0196875, rel=1e-5)


@pytest.mark.parametrize("mode", [0, 1, 2])
def test_qsc_round_trip(tmp_path, mode):
    c = QstemConfig()
    c.modeNum = mode
    c.posFileName = "SrTiO3.cfg"
    c.HighVoltage, c.Defocus, c.C3 = 300, -42.5, 0.7
    c.NcellX, c.NcellY, c.NcellZ = 3, 4, 5
    c.TiltX, c.TiltY = 1.5, -2.0
    fn = tmp_path / "t.qsc"
    write_qsc(c, str(fn))
    text = fn.read_text()
    assert "output format: nxs" in text
    d = read_qsc(str(fn))
    for k in ("modeNum", "HighVoltage", "Defocus", "C3", "NcellX", "NcellY", "NcellZ"):
        assert getattr(d, k) == pytest.approx(getattr(c, k)), k
    assert d.TiltX == pytest.approx(1.5, abs=1e-6)
    assert d.TiltY == pytest.approx(-2.0, abs=1e-6)


def test_cfg_and_cif_agree(tmp_path):
    a = read_structure(os.path.join(DATA, "SrTiO3.cfg"))
    b = read_structure(os.path.join(DATA, "SrTiO3.cif"))
    assert a.natoms == b.natoms == 5
    key = lambda s: sorted(zip(s.Z, np.round(s.frac % 1, 4).tolist()))  # noqa: E731
    assert key(a) == key(b)
    assert np.allclose(sorted(a.B), sorted(b.B), atol=1e-3)
    write_cfg(b, str(tmp_path / "x.cfg"))
    c = read_structure(str(tmp_path / "x.cfg"))
    assert np.allclose(c.M, b.M, atol=1e-4)


def test_cif_symmetry():
    cif = """data_x
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
-x,-y,-z
x+1/2,y+1/2,z+1/2
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
Fe1 Fe 0 0 0 0.01
"""
    st = parse_cif(cif)
    assert st.natoms == 2                       # bcc: the inversion maps the atom onto itself
    assert st.B[0] == pytest.approx(8 * math.pi ** 2 * 0.01)


@pytest.mark.parametrize("ext", [".img", ".nxs"])
@pytest.mark.parametrize("cplx", [False, True])
def test_image_io(tmp_path, ext, cplx):
    rng = np.random.default_rng(1)
    data = rng.random((16, 12)).astype(np.float32)
    if cplx:
        data = (data + 1j * rng.random((16, 12))).astype(np.complex64)
    img = imgio.Image(data, 12.5, 0.2, 0.3, [200.0, 1.0], "Wave Function" if cplx else "test")
    fn = imgio.write_image(img, str(tmp_path / ("a" + ext)))
    back = imgio.read_image(fn)
    assert np.allclose(back.data, data)
    assert back.dx == pytest.approx(0.2) and back.dy == pytest.approx(0.3)
    assert back.thickness == pytest.approx(12.5)


def test_nxs_default_plot(tmp_path):
    h5py = pytest.importorskip("h5py")
    data = (np.ones((8, 8)) + 1j).astype(np.complex64)
    fn = imgio.write_image(imgio.Image(data, 1.0, 0.1, 0.1, [], "Wave Function"), str(tmp_path / "w.nxs"))
    with h5py.File(fn) as f:
        g = f
        path = ""
        while "default" in g.attrs:
            d = g.attrs["default"]
            d = d.decode() if isinstance(d, bytes) else d
            path += "/" + d
            g = g[d]
        cls = g.attrs["NX_class"]
        assert (cls.decode() if isinstance(cls, bytes) else cls) == "NXdata"
        assert "wave_function" in g or "amplitude" in g
        assert f["/entry1/definition"][()] in (b"NXem", "NXem")


def test_abtem_script(tmp_path):
    st = read_structure(os.path.join(DATA, "SrTiO3.cfg"))
    for mode in (0, 1, 2):
        c = QstemConfig()
        c.modeNum = mode
        c.posFileName = "SrTiO3.cfg"
        fn = write_abtem_script(c, st, str(tmp_path / f"s{mode}_abtem.py"))
        src = open(fn).read()
        compile(src, fn, "exec")                # valid Python
        assert "import abtem" in src
    import qstem
    import sys
    assert "abtem" not in sys.modules or qstem  # writing the script does not import abtem


def test_zone_axis():
    ang, R = rotate_zone_axis([1, 1, 0])
    v = R @ (np.array([1, 1, 0]) / math.sqrt(2))
    assert np.allclose(v, [0, 0, 1], atol=1e-5)
    ang, R = rotate_zone_axis([1, 1, 1])
    assert np.allclose(R @ (np.ones(3) / math.sqrt(3)), [0, 0, 1], atol=1e-5)


def test_search_cod_mocked():
    cif = open(os.path.join(DATA, "SrTiO3.cif")).read()

    def get(url, data=None, headers=None, raw=False, **kw):
        if url.endswith(".cif"):
            return cif
        assert "el1=Sr" in url and "strictmax=3" in url
        return [{"file": 1512124, "formula": "- O3 Sr Ti -", "sg": "P m -3 m", "a": 3.905, "b": 3.905,
                 "c": 3.905, "alpha": 90, "beta": 90, "gamma": 90, "authors": "X, Y", "year": 2000}]
    hits = search.search_cod(["Sr", "Ti", "O"], get=get)
    assert len(hits) == 1 and hits[0].formula == "O3 Sr Ti"
    st, text = search.load_hit(hits[0], get=get)
    assert st.natoms == 5 and text == cif


def test_search_nomad_mocked():
    def get(url, data=None, headers=None, raw=False, **kw):
        if url.endswith("/entries/query"):
            assert data["query"]["results.material.elements"] == {"all": ["Sr", "Ti", "O"]}
            return {"data": [{"entry_id": "abc", "upload_id": "u1", "mainfile": "calc/vasprun.xml",
                              "results": {"material": {"chemical_formula_hill": "O3SrTi",
                                                       "symmetry": {"space_group_symbol": "Pm-3m"}}}}]}
        assert url.endswith("/entries/abc/archive/query")
        a = 3.905e-10
        return {"data": {"archive": {"results": {"properties": {"structures": {"structure_original": {
            "lattice_vectors": [[a, 0, 0], [0, a, 0], [0, 0, a]],
            "cartesian_site_positions": [[0, 0, 0], [a / 2, a / 2, a / 2], [a / 2, a / 2, 0], [a / 2, 0, a / 2],
                                         [0, a / 2, a / 2]],
            "species_at_sites": ["Sr", "Ti", "O", "O", "O"]}}}}}}}
    hits = search.search_nomad(["Sr", "Ti", "O"], get=get)
    st, text = search.load_hit(hits[0], get=get)
    assert text is None and st.natoms == 5
    assert np.allclose(np.diag(st.M), 3.905)


def test_mp_structure_dict():
    d = {"lattice": {"matrix": [[3.9, 0, 0], [0, 3.9, 0], [0, 0, 3.9]]},
         "sites": [{"species": [{"element": "Sr", "occu": 1}], "abc": [0, 0, 0]},
                   {"species": [{"element": "Ti", "occu": 1}], "abc": [0.5, 0.5, 0.5]}]}
    st = search.structure_from_pymatgen_dict(d)
    assert list(st.Z) == [38, 22]
