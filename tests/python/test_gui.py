"""GUI tests without a browser: build the windows and run their callbacks."""
import os

import numpy as np
import pytest

pytest.importorskip("ipywidgets")
pytest.importorskip("plotly")

from qstem import imgio  # noqa: E402
from qstem.gui.windows import Desktop  # noqa: E402

DATA = os.path.join(os.path.dirname(__file__), "..", "data")


def test_main_window(tmp_path):
    from qstem.gui.main import QstemApp
    app = QstemApp(str(tmp_path))
    app.load_model(os.path.join(DATA, "SrTiO3.cfg"))
    assert app.st.natoms == 5
    for mode in ("radiobutton_TEM", "radiobutton_CBED", "radiobutton_STEM"):
        app.win.set(mode, "Value", 1)
    app.cfg.configFile = "test.qsc"


def _wave(tmp_path):
    n = 64
    y, x = np.mgrid[0:n, 0:n]
    phase = 0.3 * np.cos(2 * np.pi * x / 32) * np.cos(2 * np.pi * y / 32)    # 0.44 1/A
    w = np.exp(1j * phase).astype(np.complex64)
    fn = str(tmp_path / "wave_1.nxs")
    imgio.write_image(imgio.Image(w.T, 50.0, 0.1, 0.1, [], "Wave Function"), fn)
    return fn


def test_imagesim(tmp_path):
    from qstem.gui.imagesim import AberrationsTEM, ImageSim
    d = Desktop()
    s = ImageSim(d, None, str(tmp_path), wave_file=_wave(tmp_path))
    img = s.image()
    assert img.shape == (64, 64) and np.isfinite(img).all()
    # weak phase object at Scherzer defocus: phase contrast appears
    s.pushbutton_Scherzer_Callback()
    assert s.image().std() > 1e-3
    s.fig.set("edit_DefCount", "String", "2")
    s.fig.set("edit_DefStep", "String", "10")
    s._foc_series(str(tmp_path))
    assert os.path.isfile(tmp_path / "img_1.nxs")
    a = AberrationsTEM(d, s)
    a.pushbutton_Test_Callback()
    a.pushbutton_Ok_Callback()


def test_model_builder(tmp_path):
    from qstem.gui.qmb import ModelBuilder
    q = ModelBuilder(Desktop(), None)
    q._load_structure(os.path.join(DATA, "SrTiO3.cif"))
    n = len(q.atomPos)
    assert n > 1000
    q.on_box(10, 20, 10, 20)
    sel = len(q.indSel)
    assert sel > 0
    q.pushbutton_DeleteColumn_Callback()
    assert len(q.atomPos) == n - sel
    st = q.model_structure()
    assert st.natoms == n - sel


def test_dialogs(tmp_path):
    from qstem.gui.main import QstemApp
    app = QstemApp(str(tmp_path))
    app.load_model(os.path.join(DATA, "SrTiO3.cif"))
    app.pushbutton_UpdateView_Callback()
    app.pushbutton_ModelProperties_Callback()
    app.pushbutton_show3Dmodel_Callback()
    app.pushbutton_MoreAberrations_Callback()
    ab = app.desktop.windows[-1]
    ab.pushbutton_Test_Callback()
    ab.pushbutton_ZoomIn_Callback()
    app.pushbutton_Advanced_Callback()
    from qstem.gui.dialogs import VirtualGoniometer
    VirtualGoniometer(app.desktop, app.st.M)
    from qstem.gui.search_window import SearchWindow
    SearchWindow(app.desktop, app)
    # slice thickness follows the model thickness
    app.win.set("edit_NcellZ", "String", "10"); app.edit_NcellZ_Callback()
    app.win.set("edit_Nslice", "String", "20"); app.edit_Nslice_Callback()
    assert app.cfg.SliceThickness == pytest.approx(3.905 * 10 / 20, rel=1e-4)


def test_showimage_stem_params(tmp_path):
    from qstem.gui.showimage import ShowImage
    d = np.random.default_rng(0).random((8, 8)).astype(np.float32)
    imgio.write_image(imgio.Image(d, 10, 0.2, 0.2, [5.0, 0.01] + [0.0] * 64, "STEM image"), str(tmp_path / "detector1.img"))
    s = ShowImage(Desktop(), str(tmp_path))
    assert "5 runs" in s.fig.get("text_ImageProperties", "String")
