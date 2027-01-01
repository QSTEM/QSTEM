"""Pop-up window: search crystal structures (CIF) in NOMAD, the COD and the Materials Project, preview them and
load one as the model of the simulation."""
from __future__ import annotations

import html
import os
import threading

import ipywidgets as W
import numpy as np

from .. import search
from ..structure import ELEMENTS
from .windows import PopupWindow

SOURCES = ["COD (Crystallography Open Database)", "Materials Project", "NOMAD: structures", "NOMAD: CIF files in my uploads"]


class SearchWindow(PopupWindow):
    kind = "search"

    def __init__(self, desktop, app):
        self.app = app
        self.hits = []
        self.loaded = None
        nomad = getattr(app, "nomad", None) or {}
        self.source = W.Dropdown(options=SOURCES, value=SOURCES[0], description="Database:",
                                 layout=W.Layout(width="420px"))
        self.elements = W.Text(value="", placeholder="e.g. Sr Ti O  or  SrTiO3", description="Elements:",
                               layout=W.Layout(width="420px"), continuous_update=False)
        self.exact = W.Checkbox(value=True, description="only these elements", indent=False)
        self.text = W.Text(value="", placeholder="mineral or compound name (COD), formula (MP)",
                           description="Text:", layout=W.Layout(width="420px"))
        self.sg = W.Text(value="", placeholder="e.g. P m -3 m", description="Space group:",
                         layout=W.Layout(width="300px"))
        self.mp_key = W.Password(value=search.mp_key(), description="MP API key:", layout=W.Layout(width="420px"))
        self.nomad_url = W.Text(value=nomad.get("api") or os.environ.get("QSTEM_NOMAD_API", search.NOMAD_URL),
                                description="NOMAD API:", layout=W.Layout(width="420px"))
        self.nomad_token = W.Password(value=nomad.get("token", ""), description="Token:",
                                      layout=W.Layout(width="420px"),
                                      placeholder="not needed for public data")
        self.go = W.Button(description="Search", button_style="", layout=W.Layout(width="100px"))
        self.results = W.Select(options=[], rows=14, layout=W.Layout(width="760px"))
        self.info = W.HTML("")
        self.preview = W.HTML("", layout=W.Layout(width="760px", max_height="180px", overflow="auto"))
        self.load = W.Button(description="Load as model", layout=W.Layout(width="130px"), disabled=True)
        self.save = W.Button(description="Save CIF", layout=W.Layout(width="100px"), disabled=True)
        self.link = W.HTML("")
        self.source.observe(lambda ch: self._visibility(), names="value")
        self.go.on_click(lambda _: self._search())
        self.elements.observe(lambda ch: self._search() if ch["new"] else None, names="value")
        self.results.observe(self._picked, names="value")
        self.load.on_click(lambda _: self._load())
        self.save.on_click(lambda _: self._save())
        self.rows = {
            "cod": W.VBox([self.text, self.sg]),
            "mp": W.VBox([self.mp_key, W.HTML("<small>Free API key: <a href='https://next-gen.materialsproject.org/"
                                              "api' target='_blank'>next-gen.materialsproject.org/api</a></small>")]),
            "nomad": W.VBox([self.nomad_url, self.nomad_token]),
        }
        body = W.VBox([self.source, W.HBox([self.elements, self.exact]), self.rows["cod"], self.rows["mp"],
                       self.rows["nomad"], W.HBox([self.go, self.info]), self.results, self.preview,
                       W.HBox([self.load, self.save, self.link])])
        body.add_class("qdlg")
        super().__init__(desktop, "Search crystal structures (CIF)", body)
        self._visibility()

    def _visibility(self):
        s = SOURCES.index(self.source.value)
        self.rows["cod"].layout.display = "" if s == 0 else "none"
        self.rows["mp"].layout.display = "" if s == 1 else "none"
        self.rows["nomad"].layout.display = "" if s >= 2 else "none"
        self.elements.disabled = s == 3
        self.exact.disabled = s == 3

    def _search(self):
        s = SOURCES.index(self.source.value)
        els = search.parse_elements(self.elements.value)
        self.info.value = "<small>searching ...</small>"
        self.go.disabled = True

        def run():
            try:
                if s == 0:
                    hits = search.search_cod(els, self.exact.value, self.text.value.strip(), self.sg.value.strip())
                elif s == 1:
                    formula = self.text.value.strip() if self.text.value.strip() and not els else ""
                    hits = search.search_mp(els, formula=formula, key=self.mp_key.value.strip(), exact=self.exact.value)
                elif s == 2:
                    hits = search.search_nomad(els, self.exact.value, self.nomad_url.value.strip(),
                                               self.nomad_token.value.strip())
                else:
                    hits = search.search_nomad_uploads(self.nomad_url.value.strip(), self.nomad_token.value.strip(),
                                                       self.elements.value.strip())
                self.hits = hits
                self.results.options = [(h.label(), i) for i, h in enumerate(hits)]
                self.info.value = f"<small>{len(hits)} structure(s) found</small>"
            except Exception as e:  # noqa: BLE001
                self.info.value = f"<small style='color:#b00'>{html.escape(str(e))}</small>"
            finally:
                self.go.disabled = False
        threading.Thread(target=run, daemon=True).start()

    def _picked(self, ch):
        if ch["new"] is None:
            return
        hit = self.hits[ch["new"]]
        self.load.disabled = self.save.disabled = True
        self.preview.value = "<small>loading ...</small>"
        self.link.value = f"<small><a href='{html.escape(hit.url)}' target='_blank'>open in {html.escape(hit.source)}</a>" \
                          f"</small>" if hit.url else ""

        def run():
            try:
                st, cif = search.load_hit(hit)
                self.loaded = (hit, st, cif)
                a, b, c, al, be, ga = st.cell_parameters
                zs, n = np.unique(st.Z, return_counts=True)
                comp = ", ".join(f"{ELEMENTS[z]}: {k}" for z, k in zip(zs, n))
                notes = "".join(f"<br><i>{html.escape(x)}</i>" for x in st.notes)
                self.preview.value = (f"<small><b>{html.escape(st.name or hit.formula)}</b> ({html.escape(hit.source)} "
                                      f"{html.escape(hit.ident)})<br>a={a:.4f} b={b:.4f} c={c:.4f} A, "
                                      f"alpha={al:.2f} beta={be:.2f} gamma={ga:.2f}<br>{st.natoms} atoms in the cell "
                                      f"({comp}){notes}</small>")
                self.load.disabled = False
                self.save.disabled = False
            except Exception as e:  # noqa: BLE001
                self.preview.value = f"<small style='color:#b00'>{html.escape(str(e))}</small>"
        threading.Thread(target=run, daemon=True).start()

    def _name(self):
        hit, st, _ = self.loaded
        base = f"{(st.name or hit.formula).replace(' ', '')}_{hit.source.split()[0]}_{hit.ident.split('/')[-1]}"
        return "".join(ch for ch in base if ch.isalnum() or ch in "_-.")

    def _load(self):
        if not self.loaded:
            return
        hit, st, cif = self.loaded
        path = self.app.set_structure(st, cif, self._name())
        self.info.value = f"<small>model loaded: {html.escape(os.path.basename(path))}</small>"

    def _save(self):
        if not self.loaded:
            return
        hit, st, cif = self.loaded
        path = os.path.join(self.app.work_dir, self._name() + ".cif")
        if cif:
            with open(path, "w", encoding="utf-8") as f:
                f.write(cif)
        else:
            search.write_cif(st, path, f"{hit.source} {hit.ident}")
        self.info.value = f"<small>saved: {html.escape(path)}</small>"
