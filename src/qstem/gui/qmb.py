"""qstem model builder (port of qmb.m, V2.3).

Build a model from one or several grains (each a crystal structure with its own tilt, offset, z-range and
polygonal boundary), optionally on top of an experimental image, then shift, warp or delete selected atom columns
and save the result as .cfg (or export .xyz).  Mouse: drag a rectangle to select atoms; 'Polygonal Selection'
and 'Define Boundaries' collect polygon corners by clicking into the plot (click the button again to close the
polygon).
"""
from __future__ import annotations

import math
import os
from typing import Dict, List, Optional

import numpy as np
import plotly.graph_objects as go

from ..imgio import read_image
from ..structure import ELEMENTS, MASSES, Structure, read_structure, write_cfg
from ..geometry import rotate_zone_axis
from .plots import _base_layout, jet_color
from .windows import FigPopup, FileDialog, InputDialog, MessageBox


def _inpolygon(x, y, px, py):
    """MATLAB inpolygon (points on the edge count as inside)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    inside = np.zeros(x.shape, bool)
    n = len(px)
    j = n - 1
    for i in range(n):
        xi, yi, xj, yj = px[i], py[i], px[j], py[j]
        cond = ((yi > y) != (yj > y))
        with np.errstate(divide="ignore", invalid="ignore"):
            xint = (xj - xi) * (y - yi) / (yj - yi) + xi
        inside ^= cond & (x < xint)
        j = i
    return inside


def _rot_xyz(tx, ty, tz):
    cx, sx = math.cos(math.radians(tx)), math.sin(math.radians(tx))
    cy, sy = math.cos(math.radians(ty)), math.sin(math.radians(ty))
    cz, sz = math.cos(math.radians(tz)), math.sin(math.radians(tz))
    Mx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    My = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    Mz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return Mz @ My @ Mx


def construct_block(grain: dict, minX, maxX, minY, maxY) -> np.ndarray:
    """constructBlock_mex: all atoms of the rotated, shifted crystal inside the box [min, max] (x, y) and the
    grain's z-range.  Returns rows [x y z Z B occ q]."""
    Mrot = _rot_xyz(grain["TiltX"], grain["TiltY"], grain["TiltZ"])
    Mm = Mrot @ grain["Mm"]
    off = np.array([grain["OffsetX"], grain["OffsetY"], grain["OffsetZ"]])
    minZ, maxZ = grain["minZ"], grain["maxZ"]
    box = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float)
    box = box * np.array([maxX, maxY, maxZ])
    red = (np.linalg.inv(Mm) @ (box - off).T).T
    lo, hi = np.floor(red.min(0)).astype(int), np.ceil(red.max(0)).astype(int)
    ap = grain["atomPos"]                                   # [Z fx fy fz B occ q]
    out = []
    ijk = np.array(np.meshgrid(np.arange(lo[1], hi[1] + 1), np.arange(lo[2], hi[2] + 1), indexing="ij")).reshape(2, -1).T
    for ix in range(lo[0], hi[0] + 1):
        shifts = np.column_stack([np.full(len(ijk), ix), ijk])
        frac = ap[None, :, 1:4] + shifts[:, None, :]
        xyz = frac.reshape(-1, 3) @ Mm.T + off
        rest = np.tile(ap[:, [0, 4, 5, 6]], (len(shifts), 1))
        m = ((xyz[:, 0] >= minX) & (xyz[:, 0] <= maxX) & (xyz[:, 1] >= minY) & (xyz[:, 1] <= maxY)
             & (xyz[:, 2] >= minZ) & (xyz[:, 2] <= maxZ))
        if m.any():
            out.append(np.column_stack([xyz[m], rest[m]]))
    if not out:
        return np.zeros((0, 7))
    return np.vstack(out)


class ModelBuilder(FigPopup):
    kind = "qmb"

    def __init__(self, desktop, app=None):
        self.app = app
        self.img = None
        self.imgRot = None
        self.imageRotation = 0.0
        self.imageDx = self.imageDy = 0.1
        self.indSel = np.zeros(0, int)
        self.atomPos = np.zeros((0, 7))                       # [x y z Z B occ q]
        self.grainCount = 0
        self.grain: Dict[int, dict] = {}
        self.offsWp = None
        self.atomPosUnWarped = None
        self.NwarpX = self.NwarpY = 0
        self.poly_mode: Optional[str] = None
        self.poly: List[tuple] = []
        self.posFileName = app.cfg.posFileName if app is not None else ""
        self.model_path = ""
        super().__init__(desktop, "qmb", self, title="qstem model builder V3.0")
        f = self.fig
        self.BoxX = self.BoxY = 100.0
        f.set("edit_BoxX", "String", self.BoxX)
        f.set("edit_BoxY", "String", self.BoxY)
        self._new_grain(1)
        w, h = f.axes_size("axes1")
        self.plot = go.FigureWidget(layout=_base_layout(w, h))
        self.plot.layout.dragmode = "select"
        self.plot.layout.xaxis.title = "x in A"
        self.plot.layout.yaxis.title = "y in A"
        self.plot.layout.margin = dict(l=50, r=10, t=10, b=40)
        f.axes("axes1").children = [self.plot]
        self.pushbutton_UpdateModel_Callback()

    # ------------------------------------------------------------------------------------------- helpers
    def _root(self):
        return self.app.work_dir if (self.app and self.app.restrict) else None

    def _start(self):
        for p in (self.posFileName, self.model_path):
            if p and os.path.isdir(os.path.dirname(p)):
                return os.path.dirname(p)
        return self.app.work_dir if self.app else os.getcwd()

    def _new_grain(self, gi):
        f = self.fig
        self.grain[gi] = dict(TiltX=0.0, TiltY=0.0, TiltZ=0.0, OffsetX=0.0, OffsetY=0.0, OffsetZ=0.0,
                              minZ=f.num("edit_minZ", 0), maxZ=f.num("edit_maxZ", 10))

    def _gi(self):
        return max(1, int(round(self.fig.num("edit_GrainIndex", 1))))

    def _title(self):
        self.fig.set("uipanel2", "Title", f"Model ({len(self.atomPos)} atoms)")

    # ------------------------------------------------------------------------------------------- image
    def pushbutton_LoadImage_Callback(self):
        FileDialog(self.desktop, "Load an image", self._start(), on_ok=self._load_image, root=self._root(),
                   patterns=[("Images (*.nxs, *.img, *.dm3, *.dm4, *.tif, *.png, *.jpg)",
                              (".nxs", ".img", ".dm3", ".dm4", ".tif", ".tiff", ".png", ".jpg")),
                             ("All files (*.*)", None)])

    def _load_image(self, path):
        f = self.fig
        ext = os.path.splitext(path)[1].lower()
        try:
            if ext in (".img", ".nxs"):
                im = read_image(path)
                img = np.abs(im.data.T) if np.iscomplexobj(im.data) else im.data.T
                dx, dy = im.dx, im.dy
            elif ext in (".dm3", ".dm4"):
                import ncempy.io.dm as dm              # optional
                d = dm.dmReader(path)
                img = np.asarray(d["data"], float)
                dx, dy = 10 * d["pixelSize"][-1], 10 * d["pixelSize"][-2]
            else:
                from PIL import Image as PILImage
                img = np.asarray(PILImage.open(path), float)
                if img.ndim == 3:
                    img = img[..., :3].sum(2)
                img = img[::-1]                       # image rows from the top
                dx, dy = f.num("edit_ImageDx", 0.1), f.num("edit_ImageDy", 0.1)
        except Exception as e:                         # noqa: BLE001
            MessageBox(self.desktop, "Load Image", f"Could not read {os.path.basename(path)}: {e}")
            return
        img = np.asarray(img, float)
        lo, hi = img.min(), img.max()
        self.img = 100 * (img - lo) / (hi - lo if hi > lo else 1)
        self.imgRot = None
        self.imageDx, self.imageDy = dx, dy
        f.set("edit_ImageDx", "String", f"{dx:.5f}")
        f.set("edit_ImageDy", "String", f"{dy:.5f}")
        f.set("edit_LimLow", "String", "0")
        f.set("edit_LimHigh", "String", "100")
        ny, nx = self.img.shape
        f.set("uipanel1", "Title", f"Image: {os.path.splitext(os.path.basename(path))[0]} ({nx} x {ny} pixels)")
        self.BoxX, self.BoxY = dx * nx, dy * ny
        f.set("edit_BoxX", "String", self.BoxX)
        f.set("edit_BoxY", "String", self.BoxY)
        f.set("edit_ImageOffsetX", "String", 0)
        f.set("edit_ImageOffsetY", "String", 0)
        self.pushbutton_UpdateModel_Callback()

    def pushbutton_AutoSize_Callback(self):
        if self.img is None:
            return
        f = self.fig
        self.imageDx, self.imageDy = f.num("edit_ImageDx", 0.1), f.num("edit_ImageDy", 0.1)
        ny, nx = self.img.shape
        self.BoxX = self.imageDx * nx - f.num("edit_ImageOffsetX")
        self.BoxY = self.imageDy * ny - f.num("edit_ImageOffsetY")
        f.set("edit_BoxX", "String", f"{self.BoxX:.1f}")
        f.set("edit_BoxY", "String", f"{self.BoxY:.1f}")
        self.pushbutton_UpdateModel_Callback()

    def _rotated_image(self):
        rot = self.fig.num("edit_ImageRotation", 0)
        if self.imgRot is None or rot != self.imageRotation:
            self.imageRotation = rot
            if rot == 0:
                self.imgRot = self.img
            else:
                from scipy.ndimage import map_coordinates
                ny, nx = self.img.shape
                y, x = np.mgrid[0:ny, 0:nx]
                x, y = x - nx / 2, y - ny / 2
                c, s = math.cos(-math.radians(rot)), math.sin(-math.radians(rot))
                xp, yp = c * x + s * y, c * y - s * x
                self.imgRot = map_coordinates(self.img, [yp + ny / 2, xp + nx / 2], order=1, cval=0)
        return self.imgRot

    def pushbutton_Redraw_Callback(self):
        self.pushbutton_UpdateModel_Callback()

    # ------------------------------------------------------------------------------------------- drawing
    def pushbutton_UpdateModel_Callback(self):
        f = self.fig
        self.BoxX, self.BoxY = f.num("edit_BoxX", 100), f.num("edit_BoxY", 100)
        atom_size = f.num("edit_AtomSize", 15)
        traces, shapes = [], []
        if self.img is not None:
            img = self._rotated_image()
            ny, nx = img.shape
            dx, dy = f.num("edit_ImageDx", 0.1), f.num("edit_ImageDy", 0.1)
            ox, oy = f.num("edit_ImageOffsetX"), f.num("edit_ImageOffsetY")
            traces.append(go.Heatmap(z=img, x=dx * np.arange(nx) - ox, y=dy * np.arange(ny) - oy,
                                     colorscale="Greys_r", showscale=False, zmin=f.num("edit_LimLow", 0),
                                     zmax=f.num("edit_LimHigh", 100), name="image",
                                     hovertemplate="x=%{x:.2f} y=%{y:.2f}<br>%{z:.3g}<extra></extra>"))
        # transparent layer so that clicks anywhere in the box register (polygon corners)
        nc = 120
        traces.append(go.Heatmap(z=np.zeros((nc, nc)), x=np.linspace(0, self.BoxX, nc), y=np.linspace(0, self.BoxY, nc),
                                 opacity=0, showscale=False, hoverinfo="skip", name="clicks"))
        ap = self.atomPos
        if len(ap):
            Zs = ap[:, 3]
            zmin, zmax = Zs.min(), Zs.max()
            if zmax == zmin:
                zmax = zmin + 1
            zscale = Zs.mean()
            for z in np.unique(Zs):
                m = Zs == z
                traces.append(go.Scattergl(x=ap[m, 0], y=ap[m, 1], mode="markers", name=f"Z={int(z)}",
                                           marker=dict(size=max(2, atom_size / 3 * math.sqrt(z / zscale)),
                                                       color=jet_color((z - zmin) / (zmax - zmin)), line=dict(width=0)),
                                           hovertemplate=f"{ELEMENTS[int(z)]} (%{{x:.2f}}, %{{y:.2f}}, "
                                                         f"%{{customdata:.2f}})<extra></extra>", customdata=ap[m, 2]))
        if len(self.indSel) and self.indSel.max() >= len(ap):
            self.indSel = np.zeros(0, int)
        if len(self.indSel):
            traces.append(go.Scattergl(x=ap[self.indSel, 0], y=ap[self.indSel, 1], mode="markers", name="selection",
                                       marker=dict(size=max(2, atom_size / 3), color="rgb(25,255,25)"), hoverinfo="skip"))
        if f.get("checkbox_showLines", "Value"):
            for g in self.grain.values():
                if "boundX" in g and "atomPos" in g:
                    traces.append(go.Scatter(x=g["boundX"], y=g["boundY"], mode="lines", line=dict(color="red", width=1),
                                             hoverinfo="skip", name="boundary"))
        traces += self._warp_traces(atom_size)
        if self.poly:
            px, py = zip(*self.poly)
            traces.append(go.Scatter(x=px, y=py, mode="lines+markers", hoverinfo="skip", name="polygon",
                                     line=dict(color="rgb(0,255,0)" if self.poly_mode == "select" else "red", width=2)))
        shapes.append(dict(type="rect", x0=0, y0=0, x1=self.BoxX, y1=self.BoxY, line=dict(width=1, color="#888",
                                                                                          dash="dot")))
        p = self.plot
        with p.batch_update():
            p.data = []
            p.add_traces(traces)
            p.layout.shapes = shapes
            p.layout.selections = []
            p.layout.yaxis.scaleanchor = "x"
            p.layout.xaxis.constrain = "domain"
            p.layout.yaxis.constrain = "domain"
            p.layout.xaxis.range = [0, self.BoxX]
            p.layout.yaxis.range = [0, self.BoxY]
            p.layout.dragmode = "zoom" if self.poly_mode else "select"
        for tr in p.data:
            tr.on_selection(self._selected)
            tr.on_click(self._clicked)
        self._title()

    def _warp_traces(self, atom_size):
        f = self.fig
        if not (f.get("radiobutton_Warp", "Value") and f.get("checkbox_ShowWarpPoints", "Value") and len(self.indSel)):
            return []
        nx, ny = self._warp_grid()
        wpX, wpY = self.wpX.copy(), self.wpY.copy()
        nwp = nx * ny
        if self.offsWp is not None and len(self.offsWp) == 2 * nwp:
            wpX = wpX + self.offsWp[:nwp].reshape(ny, nx, order="F")
            wpY = wpY + self.offsWp[nwp:].reshape(ny, nx, order="F")
        ipx, ipy = self._warp_point(nx, ny)
        return [go.Scatter(x=wpX.ravel(), y=wpY.ravel(), mode="markers", hoverinfo="skip", name="warp",
                           marker=dict(symbol="cross-thin", size=atom_size / 1.5, line=dict(width=1.5, color="blue"))),
                go.Scatter(x=[wpX[ny - ipy, ipx - 1]], y=[wpY[ny - ipy, ipx - 1]], mode="markers", hoverinfo="skip",
                           name="warp point", marker=dict(symbol="cross-thin", size=atom_size,
                                                          line=dict(width=2, color="magenta")))]

    def _selected(self, trace, points, selector):
        if self.poly_mode:
            return
        try:
            xr, yr = selector.xrange, selector.yrange
        except AttributeError:
            return
        if xr is None or yr is None:
            return
        self.on_box(xr[0], xr[1], yr[0], yr[1])

    def on_box(self, x1, x2, y1, y2):
        """assign_ButtonDownFcn: add the atoms inside the rectangle to the selection."""
        self.atomPosUnWarped = None
        self.offsWp = None
        x1, x2 = sorted((x1, x2))
        y1, y2 = sorted((y1, y2))
        if x1 == x2 and y1 == y2:
            self.indSel = np.zeros(0, int)
        else:
            ap = self.atomPos
            m = (ap[:, 0] > x1) & (ap[:, 0] < x2) & (ap[:, 1] > y1) & (ap[:, 1] < y2)
            if self.fig.get("checkbox_Sublattice", "Value"):
                m &= ap[:, 3] == self.fig.num("edit_Zsublattice", 0)
            self.indSel = np.unique(np.concatenate([self.indSel, np.nonzero(m)[0]])).astype(int)
        self.pushbutton_UpdateModel_Callback()

    def _clicked(self, trace, points, state):
        if not self.poly_mode or not points.xs:
            return
        self.poly.append((points.xs[0], points.ys[0]))
        self.pushbutton_UpdateModel_Callback()

    # ------------------------------------------------------------------------------------------- polygons
    def _polygon_button(self, mode, tag, label):
        f = self.fig
        if self.poly_mode != mode:
            self.poly_mode, self.poly = mode, []
            f.set(tag, "String", "Close polygon")
            self.pushbutton_UpdateModel_Callback()
            return None
        pts = list(self.poly)
        self.poly_mode, self.poly = None, []
        f.set(tag, "String", label)
        if len(pts) < 3:
            self.pushbutton_UpdateModel_Callback()
            return None
        pts.append(pts[0])
        return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])

    def pushbutton_SelectPolygon_Callback(self):
        res = self._polygon_button("select", "pushbutton_SelectPolygon", "Polygonal Selection")
        if res is None:
            return
        bx, by = res
        ap = self.atomPos
        m = _inpolygon(ap[:, 0], ap[:, 1], bx, by)
        if self.fig.get("checkbox_Sublattice", "Value"):
            m &= ap[:, 3] == self.fig.num("edit_Zsublattice", 0)
        self.indSel = np.unique(np.concatenate([self.indSel, np.nonzero(m)[0]])).astype(int)
        self.pushbutton_UpdateModel_Callback()

    def pushbutton_Boundaries_Callback(self):
        res = self._polygon_button("boundary", "pushbutton_Boundaries", "Define Boundaries")
        if res is None:
            return
        gi = self._gi()
        self.grain.setdefault(gi, {}).update(boundX=res[0], boundY=res[1])
        self.pushbutton_constructSuperCell()

    def pushbutton_BoundaryAll_Callback(self):
        f = self.fig
        bx, by = f.num("edit_BoxX", 100), f.num("edit_BoxY", 100)
        gi = self._gi()
        if gi not in self.grain:
            self._new_grain(gi)
        self.grain[gi].update(boundX=np.array([0, bx, bx, 0, 0.0]), boundY=np.array([0, 0, by, by, 0.0]))
        self.pushbutton_constructSuperCell()

    # ------------------------------------------------------------------------------------------- grains
    def pushbutton_LoadStructure_Callback(self):
        FileDialog(self.desktop, "Select a file", self._start(), on_ok=self._load_structure, root=self._root(),
                   patterns=[("Structure files (*.cfg, *.cif, *.xyz)", (".cfg", ".cif", ".xyz")),
                             ("All files (*.*)", None)])

    def _load_structure(self, path, st: Optional[Structure] = None):
        try:
            st = st or read_structure(path)
        except Exception as e:                         # noqa: BLE001
            MessageBox(self.desktop, "Load Structure", f"Could not read {os.path.basename(path)}: {e}")
            return
        gi = self._gi()
        if gi not in self.grain:
            self._new_grain(gi)
        g = self.grain[gi]
        self.posFileName = path
        g["cfgName"] = os.path.basename(path) or st.name
        g["atomPos"] = st.atom_pos()
        g["Mm"] = np.asarray(st.M, float)
        self.fig.set("edit_CFGName", "String", g["cfgName"])
        self.grainCount = max(self.grainCount, gi)
        if "boundX" not in g:
            self.pushbutton_BoundaryAll_Callback()
        else:
            self.pushbutton_constructSuperCell()

    def pushbutton_constructSuperCell(self):
        if self.grainCount < 1:
            return
        f = self.fig
        self.BoxX, self.BoxY = f.num("edit_BoxX", 100), f.num("edit_BoxY", 100)
        parts = []
        for gi in range(1, self.grainCount + 1):
            g = self.grain.get(gi, {})
            if "boundX" in g and "atomPos" in g:
                bx, by = g["boundX"], g["boundY"]
                c = construct_block(g, bx.min(), bx.max(), by.min(), by.max())
                if len(c):
                    parts.append(c[_inpolygon(c[:, 0], c[:, 1], bx, by)])
        if parts:
            self.atomPos = np.vstack(parts)
        self.pushbutton_UpdateModel_Callback()

    def pushbutton_UpdateGrains_Callback(self):
        self.readParams()
        self.pushbutton_constructSuperCell()

    def readParams(self):
        f = self.fig
        gi = self._gi()
        self.grainCount = max(self.grainCount, gi)
        g = self.grain.setdefault(gi, {})
        for k in ("TiltX", "TiltY", "TiltZ", "OffsetX", "OffsetY", "OffsetZ", "minZ", "maxZ"):
            g[k] = f.num("edit_" + k, 0)

    def edit_GrainIndex_Callback(self):
        f = self.fig
        gi = self._gi()
        if gi not in self.grain:
            self._new_grain(gi)
        g = self.grain[gi]
        with f.silent():
            f.set("edit_CFGName", "String", g.get("cfgName", " "))
            for k in ("TiltX", "TiltY", "TiltZ", "OffsetX", "OffsetY", "OffsetZ", "minZ", "maxZ"):
                f.set("edit_" + k, "String", g.get(k, 0))

    def _grain_edit(self):
        self.readParams()
        self.pushbutton_constructSuperCell()

    edit_TiltX_Callback = edit_TiltY_Callback = edit_TiltZ_Callback = _grain_edit
    edit_OffsetX_Callback = edit_OffsetY_Callback = edit_OffsetZ_Callback = _grain_edit
    edit_minZ_Callback = edit_maxZ_Callback = _grain_edit

    def pushbutton_Zone_Callback(self):
        gi = self._gi()
        g = self.grain.get(gi, {})
        if "Mm" not in g:
            MessageBox(self.desktop, "Error", f"Please load a crystal structure for grain {gi} first!")
            return

        def ok(vals):
            try:
                zone = [float(v) for v in vals]
            except ValueError:
                return
            ang, _ = rotate_zone_axis(zone, g["Mm"], (0, 0, 1))
            g["zone"] = vals
            f = self.fig
            with f.silent():
                for k, a in zip(("TiltX", "TiltY", "TiltZ"), ang):
                    f.set("edit_" + k, "String", f"{a:.3f}")
            self.pushbutton_UpdateGrains_Callback()
        InputDialog(self.desktop, "Define zone axis", ["h:", "k:", "l:"], g.get("zone", ["0", "0", "1"]), ok)

    # ------------------------------------------------------------------------------------------- editing
    def _move(self, dx, dy):
        if not len(self.indSel):
            self.atomPosUnWarped = None
            return
        if self.fig.get("radiobutton_Warp", "Value"):
            self.applyWarping(dx, dy)
        else:
            self.atomPos[self.indSel, 0] += dx
            self.atomPos[self.indSel, 1] += dy
        self.pushbutton_UpdateModel_Callback()

    def pushbutton_left_Callback(self):
        self._move(-self.fig.num("edit_Distance", 1), 0)

    def pushbutton_right_Callback(self):
        self._move(self.fig.num("edit_Distance", 1), 0)

    def pushbutton_up_Callback(self):
        self._move(0, self.fig.num("edit_Distance", 1))

    def pushbutton_down_Callback(self):
        self._move(0, -self.fig.num("edit_Distance", 1))

    def pushbutton_DeleteColumn_Callback(self):
        if not len(self.indSel):
            return
        keep = np.ones(len(self.atomPos), bool)
        keep[self.indSel] = False
        self.atomPos = self.atomPos[keep]
        self.indSel = np.zeros(0, int)
        self.offsWp = None
        self.pushbutton_UpdateModel_Callback()

    def pushbutton_ForgetSelection_Callback(self):
        self.indSel = np.zeros(0, int)
        self.offsWp = None
        self.pushbutton_UpdateModel_Callback()

    # warping ---------------------------------------------------------------------------------------------
    def _warp_grid(self):
        f = self.fig
        nx = max(2, int(round(f.num("edit_WarpNx", 4))))
        ny = max(2, int(round(f.num("edit_warpNy", 4))))
        if self.offsWp is None or nx != self.NwarpX or ny != self.NwarpY or self.atomPosUnWarped is None:
            self.NwarpX, self.NwarpY = nx, ny
            self.offsWp = np.zeros(2 * nx * ny)
            self.atomPosUnWarped = self.atomPos[self.indSel].copy()
            p = self.atomPosUnWarped
            self.wpX, self.wpY = np.meshgrid(np.linspace(p[:, 0].min(), p[:, 0].max(), nx),
                                             np.linspace(p[:, 1].min(), p[:, 1].max(), ny))
        return nx, ny

    def _warp_point(self, nx, ny):
        f = self.fig
        ipx = int(min(max(round(f.num("edit_PointX", 1)), 1), nx))
        ipy = int(min(max(round(f.num("edit_PointY", 1)), 1), ny))
        with f.silent():
            f.set("edit_PointX", "String", ipx)
            f.set("edit_PointY", "String", ipy)
        return ipx, ipy

    def _warp_offsets(self, offs, wpX, wpY, p0, nx, ny):
        from scipy.interpolate import RegularGridInterpolator
        nwp = nx * ny
        cx = offs[:nwp].reshape(ny, nx, order="F")
        cy = offs[nwp:].reshape(ny, nx, order="F")
        method = "linear" if nwp < 9 else "cubic"
        xs, ys = wpX[0, :], wpY[:, 0]
        if np.ptp(xs) == 0 or np.ptp(ys) == 0:
            return np.zeros((len(p0), 2))
        if method == "cubic" and (nx < 4 or ny < 4):
            method = "linear"
        ix = RegularGridInterpolator((ys, xs), cx, method=method, bounds_error=False, fill_value=0)
        iy = RegularGridInterpolator((ys, xs), cy, method=method, bounds_error=False, fill_value=0)
        q = np.column_stack([p0[:, 1], p0[:, 0]])
        return np.column_stack([ix(q), iy(q)])

    def applyWarping(self, dx, dy):
        nx, ny = self._warp_grid()
        ipx, ipy = self._warp_point(nx, ny)
        nwp = nx * ny
        ip = (ny - ipy) + (ipx - 1) * ny                 # column-major index of wpX(1+Ny-ipy, ipx)
        self.offsWp[ip] += dx
        self.offsWp[nwp + ip] += dy
        p = self._warp_offsets(self.offsWp, self.wpX, self.wpY, self.atomPosUnWarped[:, :2], nx, ny)
        self.atomPos[self.indSel, :2] = self.atomPosUnWarped[:, :2] + p

    def pushbutton_WarpPositions_Callback(self):
        """Refine a smooth distortion of the selected atoms so that they sit on bright image features."""
        if self.img is None or not len(self.indSel):
            MessageBox(self.desktop, "Warp Positions", "Please load an image and select atoms first.")
            return
        from scipy.optimize import minimize
        f = self.fig
        scale = 5e3
        nx = max(2, int(round(f.num("edit_WarpNx", 4))))
        ny = max(2, int(round(f.num("edit_warpNy", 4))))
        wpX, wpY = np.meshgrid(self.BoxX / (nx - 1) * np.arange(nx), self.BoxY / (ny - 1) * np.arange(ny))
        img = self._rotated_image()
        img = img - img.min()
        nyi, nxi = img.shape
        ox, oy = f.num("edit_ImageOffsetX"), f.num("edit_ImageOffsetY")
        dx, dy = f.num("edit_ImageDx", 0.1), f.num("edit_ImageDy", 0.1)
        p0 = self.atomPos[self.indSel, :2].copy()

        def pos(offs):
            p = p0 + np.array([ox, oy]) + self._warp_offsets(scale * offs, wpX, wpY, p0, nx, ny)
            return np.round(p[:, 0] / dx).astype(int), np.round(p[:, 1] / dy).astype(int)

        def chi2(offs):
            ix, iy = pos(offs)
            ok = (ix >= 0) & (ix < nxi) & (iy >= 0) & (iy < nyi)
            return -img[iy[ok], ix[ok]].sum()
        res = minimize(chi2, np.zeros(2 * nx * ny), method="Nelder-Mead",
                       options=dict(xatol=1e-8, fatol=1e-10, maxiter=4000))
        ix, iy = pos(res.x)
        self.atomPos[self.indSel, 0] = ix * dx - ox
        self.atomPos[self.indSel, 1] = iy * dy - oy
        self.pushbutton_UpdateModel_Callback()

    def _reset_warp(self):
        self.offsWp = None
        self.atomPosUnWarped = None
        self.pushbutton_UpdateModel_Callback()

    edit_WarpNx_Callback = edit_warpNy_Callback = uipanel3_SelectionChangeFcn = _reset_warp

    def _redraw(self):
        self.pushbutton_UpdateModel_Callback()

    edit_PointX_Callback = edit_PointY_Callback = checkbox_ShowWarpPoints_Callback = _redraw
    checkbox_showLines_Callback = edit_AtomSize_Callback = edit_LimLow_Callback = edit_LimHigh_Callback = _redraw
    edit_BoxX_Callback = edit_BoxY_Callback = _redraw

    def _image_geometry(self):
        self.pushbutton_constructSuperCell() if self.grainCount else self.pushbutton_UpdateModel_Callback()

    edit_ImageDx_Callback = edit_ImageDy_Callback = edit_ImageRotation_Callback = _image_geometry
    edit_ImageOffsetX_Callback = edit_ImageOffsetY_Callback = _image_geometry

    # ------------------------------------------------------------------------------------------- files
    def pushbutton_LoadModel_Callback(self):
        FileDialog(self.desktop, "Load model", self._start(), on_ok=self._load_model, root=self._root(),
                   patterns=[("Structure files (*.cfg, *.cif, *.xyz)", (".cfg", ".cif", ".xyz")),
                             ("All files (*.*)", None)])

    def _load_model(self, path):
        try:
            st = read_structure(path)
        except Exception as e:                         # noqa: BLE001
            MessageBox(self.desktop, "Load Model", f"Could not read {os.path.basename(path)}: {e}")
            return
        self.model_path = path
        self.atomPos = np.column_stack([st.cart, st.Z, st.B, st.occ, st.q])
        self.indSel = np.zeros(0, int)
        f = self.fig
        f.set("edit_BoxX", "String", f"{st.M[0, 0]:.4g}")
        f.set("edit_BoxY", "String", f"{st.M[1, 1]:.4g}")
        self.pushbutton_UpdateModel_Callback()

    def model_structure(self) -> Structure:
        f = self.fig
        bx, by = f.num("edit_BoxX", 100), f.num("edit_BoxY", 100)
        ap = self.atomPos
        mz = ap[:, 2].max() if len(ap) else 1.0
        zmax = max((g.get("maxZ", 0) for g in self.grain.values() if "atomPos" in g), default=0)
        if self.grainCount > 0 and zmax > 0:
            mz = zmax
        M = np.diag([bx, by, mz])
        return Structure(M, ap[:, :3] / np.array([bx, by, mz]), ap[:, 3].astype(int), ap[:, 4], ap[:, 5], ap[:, 6],
                         name="qmb model", source="qstem model builder")

    def pushbutton_SaveModel_Callback(self):
        if not len(self.atomPos):
            return

        def save(fn):
            if not fn.lower().endswith(".cfg"):
                fn += ".cfg"
            st = self.model_structure()
            write_cfg(st, fn)
            self.model_path = fn
            if self.app is not None:
                MessageBox(self.desktop, "Save Model", f"Saved {st.natoms} atoms to {fn}",
                           buttons=("Use in QSTEM", "OK"),
                           on_button=lambda b: b == "Use in QSTEM" and self.app.load_model(fn))
        FileDialog(self.desktop, "Write structure file", self._start(), save=True, file_name="model.cfg",
                   on_ok=save, root=self._root(), patterns=[("CFG file (*.cfg)", (".cfg",))])

    def pushbutton_Export_Callback(self):
        if not len(self.atomPos):
            return

        def save(fn):
            if not fn.lower().endswith(".xyz"):
                fn += ".xyz"
            with open(fn, "w") as fh:
                fh.write(f"{len(self.atomPos)}\nexported from qstem model builder\n")
                for r in self.atomPos:
                    fh.write(f"{ELEMENTS[int(r[3])]} {r[0]:.4f} {r[1]:.4f} {r[2]:.4f}\n")
        FileDialog(self.desktop, "Export XYZ file", self._start(), save=True, file_name="model.xyz", on_ok=save,
                   root=self._root(), patterns=[("XYZ file (*.xyz)", (".xyz",))])


__all__ = ["ModelBuilder", "construct_block", "MASSES"]
