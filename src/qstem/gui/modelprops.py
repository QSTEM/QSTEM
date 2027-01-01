"""Model properties (port of DisplayModelProperties.m and DisplacementParams.m): projected charge, Z number,
mean inner potential and displacement maps of the model as shown in the main window."""
from __future__ import annotations

import math
import os

import numpy as np

from ..imgio import Image, write_image
from . import plots
from .windows import FigPopup, FileDialog, MessageBox, PopupWindow

V0_NEUTRAL = [0.5286, 0.4173, 3.2556, 3.0383, 2.7850, 2.4709, 2.2034, 1.9839, 1.8017, 1.6494, 4.7387, 5.1781, 5.8665,
              5.7535, 5.4738, 5.1640, 4.8566, 4.5712, 8.8966, 9.8371, 9.2502, 8.7270, 8.2633, 6.9550, 7.4772, 7.1403,
              6.8305, 6.5466, 6.2851, 6.0434, 7.1413, 7.3741, 7.3686, 7.2661, 7.0805, 6.8811, 11.6690, 13.0052,
              12.5953, 12.1094, 10.6991, 10.2830, 10.8336, 9.5521, 9.2244, 7.5645, 8.6414, 9.2024, 10.5928, 11.0376,
              11.1772, 11.1747, 10.9811, 10.7652, 16.3483, 18.1123, 17.7054, 17.2940, 16.8631, 16.4897, 16.1899,
              15.7949, 15.4700, 15.2591, 14.8526, 14.5577, 14.2730, 13.9978, 13.7312, 13.4728, 13.4834, 13.2202,
              12.9316, 12.6434, 12.3627, 12.0917, 11.7793, 10.8225, 10.5466, 10.9356, 12.8045, 13.5344, 13.8911,
              14.0629, 13.7529, 13.4546, 18.5513, 20.3926, 20.4678, 20.2022, 19.6404, 19.2909]
V0_CHARGED = [0, 0, -3.0987, -1.4783, 0, 0, 0, -1.0576, -0.8142, 0, -3.6102, -2.1740, -1.7424, 0, 0, 0, -1.5292, 0,
              -5.4666, -3.5648, -2.3475, -1.7210, -1.3395, -1.2596, -2.3109, -2.1647, -2.0355, -1.9204, -1.8172, -1.7239,
              0, 0, 0, 0, -1.7931, 0, -6.1346, -4.1850, -2.8717, -2.1581, -1.5244, -1.2554, 0, 0, 0, -0.6757, -1.7102,
              -2.0350, 0, 0, 0, 0, -2.2140, 0, -7.3329, -5.1562, -3.6071, -2.7836, -3.3908, -3.3001, 0, -3.1356,
              -3.0601, -3.0212, -2.9177, -2.8512, -2.7873, -2.7258, -2.6664, -2.6090, -2.6405] + [0] * 21

VIEWS = ["Model", "Charge distribution", "Avg. Z number", "Avg. Z^ 2", "Avg. (Z*DW)^ 2", "Mean potential (neutral atoms)",
         "Mean potential (charged atoms)", "Displacement map", "Avg. Z (weighted, Z^1.3)"]


class ModelProperties(FigPopup):
    kind = "modelprops"

    def __init__(self, desktop, app):
        self.app = app
        super().__init__(desktop, "DisplayModelProperties", self, title="Model properties")
        f = self.fig
        self.model_plot = plots.ImagePlot(*f.axes_size("axes_Model"))
        self.line_plot = plots.ImagePlot(*f.axes_size("axes_Plot"), colorbar=False)
        f.axes("axes_Model").children = [self.model_plot.widget]
        f.axes("axes_Plot").children = [self.line_plot.widget]
        f.set("listbox_SelectView", "String", VIEWS)
        f.set("edit_HighVoltage", "String", app.cfg.HighVoltage)
        f.set("pushbutton_LoadModel", "Enable", "on")
        self.refresh()

    def refresh(self):
        app = self.app
        if app.coords is None and app.st is not None:
            app.pushbutton_UpdateView_Callback()
        if app.coords is None:
            return
        self.a = app.coords.copy()  # [Z x y z B occ q] in angstrom, as shown in the main window
        bb = app.boundingBox
        self.Mm = np.diag([np.ptp(bb[:, 0]), np.ptp(bb[:, 1]), np.ptp(bb[:, 2])])
        self.fig.set("edit_thickness", "String", f"{0.1 * np.ptp(bb[:, 2]):.3g}")
        self.pushbutton_UpdateView_Callback()

    def pushbutton_LoadModel_Callback(self):
        def load(fn):
            from ..structure import read_structure
            st = read_structure(fn)
            self.a = np.column_stack([st.Z, st.cart, st.B, st.occ, st.q])
            self.Mm = np.diag([np.linalg.norm(st.M[:, i]) for i in range(3)])
            self.pushbutton_UpdateView_Callback()
        FileDialog(self.desktop, "Select a file", self.app.work_dir, on_ok=load,
                   patterns=[("Atomic models (*.cfg, *.cif, *.xyz)", (".cfg", ".cif", ".xyz"))],
                   root=self.app.work_dir if self.app.restrict else None)

    def pushbutton_UpdateView_Callback(self):
        if getattr(self, "a", None) is None:
            return
        f = self.fig
        mode = f.get("listbox_SelectView", "Value")
        psf = 10 * f.num("edit_PSFwidth", 0.2) / (math.sqrt(-math.log(0.5)) * 2)
        psf = (math.pi * psf) ** 2
        nb = max(8, int(round(f.num("edit_Nbins", 512))))
        unit_area = f.num("edit_UnitArea", 1)
        thickness = f.num("edit_thickness", 1)
        Z, xy, B, occ, q = self.a[:, 0].astype(int), self.a[:, 1:3], self.a[:, 4], self.a[:, 5], self.a[:, 6]
        Mm = self.Mm
        dx, dy = Mm[0, 0] / (nb - 1), Mm[1, 1] / (nb - 1)
        if mode == 1:
            order = np.argsort(Z)
            self.model_plot.line([xy[order, 0]], [xy[order, 1]], title="model")
            self.model_plot.widget.data[0].mode = "markers"
            self.model_plot.widget.data[0].marker = dict(size=4, color=Z[order], colorscale="Jet")
            self.model_plot.widget.layout.yaxis.scaleanchor = "x"
            return
        if mode == 8:
            DisplacementParams(self.desktop, self.a)
            return
        ix = np.clip(np.round(xy[:, 1] / dy).astype(int), 0, nb - 1)
        iy = np.clip(np.round(xy[:, 0] / dx).astype(int), 0, nb - 1)
        ok = (xy[:, 1] >= -0.5 * dy) & (xy[:, 0] >= -0.5 * dx)
        w = {2: q * occ, 3: Z * occ, 4: (Z * occ) ** 2, 5: (Z * B * occ) ** 2,
             6: np.array([V0_NEUTRAL[z - 1] for z in Z]) * occ,
             7: (np.array([V0_NEUTRAL[z - 1] for z in Z]) + np.array([V0_CHARGED[z - 1] for z in Z]) * q) * occ}
        arr = np.zeros((nb, nb))
        if mode in w:
            np.add.at(arr, (ix[ok], iy[ok]), w[mode][ok])
            if mode in (6, 7):
                arr *= 0.479 / Mm[2, 2]
        elif mode == 9:
            simple = bool(f.get("checkbox_SimpleAverage", "Value"))
            num, cnt = np.zeros((nb, nb)), np.zeros((nb, nb))
            np.add.at(num, (ix[ok], iy[ok]), (Z * occ if simple else Z ** 1.3 * occ)[ok])
            np.add.at(cnt, (ix[ok], iy[ok]), (occ if simple else Z ** 0.3 * occ)[ok])
            arr = np.where(cnt > 0, num / np.where(cnt > 0, cnt, 1), 0)
        kx, ky = np.meshgrid(np.arange(-nb // 2, nb // 2) / Mm[0, 0], np.arange(-nb // 2, nb // 2) / Mm[1, 1])
        k2 = np.fft.fftshift(kx ** 2 + ky ** 2)
        arr = np.real(np.fft.ifft2(np.fft.fft2(arr) * np.exp(-psf * k2)))
        scale = 100.0 / ((Mm[0, 0] / nb) * (Mm[1, 1] / nb)) * unit_area / thickness
        arr *= scale
        x = dx * np.arange(nb)
        y = dy * np.arange(nb)
        title = {2: f"Average number of electrons per {unit_area:g} nm^2", 3: f"Average Z number per {unit_area:g} nm^2"}
        self.model_plot.show(arr, 0.1 * x, 0.1 * y, title.get(mode, VIEWS[mode - 1]), cmap="Viridis",
                             xlabel="x in nm", ylabel="y in nm", reverse_y=False)
        edge = min(100, nb // 4)
        prof = arr[edge:nb - edge, :].mean(0)
        self.line_plot.line([0.1 * x], [prof], xlabel="x in nm")
        self.qArray2D, self.dx, self.dy, self.thickness = arr, dx, dy, thickness

    def listbox_SelectView_Callback(self):
        self.pushbutton_UpdateView_Callback()

    def pushbutton_SaveData_Callback(self):
        self.pushbutton_UpdateView_Callback()
        if getattr(self, "qArray2D", None) is None:
            return

        def save(fn):
            if not fn.lower().endswith((".nxs", ".img")):
                fn += ".nxs"
            write_image(Image(self.qArray2D.T.astype(np.float32), 10 * self.thickness, self.dx, self.dy, [],
                              VIEWS[self.fig.get("listbox_SelectView", "Value") - 1]), fn)
        FileDialog(self.desktop, "Save map as", self.app.work_dir, save=True, file_name="model_map.nxs", on_ok=save,
                   patterns=[("NeXus/NXem (*.nxs)", (".nxs",)), ("QSTEM image (*.img)", (".img",))],
                   root=self.app.work_dir if self.app.restrict else None)


class DisplacementParams(FigPopup):
    """Displacement of atoms of one element relative to the mean position of their neighbours of another
    element (e.g. Ti in a Sr lattice)."""
    kind = "displacement"

    def __init__(self, desktop, a):
        a = a[np.lexsort((a[:, 3], a[:, 2], a[:, 1], a[:, 0]))]
        keep = np.r_[True, np.abs(np.diff(a[:, 0])) + np.abs(np.diff(a[:, 1])) + np.abs(np.diff(a[:, 2])) > 0]
        self.a = a[keep]
        super().__init__(desktop, "DisplacementParams", self, title="Displacement map")

    def _compute(self):
        f = self.fig
        zr, zt = int(f.num("edit_Zreference", 0)), int(f.num("edit_Ztarget", 0))
        r2 = f.num("edit_Radius", 3) ** 2
        nn = int(f.num("edit_Nneighbors", 4))
        if zr == 0 or zt == 0:
            MessageBox(self.desktop, "Create displacement map",
                       "Please make sure the atomic numbers of the desired species are properly defined.")
            return None
        tgt = self.a[self.a[:, 0] == zt][:, 1:3]
        ref = self.a[self.a[:, 0] == zr][:, 1:3]
        if len(tgt) == 0 or len(ref) == 0:
            MessageBox(self.desktop, "Create displacement map", f"Could not find atoms with Z={zt if len(tgt) == 0 else zr}")
            return None
        d = np.zeros_like(tgt)
        for j, p in enumerate(tgt):
            dist = np.sum((ref - p) ** 2, 1)
            ind = np.where(dist < r2)[0]
            if len(ind) > nn:
                ind = ind[np.argsort(dist[ind])[:nn]]
            if len(ind):
                d[j] = p - ref[ind].mean(0)
        d[np.hypot(d[:, 0], d[:, 1]) > 1.2] = 0
        return tgt, d

    def pushbutton_Compute_Callback(self):
        r = self._compute()
        if r is None:
            return
        import plotly.figure_factory as ff
        import plotly.graph_objects as go
        tgt, d = r
        fig = ff.create_quiver(tgt[:, 0], tgt[:, 1], d[:, 0], d[:, 1], scale=5)
        w = go.FigureWidget(fig)
        w.layout.update(width=560, height=520, yaxis=dict(scaleanchor="x"), showlegend=False,
                        margin=dict(l=40, r=10, t=10, b=30))
        PopupWindow(self.desktop, "Displacements (x5)", w, 562)

    def pushbutton_Export_Callback(self):
        r = self._compute()
        if r is None:
            return
        tgt, d = r
        fn = os.path.join(os.getcwd(), "displacements.txt")
        np.savetxt(fn, np.column_stack([tgt, d]), header="x y dx dy (angstrom)")
        MessageBox(self.desktop, "Export", f"written: {fn}")
