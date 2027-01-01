"""Higher-order aberrations of the STEM probe (port of aberrations.m): coefficients in three nomenclatures
(CEOS, NION/Krivanek, k-order), probe intensity and phase of the aberration function."""
from __future__ import annotations

import math

import numpy as np

from ..config import wavelength
from . import plots
from .windows import FigPopup

# (edit tag, a index, scale to angstrom) and the phi tags, as in readParams / writeParams
AMPS = [("edit_A1", (2, 2), 10), ("edit_B2", (3, 1), 10), ("edit_A2", (3, 3), 10), ("edit_A3", (4, 4), 1e4),
        ("edit_S3", (4, 2), 1e4), ("edit_A4", (5, 5), 1e4), ("edit_D4", (5, 3), 1e4), ("edit_B4", (5, 1), 1e4),
        ("edit_A5", (6, 6), 1e7), ("edit_D5", (6, 4), 1e7), ("edit_B5", (6, 2), 1e7)]
PHIS = {(2, 2): "edit_Phi22", (3, 1): "edit_Phi31", (3, 3): "edit_Phi33", (4, 4): "edit_Phi44", (4, 2): "edit_Phi42",
        (5, 5): "edit_Phi55", (5, 3): "edit_Phi53", (5, 1): "edit_Phi51", (6, 6): "edit_Phi66", (6, 4): "edit_Phi64",
        (6, 2): "edit_Phi62"}
SYM = [("edit_C1", 2, 10), ("edit_C3", 4, 1e4), ("edit_C5", 6, 1e7)]
PHI_SCALE = {2: 10, 3: 10, 4: 1e4, 5: 1e4, 6: 1e7}   # NION: b-components in the same units as the a-components

LABELS = {
    1: {"text_A1": "|A_1| (nm):", "text_Phi22": "Phi_2,2:", "text_C1": "C1 (nm):", "text_A2": "|A_2| (nm):",
        "text_Phi33": "Phi_3,3:", "text_B2": "|B_2| (nm):", "text_Phi31": "Phi_3,1:", "text_A3": "|A_3| (um):",
        "text_Phi44": "Phi_4,4:", "text_S3": "|S_3| (um):", "text_Phi42": "Phi_4,2:", "text_C3": "C3 (um):",
        "text_A4": "|A_4| (um):", "text_Phi55": "Phi_5,5:", "text_D4": "|D_4| (um):", "text_Phi53": "Phi_5,3:",
        "text_B4": "|B_4| (um):", "text_Phi51": "Phi_5,1:", "text_A5": "|A_5| (mm):", "text_Phi66": "Phi_6,6:",
        "text_D5": "|R_5| (mm):", "text_Phi64": "Phi_6,4:", "text_B5": "|S_5| (mm):", "text_Phi62": "Phi_6,2:",
        "text_C5": "C_5 (mm):"},
    3: {"text_A1": "a_2,2 (nm):", "text_Phi22": "Phi_2,2:", "text_C1": "a_2,0 (nm):", "text_A2": "a_3,3 (nm):",
        "text_Phi33": "Phi_3,3:", "text_B2": "a_3,1 (nm):", "text_Phi31": "Phi_3,1:", "text_A3": "a_4,4 (um):",
        "text_Phi44": "Phi_4,4:", "text_S3": "a_4,2 (um):", "text_Phi42": "Phi_4,2:", "text_C3": "a_4,0 (um):",
        "text_A4": "a_5,5 (um):", "text_Phi55": "Phi_5,5:", "text_D4": "a_5,3 (um):", "text_Phi53": "Phi_5,3:",
        "text_B4": "a_5,1 (um):", "text_Phi51": "Phi_5,1:", "text_A5": "a_6,6 (mm):", "text_Phi66": "Phi_6,6:",
        "text_D5": "a_6,4 (mm):", "text_Phi64": "Phi_6,4:", "text_B5": "a_6,2 (mm):", "text_Phi62": "Phi_6,2:",
        "text_C5": "a_6,0 (mm):"},
    2: {"text_A1": "C1,2a (nm):", "text_Phi22": "C1,2b (nm):", "text_C1": "C1 (nm):", "text_A2": "C2,3a (nm):",
        "text_Phi33": "C2,3b (nm):", "text_B2": "C2,1a (nm):", "text_Phi31": "C2,1b (nm):", "text_A3": "C3,4a (um):",
        "text_Phi44": "C3,4b (um):", "text_S3": "C3,2a (um):", "text_Phi42": "C3,2b (um):", "text_C3": "C3 (um):",
        "text_A4": "C4,5a (um):", "text_Phi55": "C4,5b (um):", "text_D4": "C4,3a (um):", "text_Phi53": "C4,3b (um):",
        "text_B4": "C4,1a (um):", "text_Phi51": "C4,1b (um):", "text_A5": "C5,6a (mm):", "text_Phi66": "C5,6b (mm):",
        "text_D5": "C5,4a (mm):", "text_Phi64": "C5,4b (mm):", "text_B5": "C5,2a (mm):", "text_Phi62": "C5,2b (mm):",
        "text_C5": "C_5 (mm):"},
}


def aberration_function(kx, ky, lam, a, phi, c):
    """chi(k) of aberrations.m (a, phi: 7x7 arrays indexed [n][m] like MATLAB, c[2], c[4], c[6] in A)."""
    th = np.arcsin(np.clip(np.sqrt(kx ** 2 + ky ** 2) * lam, 0, 1))
    ph = np.arctan2(ky, kx)
    chi = (1 / 2 * (a[2][2] * np.cos(2 * (ph - phi[2][2])) + c[2]) * th ** 2
           + 1 / 3 * (a[3][3] * np.cos(3 * (ph - phi[3][3])) + a[3][1] * np.cos(ph - phi[3][1])) * th ** 3
           + 1 / 4 * (a[4][4] * np.cos(4 * (ph - phi[4][4])) + a[4][2] * np.cos(2 * (ph - phi[4][2])) + c[4]) * th ** 4
           + 1 / 5 * (a[5][5] * np.cos(5 * (ph - phi[5][5])) + a[5][3] * np.cos(3 * (ph - phi[5][3]))
                      + a[5][1] * np.cos(ph - phi[5][1])) * th ** 5
           + 1 / 6 * (a[6][6] * np.cos(6 * (ph - phi[6][6])) + a[6][4] * np.cos(4 * (ph - phi[6][4]))
                      + a[6][2] * np.cos(2 * (ph - phi[6][2])) + c[6]) * th ** 6)
    return 2 * math.pi / lam * chi, th


class Aberrations(FigPopup):
    """The window 'STEM Probe Aberrations' (higher orders).  ``on_ok(cfg)`` is called with the new values."""
    kind = "aberrations"

    def __init__(self, desktop, cfg, on_ok=None):
        self.cfg, self.on_ok = cfg, on_ok
        self.a = np.array(cfg.a, float).copy()
        self.phi = np.array(cfg.phi, float).copy()
        self.a[2][2] = 10 * cfg.AstigMag
        self.phi[2][2] = math.radians(cfg.AstigAngle)
        self.c = np.zeros(7)
        self.c[2], self.c[4], self.c[6] = 10 * cfg.Defocus, 1e7 * cfg.C3, 1e7 * cfg.C5
        self.params = [cfg.ProbeNx, cfg.ProbeNy, cfg.ProbeResolutionX, cfg.ProbeResolutionY, cfg.HighVoltage, cfg.alpha]
        self.oldNomenclature, self.oldDeg = 1, True
        super().__init__(desktop, getattr(self, "_layout", "aberrations"), self,
                         title=getattr(self, "_title", "STEM Probe Aberrations"))
        f = self.fig
        self.probe_plot = plots.ImagePlot(*f.axes_size("axes_Probe"), colorbar=False)
        self.phase_plot = plots.ImagePlot(*f.axes_size("axes_Phasemap"), colorbar=False)
        f.axes("axes_Probe").children = [self.probe_plot.widget]
        f.axes("axes_Phasemap").children = [self.phase_plot.widget]
        f.set("radiobutton_Nomenclature1", "Value", 1)
        f.set("radiobutton_deg", "Value", 1)
        f.set("edit_Alpha", "String", cfg.alpha)
        self.writeParams()

    def _nomenclature(self):
        f = self.fig
        return 2 if f.get("radiobutton_Nomenclature2", "Value") else (3 if f.get("radiobutton_Nomenclature3", "Value") else 1)

    def readParams(self):
        f = self.fig
        a, phi, c = np.zeros((7, 7)), np.zeros((7, 7)), np.zeros(7)
        for tag, n, s in SYM:
            c[n] = s * f.num(tag)
        for tag, (n, m), s in AMPS:
            a[n][m] = s * f.num(tag)
            phi[n][m] = f.num(PHIS[(n, m)])
        self.params[4] = f.num("edit_HighVoltage", self.params[4])
        if self.oldNomenclature == 2:
            for n in range(2, 7):
                phi[n, :] *= PHI_SCALE[n]
            v = a + 1j * phi
            a, phi = np.abs(v), np.angle(v)
        elif self.oldDeg:
            phi = np.radians(phi)
        self.a, self.phi, self.c = a, phi, c

    def writeParams(self):
        f = self.fig
        a, phi, c = self.a.copy(), self.phi.copy(), self.c
        if f.get("radiobutton_Nomenclature2", "Value"):
            v = a * np.exp(1j * phi)
            a, phi = v.real, v.imag
            for n in range(2, 7):
                phi[n, :] /= PHI_SCALE[n]
        elif f.get("radiobutton_deg", "Value"):
            phi = np.degrees(phi)
        for tag, n, s in SYM:
            f.set(tag, "String", f"{c[n] / s:.3f}")
        for tag, (n, m), s in AMPS:
            f.set(tag, "String", f"{a[n][m] / s:.3f}")
            f.set(PHIS[(n, m)], "String", f"{phi[n][m]:.3f}")
        f.set("edit_HighVoltage", "String", self.params[4])

    def _switch(self, nom):
        self.readParams()
        self.oldNomenclature = nom
        f = self.fig
        for t, s in LABELS[nom].items():
            if t in f.h:
                f.set(t, "String", s)
        en = "off" if nom == 2 else "on"
        f.set("radiobutton_deg", "Enable", en)
        f.set("radiobutton_rad", "Enable", en)
        self.writeParams()

    def radiobutton_Nomenclature1_Callback(self):
        self._switch(1)

    def radiobutton_Nomenclature2_Callback(self):
        self._switch(2)

    def radiobutton_Nomenclature3_Callback(self):
        self._switch(3)

    def radiobutton_deg_Callback(self):
        self.readParams()
        self.oldDeg = True
        self.writeParams()

    def radiobutton_rad_Callback(self):
        self.readParams()
        self.oldDeg = False
        self.writeParams()

    def pushbutton_Scherzer_Callback(self):
        self.readParams()
        C3 = self.c[4]
        self.c[2] = -math.copysign(1, C3) * math.sqrt(1.5 * abs(C3) * wavelength(self.params[4]))
        self.writeParams()

    def pushbutton_Test_Callback(self):
        """'Display ->': probe intensity and phase of the aberration function inside the aperture."""
        f = self.fig
        Nx, Ny, dx, dy = int(self.params[0]), int(self.params[1]), self.params[2], self.params[3]
        Nx, Ny = min(Nx, 512), min(Ny, 512)
        dkx, dky = 1 / (Nx * dx), 1 / (Ny * dy)
        self.readParams()
        lam = wavelength(self.params[4])
        alpha = 1e-3 * f.num("edit_Alpha", self.params[5])
        qmax = math.sin(alpha) / lam
        kx, ky = np.meshgrid(dkx * (np.arange(Nx) - Nx / 2), dky * (np.arange(Ny) - Ny / 2))
        chi, th = aberration_function(kx, ky, lam, self.a, self.phi, self.c)
        ktm = math.asin(min(qmax * lam, 1))
        ap = (th < ktm).astype(float)
        edge = 2 / (qmax / dkx) if qmax > 0 else 0
        ind = (th / ktm > 1 - edge) & (th / ktm < 1 + edge) if ktm > 0 else np.zeros_like(ap, bool)
        ap[ind] = 0.5 * (1 - np.sin(math.pi / (2 * edge) * (th[ind] / ktm - 1)))
        probe = ap * np.exp(1j * chi)
        inten = np.fft.fftshift(np.abs(np.fft.ifft2(np.fft.ifftshift(probe))) ** 2)
        cmap = "Viridis" if f.get("checkbox_Color", "Value") else "gray"
        x = dx * (np.arange(Nx) - Nx / 2)
        y = dy * (np.arange(Ny) - Ny / 2)
        if f.get("checkbox_Surf", "Value"):
            self.probe_plot.surface(inten, "probe intensity")
        else:
            self.probe_plot.show(inten, x, y, "", cmap=cmap, xlabel="x in A", ylabel="y in A", reverse_y=False)
        self.phase_plot.show(np.where(ap > 0, np.angle(probe), np.nan), kx[0], ky[:, 0], "", cmap=cmap,
                             xlabel="k_x in 1/A", ylabel="k_y in 1/A", reverse_y=False)
        self.probe = probe

    def _zoom(self, factor):
        for p in getattr(self, "zoom_plots", None) or (self.probe_plot, self.phase_plot):
            fig = p.widget
            for ax in (fig.layout.xaxis, fig.layout.yaxis):
                r = ax.range
                if r is None:
                    tr = fig.data[0] if fig.data else None
                    if tr is None or tr.x is None:
                        continue
                    vals = tr.x if ax is fig.layout.xaxis else tr.y
                    r = (float(np.nanmin(vals)), float(np.nanmax(vals)))
                ax.range = [r[0] * factor, r[1] * factor]
                ax.autorange = False

    def pushbutton_ZoomIn_Callback(self):
        self._zoom(0.5)

    def pushbutton_ZoomOut_Callback(self):
        self._zoom(2.0)

    def pushbutton8_Callback(self):
        """Save image (the probe intensity) as .nxs."""
        if getattr(self, "probe", None) is None:
            self.pushbutton_Test_Callback()
        from ..imgio import Image, write_image
        import os
        inten = np.fft.fftshift(np.abs(np.fft.ifft2(np.fft.ifftshift(self.probe))) ** 2).astype(np.float32)
        fn = os.path.join(os.getcwd(), "probe_intensity.nxs")
        write_image(Image(inten.T, 0, self.params[2], self.params[3], [], "probe intensity"), fn)

    def pushbutton_Ok_Callback(self):
        self.readParams()
        cfg = self.cfg
        cfg.alpha = self.fig.num("edit_Alpha", cfg.alpha)
        cfg.HighVoltage = self.params[4]
        cfg.a = self.a.copy()
        cfg.phi = self.phi.copy()
        cfg.Defocus = 0.1 * self.c[2]
        cfg.C3 = 1e-7 * self.c[4]
        cfg.C5 = 1e-7 * self.c[6]
        cfg.AstigAngle = math.degrees(self.phi[2][2])
        cfg.AstigMag = 0.1 * self.a[2][2]
        cfg.a[2][2] = cfg.phi[2][2] = 0.0   # astigmatism is written separately (astigmatism, astigmatism angle)
        self.close()
        if self.on_ok:
            self.on_ok(cfg)

    def pushbutton_Cancel_Callback(self):
        self.close()
