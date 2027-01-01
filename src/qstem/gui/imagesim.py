"""TEM image formation from exit wave functions (port of imageSim.m and aberrations_TEM.m).

The wave function (from stem3 in TEM mode, .nxs or .img) is multiplied by the contrast transfer function
(defocus, Cs, astigmatism, coma, 3-fold astigmatism, beam tilt, objective aperture, higher orders) with partial
temporal (focal spread) and spatial (convergence) coherence in the quasi-coherent or flux-preserving
approximation; vibration, amorphous phase noise and shot noise can be added.  Single images, focal series and
thickness-defocus series are written as NeXus/NXem (.nxs) or .img files.
"""
from __future__ import annotations

import math
import os

import numpy as np

from ..config import wavelength
from ..imgio import Image, list_results, read_image, write_image
from . import plots
from .aberrations import Aberrations, aberration_function
from .windows import FigPopup, FileDialog, InputDialog, MessageBox, PopupWindow


def _interp2(img, dx, dy, sampling):
    """interp2 of the image onto a grid with the given sampling (linear, zero outside)."""
    ny, nx = img.shape
    nx2 = int(round((nx - 1) * dx / sampling)) + 1
    ny2 = int(round((ny - 1) * dy / sampling)) + 1
    xi = np.minimum(sampling * np.arange(nx2), dx * (nx - 1)) / dx
    yi = np.minimum(sampling * np.arange(ny2), dy * (ny - 1)) / dy
    x0, y0 = np.floor(xi).astype(int), np.floor(yi).astype(int)
    x1, y1 = np.minimum(x0 + 1, nx - 1), np.minimum(y0 + 1, ny - 1)
    fx, fy = xi - x0, yi - y0
    a = img[np.ix_(y0, x0)] * (1 - fx) + img[np.ix_(y0, x1)] * fx
    b = img[np.ix_(y1, x0)] * (1 - fx) + img[np.ix_(y1, x1)] * fx
    return a * (1 - fy)[:, None] + b * fy[:, None]


class ImageSim(FigPopup):
    kind = "imagesim"

    def __init__(self, desktop, app, folder, wave_file: str = ""):
        self.app = app
        self.folder = folder
        self.wave0 = None
        self.c, self.a, self.phi = np.zeros(7), np.zeros((7, 7)), np.zeros((7, 7))
        self.numWaves = 1
        self.waveNames = []
        self.wavePath = folder
        self.Espat = None
        super().__init__(desktop, "imageSim", self, title="TEM Image Formation")
        f = self.fig
        self.p_amp = plots.ImagePlot(*f.axes_size("axesAmplitude"), colorbar=False)
        self.p_phase = plots.ImagePlot(*f.axes_size("axesPhase"), colorbar=False)
        self.p_img = plots.ImagePlot(*f.axes_size("axesImage"))
        f.axes("axesAmplitude").children = [self.p_amp.widget]
        f.axes("axesPhase").children = [self.p_phase.widget]
        f.axes("axesImage").children = [self.p_img.widget]
        if app is not None:
            f.set("editAccVoltage", "String", app.cfg.HighVoltage)
        if wave_file:
            self.read_wave(wave_file)
        else:
            self.choose_wave()

    # ----------------------------------------------------------------------------------------------- wave
    def choose_wave(self):
        start = self.folder if os.path.isdir(self.folder) else os.getcwd()
        root = self.app.work_dir if (self.app and self.app.restrict) else None
        FileDialog(self.desktop, "Select a complex wave function", start, on_ok=self.read_wave, root=root,
                   patterns=[("Wave function (*.nxs, *.img)", (".nxs", ".img")), ("All files (*.*)", None)])

    def read_wave(self, file_name):
        """readWave: wave function and the microscope parameters stored with it by stem3."""
        im = read_image(file_name)
        if not im.is_complex:
            MessageBox(self.desktop, "Image simulation", f"{os.path.basename(file_name)} is not a wave function")
            return
        f = self.fig
        self.wave0 = im.data.T.astype(complex)
        self.dx, self.dy, self.thickness = im.dx, im.dy, im.thickness
        self.wavePath = os.path.dirname(file_name)
        p = im.params
        if len(p) > 8:
            self.highVoltage = p[0]
            self.Cs = 1e-7 * p[1]
            astig = 0.01 * p[3] * np.exp(1j * p[4])
            f.set("editAccVoltage", "String", p[0])
            f.set("editAstig1", "String", 10 * abs(astig))
            f.set("editAstig2", "String", 180 / math.pi * np.angle(astig))
            f.set("editDefocus", "String", 0.1 * p[2])
            f.set("editCs", "String", f"{1e-7 * p[1]:.4f}")
            f.set("editConvAngle", "String", p[6])
            f.set("editDelta", "String", 0.1 * p[5])
            f.set("editTiltX", "String", 1e3 * 1e-3 * 180 / math.pi * p[7])
            f.set("editTiltY", "String", 1e3 * 1e-3 * 180 / math.pi * p[8])
        f.set("editSampling", "String", 0.1 * min(self.dx, self.dy))
        self.numWaves = 1
        self.updateKArrays()
        self.initialized = False
        self.pushbuttonUpdate_Callback()

    def updateKArrays(self):
        h, w = self.wave0.shape
        self.dkx = 1 / (w * self.dx)
        self.dky = 1 / (h * self.dy)
        kx = np.fft.fftshift(self.dkx * (np.arange(w) - w // 2))
        ky = np.fft.fftshift(self.dky * (np.arange(h) - h // 2))
        self.kx2 = np.tile(kx, (h, 1))
        self.ky2 = np.tile(ky[:, None], (1, w))

    # ----------------------------------------------------------------------------------------------- fields
    def readAllFields(self):
        f = self.fig
        self.MinAmplitude = f.num("editMinAmplitude", 0.5)
        self.MaxPhase = f.num("editMaxPhase", 1)
        self.Amorph = f.num("editAmorph", 0)
        self.highVoltage = f.num("editAccVoltage", 300)
        self.lam = wavelength(self.highVoltage)
        if "textAccVoltageUnit" in f.h:
            f.set("textAccVoltageUnit", "String", f"kV, lambda={self.lam:.4f} A")
        on = lambda t: bool(f.get(t, "Value"))
        self.Defocus = 10 * f.num("editDefocus") if on("checkboxDefocus") else 0.0
        self.Cs = 1e7 * f.num("editCs") if on("checkboxCs") else 0.0
        if on("checkboxTilt"):
            self.TiltX, self.TiltY = 1e-3 * f.num("editTiltX"), 1e-3 * f.num("editTiltY")
        else:
            self.TiltX = self.TiltY = 0.0
        self.Coma = 1e4 * abs(f.num("editComa")) * np.exp(1j * math.radians(f.num("editComaAngle"))) if on("checkboxComa") else 0
        self.Astig3 = 1e4 * abs(f.num("edit3foldAstig")) * np.exp(1j * math.radians(f.num("edit3foldAstigAngle"))) \
            if on("checkbox3foldAstig") else 0
        self.Astig = 10 * f.num("editAstig1") * np.exp(1j * math.radians(f.num("editAstig2"))) if on("checkboxAstig") else 0
        self.Delta = 10 * f.num("editDelta") if on("checkboxDelta") else 0.0
        self.Convergence = 1e-3 * f.num("editConvAngle") if on("checkboxConvAngle") else 0.0
        self.ObjApertureTheta = 1e-3 * f.num("edit_ObjApertureTheta") if on("checkbox_ObjAperture") else 0.0
        if on("checkbox_Vibration"):
            self.vib = (0.1 * f.num("edit_Vibration_Axis1"), 0.1 * f.num("edit_Vibration_Axis2"),
                        math.radians(f.num("edit_Vibration_Angle")))
        else:
            self.vib = None

    # ----------------------------------------------------------------------------------------------- image
    def updateImages(self, display=True):
        f = self.fig
        ny, nx = self.wave0.shape
        amorph = self.Amorph * (np.random.rand(ny, nx) - 0.5)
        self.wave = self.wave0 + 1j * amorph
        kx2, ky2 = self.kx2, self.ky2
        k2 = kx2 ** 2 + ky2 ** 2
        theta2 = k2 * self.lam ** 2
        theta = np.sqrt(theta2)
        phi = np.arctan2(ky2, kx2)
        c, a, ph = self.c, self.a, self.phi
        c[2], c[4] = self.Defocus, self.Cs
        ph[2][2], a[2][2] = np.angle(self.Astig), abs(self.Astig)
        a[3][1], ph[3][1] = abs(self.Coma), np.angle(self.Coma)
        a[3][3], ph[3][3] = abs(self.Astig3), np.angle(self.Astig3)
        higher = bool(f.get("checkbox_IncludeHigherOrders", "Value"))
        if not higher:
            a2, ph2, c2 = np.zeros((7, 7)), np.zeros((7, 7)), np.zeros(7)
            for (n, m) in ((2, 2), (3, 3), (3, 1)):
                a2[n][m], ph2[n][m] = a[n][m], ph[n][m]
            c2[2], c2[4] = c[2], c[4]
        else:
            a2, ph2, c2 = a, ph, c
        pl = math.pi / self.lam
        chi = 2 * pl * (1 / 2 * (a2[2][2] * np.cos(2 * (phi - ph2[2][2])) + c2[2]) * theta2
                        + 1 / 3 * (a2[3][3] * np.cos(3 * (phi - ph2[3][3])) + a2[3][1] * np.cos(phi - ph2[3][1])) * theta2 * theta
                        + 1 / 4 * (a2[4][4] * np.cos(4 * (phi - ph2[4][4])) + a2[4][2] * np.cos(2 * (phi - ph2[4][2])) + c2[4]) * theta2 ** 2
                        + 1 / 5 * (a2[5][5] * np.cos(5 * (phi - ph2[5][5])) + a2[5][3] * np.cos(3 * (phi - ph2[5][3]))
                                   + a2[5][1] * np.cos(phi - ph2[5][1])) * theta ** 5
                        + 1 / 6 * (a2[6][6] * np.cos(6 * (phi - ph2[6][6])) + a2[6][4] * np.cos(4 * (phi - ph2[6][4]))
                                   + a2[6][2] * np.cos(2 * (phi - ph2[6][2])) + c2[6]) * theta2 ** 3)
        ctf = np.exp(-1j * chi)
        ctfc = ctf.copy()
        Espat = np.ones_like(theta)
        if f.get("checkboxConvAngle", "Value"):
            dchi_dq = ((a2[2][2] * np.cos(2 * (phi - ph2[2][2])) + c2[2]) * theta
                       + (a2[3][3] * np.cos(3 * (phi - ph2[3][3])) + a2[3][1] * np.cos(phi - ph2[3][1])) * theta2
                       + (a2[4][4] * np.cos(4 * (phi - ph2[4][4])) + a2[4][2] * np.cos(2 * (phi - ph2[4][2])) + c2[4]) * theta ** 3
                       + (a2[5][5] * np.cos(5 * (phi - ph2[5][5])) + a2[5][3] * np.cos(3 * (phi - ph2[5][3]))
                          + a2[5][1] * np.cos(phi - ph2[5][1])) * theta2 ** 2
                       + (a2[6][6] * np.cos(6 * (phi - ph2[6][6])) + a2[6][4] * np.cos(4 * (phi - ph2[6][4]))
                          + a2[6][2] * np.cos(2 * (phi - ph2[6][2])) + c2[6]) * theta ** 5) * 2 * math.pi
            dchi_dphi = (1 / 2 * (2 * a2[2][2] * np.sin(2 * (phi - ph2[2][2]))) * theta
                         + 1 / 3 * (3 * a2[3][3] * np.sin(3 * (phi - ph2[3][3])) + a2[3][1] * np.sin(phi - ph2[3][1])) * theta2
                         + 1 / 4 * (4 * a2[4][4] * np.sin(4 * (phi - ph2[4][4])) + 2 * a2[4][2] * np.sin(2 * (phi - ph2[4][2]))) * theta ** 3
                         + 1 / 5 * (5 * a2[5][5] * np.sin(5 * (phi - ph2[5][5])) + 3 * a2[5][3] * np.sin(3 * (phi - ph2[5][3]))
                                    + a2[5][1] * np.sin(phi - ph2[5][1])) * theta2 ** 2
                         + 1 / 6 * (6 * a2[6][6] * np.sin(6 * (phi - ph2[6][6])) + 4 * a2[6][4] * np.sin(4 * (phi - ph2[6][4]))
                                    + 2 * a2[6][2] * np.sin(2 * (phi - ph2[6][2]))) * theta ** 5) * (-2 * math.pi)
            Espat = np.exp(-math.copysign(1, self.Convergence or 1) * (self.Convergence / (2 * self.lam)) ** 2
                           * (dchi_dq ** 2 + dchi_dphi ** 2))
            Espat = np.minimum(Espat, 5)
            ctf = ctf * Espat
        if self.ObjApertureTheta > 0:
            edge = 1e-3 * f.num("edit_ObjApertureEdge", 1)
            t0 = self.ObjApertureTheta
            out = theta >= t0 + edge
            ctf[out] = 0
            ctfc[out] = 0
            ind = (theta < t0 + edge) & (theta > t0)
            if edge > 0:
                w = 0.5 * (1 + np.cos(math.pi * (theta[ind] - t0) / edge))
                ctf[ind] *= w
                ctfc[ind] *= w
        Etemp = np.ones_like(theta)
        if f.get("checkboxDelta", "Value"):
            Etemp = np.exp(-math.copysign(1, self.Delta or 1) * (0.5 * math.pi / self.lam * self.Delta * theta2) ** 2)
            Etemp = np.minimum(Etemp, 3)
            ctf = Etemp * ctf
            ctfc = Etemp * ctfc
        quasi = bool(f.get("radiobutton_QuasiCoherent", "Value"))
        W = np.fft.fft2(self.wave)
        tx = ty = 0
        if self.TiltX != 0 or self.TiltY != 0:
            tx = int(round(self.TiltX / (self.lam * self.dkx)))
            ty = int(round(self.TiltY / (self.lam * self.dky)))
            W = np.roll(W, (ty, tx), axis=(0, 1))
        self.Psi = np.fft.ifft2(W * (ctf if quasi else ctfc))
        self.Espat = None if quasi else Espat
        self.ctf, self.Etemp, self.Espat_full = ctf, Etemp, Espat
        self.tilt_px = (tx, ty)
        if display:
            self._display()

    def _post(self, img):
        """Flux-preserving partial coherence and vibration applied to the image intensity."""
        k2 = self.kx2 ** 2 + self.ky2 ** 2
        phi = np.arctan2(self.ky2, self.kx2)
        filt = np.ones_like(k2)
        if self.Espat is not None:
            filt = filt * self.Espat
        if self.vib is not None:
            v1 = (math.pi * self.vib[0] / (-math.log(0.5))) ** 2
            v2 = (math.pi * self.vib[1] / (-math.log(0.5))) ** 2
            filt = filt * np.exp(-v1 * k2 * np.abs(np.cos(phi - self.vib[2])) - v2 * k2 * np.abs(np.sin(phi - self.vib[2])))
        if np.allclose(filt, 1):
            return img
        return np.real(np.fft.ifft2(np.fft.fft2(img) * filt))

    def _counts(self, img):
        f = self.fig
        if f.get("checkbox_Counts", "Value"):
            cnts = f.num("edit_ImgCounts", 1)
            img = cnts * img + np.sqrt(np.clip(cnts * img, 0, None)) * np.random.randn(*img.shape)
            img[img < 0] = 0
        return img

    def image(self):
        return self._counts(self._post(np.abs(self.Psi) ** 2))

    def _display(self):
        f = self.fig
        ny, nx = self.wave0.shape
        xs, ys = self.dx / 10 * np.arange(nx), self.dy / 10 * np.arange(ny)
        kxs, kys = self.dkx * 10 * (np.arange(nx) - nx // 2), self.dky * 10 * (np.arange(ny) - ny // 2)
        if f.get("radiobuttonWave", "Value"):
            self.p_amp.show(np.abs(self.wave), xs, ys, "amplitude", xlabel="x in nm", ylabel="y in nm", reverse_y=False)
            self.p_phase.show(np.angle(self.wave), xs, ys, "phase", reverse_y=False)
        else:
            self.p_amp.show(np.fft.fftshift(self.ctf.real), kxs, kys, "Real(CTF)", xlabel="kx in 1/nm",
                            ylabel="ky in 1/nm", reverse_y=False)
            self.p_phase.show(np.fft.fftshift(self.ctf.imag), kxs, kys, "Imag(CTF)", reverse_y=False)
        tx, ty = self.tilt_px
        if f.get("radiobuttonImage", "Value"):
            img = self.image()
            self.p_img.show(img, xs, ys, f"Image t={0.1 * self.thickness:.1f} nm [{img.min():.4f} .. {img.max():.4f}]",
                            xlabel="x in nm", ylabel="y in nm", reverse_y=False)
        elif f.get("radiobutton_WaveAmplitude", "Value"):
            d = np.log(1 + np.abs(np.fft.fft2(self.Psi)))
            d[ty % ny, tx % nx] = 0
            self.p_img.show(np.fft.fftshift(d), kxs, kys, "Diffraction Pattern (log scale)", xlabel="x in 1/nm",
                            ylabel="y in 1/nm", reverse_y=False)
        elif f.get("radiobutton_WavePhase", "Value"):
            img = np.angle(self.Psi)
            self.p_img.show(img, xs, ys, f"Phase t={0.1 * self.thickness:.1f} nm [{img.min():.4f} .. {img.max():.4f}]",
                            xlabel="x in nm", ylabel="y in nm", reverse_y=False)
        else:
            img = self._counts(np.abs(self.Psi) ** 2)
            d = np.abs(np.fft.fft2(img) * (self.Espat if self.Espat is not None else 1))
            if self.vib is not None:
                d = np.abs(np.fft.fft2(self._post(img)))
            d = np.log(1 + d)
            d[0, 0] = 0
            self.p_img.show(np.fft.fftshift(d), kxs, kys, "Diffractogram (log scale)", xlabel="x in 1/nm",
                            ylabel="y in 1/nm", reverse_y=False)

    # ----------------------------------------------------------------------------------------------- callbacks
    def pushbuttonUpdate_Callback(self):
        if self.wave0 is None:
            self.choose_wave()
            return
        self.readAllFields()
        self.updateImages()

    def __getattr__(self, name):
        # all check boxes, edit boxes and display radio buttons redraw the images (as in imageSim.m)
        if name.endswith("_Callback") and (name.startswith(("check", "edit", "radiobutton")) and name not in
                                           ("edit_DefStep_Callback", "edit_DefCount_Callback", "editSampling_Callback",
                                            "checkbox_Sampling_Callback")):
            return self.pushbuttonUpdate_Callback
        raise AttributeError(name)

    def listbox1_Callback(self):
        """test amplitude: delta function(s)"""
        if self.wave0 is None:
            return
        ny, nx = self.wave0.shape
        v = self.fig.get("listbox1", "Value")
        amp = np.zeros((ny, nx))
        if v == 2:
            amp[ny // 2, nx // 2] = 1
        elif v == 3:
            amp[ny // 2, nx // 2 + np.array([-nx // 4, nx // 4])] = 1
        else:
            return
        self.wave0 = amp * np.exp(1j * np.angle(self.wave0))
        self.pushbuttonUpdate_Callback()

    def listbox2_Callback(self):
        """test phase: delta function(s)"""
        if self.wave0 is None:
            return
        ny, nx = self.wave0.shape
        v = self.fig.get("listbox2", "Value")
        p = np.zeros((ny, nx))
        if v == 2:
            p[ny // 2, nx // 2] = 1
        elif v == 3:
            p[ny // 2, nx // 2 + np.array([-nx // 4, nx // 4])] = 1
        else:
            return
        self.wave0 = np.abs(self.wave0) * np.exp(1j * (p / p.max() - 0.5))
        self.pushbuttonUpdate_Callback()

    def pushbutton_Scherzer_Callback(self):
        f = self.fig
        cs = f.num("editCs", 1.2)
        d = -0.1 * math.copysign(1, cs) * math.sqrt(1.5 * abs(cs) * 1e7 * wavelength(f.num("editAccVoltage", 300)))
        f.set("editDefocus", "String", f"{d:.1f}" if abs(d) > 1 else f"{d:.4f}")
        self.pushbuttonUpdate_Callback()

    def pushbutton_NewWindow_Callback(self):
        if self.wave0 is None:
            return
        self.pushbuttonUpdate_Callback()
        p = plots.ImagePlot(620, 560)
        ny, nx = self.wave0.shape
        f = self.fig
        if f.get("radiobuttonImage", "Value"):
            img = self.image()
            p.show(img, self.dx / 10 * np.arange(nx), self.dy / 10 * np.arange(ny),
                   f"Image t={0.1 * self.thickness:.1f} nm", xlabel="x in nm", ylabel="y in nm", reverse_y=False)
        else:
            src = self.p_img.widget.data[0]
            p.show(np.asarray(src.z), src.x, src.y, self.p_img.widget.layout.title.text or "", reverse_y=False)
        PopupWindow(self.desktop, "Image", p.widget, 622)

    def _target(self, title, default, on_ok, folder_only=False):
        root = self.app.work_dir if (self.app and self.app.restrict) else None
        FileDialog(self.desktop, title, self.wavePath, save=not folder_only, folder_only=folder_only,
                   file_name=default, on_ok=on_ok, root=root,
                   patterns=[("NeXus/NXem (*.nxs)", (".nxs",)), ("QSTEM image (*.img)", (".img",))])

    def _write(self, data, fn, dx, dy, comment):
        if not fn.lower().endswith((".nxs", ".img")):
            fn += ".nxs"
        write_image(Image(np.asarray(data).T, self.thickness, dx, dy, [], comment), fn, program="qstem imageSim")
        return fn

    def pushbutton_saveImg_Callback(self):
        if self.wave0 is None:
            return

        def save(fn):
            self.pushbuttonUpdate_Callback()
            img = self._post(np.abs(self.Psi) ** 2)
            dx, dy = self.dx, self.dy
            if self.fig.get("checkbox_Sampling", "Value"):
                s = 10 * self.fig.num("editSampling", 0.1)
                img, dx, dy = _interp2(img, self.dx, self.dy, s), s, s
            self._write(self._counts(img).astype(np.float32), fn, dx, dy, "Image intensity")
        self._target("Save image as", "image.nxs", save)

    def pushbutton_SaveWave_Callback(self):
        if self.wave0 is None:
            return

        def save(fn):
            self.pushbuttonUpdate_Callback()
            psi, dx, dy = self.Psi, self.dx, self.dy
            if self.fig.get("checkbox_Sampling", "Value"):
                s = 10 * self.fig.num("editSampling", 0.1)
                psi = _interp2(psi.real, dx, dy, s) + 1j * _interp2(psi.imag, dx, dy, s)
                dx = dy = s
            self._write(psi.astype(np.complex64), fn, dx, dy, "Wave Function (image plane)")
        self._target("Save wave function as", "wave_image_plane.nxs", save)

    def pushbutton_ThicknessDefocusSeries_Callback(self):
        """Select several wave functions (e.g. the thickness series wave_0 ... wave_N of stem3)."""
        waves = [w for w in list_results(self.wavePath) if w.startswith("wave")]
        if not waves:
            MessageBox(self.desktop, "t-df Series", f"no wave functions (wave*.nxs / wave*.img) in {self.wavePath}")
            return

        def ok(vals):
            sel = [w.strip() for w in vals[0].split(",") if w.strip()]
            sel = [w for w in sel if w in waves] or waves
            self.waveNames = sel
            self.numWaves = len(sel)
            self.pushbutton_FocSeries_Callback()
        InputDialog(self.desktop, "Select set of wave functions", ["Wave functions:"], [", ".join(waves)], ok)

    def pushbutton_FocSeries_Callback(self):
        if self.wave0 is None and not self.waveNames:
            return
        root = self.app.work_dir if (self.app and self.app.restrict) else None
        FileDialog(self.desktop, "Select the target folder", self.wavePath, folder_only=True, root=root,
                   on_ok=self._foc_series)

    def _foc_series(self, folder):
        f = self.fig
        f.set("checkboxDefocus", "Value", 1)
        df0 = f.num("editDefocus", 0)
        n_df = max(1, int(round(f.num("edit_DefCount", 1))))
        step = f.num("edit_DefStep", 0)
        sampling = 10 * f.num("editSampling", 0.1)
        waves = self.waveNames if self.numWaves > 1 else [None]
        written = []
        for name in waves:
            if name is not None:
                im = read_image(os.path.join(self.wavePath, name))
                self.wave0, self.dx, self.dy, self.thickness = im.data.T.astype(complex), im.dx, im.dy, im.thickness
                self.updateKArrays()
            for idf in range(n_df):
                d = df0 + idf * step
                f.set("editDefocus", "String", d)
                self.readAllFields()
                self.updateImages(display=False)
                img = self._post(np.abs(self.Psi) ** 2)
                dx, dy = self.dx, self.dy
                if f.get("checkbox_Sampling", "Value"):
                    img, dx, dy = _interp2(img, self.dx, self.dy, sampling), sampling, sampling
                img = self._counts(img)
                ident = os.path.splitext(name)[0][5:] if name else ""
                base = f"img_{ident}" if ident else "img"
                fn = os.path.join(folder, f"{base}.nxs" if n_df == 1 else f"{base}_{idf}.nxs")
                self._write(img.astype(np.float32), fn, dx, dy, f"Image intensity (defocus {d:g} nm)")
                written.append(os.path.basename(fn))
        f.set("editDefocus", "String", df0)
        self.readAllFields()
        self.updateImages()
        MessageBox(self.desktop, "Series written", f"{len(written)} image(s) in {folder}:\n" + ", ".join(written[:20]))

    def pushbutton_moreAberrations_Callback(self):
        if self.wave0 is None:
            return
        self.pushbuttonUpdate_Callback()
        AberrationsTEM(self.desktop, self)


class AberrationsTEM(Aberrations):
    """'More Aberration Coefficients' of the image simulation (aberrations_TEM.m): the same coefficients as for
    the STEM probe, with the CTF (real, imaginary, amplitude, phase part or chi) as display."""
    kind = "aberrations_tem"

    def __init__(self, desktop, sim: ImageSim):
        from ..config import QstemConfig
        self.sim = sim
        cfg = QstemConfig()
        cfg.a, cfg.phi = sim.a.copy(), sim.phi.copy()
        cfg.AstigMag, cfg.AstigAngle = 0.1 * sim.a[2][2], math.degrees(sim.phi[2][2])
        cfg.Defocus, cfg.C3, cfg.C5 = 0.1 * sim.c[2], 1e-7 * sim.c[4], 1e-7 * sim.c[6]
        ny, nx = sim.wave0.shape
        cfg.ProbeNx, cfg.ProbeNy, cfg.ProbeResolutionX, cfg.ProbeResolutionY = nx, ny, sim.dx, sim.dy
        cfg.HighVoltage, cfg.alpha = sim.highVoltage, 1e3 * sim.Convergence
        self._layout, self._title = "aberrations_TEM", "More Aberration Coefficients"
        Aberrations.__init__(self, desktop, cfg, on_ok=None)
        self.fig.set("edit_Delta", "String", 0.1 * sim.Delta)
        self.zoom_plots = [self.probe_plot]          # zoom the CTF, not the image

    def pushbutton_Test_Callback(self):
        """Update ->: the CTF with these coefficients."""
        f = self.fig
        self.readParams()
        sim = self.sim
        lam = wavelength(self.params[4])
        ny, nx = sim.wave0.shape
        kx = sim.dkx * (np.arange(nx) - nx // 2)
        ky = sim.dky * (np.arange(ny) - ny // 2)
        KX, KY = np.meshgrid(kx, ky)
        chi, th = aberration_function(KX, KY, lam, self.a, self.phi, self.c)
        ctf = np.exp(-1j * chi)
        delta = 10 * f.num("edit_Delta", 0)
        if delta:
            ctf *= np.exp(-(0.5 * math.pi / lam * delta * th ** 2) ** 2)
        lo, hi = f.num("edit_CTF_low", 0), f.num("edit_CTF_high", 1)
        sel = next((t for t in ("radiobutton_realPart", "radiobutton_imagPart", "radiobutton_phasePart",
                                "radiobutton_amplitudePart", "radiobutton_chi") if f.get(t, "Value")), "radiobutton_realPart")
        img = {"radiobutton_realPart": ctf.real, "radiobutton_imagPart": ctf.imag, "radiobutton_phasePart": np.angle(ctf),
               "radiobutton_amplitudePart": np.abs(ctf), "radiobutton_chi": chi}[sel]
        kmax = max(kx.max(), ky.max())
        m = (np.hypot(KX, KY) >= lo * kmax) & (np.hypot(KX, KY) <= hi * kmax)
        img = np.where(m, img, np.nan)
        cmap = "Viridis" if f.get("checkbox_Color", "Value") else "gray"
        self.probe_plot.show(img, 10 * kx, 10 * ky, sel.split("_")[1], cmap=cmap, xlabel="kx in 1/nm",
                             ylabel="ky in 1/nm", reverse_y=False)
        inten = np.abs(np.fft.ifft2(np.fft.fft2(sim.wave) * np.fft.ifftshift(ctf))) ** 2
        self.phase_plot.show(inten, sim.dx / 10 * np.arange(nx), sim.dy / 10 * np.arange(ny), "image", cmap=cmap,
                             reverse_y=False)

    def pushbutton_CTF_NewFigure_Callback(self):
        p = plots.ImagePlot(560, 500)
        src = self.probe_plot.widget.data[0] if self.probe_plot.widget.data else None
        if src is None:
            return
        p.show(np.asarray(src.z), src.x, src.y, "CTF", reverse_y=False)
        PopupWindow(self.desktop, "CTF", p.widget, 562)

    def radiobutton_realPart_Callback(self):
        self.pushbutton_Test_Callback()

    radiobutton_imagPart_Callback = radiobutton_realPart_Callback
    radiobutton_phasePart_Callback = radiobutton_realPart_Callback
    radiobutton_amplitudePart_Callback = radiobutton_realPart_Callback
    radiobutton_chi_Callback = radiobutton_realPart_Callback

    def pushbutton_Ok_Callback(self):
        self.readParams()
        sim, f = self.sim, self.fig
        sim.a, sim.phi, sim.c = self.a.copy(), self.phi.copy(), self.c.copy()
        s = sim.fig
        s.set("editDefocus", "String", f"{0.1 * self.c[2]:.1f}")
        s.set("editCs", "String", f"{1e-7 * self.c[4]:.4f}")
        s.set("editAstig1", "String", f"{0.1 * self.a[2][2]:.1f}")
        s.set("editAstig2", "String", f"{math.degrees(self.phi[2][2]):.1f}")
        s.set("editComa", "String", 1e-4 * self.a[3][1])
        s.set("editComaAngle", "String", math.degrees(self.phi[3][1]))
        s.set("edit3foldAstig", "String", 1e-4 * self.a[3][3])
        s.set("edit3foldAstigAngle", "String", math.degrees(self.phi[3][3]))
        s.set("editDelta", "String", f.num("edit_Delta", 0))
        s.set("editConvAngle", "String", f.num("edit_Alpha", 0))
        s.set("editAccVoltage", "String", self.params[4])
        for t, v in (("checkboxComa", self.a[3][1]), ("checkbox3foldAstig", self.a[3][3]), ("checkboxAstig", self.a[2][2]),
                     ("checkboxCs", self.c[4]), ("checkboxDefocus", self.c[2])):
            if abs(v) > 0:
                s.set(t, "Value", 1)
        s.set("checkbox_IncludeHigherOrders", "Value", 1)
        self.close()
        sim.pushbuttonUpdate_Callback()
