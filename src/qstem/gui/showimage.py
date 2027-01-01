"""Display of simulation results (port of showimage.m and scaleSTEMImage.m): .nxs and .img files."""
from __future__ import annotations

import math
import os

import numpy as np

from .. import config
from ..imgio import Image, list_results, read_image, write_image
from . import plots
from .figwin import fmt
from .windows import FigPopup, FileDialog, PopupWindow


class ShowImage(FigPopup):
    kind = "showimage"

    def __init__(self, desktop, folder, app=None, file_name: str = ""):
        self.app = app
        super().__init__(desktop, "showimage", self, title="showimage")
        f = self.fig
        self.plot = plots.ImagePlot(*f.axes_size("axes_Image"))
        f.axes("axes_Image").children = [self.plot.widget]
        f.set("listbox_Complex", "String", ["Modulus", "Phase", "Real", "Imaginary", "Intensity |psi|^2"])
        f.set("edit_directoryname", "String", folder)
        self.imgFinal = None
        self.dx = self.dy = 1.0
        self.t = 0.0
        self.sourceSize = 0.0
        self.pushbutton_SelectDir_Callback(ask=False, file_name=file_name)

    # ---------------------------------------------------------------------------------------------------
    def edit_directoryname_Callback(self):
        self.pushbutton_SelectDir_Callback(ask=False)

    def pushbutton_SelectDir_Callback(self, ask: bool = True, file_name: str = ""):
        f = self.fig
        folder = f.get("edit_directoryname", "String")
        if ask:
            root = self.app.work_dir if (self.app and self.app.restrict) else None
            FileDialog(self.desktop, "Select a folder with results", folder, folder_only=True, root=root,
                       on_ok=lambda d: (f.set("edit_directoryname", "String", d), self.pushbutton_SelectDir_Callback(False)))
            return
        files = list_results(folder)
        f.set("listbox_image", "String", files)
        if files:
            f.set("listbox_image", "Value", files.index(file_name) + 1 if file_name in files else 1)
            self.listbox_image_Callback()
        else:
            f.set("text_ImageProperties", "String", "no .nxs or .img files in this folder")
            self.plot.clear()

    def pushbutton_NewWindow_Callback(self):
        name = self._current()
        if name:
            ShowImage(self.desktop, os.path.dirname(name), self.app, os.path.basename(name))

    def _current(self):
        f = self.fig
        files = f.get("listbox_image", "String")
        if not files:
            return ""
        return os.path.join(f.get("edit_directoryname", "String"), files[f.get("listbox_image", "Value") - 1])

    def listbox_image_Callback(self):
        f = self.fig
        name = self._current()
        if not name:
            return
        try:
            im = read_image(name)
        except Exception as e:  # noqa: BLE001
            f.set("text_ImageProperties", "String", f"cannot read {os.path.basename(name)}:\n{e}")
            return
        img = im.data.T  # rows: y, columns: x (as imagesc)
        Ny, Nx = img.shape
        dx, dy, t = im.dx, im.dy, im.thickness
        real = not np.iscomplexobj(img)
        stem = im.comment.strip() == "STEM image"
        ss = 0.0
        if stem:
            ss = abs(f.num("edit_SourceSize", 0))
            ss = ss / (math.sqrt(-math.log(0.5)) * 2)
            runs = int(im.params[0]) if im.params else 1
            f.set("text_ImageProperties", "String",
                  f"Thickness: {t:.1f}A\nSampling: {dx:.3g} x {dy:.3g}A, {runs} runs averaged over\n{im.comment}")
            f.set("edit_SourceSize", "Enable", "on")
            f.set("pushbutton_Quantify", "Enable", "on")
        else:
            f.set("text_ImageProperties", "String", f"Thickness: {t:.1f}A\nSampling: {dx:.3g} x {dy:.3g}"
                  f"{'1/A' if im.is_diffraction else 'A'}\n{im.comment}")
            f.set("edit_SourceSize", "Enable", "off")
            f.set("pushbutton_Quantify", "Enable", "off")
        over = abs(f.num("edit_Oversampling", 1))
        if over * max(Nx, Ny) > 1024:
            over = math.floor(1024 / max(Nx, Ny))
        over = max(1, int(over))
        f.set("edit_Oversampling", "String", over)
        if over > 1:
            NyO, NxO = over * Ny, over * Nx
            ft = np.zeros((NyO, NxO), complex)
            cy, cx = NyO // 2 - Ny // 2, NxO // 2 - Nx // 2
            ft[cy:cy + Ny, cx:cx + Nx] = np.fft.fftshift(np.fft.fft2(img))
            if ss > 0:
                qx, qy = np.meshgrid((np.arange(NxO) - NxO // 2) / (Nx * dx), (np.arange(NyO) - NyO // 2) / (Ny * dy))
                ft *= np.exp(-(math.pi * ss) ** 2 * (qx ** 2 + qy ** 2))
            img = np.fft.ifft2(np.fft.ifftshift(ft)) * over * over
            if real:
                img = img.real
            Nx, Ny, dx, dy = NxO, NyO, dx / over, dy / over
        elif ss > 0:
            qx, qy = np.meshgrid((np.arange(Nx) - Nx // 2) / (Nx * dx), (np.arange(Ny) - Ny // 2) / (Ny * dy))
            img = np.real(np.fft.ifft2(np.fft.fft2(img) * np.fft.ifftshift(np.exp(-(math.pi * ss) ** 2 * (qx ** 2 + qy ** 2)))))
        if np.iscomplexobj(img):
            f.set("listbox_Complex", "Enable", "on")
            mode = f.get("listbox_Complex", "Value")
            img = {1: np.abs, 2: np.angle, 3: np.real, 4: np.imag, 5: lambda a: np.abs(a) ** 2}[mode](img)
        else:
            f.set("listbox_Complex", "Enable", "off")
        img = np.asarray(img, float)
        if f.get("checkbox_Log", "Value"):
            img = np.log(1 + img - img.min())
        rx = max(1, int(f.num("edit_ReplicateX", 1)))
        ry = max(1, int(f.num("edit_ReplicateY", 1)))
        if rx > 1 or ry > 1:
            img = np.tile(img, (ry, rx))
        diff = im.is_diffraction
        x = dx * (np.arange(img.shape[1]) - (img.shape[1] // 2 if diff else 0))
        y = dy * (np.arange(img.shape[0]) - (img.shape[0] // 2 if diff else 0))
        unit = "1/A" if diff else "A"
        if f.get("checkbox_Surfplot", "Value"):
            self.plot.surface(img, os.path.basename(name))
        else:
            self.plot.show(img, x, y, os.path.basename(name), xlabel=f"x ({unit})", ylabel=f"y ({unit})",
                           reverse_y=False)
        self.imgFinal, self.dx, self.dy, self.t = img, dx, dy, t
        self.sourceSize = abs(f.num("edit_SourceSize", 0))

    def edit_Oversampling_Callback(self):
        self.listbox_image_Callback()

    def checkbox_Log_Callback(self):
        self.listbox_image_Callback()

    def checkbox_Surfplot_Callback(self):
        self.listbox_image_Callback()

    def listbox_Complex_Callback(self):
        self.listbox_image_Callback()

    def edit_SourceSize_Callback(self):
        self.listbox_image_Callback()

    def edit_ReplicateX_Callback(self):
        self.listbox_image_Callback()

    def edit_ReplicateY_Callback(self):
        self.listbox_image_Callback()

    def pushbutton_Quantify_Callback(self):
        if self.imgFinal is not None:
            ScaleSTEMImage(self.desktop, self)


class ScaleSTEMImage(FigPopup):
    """Absolute scale of a STEM image: incident electrons per pixel from brightness, dwell time, source size and
    convergence angle (scaleSTEMImage.m), optionally with Poisson noise."""
    kind = "scalestem"

    def __init__(self, desktop, show: ShowImage):
        self.h = show
        super().__init__(desktop, "scaleSTEMImage", self, title="Quantify STEM image")
        f = self.fig
        f.set("edit_SourceSize", "String", show.sourceSize)
        app = show.app
        if app is not None:
            f.set("edit_HighVoltage", "String", app.cfg.HighVoltage)
            f.set("edit_alpha", "String", app.cfg.alpha)
            f.set("edit_Brightness", "String", app.cfg.Brightness)
            f.set("edit_DwellTime", "String", app.cfg.DwellTime)
        self.plot = None
        self.readAllFields()

    def readAllFields(self):
        f = self.fig
        brightness = f.num("edit_Brightness", 5) * 1e8
        dwell = f.num("edit_DwellTime", 1) * 1e-6
        source = f.num("edit_SourceSize", 0)
        alpha = f.num("edit_alpha", 20) * 1e-3
        lam = config.wavelength(f.num("edit_HighVoltage", 200))
        scale = brightness * (1e-8 * math.pi * alpha * math.sqrt((lam / (math.pi * alpha)) ** 2 + (0.5 * source) ** 2)) ** 2
        scale *= dwell / 1.602176487e-19
        self.scale = scale
        self.noise = bool(f.get("checkbox_AddNoise", "Value"))
        f.set("text_scale", "String", f"Incident electrons per pixel: {scale:.1f}")

    def _image(self):
        self.readAllFields()
        img = self.scale * self.h.imgFinal
        if self.noise:
            img = np.random.poisson(np.clip(img, 0, None)).astype(float)
        return img

    def pushbutton_Display_Callback(self):
        img = self._image()
        p = plots.ImagePlot(560, 480)
        p.show(img, self.h.dx * np.arange(img.shape[1]), self.h.dy * np.arange(img.shape[0]),
               "electrons per pixel", xlabel="x (A)", ylabel="y (A)", reverse_y=False)
        PopupWindow(self.desktop, "STEM image (electrons per pixel)", p.widget, 562)

    def pushbutton_Save_Callback(self):
        img = self._image()
        root = self.h.app.work_dir if (self.h.app and self.h.app.restrict) else None
        folder = self.h.fig.get("edit_directoryname", "String")

        def save(fn):
            if not fn.lower().endswith((".img", ".nxs")):
                fn += ".nxs"
            write_image(Image(img.T.astype(np.float32), self.h.t, self.h.dx, self.h.dy, [], "STEM image (counts)"), fn)
        FileDialog(self.desktop, "Save STEM image (.nxs or .img)", folder, save=True, file_name="stem_counts.nxs",
                   patterns=[("NeXus/NXem (*.nxs)", (".nxs",)), ("QSTEM image (*.img)", (".img",))], on_ok=save,
                   root=root)

    def edit_Brightness_Callback(self):
        self.readAllFields()

    def edit_DwellTime_Callback(self):
        self.readAllFields()

    def edit_alpha_Callback(self):
        self.readAllFields()

    def edit_SourceSize_Callback(self):
        self.readAllFields()

    def edit_HighVoltage_Callback(self):
        self.readAllFields()


__all__ = ["ShowImage", "ScaleSTEMImage", "fmt"]
