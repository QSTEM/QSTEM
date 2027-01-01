"""The main window of QSTEM (port of qstem.m / qstem.fig).

:class:`QstemApp` shows the main window with the same layout and behaviour as the MATLAB GUI, plus a menu bar
for the new functions (structure database search, abTEM export, NeXus results).  The other windows (model
builder, image simulation, result display, ...) open as pop-up windows.
"""
from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import threading
import traceback
from typing import Optional

import ipywidgets as W
import numpy as np

from .. import __version__
from ..config import QstemConfig, read_qsc, write_qsc
from ..structure import ELEMENTS, Structure, read_structure, write_cfg
from .figwin import FigWindow, fmt
from . import plots
from .windows import Desktop, FileDialog, MessageBox

MANUAL_URL = "https://raw.githubusercontent.com/christophys/QSTEM/master/docs/QSTEM_User_Manual.pdf"


def find_stem3() -> Optional[str]:
    """stem3 executable: $QSTEM_STEM3, next to this package (bundled), the build folder, or the PATH."""
    cands = [os.environ.get("QSTEM_STEM3")]
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    exe = "stem3.exe" if sys.platform.startswith("win") else "stem3"
    cands += [os.path.join(here, "bin", exe),
              os.path.join(here, "..", "..", "build", "bin", exe),
              os.path.join(here, "..", "..", "build", "bin", "Release", exe),
              shutil.which("stem3")]
    for c in cands:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return os.path.abspath(c)
    return None


class QstemApp:
    """QSTEM main window.  ``app.ui`` is the widget to display (Jupyter, Voila, Solara, NOMAD dashboard)."""

    def __init__(self, work_dir: Optional[str] = None, restrict_to_work_dir: bool = False, nomad=None):
        self.work_dir = os.path.abspath(work_dir or os.getcwd())
        os.makedirs(self.work_dir, exist_ok=True)
        self.restrict = restrict_to_work_dir
        self.nomad = nomad                          # NOMAD connection (dashboard), optional
        self.cfg = QstemConfig()
        self.cfg.configPath = self.work_dir
        self.st: Optional[Structure] = None         # the loaded model (handles.atomPos, handles.Mm)
        self.coords = None                          # atoms as shown (handles.coords)
        self.boundingBox = None
        self.NcellPotOffset = np.zeros(3)
        self.zone = ["0", "0", "1"]
        self.XstartOld = None
        self.atomSize = 15
        self.proc = None
        self.win = FigWindow("qstem", self, title=f"qstem V{__version__}")
        self.desktop = Desktop()
        self.model_plot = plots.ModelPlot(*self.win.axes_size("axes_model"), on_select=self._scan_selected)
        self.win.axes("axes_model").children = [self.model_plot.widget]
        self.status = W.HTML("", layout=W.Layout(margin="2px 6px"))
        self.menu = self._menubar()
        main = W.VBox([self.menu, self.win.box, self.status])
        self.desktop.set_main(main, self.win.title)
        self.ui = self.desktop.widget
        self.opening()

    # ================================================================================================ helpers
    def error(self, msg: str):
        MessageBox(self.desktop, "Error", msg)

    def message(self, msg: str, title: str = "qstem"):
        MessageBox(self.desktop, title, msg)

    def say(self, msg: str):
        self.status.value = f"<small>{msg}</small>"

    def _menubar(self):
        def item(label, fn, tip=""):
            b = W.Button(description=label, tooltip=tip)
            b.add_class("qmenu-item")
            b.on_click(lambda _: self._guard(fn))
            return b
        items = [
            item("Load Model…", lambda: self.pushbuttonLoadModel_Callback(), "atomic model: .cfg, .cif or .xyz"),
            item("Search Structures…", self.open_search, "search CIF structures in NOMAD, COD, Materials Project"),
            item("Load Config…", lambda: self.pushbutton_LoadConfigFile_Callback()),
            item("Save Config…", self.pushbutton_SaveConfigFile_Callback),
            item("Export abTEM Script…", self.export_abtem, "python script that runs this simulation with abTEM"),
            item("Model Builder", self.open_qmb),
            item("Image Simulation", self.open_imagesim),
            item("Display Results", self.pushbutton_DisplayResults_Callback),
            item("Files", self.open_files, "upload and download files of the working folder"),
            item("Help", self.show_help),
        ]
        css = W.HTML("<style>.qmenubar{background:#f5f6f7;border-bottom:1px solid #d7d7d7;padding:1px 2px;}"
                     ".qmenu-item{background:transparent !important;border:1px solid transparent !important;"
                     "box-shadow:none !important;font-family:'Segoe UI',Tahoma,Arial,sans-serif;font-size:12px !important;"
                     "height:22px !important;width:auto !important;padding:0 7px !important;margin:0 !important;}"
                     ".qmenu-item:hover{background:#e5f3ff !important;border-color:#cce8ff !important;}</style>",
                     layout=W.Layout(display="none"))
        bar = W.HBox([css] + items)
        bar.add_class("qmenubar")
        return bar

    def _guard(self, fn):
        try:
            fn()
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            self.error(f"{type(e).__name__}: {e}")

    def _path(self, name: str) -> str:
        return name if os.path.isabs(name) else os.path.join(self.cfg.configPath or self.work_dir, name)

    # ================================================================================================ opening
    def opening(self):
        """qstem_OpeningFcn"""
        w = self.win
        self.cfg.modeNum = 1
        self.cfg.Detectors = [[70.0, 200.0, 0, 0], [0.0, 40.0, 0, 0]]
        w.set("edit_atomSize", "String", self.atomSize)
        self.readAllFields()
        w.set("edit_DetectorNumber", "String", 1)
        self._show_detector(1)
        self.model_plot.clear()

    # ================================================================================================ fields
    def readAllFields(self):
        """readAllFields: the values of the controls into self.cfg."""
        w, c = self.win, self.cfg
        c.HighVoltage = w.num("edit_HighVoltage", c.HighVoltage)
        w.set("text_wavelength", "String", f"kV    (wavelength = {100 * c.Wavelength:.2f}pm)")
        c.Defocus = w.num("edit_Defocus", c.Defocus)
        c.AstigMag = w.num("edit_AstigMag", c.AstigMag)
        c.AstigAngle = w.num("edit_AstigAngle", c.AstigAngle)
        c.alpha = w.num("edit_alpha", c.alpha)
        c.C3 = w.num("edit_C3", c.C3)
        c.Cc = w.num("edit_Cc", c.Cc)
        c.dE = w.num("edit_dE", c.dE)
        c.TDS = bool(w.get("checkbox_TDS", "Value"))
        c.Temperature = w.num("edit_Temperature", c.Temperature)
        c.TDSruns = int(math.floor(w.num("edit_TDSruns", c.TDSruns)))
        c.BeamTiltX = w.num("edit_BtiltX", c.BeamTiltX)
        c.BeamTiltY = w.num("edit_BtiltY", c.BeamTiltY)
        c.TiltBack = bool(w.get("checkbox_TiltBack", "Value"))
        c.Brightness = w.num("edit_Brightness", c.Brightness)
        c.DwellTime = w.num("edit_DwellTime", c.DwellTime)
        self.atomSize = int(math.floor(w.num("edit_atomSize", self.atomSize)))
        if w.get("radiobutton_Ncells", "Value"):
            c.NcellX = int(math.floor(w.num("edit_NcellX", c.NcellX)))
            c.NcellY = int(math.floor(w.num("edit_NcellY", c.NcellY)))
            c.NcellZ = int(math.floor(w.num("edit_NcellZ", c.NcellZ)))
            c.BoxMode = False
        else:
            c.BoxX = w.num("edit_NcellX", c.BoxX)
            c.BoxY = w.num("edit_NcellY", c.BoxY)
            c.BoxZ = w.num("edit_NcellZ", c.BoxZ)
            c.BoxMode = True
        c.degree = bool(w.get("radiobutton_degree", "Value"))
        c.TiltX = w.num("edit_TiltX", c.TiltX)
        c.TiltY = w.num("edit_TiltY", c.TiltY)
        c.TiltZ = w.num("edit_TiltZ", c.TiltZ)
        c.NsubSlabs = max(1, int(math.floor(w.num("edit_NsubSlabs", c.NsubSlabs))))
        c.Nslice = max(1, int(math.floor(w.num("edit_Nslice", c.Nslice))))
        c.SliceThickness = w.num("edit_SliceThickness", c.SliceThickness)
        c.CenterSlices = bool(w.get("checkbox_CenterSlices", "Value"))
        if c.modeNum != 0 or w.get("edit_Xstart", "Visible") == "on":
            c.Xstart = w.num("edit_Xstart", c.Xstart)
            c.Xstop = w.num("edit_Xstop", c.Xstop)
            c.Ystart = w.num("edit_Ystart", c.Ystart)
            c.Ystop = w.num("edit_Ystop", c.Ystop)
            c.Xpixels = int(math.floor(w.num("edit_Xpixels", c.Xpixels)))
            c.Ypixels = int(math.floor(w.num("edit_Ypixels", c.Ypixels)))
        c.ProbeNx = int(math.floor(w.num("edit_ProbeNx", c.ProbeNx)))
        c.ProbeNy = int(math.floor(w.num("edit_ProbeNy", c.ProbeNy)))
        c.ProbeResolutionX = w.num("edit_ProbeResolutionX", c.ProbeResolutionX)
        c.ProbeResolutionY = w.num("edit_ProbeResolutionY", c.ProbeResolutionY)
        c.PotentialOffsetX = w.num("edit_PotentialOffsetX", c.PotentialOffsetX)
        c.PotentialOffsetY = w.num("edit_PotentialOffsetY", c.PotentialOffsetY)
        c.PotentialOffsetZ = w.num("edit_PotentialOffsetZ", c.PotentialOffsetZ)
        c.PeriodicZ = bool(w.get("checkbox_PeriodicZ", "Value"))
        c.PeriodicXY = bool(w.get("checkbox_PeriodicXY", "Value"))
        self._show_max_angles()
        c.OutputFolder = str(w.get("edit_OutputFolder", "String"))
        c.SlicesBetweenOutputs = int(w.num("edit_SlicesBetweenOutputs", c.SlicesBetweenOutputs))
        if w.get("radiobutton_STEM", "Value"):
            c.modeNum = 1
        elif w.get("radiobutton_TEM", "Value"):
            c.modeNum = 0
        elif w.get("radiobutton_CBED", "Value"):
            c.modeNum = 2
        return c

    def _show_max_angles(self):
        c, w = self.cfg, self.win
        w.set("edit_ProbeMaxAngleX", "String", f"{1e3 * c.ProbeMaxAngleX:.1f}")
        w.set("edit_ProbeMaxAngleY", "String", f"{1e3 * c.ProbeMaxAngleY:.1f}")

    def writeAllFields(self):
        """Show the values of self.cfg in the controls (the set(...) calls of LoadConfigFile)."""
        w, c = self.win, self.cfg
        w.set("checkbox_CenterSlices", "Value", c.CenterSlices)
        w.set("checkbox_PeriodicXY", "Value", c.PeriodicXY)
        w.set("checkbox_PeriodicZ", "Value", c.PeriodicZ)
        w.set("edit_NsubSlabs", "String", c.NsubSlabs)
        w.set("edit_Nslice", "String", c.Nslice)
        w.set("edit_PotentialOffsetZ", "String", f"{c.PotentialOffsetZ:.3f}")
        w.set("edit_PotentialOffsetY", "String", f"{c.PotentialOffsetY:.3f}")
        w.set("edit_PotentialOffsetX", "String", f"{c.PotentialOffsetX:.3f}")
        w.set("text_NsliceTot", "String", f"(Total: {c.NsliceTot})")
        w.set("checkbox_TDS", "Value", c.TDS)
        w.set("edit_Temperature", "String", c.Temperature)
        w.set("edit_TDSruns", "String", c.TDSruns)
        if c.BoxMode:
            w.set("radiobutton_Box", "Value", 1)
            w.set("edit_NcellX", "String", c.BoxX)
            w.set("edit_NcellY", "String", c.BoxY)
            w.set("edit_NcellZ", "String", c.BoxZ)
            w.set("text_Nx", "String", "Box:         ax:")
            w.set("text_Ny", "String", "by:")
            w.set("text_Nz", "String", "cz:")
        else:
            w.set("radiobutton_Ncells", "Value", 1)
            w.set("edit_NcellX", "String", c.NcellX)
            w.set("edit_NcellY", "String", c.NcellY)
            w.set("edit_NcellZ", "String", c.NcellZ)
            w.set("text_Nx", "String", "Unit cells:  Nx:")
            w.set("text_Ny", "String", "Ny:")
            w.set("text_Nz", "String", "Nz:")
        w.set("edit_SliceThickness", "String", f"{c.SliceThickness:.4f}")
        w.set("radiobutton_degree" if c.degree else "radiobutton_radians", "Value", 1)
        w.set("edit_TiltX", "String", c.TiltX)
        w.set("edit_TiltY", "String", c.TiltY)
        w.set("edit_TiltZ", "String", c.TiltZ)
        w.set("edit_BtiltX", "String", c.BeamTiltX)
        w.set("edit_BtiltY", "String", c.BeamTiltY)
        w.set("checkbox_TiltBack", "Value", c.TiltBack)
        w.set("edit_AstigMag", "String", c.AstigMag)
        w.set("edit_AstigAngle", "String", c.AstigAngle)
        w.set("edit_HighVoltage", "String", c.HighVoltage)
        w.set("text_wavelength", "String", f"kV    (wavelength = {100 * c.Wavelength:.2f}pm)")
        w.set("edit_Defocus", "String", f"{c.Defocus:.4f}" if abs(c.Defocus) < 1 else f"{c.Defocus:.1f}")
        w.set("edit_alpha", "String", c.alpha)
        w.set("edit_C3", "String", c.C3)
        w.set("edit_Cc", "String", c.Cc)
        w.set("edit_dE", "String", c.dE)
        w.set("edit_OutputFolder", "String", c.OutputFolder)
        w.set("edit_SlicesBetweenOutputs", "String", c.SlicesBetweenOutputs)
        w.set("edit_ProbeNx", "String", c.ProbeNx)
        w.set("edit_ProbeNy", "String", c.ProbeNy)
        w.set("edit_ProbeResolutionX", "String", c.ProbeResolutionX)
        w.set("edit_ProbeResolutionY", "String", c.ProbeResolutionY)
        w.set("edit_ProbeWindowX", "String", c.ProbeWindowX)
        w.set("edit_ProbeWindowY", "String", c.ProbeWindowY)
        self._show_max_angles()
        for t, v in (("edit_Xstart", c.Xstart), ("edit_Xstop", c.Xstop), ("edit_Xpixels", c.Xpixels),
                     ("edit_Ystart", c.Ystart), ("edit_Ystop", c.Ystop), ("edit_Ypixels", c.Ypixels)):
            w.set(t, "String", v)
        w.set("edit_DetectorNumber", "String", 1)
        self._show_detector(1)
        w.set({0: "radiobutton_TEM", 1: "radiobutton_STEM", 2: "radiobutton_CBED"}[c.modeNum], "Value", 1)

    # ================================================================================================ files
    def pushbutton_LoadConfigFile_Callback(self, file_name: Optional[str] = None):
        if file_name is None:
            FileDialog(self.desktop, "Select a file", self.cfg.configPath or self.work_dir,
                       patterns=[("QSTEM simulation config file (*.qsc, *.dat)", (".qsc", ".dat")),
                                 ("All files (*.*)", None)],
                       on_ok=lambda f: self._guard(lambda: self.pushbutton_LoadConfigFile_Callback(f)),
                       root=self.work_dir if self.restrict else None)
            return
        cfg = read_qsc(file_name, self.cfg)
        self.cfg = cfg
        self.writeAllFields()
        if cfg.posFileName and os.path.exists(cfg.posFileName):
            self.load_model(cfg.posFileName, show=False)
        elif cfg.posFileName:
            self.message(f"Could not open the model file {cfg.posFileName}")
        # probe array: resolution from the cell if not given
        if self.cfg.ProbeResolutionX <= 1e-4 and self.st is not None:
            self.cfg.ProbeResolutionX = self.st.M[0, 0] / self.cfg.ProbeNx
        if self.cfg.ProbeResolutionY <= 1e-4 and self.st is not None:
            self.cfg.ProbeResolutionY = self.st.M[1, 1] / self.cfg.ProbeNy
        self.win.set("edit_ProbeResolutionX", "String", self.cfg.ProbeResolutionX)
        self.win.set("edit_ProbeResolutionY", "String", self.cfg.ProbeResolutionY)
        self.win.set("edit_ProbeWindowX", "String", self.cfg.ProbeWindowX)
        self.win.set("edit_ProbeWindowY", "String", self.cfg.ProbeWindowY)
        self._show_max_angles()
        if self.cfg.SliceThickness == 0:
            base = self.cfg.BoxZ if self.cfg.BoxMode else (self.st.M[2, 2] * self.cfg.NcellZ if self.st else 1)
            self.cfg.SliceThickness = base / self.cfg.NsliceTot
            self.win.set("edit_SliceThickness", "String", f"{self.cfg.SliceThickness:.4f}")
        {2: self.radiobutton_CBED_Callback, 1: self.radiobutton_STEM_Callback,
         0: self.radiobutton_TEM_Callback}[self.cfg.modeNum]()
        self.say(f"configuration {os.path.basename(file_name)} loaded")

    def pushbutton_SaveConfigFile_Callback(self, file_name: Optional[str] = None):
        if file_name is None:
            if self.cfg.modeNum == 0 and self.win.get("checkbox_TDS", "Value"):
                MessageBox(self.desktop, "Verify TDS flag",
                           "Are you sure about including TDS?\nThis will greatly increase the computational effort.",
                           buttons=["Keep TDS on", "Turn TDS off"],
                           on_button=lambda b: (self.win.set("checkbox_TDS", "Value", 0) if b == "Turn TDS off"
                                                else None, self._save_dialog()))
                return
            self._save_dialog()
            return
        if not file_name.lower().endswith((".qsc", ".dat")):
            file_name += ".qsc"
        self.cfg.configPath = os.path.dirname(os.path.abspath(file_name))
        self.cfg.configFile = os.path.basename(file_name)
        self.readAllFields()
        self._model_file_for(self.cfg.configPath)
        write_qsc(self.cfg, file_name)
        self.say(f"configuration saved: {file_name}")
        return file_name

    def _save_dialog(self):
        FileDialog(self.desktop, "Save file", self.cfg.configPath or self.work_dir, save=True,
                   file_name=self.cfg.configFile,
                   patterns=[("QSTEM simulation config files (*.qsc, *.dat)", (".qsc", ".dat")),
                             ("All files (*.*)", None)],
                   on_ok=lambda f: self._guard(lambda: self.pushbutton_SaveConfigFile_Callback(f)),
                   root=self.work_dir if self.restrict else None)

    def _model_file_for(self, folder: str):
        """stem3 reads the model from a file: models from databases or the model builder are written next to
        the configuration file."""
        if self.st is None:
            return
        pos = self.cfg.posFileName
        if not pos or not os.path.exists(pos):
            name = (self.st.name or "model").replace(" ", "")
            pos = os.path.join(folder, "".join(ch for ch in name if ch.isalnum() or ch in "_-") + ".cfg")
            write_cfg(self.st, pos)
            self.cfg.posFileName = pos

    def pushbuttonLoadModel_Callback(self, file_name: Optional[str] = None):
        if file_name is None:
            start = os.path.dirname(self.cfg.posFileName) if self.cfg.posFileName else self.work_dir
            FileDialog(self.desktop, "Select a file", start,
                       patterns=[("Atomic models (*.cfg, *.cif, *.xyz)", (".cfg", ".cif", ".xyz")),
                                 ("CFG file (*.cfg)", (".cfg",)), ("CIF file (*.cif)", (".cif",)),
                                 ("All files (*.*)", None)],
                       on_ok=lambda f: self._guard(lambda: self.load_model(f)),
                       root=self.work_dir if self.restrict else None)
            return
        self.load_model(file_name)

    def load_model(self, file_name: str, show: bool = True, structure: Optional[Structure] = None):
        st = structure if structure is not None else read_structure(file_name)
        self.st = st
        self.cfg.posFileName = file_name or ""
        label = os.path.basename(file_name) if file_name else (st.source or st.name)
        self.win.set("uipanel_model", "Title", f"Model: {label}")
        if st.notes:
            self.say("; ".join(st.notes))
        if show:
            self.pushbutton_UpdateView_Callback()
        for w in self.desktop.windows_of_type("modelprops"):
            w.refresh()

    def set_structure(self, st: Structure, cif_text: Optional[str] = None, name: str = ""):
        """A structure from a database search or the model builder becomes the model of the simulation."""
        base = "".join(ch for ch in (name or st.name or "model") if ch.isalnum() or ch in "_-.") or "model"
        if cif_text:
            path = os.path.join(self.work_dir, base + ".cif")
            with open(path, "w", encoding="utf-8") as f:
                f.write(cif_text)
        else:
            path = os.path.join(self.work_dir, base + ".cfg")
            write_cfg(st, path)
        self.load_model(path, structure=st if not cif_text else None)
        return path

    # ================================================================================================ run
    def pushbutton_RunStem3_Callback(self):
        """Start Simulation: saves the configuration, then a pop-up offers a) stem3 in a terminal window (or in the
        log window of this GUI) and b) a remote HPC server (EMingest)."""
        from .run_dialog import RunDialog
        path = self._path(self.cfg.configFile or "qstem.qsc")
        self.pushbutton_SaveConfigFile_Callback(path)
        return RunDialog(self, path, find_stem3())

    def hpc_panel(self):
        """The HPC block (EMingest) of this GUI; ImportError if EMingest is not installed."""
        if getattr(self, "_hpc", None) is None:
            from .run_dialog import HpcRun
            self._hpc = HpcRun(self)
        return self._hpc

    def run_stem3_here(self, path: str):
        """stem3 on the configuration file, its output in a log window of this GUI."""
        exe = find_stem3()
        if exe is None:
            self.message("stem3 was not found on this computer.", "Running stem3")
            return
        from .windows import LogWindow
        log = LogWindow(self.desktop, f"stem3 {os.path.basename(path)}")
        cmd = [exe, os.path.basename(path)]

        def run():
            try:
                self.proc = subprocess.Popen(cmd, cwd=os.path.dirname(path), stdout=subprocess.PIPE,
                                             stderr=subprocess.STDOUT, text=True, bufsize=1)
                log.set_process(self.proc)
                for line in self.proc.stdout:
                    log.append(line)
                rc = self.proc.wait()
                log.append(f"\n*** stem3 finished (exit code {rc}) ***\n")
                if rc == 0:
                    self.say(f"simulation finished: results in {self.cfg.OutputFolder}")
            except Exception as e:  # noqa: BLE001
                log.append(f"\nERROR: {e}\n")
        threading.Thread(target=run, daemon=True).start()
        self.say(f"stem3 started: {' '.join(cmd)}")

    def pushbutton_DisplayResults_Callback(self):
        from .showimage import ShowImage
        self.readAllFields()
        folder = self._path(self.cfg.OutputFolder) if self.cfg.OutputFolder else self.cfg.configPath
        ShowImage(self.desktop, folder if os.path.isdir(folder) else self.work_dir, app=self)

    def export_abtem(self, file_name: Optional[str] = None):
        from ..abtem_script import write_abtem_script
        if self.st is None:
            self.message("Please load a model structure first")
            return
        if file_name is None:
            base = os.path.splitext(self.cfg.configFile or "qstem.qsc")[0] + "_abtem.py"
            FileDialog(self.desktop, "Export abTEM script", self.cfg.configPath or self.work_dir, save=True,
                       file_name=base, patterns=[("Python script (*.py)", (".py",))],
                       on_ok=lambda f: self._guard(lambda: self.export_abtem(f)),
                       root=self.work_dir if self.restrict else None)
            return
        if not file_name.endswith(".py"):
            file_name += ".py"
        self.readAllFields()
        write_abtem_script(self.cfg, self.st, file_name)
        self.message(f"abTEM script written:\n{file_name}\n\nRun it with:  python {os.path.basename(file_name)}\n"
                     f"(needs: pip install abtem h5py; add --gpu to run on a GPU)", "Export abTEM script")

    # ================================================================================================ view
    def pushbutton_UpdateView_Callback(self):
        """pushbutton_UpdateView_Callback: draws the model (top or front view) with scan window and slices."""
        w, c = self.win, self.cfg
        w.set("pushbutton_ScanAccept", "Visible", "off")
        w.set("pushbutton_ScanReject", "Visible", "off")
        self.readAllFields()
        if self.st is None:
            return
        M, Mrot = self.st.M, c.Mrot
        atom_pos = self.st.atom_pos()
        model_size = w.get("radiobutton_SuperCell", "Value") * c.NcellZ
        if w.get("radiobutton_Slab", "Value"):
            model_size = math.ceil(c.NcellZ / c.NsubSlabs)
        rotation_center = self._update_box()
        if c.modeNum == 0:
            self._tem_window_from_box()
        self._image_buttons()
        front = bool(w.get("radiobutton_viewFront", "Value"))
        coords = self._model_coords(atom_pos, M, Mrot, rotation_center, model_size, front)
        if front and c.BoxMode:
            if w.get("radiobutton_Slab", "Value"):
                coords = coords[coords[:, 3] <= c.BoxZ / c.NsubSlabs]
            elif w.get("radiobutton_UnitCell", "Value"):
                coords = coords[coords[:, 3] <= M[2, 2]]
        self.coords = coords
        self._draw(coords, front)

    def _update_box(self):
        """Bounding box of the (tilted) super cell and the slice thickness that fills it (part of
        pushbutton_UpdateView_Callback; also called when cells, tilts or slices change, so that the slice
        thickness never refers to an old model size).  Returns the rotation centre."""
        c = self.cfg
        if self.st is None:
            return None
        M, Mrot = self.st.M, c.Mrot
        if not c.BoxMode:
            center = 0.5 * np.array([c.NcellX, c.NcellY, c.NcellZ], float)
            box = np.array([[0, 0, 0], [c.NcellX, 0, 0], [c.NcellX, c.NcellY, 0], [0, c.NcellY, 0],
                            [0, 0, c.NcellZ], [c.NcellX, 0, c.NcellZ], [c.NcellX, c.NcellY, c.NcellZ],
                            [0, c.NcellY, c.NcellZ]], float)
            box = (M @ (box - center).T).T
            rotation_center = M @ center
            box = rotation_center + (Mrot @ box.T).T
            self.NcellPotOffset = box.min(0)
            box = box - self.NcellPotOffset
        else:
            box = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]],
                           float) * np.array([c.BoxX, c.BoxY, c.BoxZ])
            rotation_center = 0.5 * np.array([c.BoxX, c.BoxY, c.BoxZ])
            self.NcellPotOffset = np.zeros(3)
        self.boundingBox = box
        c.SliceThickness = (box[:, 2].max() - box[:, 2].min()) / c.NsliceTot
        self.win.set("edit_SliceThickness", "String", f"{c.SliceThickness:.4f}")
        return rotation_center

    def _geometry_changed(self):
        self.readAllFields()
        self._update_box()

    edit_NcellX_Callback = edit_NcellY_Callback = _geometry_changed
    edit_TiltX_Callback = edit_TiltY_Callback = edit_TiltZ_Callback = _geometry_changed

    def _model_coords(self, atom_pos, M, Mrot, rotation_center, model_size, front):
        """Replicated, rotated atom coordinates [Z x y z B occ q] in angstrom (as in UpdateView)."""
        c = self.cfg
        if not c.BoxMode:
            if front:
                reps = [(ix, iy, iz) for iy in range(c.NcellY) for ix in range(c.NcellX)
                        for iz in range(max(int(model_size), 1))]
            else:
                reps = [(ix, iy, iz) for iz in range(c.NcellZ if model_size > 0 else 1)
                        for ix in range(c.NcellX) for iy in range(c.NcellY)] if model_size > 0 else \
                       [(ix, iy, 0) for ix in range(c.NcellX) for iy in range(c.NcellY)]
            if model_size <= 0:
                reps = [(0, 0, 0)]
            shifts = np.array(reps, float)
            n = len(atom_pos)
            coords = np.tile(atom_pos, (len(shifts), 1))
            coords[:, 1:4] += np.repeat(shifts, n, axis=0)
            coords[:, 1:4] = (M @ coords[:, 1:4].T).T
            if not np.allclose(Mrot, np.eye(3)):
                coords[:, 1:4] = rotation_center + (Mrot @ (coords[:, 1:4] - rotation_center).T).T
            coords[:, 1:4] -= self.NcellPotOffset - np.array([c.PotentialOffsetX, c.PotentialOffsetY, 0])
            return coords
        # box mode
        Mm = Mrot @ M
        Minv = np.linalg.inv(Mm)
        Mbox = np.diag([c.BoxX, c.BoxY, c.BoxZ])
        box = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]],
                       float) @ Mbox
        red = (Minv @ box.T).T
        lo = np.floor(red.min(0)).astype(int) - 1
        hi = np.ceil(red.max(0)).astype(int)
        cells = np.array([[i, j, k] for i in range(lo[0], hi[0] + 1) for j in range(lo[1], hi[1] + 1)
                          for k in range(lo[2], hi[2] + 1)], float)
        n = len(atom_pos)
        if len(cells) * n > 3_000_000:
            raise RuntimeError(f"the box contains too many atoms to display ({len(cells) * n})")
        coords = np.tile(atom_pos, (len(cells), 1))
        frac = coords[:, 1:4] + np.repeat(cells, n, axis=0)
        coords[:, 1:4] = (Mm @ frac.T).T + np.array([c.PotentialOffsetX, c.PotentialOffsetY, 0])
        keep = np.all(coords[:, 1:4] >= 0, axis=1) & (coords[:, 1] <= c.BoxX) & (coords[:, 2] <= c.BoxY) & \
            (coords[:, 3] <= c.BoxZ)
        return coords[keep]

    def _draw(self, coords, front):
        c, w = self.cfg, self.win
        bb = self.boundingBox
        if not front:
            shapes = []
            if c.modeNum in (1, 2):
                x1, x2 = c.Xstart - 0.5 * c.ProbeWindowX, c.Xstop + 0.5 * c.ProbeWindowX
                y1, y2 = c.Ystart - 0.5 * c.ProbeWindowY, c.Ystop + 0.5 * c.ProbeWindowY
                shapes.append(("rect", x1, y1, x2, y2, "rgba(255,0,0,0.2)"))
                shapes.append(("rect", c.Xstart, c.Ystart, c.Xstop, c.Ystop, "rgba(0,255,0,0.2)"))
                nx, ny = max(c.Xpixels, 1), max(c.Ypixels, 1)
                dx, dy = (c.Xstop - c.Xstart) / nx, (c.Ystop - c.Ystart) / ny
                gx, gy = np.meshgrid(c.Xstart + dx * np.arange(nx + 1), c.Ystart + dy * np.arange(ny + 1))
                grid = (gx.ravel(), gy.ravel())
                xr = yr = None
            else:
                shapes.append(("rect", 0, 0, c.ProbeWindowX, c.ProbeWindowY, "rgba(255,0,0,0.2)"))
                grid = None
                xr = (min(bb[:, 0].min(), 0), max(bb[:, 0].max(), c.ProbeWindowX))
                yr = (min(bb[:, 1].min(), 0), max(bb[:, 1].max(), c.ProbeWindowY))
            self.model_plot.draw(coords[:, 0], coords[:, 1], coords[:, 2], self.atomSize, shapes, grid,
                                 y_reverse=False, xrange=xr, yrange=yr, selectable=c.modeNum in (1, 2))
        else:
            dz = -bb[:, 2].min()
            if c.modeNum in (1, 2):
                x1, x2 = c.Xstart - 0.5 * c.ProbeWindowX, c.Xstop + 0.5 * c.ProbeWindowX
            else:
                x1, x2 = bb[:, 0].min(), bb[:, 0].max()
            z = c.PotentialOffsetZ + dz + coords[:, 3]
            shapes = []
            cs = 1 if c.CenterSlices else 0
            st = c.SliceThickness
            col = lambda iz: f"rgba({255 if iz % 3 == 0 else 0},{255 if iz % 3 == 1 else 0},{255 if iz % 3 == 2 else 0},0.2)"
            if not c.BoxMode:
                if w.get("radiobutton_UnitCell", "Value"):
                    n = math.ceil(c.NsliceTot / max(c.NcellZ, 1)) + cs
                    shapes += [("rect", x1, st * (iz - 0.5 * cs), x2, st * (iz + 1 - 0.5 * cs), col(iz)) for iz in range(n)]
                elif w.get("radiobutton_Slab", "Value"):
                    shapes += [("rect", x1, st * (iz - 0.5 * cs), x2, st * (iz + 1 - 0.5 * cs), col(iz))
                               for iz in range(c.Nslice + cs)]
                else:
                    shapes += [("rect", x1, c.Nslice * st * iz, x2, c.Nslice * st * (iz + 1), col(iz))
                               for iz in range(c.NsubSlabs)]
            else:
                st = c.BoxZ / c.NsliceTot
                if w.get("radiobutton_UnitCell", "Value"):
                    n = math.ceil(c.NsliceTot / (c.BoxZ / self.st.M[2, 2])) + cs
                elif w.get("radiobutton_Slab", "Value"):
                    n = math.ceil(c.BoxZ / (c.NsubSlabs * st)) + cs
                else:
                    n = 0
                    shapes += [("rect", x1, c.Nslice * st * iz, x2, c.Nslice * st * (iz + 1), col(iz))
                               for iz in range(c.NsubSlabs)]
                shapes += [("rect", x1, st * (iz - 0.5 * cs), x2, st * (iz + 1 - 0.5 * cs), col(iz)) for iz in range(n)]
            self.model_plot.draw(coords[:, 0], coords[:, 1], z, self.atomSize, shapes, None, y_reverse=True,
                                 selectable=False)

    def _image_buttons(self):
        w = self.win
        tem = self.cfg.modeNum == 0
        w.set("pushbutton_ImageSim", "Visible", "on" if tem else "off")
        w.set("pushbutton_MoreAberrations", "Visible", "off" if tem else "on")

    def _tem_window_from_box(self):
        c, w, bb = self.cfg, self.win, self.boundingBox
        wx = bb[:, 0].max() - bb[:, 0].min()
        wy = bb[:, 1].max() - bb[:, 1].min()
        c.ProbeResolutionX = wx / c.ProbeNx
        c.ProbeResolutionY = wy / c.ProbeNy
        w.set("edit_ProbeWindowX", "String", c.ProbeWindowX)
        w.set("edit_ProbeWindowY", "String", c.ProbeWindowY)
        w.set("edit_ProbeResolutionX", "String", c.ProbeResolutionX)
        w.set("edit_ProbeResolutionY", "String", c.ProbeResolutionY)

    def pushbutton_show3Dmodel_Callback(self):
        from .view3d import View3D
        if self.coords is None:
            if self.st is None:
                self.message("Please load a model structure first")
                return
            self.pushbutton_UpdateView_Callback()
        View3D(self.desktop, self.coords, self.st.M, -self.NcellPotOffset, title=self.win.get("uipanel_model", "Title"))

    # scan window by dragging a rectangle in the top view (rbbox in MATLAB)
    def _scan_selected(self, x0, x1, y0, y1):
        w = self.win
        w.set("pushbutton_ScanAccept", "Visible", "on")
        w.set("pushbutton_ScanReject", "Visible", "on")
        w.set("edit_Xstart", "String", f"{min(x0, x1):.2f}")
        w.set("edit_Xstop", "String", f"{max(x0, x1):.2f}")
        w.set("edit_Ystart", "String", f"{min(y0, y1):.2f}")
        w.set("edit_Ystop", "String", f"{max(y0, y1):.2f}")

    def pushbutton_ScanAccept_Callback(self):
        self.win.set("pushbutton_ScanAccept", "Visible", "off")
        self.win.set("pushbutton_ScanReject", "Visible", "off")
        self.pushbutton_UpdateView_Callback()

    def pushbutton_ScanReject_Callback(self):
        c, w = self.cfg, self.win
        for t, v in (("edit_Xstart", c.Xstart), ("edit_Xstop", c.Xstop), ("edit_Ystart", c.Ystart),
                     ("edit_Ystop", c.Ystop)):
            w.set(t, "String", v)
        w.set("pushbutton_ScanAccept", "Visible", "off")
        w.set("pushbutton_ScanReject", "Visible", "off")
        self.model_plot.clear_selection()

    def pushbutton_AutoScanX_Callback(self):
        """Scan window in x: the whole model minus half a probe window on each side."""
        self._auto_scan(0)

    def pushbutton_AutoScanY_Callback(self):
        self._auto_scan(1)

    def _auto_scan(self, axis):
        if self.boundingBox is None:
            return
        c, w = self.cfg, self.win
        lo, hi = self.boundingBox[:, axis].min(), self.boundingBox[:, axis].max()
        half = 0.5 * (c.ProbeWindowX if axis == 0 else c.ProbeWindowY)
        a, b = lo + half, hi - half
        if b <= a:
            a = b = 0.5 * (lo + hi)
        tags = ("edit_Xstart", "edit_Xstop") if axis == 0 else ("edit_Ystart", "edit_Ystop")
        w.set(tags[0], "String", f"{a:.2f}")
        w.set(tags[1], "String", f"{b:.2f}")
        self.pushbutton_UpdateView_Callback()

    # ================================================================================================ edits
    def edit_Xstart_Callback(self):
        if self.cfg.modeNum == 2:
            self._cbed_position()

    def edit_Ystart_Callback(self):
        if self.cfg.modeNum == 2:
            self._cbed_position()

    def _cbed_position(self):
        c, w = self.cfg, self.win
        c.Xstart = c.Xstop = w.num("edit_Xstart", c.Xstart)
        c.Ystart = c.Ystop = w.num("edit_Ystart", c.Ystart)
        w.set("edit_Xstop", "String", c.Xstop)
        w.set("edit_Ystop", "String", c.Ystop)
        self.pushbutton_UpdateView_Callback()

    def _probe_dim(self, axis: str, changed: str):
        """edit_ProbeNx/Ny, edit_ProbeResolutionX/Y, edit_ProbeWindowX/Y callbacks."""
        c, w = self.cfg, self.win
        n_tag, r_tag, win_tag = f"edit_ProbeN{axis.lower()}", f"edit_ProbeResolution{axis}", f"edit_ProbeWindow{axis}"
        n = int(w.num(n_tag, 8))
        res = w.num(r_tag, 0.05)
        win = w.num(win_tag, 1)
        if changed == "n":
            if n < 8 and c.modeNum > 0:
                n = 8
                w.set(n_tag, "String", n)
            if c.modeNum > 0:
                win = res * n
            else:
                res = win / n
        elif changed == "res":
            if res < 1e-4:
                res = 1e-4
                w.set(r_tag, "String", res)
            win = res * n
        else:
            if win < 1:
                win = 1
                w.set(win_tag, "String", win)
            res = win / n
        if axis == "X":
            c.ProbeNx, c.ProbeResolutionX = n, res
        else:
            c.ProbeNy, c.ProbeResolutionY = n, res
        w.set(win_tag, "String", win)
        w.set(r_tag, "String", res)
        self._show_max_angles()

    def edit_ProbeNx_Callback(self):
        self._probe_dim("X", "n")

    def edit_ProbeNy_Callback(self):
        self._probe_dim("Y", "n")

    def edit_ProbeResolutionX_Callback(self):
        self._probe_dim("X", "res")

    def edit_ProbeResolutionY_Callback(self):
        self._probe_dim("Y", "res")

    def edit_ProbeWindowX_Callback(self):
        self._probe_dim("X", "win")

    def edit_ProbeWindowY_Callback(self):
        self._probe_dim("Y", "win")

    def _slices_changed(self):
        c, w = self.cfg, self.win
        c.NcellZ = int(math.floor(w.num("edit_NcellZ", c.NcellZ))) if not c.BoxMode else c.NcellZ
        c.NsubSlabs = max(1, int(math.floor(w.num("edit_NsubSlabs", c.NsubSlabs))))
        c.Nslice = max(1, int(math.floor(w.num("edit_Nslice", c.Nslice))))
        if w.get("radiobutton_Box", "Value"):
            c.SliceThickness = c.BoxZ / c.NsliceTot
        elif self.st is not None:
            self.readAllFields()
            self._update_box()
        w.set("text_NsliceTot", "String", f"(Total: {c.NsliceTot})")
        w.set("edit_SliceThickness", "String", f"{c.SliceThickness:.4f}")

    def edit_NsubSlabs_Callback(self):
        self._slices_changed()

    def edit_Nslice_Callback(self):
        self._slices_changed()

    def edit_NcellZ_Callback(self):
        c, w = self.cfg, self.win
        if w.get("radiobutton_Box", "Value"):
            c.BoxZ = w.num("edit_NcellZ", c.BoxZ)
            c.SliceThickness = c.BoxZ / c.NsliceTot
        else:
            c.NcellZ = int(w.num("edit_NcellZ", c.NcellZ))
            c.SliceThickness = (self.st.M[2, 2] if self.st is not None else 1) * c.NcellZ / c.NsliceTot
            if self.st is not None:
                self.readAllFields()
                self._update_box()
        w.set("edit_SliceThickness", "String", f"{c.SliceThickness:.4f}")

    def edit_HighVoltage_Callback(self):
        c, w = self.cfg, self.win
        c.HighVoltage = w.num("edit_HighVoltage", c.HighVoltage)
        w.set("text_wavelength", "String", f"kV    (wavelength = {100 * c.Wavelength:.2f}pm)")
        self._show_max_angles()

    def pushbutton_Scherzer_Callback(self):
        c, w = self.cfg, self.win
        c.C3 = w.num("edit_C3", c.C3)
        c.HighVoltage = w.num("edit_HighVoltage", c.HighVoltage)
        c.Defocus = c.scherzer_defocus()
        w.set("edit_Defocus", "String", f"{c.Defocus:.1f}" if abs(c.Defocus) > 1 else f"{c.Defocus:.4f}")

    def pushbutton_AutoZOffset_Callback(self):
        c, w = self.cfg, self.win
        st = w.num("edit_SliceThickness", c.SliceThickness)
        c.PotentialOffsetZ = 0.5 * st
        w.set("edit_PotentialOffsetZ", "String", f"{c.PotentialOffsetZ:.3f}")
        w.set("checkbox_CenterSlices", "Value", 0)

    def edit_atomSize_Callback(self):
        self.atomSize = int(max(1, self.win.num("edit_atomSize", self.atomSize)))
        if self.coords is not None:
            self.model_plot.set_marker_size(self.atomSize)

    # radio buttons of the model panel
    def radiobutton_SuperCell_Callback(self):
        self.pushbutton_UpdateView_Callback()

    def radiobutton_Slab_Callback(self):
        self.pushbutton_UpdateView_Callback()

    def radiobutton_UnitCell_Callback(self):
        self.pushbutton_UpdateView_Callback()

    def radiobutton_viewTop_Callback(self):
        self.pushbutton_UpdateView_Callback()

    def radiobutton_viewFront_Callback(self):
        self.pushbutton_UpdateView_Callback()

    def radiobutton_Box_Callback(self):
        c, w = self.cfg, self.win
        c.BoxMode = True
        w.set("text_Nx", "String", "Box:         ax:")
        w.set("text_Ny", "String", "by:")
        w.set("text_Nz", "String", "cz:")
        if self.st is not None and (c.BoxX, c.BoxY, c.BoxZ) == (50.0, 50.0, 100.0):
            c.BoxX = self.st.M[0, 0] * c.NcellX
            c.BoxY = self.st.M[1, 1] * c.NcellY
            c.BoxZ = self.st.M[2, 2] * c.NcellZ
        w.set("edit_NcellX", "String", c.BoxX)
        w.set("edit_NcellY", "String", c.BoxY)
        w.set("edit_NcellZ", "String", c.BoxZ)
        c.SliceThickness = c.BoxZ / c.NsliceTot
        w.set("edit_SliceThickness", "String", f"{c.SliceThickness:.4f}")

    def radiobutton_Ncells_Callback(self):
        c, w = self.cfg, self.win
        c.BoxMode = False
        w.set("text_Nx", "String", "Unit cells:  Nx:")
        w.set("text_Ny", "String", "Ny:")
        w.set("text_Nz", "String", "Nz:")
        w.set("edit_NcellX", "String", c.NcellX)
        w.set("edit_NcellY", "String", c.NcellY)
        w.set("edit_NcellZ", "String", c.NcellZ)
        c.SliceThickness = (self.st.M[2, 2] if self.st is not None else 1) * c.NcellZ / c.NsliceTot
        w.set("edit_SliceThickness", "String", f"{c.SliceThickness:.4f}")

    def _convert_tilts(self, to_degree: bool):
        w = self.win
        f = 180.0 / math.pi if to_degree else math.pi / 180.0
        for t in ("edit_TiltX", "edit_TiltY", "edit_TiltZ"):
            w.set(t, "String", fmt(w.num(t) * f))

    def radiobutton_degree_Callback(self):
        if not self.cfg.degree:
            self._convert_tilts(True)
        self.cfg.degree = True

    def radiobutton_radians_Callback(self):
        if self.cfg.degree:
            self._convert_tilts(False)
        self.cfg.degree = False

    # ================================================================================================ detectors
    def _show_detector(self, j):
        w, d = self.win, self.cfg.Detectors
        if not d:
            for t in ("edit_InnerAngle", "edit_OuterAngle", "edit_OffsetX", "edit_OffsetY"):
                w.set(t, "String", " ")
            return
        j = max(1, min(j, len(d)))
        w.set("edit_DetectorNumber", "String", j)
        w.set("edit_InnerAngle", "String", d[j - 1][0])
        w.set("edit_OuterAngle", "String", d[j - 1][1])
        w.set("edit_OffsetX", "String", d[j - 1][2])
        w.set("edit_OffsetY", "String", d[j - 1][3])

    def _det_number(self):
        return int(math.floor(self.win.num("edit_DetectorNumber", 1)))

    def pushbutton_IncreaseDetector_Callback(self):
        self._show_detector(min(self._det_number() + 1, len(self.cfg.Detectors)) if self.cfg.Detectors else 1)

    def pushbutton_DecreaseDetector_Callback(self):
        self._show_detector(max(self._det_number() - 1, 1))

    def edit_DetectorNumber_Callback(self):
        self._show_detector(self._det_number())

    def _det_edit(self, col, tag, absval):
        j = self._det_number()
        if not self.cfg.Detectors or not 1 <= j <= len(self.cfg.Detectors):
            return
        v = self.win.num(tag)
        self.cfg.Detectors[j - 1][col] = abs(v) if absval else v
        self.win.set(tag, "String", self.cfg.Detectors[j - 1][col])

    def edit_InnerAngle_Callback(self):
        self._det_edit(0, "edit_InnerAngle", True)

    def edit_OuterAngle_Callback(self):
        self._det_edit(1, "edit_OuterAngle", True)

    def edit_OffsetX_Callback(self):
        self._det_edit(2, "edit_OffsetX", False)

    def edit_OffsetY_Callback(self):
        self._det_edit(3, "edit_OffsetY", False)

    def pushbutton_AddDetector_Callback(self):
        self.cfg.Detectors.append([0.0, 0.0, 0.0, 0.0])
        self._show_detector(len(self.cfg.Detectors))

    def pushbutton_DeleteDetector_Callback(self):
        j = self._det_number()
        if self.cfg.Detectors and 1 <= j <= len(self.cfg.Detectors):
            del self.cfg.Detectors[j - 1]
        self._show_detector(min(j, len(self.cfg.Detectors)))

    # ================================================================================================ modes
    def _scan_controls(self, visible_all: bool, cbed: bool = False):
        w = self.win
        for t in ("edit_Xstart", "edit_Ystart", "text3", "text6"):
            w.set(t, "Visible", "on" if (visible_all or cbed) else "off")
        for t in ("edit_Xstop", "edit_Xpixels", "edit_Ystop", "edit_Ypixels", "text4", "text5", "text7", "text8",
                  "text9", "text10", "pushbutton_AutoScanX", "pushbutton_AutoScanY"):
            w.set(t, "Visible", "on" if visible_all else "off")

    def _restore_old(self):
        c = self.cfg
        if self.XstartOld is not None:
            (c.Xstart, c.Ystart, c.Xstop, c.Ystop, c.Xpixels, c.Ypixels, c.ProbeResolutionX,
             c.ProbeResolutionY) = self.XstartOld

    def radiobutton_STEM_Callback(self):
        c, w = self.cfg, self.win
        w.set("uipanel_ScanningWindow", "Title", "Scan Window")
        w.set("uipanel_ScanningWindow", "Visible", "on")
        if c.modeNum == 0:
            self._restore_old()
        c.modeNum = 1
        for t in ("edit_ProbeWindowX", "edit_ProbeWindowY", "edit_ProbeResolutionX", "edit_ProbeResolutionY"):
            w.set(t, "Enable", "on")
        self._scan_controls(True)
        w.set("text3", "String", "X     start:")
        w.set("text6", "String", "Y     start:")
        self._image_buttons()
        for t, v in (("edit_Xstart", c.Xstart), ("edit_Xstop", c.Xstop), ("edit_Xpixels", c.Xpixels),
                     ("edit_Ystart", c.Ystart), ("edit_Ystop", c.Ystop), ("edit_Ypixels", c.Ypixels),
                     ("edit_ProbeWindowX", c.ProbeWindowX), ("edit_ProbeWindowY", c.ProbeWindowY),
                     ("edit_ProbeResolutionX", c.ProbeResolutionX), ("edit_ProbeResolutionY", c.ProbeResolutionY)):
            w.set(t, "String", v)
        self.pushbutton_UpdateView_Callback()

    def radiobutton_CBED_Callback(self):
        c, w = self.cfg, self.win
        w.set("uipanel_ScanningWindow", "Title", "Probe Position")
        w.set("uipanel_ScanningWindow", "Visible", "on")
        if c.modeNum == 0 and self.XstartOld is not None:
            self._restore_old()
        if c.modeNum == 1:
            c.Xstart = 0.5 * (w.num("edit_Xstart") + w.num("edit_Xstop"))
            c.Ystart = 0.5 * (w.num("edit_Ystart") + w.num("edit_Ystop"))
        c.modeNum = 2
        c.Xstop, c.Ystop = c.Xstart, c.Ystart
        c.Xpixels = c.Ypixels = 1
        for t in ("edit_ProbeWindowX", "edit_ProbeWindowY", "edit_ProbeResolutionX", "edit_ProbeResolutionY"):
            w.set(t, "Enable", "on")
        self._scan_controls(False, cbed=True)
        w.set("text3", "String", "X  position:")
        w.set("text6", "String", "Y  position:")
        self._image_buttons()
        for t, v in (("edit_Xstart", c.Xstart), ("edit_Xstop", c.Xstop), ("edit_Xpixels", 1),
                     ("edit_Ystart", c.Ystart), ("edit_Ystop", c.Ystop), ("edit_Ypixels", 1)):
            w.set(t, "String", v)
        self.pushbutton_UpdateView_Callback()

    def radiobutton_TEM_Callback(self):
        c, w = self.cfg, self.win
        if self.st is None:
            self.message("Please load a model structure first", "Error")
            w.set({1: "radiobutton_STEM", 2: "radiobutton_CBED"}.get(c.modeNum, "radiobutton_STEM"), "Value", 1)
            return
        w.set("uipanel_ScanningWindow", "Title", "")
        w.set("uipanel_ScanningWindow", "Visible", "off")
        if c.modeNum > 0:
            self.readAllFields()
            c.modeNum = 0
            self.XstartOld = (c.Xstart, c.Ystart, c.Xstop, c.Ystop, c.Xpixels, c.Ypixels, c.ProbeResolutionX,
                              c.ProbeResolutionY)
        c.modeNum = 0
        for t in ("edit_ProbeWindowX", "edit_ProbeWindowY", "edit_ProbeResolutionX", "edit_ProbeResolutionY"):
            w.set(t, "Enable", "off")
        self._scan_controls(False)
        self.pushbutton_UpdateView_Callback()

    # ================================================================================================ dialogs
    def pushbutton_Advanced_Callback(self):
        from .dialogs import AdvancedSettings
        AdvancedSettings(self.desktop, self.cfg)

    def pushbutton_MoreAberrations_Callback(self):
        from .aberrations import Aberrations
        self.readAllFields()

        def done(cfg):
            w = self.win
            w.set("edit_Defocus", "String", f"{cfg.Defocus:.1f}")
            w.set("edit_AstigMag", "String", f"{cfg.AstigMag:.1f}")
            w.set("edit_AstigAngle", "String", f"{cfg.AstigAngle:.1f}")
            w.set("edit_C3", "String", f"{cfg.C3:.3f}")
            w.set("edit_alpha", "String", cfg.alpha)
            w.set("edit_HighVoltage", "String", cfg.HighVoltage)
            self.edit_HighVoltage_Callback()
        Aberrations(self.desktop, self.cfg, on_ok=done)

    def pushbutton_ModelProperties_Callback(self):
        from .modelprops import ModelProperties
        if self.st is None:
            self.message("Please load a model structure first")
            return
        ModelProperties(self.desktop, self)

    def pushbutton_Zone_Callback(self):
        from .dialogs import ZoneDialog
        if self.st is None:
            self.message("Please load a model structure first")
            return
        ZoneDialog(self.desktop, self.zone, self._zone_chosen)

    def _zone_chosen(self, answer):
        from ..geometry import rotate_zone_axis
        zone = np.array([float(a) for a in answer])
        angles, _ = rotate_zone_axis(zone, self.st.M, np.array([0, 0, 1.0]))
        self.zone = list(answer)
        w = self.win
        if w.get("radiobutton_degree", "Value"):
            vals = angles
        else:
            vals = [a * math.pi / 180 for a in angles]
        for t, v in zip(("edit_TiltX", "edit_TiltY", "edit_TiltZ"), vals):
            w.set(t, "String", f"{v:.3f}")
        self.pushbutton_UpdateView_Callback()

    def pushbutton_ImageSim_Callback(self):
        self.open_imagesim()

    def pushbutton_SelectFolder_Callback(self):
        def chosen(folder):
            rel = os.path.relpath(folder, self.cfg.configPath or self.work_dir)
            self.cfg.OutputFolder = rel if not rel.startswith("..") else folder
            self.win.set("edit_OutputFolder", "String", self.cfg.OutputFolder)
        start = self._path(self.cfg.OutputFolder) if os.path.isdir(self._path(self.cfg.OutputFolder)) else \
            (self.cfg.configPath or self.work_dir)
        FileDialog(self.desktop, "Select target folder for simulation results", start, folder_only=True,
                   on_ok=chosen, root=self.work_dir if self.restrict else None)

    def open_search(self):
        from .search_window import SearchWindow
        SearchWindow(self.desktop, self)

    def open_qmb(self):
        from .qmb import ModelBuilder
        ModelBuilder(self.desktop, self)

    def open_imagesim(self):
        from .imagesim import ImageSim
        self.readAllFields()
        folder = self._path(self.cfg.OutputFolder)
        ImageSim(self.desktop, self, folder if os.path.isdir(folder) else self.work_dir)

    def open_files(self):
        from .windows import FilesWindow
        FilesWindow(self.desktop, self.work_dir)

    def show_help(self):
        exe = find_stem3()
        gpu = ""
        if exe:
            try:
                gpu = subprocess.run([exe, "--list-devices"], capture_output=True, text=True, timeout=20).stdout
            except Exception:  # noqa: BLE001
                gpu = ""
        self.message(
            f"QSTEM {__version__} - TEM, STEM and CBED image simulation (Christoph Koch et al.)\n\n"
            f"User manual (PDF): {MANUAL_URL}\nSource code: https://github.com/christophys/QSTEM\n\n"
            f"stem3: {exe or 'not found (save the configuration and run stem3 elsewhere)'}\n"
            + (f"OpenCL devices:\n{gpu.strip()}\n" if gpu.strip() else "")
            + f"Working folder: {self.work_dir}", "About QSTEM")


def main(argv=None):
    """Command line: ``qstem-gui [folder]`` starts the GUI as a local web app (Solara)."""
    import argparse
    ap = argparse.ArgumentParser(description="QSTEM graphical user interface (web app)")
    ap.add_argument("folder", nargs="?", default=os.getcwd(), help="working folder")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--host", default="localhost")
    a = ap.parse_args(argv)
    os.environ["QSTEM_WORK"] = os.path.abspath(a.folder)
    page = os.path.join(os.path.dirname(__file__), "solara_page.py")
    cmd = [sys.executable, "-m", "solara", "run", page, "--port", str(a.port), "--host", a.host]
    print("QSTEM:", " ".join(cmd))
    return subprocess.call(cmd)
