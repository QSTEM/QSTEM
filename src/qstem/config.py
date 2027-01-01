"""stem3 configuration files (.qsc): reading and writing.

:class:`QstemConfig` holds the same quantities as the ``handles`` structure of the MATLAB GUI (``qstem.m``), with
the same names and units as in the GUI:

* lengths in angstrom, defocus and astigmatism in nm, C3 (Cs), C5 and Cc in mm, angles in mrad,
* crystal tilts in degrees (``degree`` = True) or radians, beam tilt in degrees,
* high voltage in kV, energy spread ``dE`` in eV, temperature in K.

:func:`write_qsc` writes exactly the file that ``writeFields2File.m`` wrote (plus the new keys ``gpu`` and
``output format``); :func:`read_qsc` reads it like ``pushbutton_LoadConfigFile_Callback``.
"""
from __future__ import annotations

import copy
import math
import os
import re
from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np

MODES = {0: "TEM", 1: "STEM", 2: "CBED"}
MODE_NUMBERS = {v: k for k, v in MODES.items()}


def wavelength(v0_kV: float) -> float:
    """Relativistic electron wavelength in angstrom for a high voltage in kV (wavelength.m)."""
    emass = 510.99906  # electron rest mass in keV
    hc = 12.3984244
    return hc / math.sqrt(v0_kV * (2 * emass + v0_kV))


def rotation_matrix(tx: float, ty: float, tz: float) -> np.ndarray:
    """Mrot = Mz*My*Mx for tilts in radians (readAllFields in qstem.m)."""
    cx, sx, cy, sy, cz, sz = math.cos(tx), math.sin(tx), math.cos(ty), math.sin(ty), math.cos(tz), math.sin(tz)
    mx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    my = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    mz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return mz @ my @ mx


@dataclass
class QstemConfig:
    """All parameters of a QSTEM simulation (the ``handles`` of the MATLAB GUI)."""

    modeNum: int = 1                      # 0: TEM, 1: STEM, 2: CBED
    posFileName: str = ""                 # atomic model (.cfg, .cif, ...)
    configPath: str = ""
    configFile: str = "qstem.qsc"
    printLevel: int = 2
    saveLevel: int = 0
    # model
    NcellX: int = 1
    NcellY: int = 1
    NcellZ: int = 1
    NsubSlabs: int = 1
    BoxMode: bool = False
    BoxX: float = 50.0
    BoxY: float = 50.0
    BoxZ: float = 100.0
    TiltX: float = 0.0                    # crystal tilt (degrees if degree, else rad)
    TiltY: float = 0.0
    TiltZ: float = 0.0
    degree: bool = True
    # slicing
    Nslice: int = 20
    SliceThickness: float = 1.0
    CenterSlices: bool = False
    PeriodicXY: bool = False
    PeriodicZ: bool = False
    PotentialOffsetX: float = 0.0
    PotentialOffsetY: float = 0.0
    PotentialOffsetZ: float = 0.0
    # scan window
    Xstart: float = 10.0
    Xstop: float = 20.0
    Xpixels: int = 10
    Ystart: float = 10.0
    Ystop: float = 20.0
    Ypixels: int = 10
    # probe array
    ProbeNx: int = 400
    ProbeNy: int = 400
    ProbeResolutionX: float = 0.05
    ProbeResolutionY: float = 0.05
    # microscope
    HighVoltage: float = 200.0
    Defocus: float = -60.0                # nm
    AstigMag: float = 0.0                 # nm
    AstigAngle: float = 0.0               # deg
    C3: float = 1.0                       # mm
    C5: float = 0.0                       # mm
    Cc: float = 1.0                       # mm
    dE: float = 0.5                       # eV
    alpha: float = 15.0                   # mrad
    Temperature: float = 300.0
    TDS: bool = False
    TDSruns: int = 30
    writeTdsTrajectory: bool = False   # CFG file of the displaced atoms of every TDS run
    BeamTiltX: float = 0.0                # deg
    BeamTiltY: float = 0.0
    TiltBack: bool = False
    Brightness: float = 5.0               # x 1e8 A/cm2sr
    DwellTime: float = 1.0                # microseconds
    # higher order aberrations a(n,m) in A and phi(n,m) in rad (aberrations.m), 1-based like MATLAB: a[n][m]
    a: np.ndarray = field(default_factory=lambda: np.zeros((7, 7)))
    phi: np.ndarray = field(default_factory=lambda: np.zeros((7, 7)))
    # detectors: rows [inner angle, outer angle, offset x, offset y] in mrad
    Detectors: List[List[float]] = field(default_factory=lambda: [[70.0, 200.0, 0.0, 0.0], [0.0, 40.0, 0.0, 0.0]])
    # output
    SlicesBetweenOutputs: int = 10
    OutputFolder: str = "test"
    outputFormat: str = "nxs"             # "nxs" (NeXus/NXem) or "img"
    gpu: str = "auto"                     # "auto", "yes" or "no"
    # advanced settings
    atomRadius: float = 5.0
    savePotential: bool = False
    saveTotalPotential: bool = False
    propProgInterval: int = 10
    potProgInterval: int = 1000

    # ------------------------------------------------------------------ derived quantities
    @property
    def mode(self) -> str:
        return MODES[self.modeNum]

    @property
    def Wavelength(self) -> float:
        return wavelength(self.HighVoltage)

    @property
    def NsliceTot(self) -> int:
        return self.NsubSlabs * self.Nslice

    @property
    def ProbeWindowX(self) -> float:
        return self.ProbeResolutionX * self.ProbeNx

    @property
    def ProbeWindowY(self) -> float:
        return self.ProbeResolutionY * self.ProbeNy

    @property
    def ProbeMaxAngleX(self) -> float:
        """Largest scattering angle (rad) without aliasing: 2/3 of the Nyquist frequency."""
        return 2 / 6 * self.Wavelength * (self.ProbeNx / self.ProbeWindowX)

    @property
    def ProbeMaxAngleY(self) -> float:
        return 2 / 6 * self.Wavelength * (self.ProbeNy / self.ProbeWindowY)

    def tilts_rad(self):
        f = math.pi / 180 if self.degree else 1.0
        return self.TiltX * f, self.TiltY * f, self.TiltZ * f

    @property
    def Mrot(self) -> np.ndarray:
        return rotation_matrix(*self.tilts_rad())

    def scherzer_defocus(self) -> float:
        """Scherzer defocus in nm (pushbutton_Scherzer_Callback)."""
        return -0.1 * math.copysign(1, self.C3) * math.sqrt(1.5 * abs(self.C3) * 1e7 * self.Wavelength)

    def copy(self) -> "QstemConfig":
        return copy.deepcopy(self)


# ---------------------------------------------------------------------------------------------- writing
def _yn(flag) -> str:
    return "yes" if flag else "no"


def write_qsc(cfg: QstemConfig, file_name: Optional[str] = None) -> str:
    """Write the configuration file for stem3 (writeFields2File.m); returns the text."""
    L = []
    w = L.append
    bar = "%" * 88
    w(bar)
    w("% STEM configuration file generated by qstem")
    w(bar + "\n")
    w(f"mode: {cfg.mode}")
    w(f"print level: {cfg.printLevel}  % indicates how much information in output")
    w(f"save level:  {cfg.saveLevel}  % indicates how much information shall be saved ")
    pos = cfg.posFileName or ""
    target_dir = os.path.dirname(os.path.abspath(file_name)) if file_name else (cfg.configPath or "")
    if pos and os.path.dirname(os.path.abspath(pos)) == os.path.abspath(target_dir or "."):
        w(f"filename: {os.path.basename(pos)} ")
    elif pos and not os.path.isabs(pos):
        w(f"filename: {pos} ")
    else:
        w(f'filename: "{pos}" ')
    w(f"resolutionX:  {cfg.ProbeResolutionX:f} ")
    w(f"resolutionY:  {cfg.ProbeResolutionY:f} ")
    w(f"NCELLX: {int(cfg.NcellX)}")
    w(f"NCELLY: {int(cfg.NcellY)}")
    if cfg.NsubSlabs <= 1:
        w(f"NCELLZ: {int(cfg.NcellZ)}")
    else:
        w(f"NCELLZ: {int(cfg.NcellZ)}/{int(cfg.NsubSlabs)}")
    if cfg.BoxMode:
        w(f"Cube: {cfg.BoxX:.3f} {cfg.BoxY:.3f} {cfg.BoxZ:.3f}")
    w(f"v0: {cfg.HighVoltage:f}  % beam energy")
    if cfg.TDS:
        w("tds: yes % include thermal diffuse scattering")
    else:
        w("tds: no % do NOT include thermal diffuse scattering")
    w(f"temperature: {cfg.Temperature:f}\t% temperature in Kelvin ")
    if cfg.writeTdsTrajectory:
        w("write TDS trajectory: yes % CFG file of the displaced atoms of every TDS run")
    w(f"slice-thickness: {cfg.SliceThickness:f}  % slice thckness in A")
    w(f"slices: {int(cfg.Nslice)}\t\t% number of different slices per slab in z-direction")
    w("center slices: yes      % center slices" if cfg.CenterSlices else "center slices: no       % do not center slices")
    w(f"slices between outputs: {int(cfg.SlicesBetweenOutputs)}  % give intermediate results after every "
      f"{int(cfg.SlicesBetweenOutputs)} slices")
    w(f"xOffset:  {cfg.PotentialOffsetX:f}   %  x-position offset in cartesian coords ")
    w(f"yOffset:  {cfg.PotentialOffsetY:f}   %  y-position offset in cartesian coords ")
    w(f"zOffset:  {cfg.PotentialOffsetZ:f}   %  slize z-position offset in cartesian coords ")
    w("periodicXY: yes\t% periodic in x- and y-direction" if cfg.PeriodicXY
      else "periodicXY: no\t\t% not periodic in x- and y-direction")
    w("periodicZ: yes\t\t% periodic in z-direction" if cfg.PeriodicZ else "periodicZ: no\t\t% not periodic in z-direction")
    if cfg.modeNum in (1, 2):
        w("\n% Scanning window ")
        w(bar + " \n")
        w(f"scan_x_start:  {cfg.Xstart:f}  % X position of top left corner of scan window ")
        w(f"scan_x_stop:   {cfg.Xstop:f}\t% X position of bottom right corner of scan window ")
        w(f"scan_x_pixels: {int(cfg.Xpixels)}\t% number of pixels in X-direction ")
        w(f"scan_y_start:  {cfg.Ystart:f} ")
        w(f"scan_y_stop:   {cfg.Ystop:f} ")
        w(f"scan_y_pixels: {int(cfg.Ypixels)} ")
    if cfg.modeNum == 1:
        w("\n% STEM detectors ")
        w(bar + " ")
        w("% syntax: rInside rOutside name (name will be used to store images under) \n")
        for j, d in enumerate(cfg.Detectors, start=1):
            w(f"detector: {d[0]:f} {d[1]:f} detector{j} {d[2]:f} {d[3]:f}")
    w("\n% Geometrical properties ")
    w(bar + " \n")
    tx, ty, tz = cfg.tilts_rad()
    w(f"Crystal tilt X: {tx:.10g}\t% tilt in rad ")
    w(f"Crystal tilt Y: {ty:.10g}  ")
    w(f"Crystal tilt Z: {tz:.10g}  ")
    w(f"Beam tilt X: {cfg.BeamTiltX:f} deg\t% beam tilt deg ")
    w(f"Beam tilt Y: {cfg.BeamTiltY:f} deg ")
    w(f"Tilt back: {_yn(cfg.TiltBack)} ")
    w({2: "\n% CBED probe parameters ", 1: "\n% STEM probe parameters ", 0: "\n% TEM imaging parameters "}[cfg.modeNum])
    w(bar + " \n")
    w(f"nx: {int(cfg.ProbeNx)}\t\t% array size used for probe ")
    w(f"ny: {int(cfg.ProbeNy)}     % ny = nx, if not specified")
    w(f"Cs: {cfg.C3:f}\t\t% Spherical abberation in mm")
    w(f"C5: {cfg.C5:f}\t\t% C_5 abberation in mm")
    w(f"Cc: {cfg.Cc:f}\t    % Chromatic abberation in mm")
    w(f"dV/V: {1e-3 * cfg.dE / cfg.HighVoltage:f}\t% energy spread in eV (FWHM)")
    w(f"alpha: {cfg.alpha:f}\t % Illumination angle in mrad")
    w(f"defocus: {cfg.Defocus:f}\t")
    w(f"astigmatism: {cfg.AstigMag:f}\t")
    w(f"astigmatism angle: {cfg.AstigAngle:f}\t")
    for ix in range(3, 7):
        for iy in range(1, 7):
            if abs(cfg.a[ix][iy]) > 0:
                w(f"a_{ix}{iy}: {cfg.a[ix][iy]:f}\t")
                w(f"phi_{ix}{iy}: {180 / math.pi * cfg.phi[ix][iy]:f}\t")
    w("\n")
    w("Source Size (diameter): 0  % source size in A")
    w("beam current: 1         % beam current in pA (default: 1)")
    w("dwell time: 1.6021773e-4 % dwell time in msec (default: 1)")
    w("smooth: yes\t\t% smoothen edge of probe in rec. space")
    w("gaussian: no\t\t% Apply gaussian smoothing on CBED probe")
    w("\n% Parameters for potential calculation")
    w(bar + " \n")
    w("potential3D:          yes  % use 3D or 2D potential (3D realistically simulates z-motion of atoms)")
    w(f"atom radius:          {cfg.atomRadius:.1f}\t% radius used for calculation of proj potential V_proj(r)")
    w("plot V(r)*r:          no\t% will create a plot for V_proj(r)*r vs. r  for all slices and 1st atom")
    w("bandlimit f_trans:    no\t% indicate whether to band limit transmission function or not")
    w(f"save potential:       {_yn(cfg.savePotential)}\t% whether we want to save the projected potential in files")
    w(f"save projected potential:       {_yn(cfg.saveTotalPotential)}\t% whether we want to save the total "
      f"projected potential")
    w("one time integration: yes  % calculate V_proj once and then copy (much faster) ")
    w("Display Gamma: 0     % Gamma value for image scaling (0 = logarithmic)")
    w(f'Folder: "{cfg.OutputFolder}"')
    w(f"Runs for averaging: {int(cfg.TDSruns)}  % averaging over {int(cfg.TDSruns)} images for TDS simulation")
    w("Structure Factors: WK")
    w("show Probe: no\t\t% displays a graph of the crosssection of the inc. e-beam")
    w(f"propagation progress interval: {int(cfg.propProgInterval)} % show progress every N_prop_prog beam positions")
    w(f"potential progress interval: {int(cfg.potProgInterval)} % show progress every N_pot_prog atoms")
    w("update Web: no\t\t% put results on web page")
    w("Pendelloesung plot: no  % flag indicates whether to store Pendeloesung plot")
    w("sequence: 1 1")
    w("\n% stem3 version 3: output format and GPU")
    w(bar + " \n")
    w(f"output format: {cfg.outputFormat}  % nxs (NeXus/NXem, default) or img")
    w(f"gpu: {cfg.gpu}  % auto: use a GPU if one is found, yes: GPU required, no: CPU only")
    text = "\n".join(L) + "\n"
    if file_name:
        with open(file_name, "w", encoding="utf-8") as f:
            f.write(text)
    return text


# ---------------------------------------------------------------------------------------------- reading
def parse_qsc(text: str):
    """Parameters of a .qsc file as a list of (name, value) in file order ('%' starts a comment)."""
    out = []
    for line in text.splitlines():
        s = line.split("%", 1)[0].strip() if "%" in line else line.strip()
        if not s or ":" not in s:
            continue
        name, value = s.split(":", 1)
        out.append((name.strip(), value.strip()))
    return out


def _first_word(v) -> str:
    if v is None:
        return ""
    v = v.strip()
    if v.startswith('"'):
        end = v.find('"', 1)
        return v[1:end] if end > 0 else v[1:]
    return v.split()[0] if v.split() else ""


def _num(v, default=0.0):
    try:
        return float(_first_word(v))
    except (TypeError, ValueError, IndexError):
        return default


def read_qsc(file_name: str, cfg: Optional[QstemConfig] = None) -> QstemConfig:
    """Read a stem3 configuration file (pushbutton_LoadConfigFile_Callback in qstem.m)."""
    with open(file_name, encoding="utf-8", errors="replace") as f:
        text = f.read()
    cfg = cfg.copy() if cfg is not None else QstemConfig()
    cfg.configPath = os.path.dirname(os.path.abspath(file_name))
    cfg.configFile = os.path.basename(file_name)
    items = parse_qsc(text)
    p = {}
    detectors = []
    for name, value in items:
        if name == "detector":
            parts = value.split()
            try:
                d = [float(parts[0]), float(parts[1])]
                d += [float(parts[3]), float(parts[4])] if len(parts) >= 5 else [0.0, 0.0]
                detectors.append(d)
            except (ValueError, IndexError):
                pass
        elif name not in p:
            p[name] = value
    mode = _first_word(p.get("mode", "STEM"))
    if mode not in MODE_NUMBERS:
        raise ValueError(f"{file_name} does not seem to be a valid stem3 input file (mode: {mode})")
    cfg.modeNum = MODE_NUMBERS[mode]
    cfg.posFileName = _first_word(p.get("filename", ""))
    if cfg.posFileName and not os.path.isabs(cfg.posFileName):
        cand = os.path.join(cfg.configPath, cfg.posFileName)
        if os.path.exists(cand):
            cfg.posFileName = cand
    cfg.NcellX = int(_num(p.get("NCELLX"), 1))
    cfg.NcellY = int(_num(p.get("NCELLY"), 1))
    nz = _first_word(p.get("NCELLZ", "1"))
    if "/" in nz:
        a, b = nz.split("/", 1)
        cfg.NcellZ, cfg.NsubSlabs = int(float(a)), int(float(b))
    else:
        cfg.NcellZ, cfg.NsubSlabs = int(float(nz or 1)), 1
    cfg.Nslice = int(_num(p.get("slices"), 20))
    cfg.PotentialOffsetX = _num(p.get("xOffset"))
    cfg.PotentialOffsetY = _num(p.get("yOffset"))
    cfg.PotentialOffsetZ = _num(p.get("zOffset"))
    cfg.SliceThickness = _num(p.get("slice-thickness"))
    cfg.CenterSlices = p.get("center slices", "no").startswith("y")
    cfg.PeriodicXY = p.get("periodicXY", "no").startswith("y")
    cfg.PeriodicZ = p.get("periodicZ", "no").startswith("y")
    cfg.TDS = p.get("tds", "no").startswith("y")
    cfg.Temperature = _num(p.get("temperature"), 300)
    cfg.TDSruns = int(_num(p.get("Runs for averaging"), 1))
    cfg.writeTdsTrajectory = p.get("write TDS trajectory", "no").startswith("y")
    cube = p.get("Cube")
    if cube:
        v = [float(x) for x in re.findall(r"[-+0-9.eE]+", cube)[:3]]
        if len(v) == 3:
            cfg.BoxX, cfg.BoxY, cfg.BoxZ = v
            cfg.BoxMode = True
    else:
        cfg.BoxMode = False
    # tilts are stored in rad; the GUI shows degrees
    cfg.degree = True
    cfg.TiltX = 180 / math.pi * _num(p.get("Crystal tilt X"))
    cfg.TiltY = 180 / math.pi * _num(p.get("Crystal tilt Y"))
    cfg.TiltZ = 180 / math.pi * _num(p.get("Crystal tilt Z"))
    cfg.BeamTiltX = _num(p.get("Beam tilt X"))
    cfg.BeamTiltY = _num(p.get("Beam tilt Y"))
    cfg.TiltBack = p.get("Tilt back", "no").startswith("y")
    cfg.AstigMag = _num(p.get("astigmatism"))
    cfg.AstigAngle = _num(p.get("astigmatism angle"))
    cfg.HighVoltage = _num(p.get("v0"), 200)
    cfg.Defocus = _num(p.get("defocus"))
    cfg.alpha = _num(p.get("alpha"), 15)
    cfg.C3 = _num(p.get("Cs"))
    cfg.C5 = _num(p.get("C5"))
    cfg.a = np.zeros((7, 7))
    cfg.phi = np.zeros((7, 7))
    for ix in range(3, 7):
        for iy in range(1, 7):
            v = _num(p.get(f"a_{ix}{iy}"))
            if v > 0:
                cfg.a[ix][iy] = v
                cfg.phi[ix][iy] = math.pi / 180 * _num(p.get(f"phi_{ix}{iy}"))
    cfg.Cc = _num(p.get("Cc"), 1)
    cfg.dE = _num(p.get("dV/V")) * cfg.HighVoltage * 1e3
    cfg.SlicesBetweenOutputs = int(_num(p.get("slices between outputs"), 10))
    cfg.OutputFolder = _first_word(p.get("Folder", "")) or cfg.OutputFolder
    cfg.ProbeNx = int(_num(p.get("nx"), 400))
    cfg.ProbeNy = int(_num(p.get("ny"), 0)) or cfg.ProbeNx
    cfg.ProbeResolutionX = _num(p.get("resolutionX"))
    cfg.ProbeResolutionY = _num(p.get("resolutionY"))
    if cfg.modeNum == 1:
        cfg.Xstart, cfg.Xstop = _num(p.get("scan_x_start")), _num(p.get("scan_x_stop"))
        cfg.Xpixels = int(_num(p.get("scan_x_pixels"), 1))
        cfg.Ystart, cfg.Ystop = _num(p.get("scan_y_start")), _num(p.get("scan_y_stop"))
        cfg.Ypixels = int(_num(p.get("scan_y_pixels"), 1))
        cfg.Detectors = detectors
    elif cfg.modeNum == 2:
        cfg.Xstart = cfg.Xstop = _num(p.get("scan_x_start"))
        cfg.Ystart = cfg.Ystop = _num(p.get("scan_y_start"))
        cfg.Xpixels = cfg.Ypixels = 1
    cfg.saveLevel = int(_num(p.get("save level"), 0))
    cfg.printLevel = int(_num(p.get("print level"), 2))
    cfg.atomRadius = _num(p.get("atom radius"), 5.0)
    cfg.savePotential = _first_word(p.get("save potential", "no")) == "yes"
    cfg.saveTotalPotential = _first_word(p.get("save projected potential", "no")) == "yes"
    cfg.potProgInterval = int(_num(p.get("potential progress interval"), 1000))
    cfg.propProgInterval = int(_num(p.get("propagation progress interval"), 10))
    fmt = _first_word(p.get("output format", "nxs")).lower()
    cfg.outputFormat = "img" if fmt.startswith("img") else "nxs"
    cfg.gpu = _first_word(p.get("gpu", "auto")).lower() or "auto"
    return cfg
