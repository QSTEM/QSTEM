"""Small dialogs: advanced settings (advancedSettings.m), zone axis (inputdlg in qstem.m) and the virtual
goniometer (virtualGoniometer.m)."""
from __future__ import annotations

import math

import numpy as np

from ..geometry import rotate_zone_axis
from ..structure import cell_matrix
from .windows import FigPopup, InputDialog


class AdvancedSettings(FigPopup):
    kind = "advanced"

    def __init__(self, desktop, cfg):
        self.cfg = cfg
        super().__init__(desktop, "advancedSettings", self, title="Advanced Settings")
        f = self.fig
        f.set("edit_SaveLevel", "String", f"{cfg.saveLevel:d}")
        f.set("edit_PrintLevel", "String", f"{cfg.printLevel:d}")
        f.set("edit_AtomRadius", "String", f"{cfg.atomRadius:.1f}")
        f.set("checkbox_SavePotential", "Value", cfg.savePotential)
        f.set("checkbox_SaveTotalPotential", "Value", cfg.saveTotalPotential)
        f.set("edit_propProgInterval", "String", f"{cfg.propProgInterval:d}")
        f.set("edit_potProgInterval", "String", f"{cfg.potProgInterval:d}")
        f.set("checkbox_TDStrajectory", "Value", cfg.writeTdsTrajectory)

    def pushbutton_Ok_Callback(self):
        f, c = self.fig, self.cfg
        c.saveLevel = int(math.floor(f.num("edit_SaveLevel", c.saveLevel)))
        c.printLevel = int(math.floor(f.num("edit_PrintLevel", c.printLevel)))
        c.atomRadius = abs(f.num("edit_AtomRadius", c.atomRadius))
        c.savePotential = bool(f.get("checkbox_SavePotential", "Value"))
        c.saveTotalPotential = bool(f.get("checkbox_SaveTotalPotential", "Value"))
        c.propProgInterval = int(math.floor(f.num("edit_propProgInterval", c.propProgInterval)))
        c.potProgInterval = int(math.floor(f.num("edit_potProgInterval", c.potProgInterval)))
        c.writeTdsTrajectory = bool(f.get("checkbox_TDStrajectory", "Value"))
        self.close()

    def pushbutton_Cancel_Callback(self):
        self.close()


def ZoneDialog(desktop, defaults, on_ok):
    """'Define zone axis' (h, k, l)."""
    def ok(vals):
        try:
            [float(v) for v in vals]
        except ValueError:
            return
        on_ok(vals)
    return InputDialog(desktop, "Define zone axis", ["h:", "k:", "l:"], defaults, ok)


class VirtualGoniometer(FigPopup):
    """Cell parameters -> unit cell matrix, and the tilts that bring a zone axis parallel to the beam."""
    kind = "goniometer"

    def __init__(self, desktop, M=None):
        super().__init__(desktop, "virtualGoniometer", self, title="Virtual Goniometer")
        if M is not None:
            self._show_matrix(M)
            a, b, c = (np.linalg.norm(M[:, i]) for i in range(3))
            f = self.fig
            for t, v in zip(("edit_a", "edit_b", "edit_c"), (a, b, c)):
                if t in f.h:
                    f.set(t, "String", f"{v:.4f}")

    def _show_matrix(self, M):
        f = self.fig
        for i in range(3):
            for j in range(3):
                f.set(f"edit_H{i}{j}", "String", f"{M[j, i]:.4f}")

    def _matrix(self):
        f = self.fig
        M = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                t = f"edit_H{i}{j}"
                if t in f.h:
                    M[j, i] = f.num(t)
        return M

    def pushbutton_Matrix_Callback(self):
        f = self.fig
        vals = [f.num(t, d) for t, d in (("edit_a", 1), ("edit_b", 1), ("edit_c", 1), ("edit_alpha", 90),
                                         ("edit_beta", 90), ("edit_gamma", 90))]
        self._show_matrix(cell_matrix(*vals))

    def pushbutton_FindTilts_Callback(self):
        f = self.fig
        zone = [f.num(t, d) for t, d in (("edit_h", 0), ("edit_k", 0), ("edit_l", 1))]
        ref = [f.num(t, d) for t, d in (("edit_href", 0), ("edit_kref", 0), ("edit_lref", 1))]
        ang, _ = rotate_zone_axis(zone, self._matrix(), ref)
        for t, v in zip(("edit_tiltx", "edit_tilty", "edit_tiltz"), ang):
            f.set(t, "String", f"{v:.3f}")
