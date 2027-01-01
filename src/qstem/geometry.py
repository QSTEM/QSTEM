"""Crystal geometry: tilt angles that bring a zone axis parallel to the beam (rotateZoneAxis.m)."""
from __future__ import annotations

import math

import numpy as np

from .config import rotation_matrix


def _cost(angles_deg, M, zone, ref):
    R = rotation_matrix(*np.radians(angles_deg))
    v = R @ M @ zone
    v = v / np.linalg.norm(v)
    chi2 = float(np.sum((v - ref) ** 2))
    if ref[0] == 0:  # the x axis of the crystal should point to the right (no y component)
        vx = R @ M @ np.array([1.0, 0, 0])
        chi2 += float(vx[1] ** 2)
    return chi2


def rotate_zone_axis(zone, M=None, ref=(0, 0, 1)):
    """Tilt angles (degrees, about x, then y, then z) that rotate the direction ``zone`` (in lattice
    coordinates [u v w], M: cell matrix with the lattice vectors as columns) onto ``ref``.  Returns
    (angles, Mrot)."""
    M = np.eye(3) if M is None else np.asarray(M, float)
    zone = np.asarray(zone, float)
    zone = zone / np.linalg.norm(zone)
    ref = np.asarray(ref, float)
    ref = ref / np.linalg.norm(ref)
    from scipy.optimize import minimize
    best = None
    for start in ([0, 0, 0], [20, 20, 0], [-20, 20, 0], [20, -20, 0], [45, 45, 45], [90, 0, 0], [0, 90, 0],
                  [-45, 35, 0], [135, 0, 0]):
        r = minimize(_cost, start, args=(M, zone, ref), method="Nelder-Mead",
                     options=dict(xatol=1e-7, fatol=1e-12, maxiter=4000))
        if best is None or r.fun < best.fun - 1e-12:
            best = r
    ang = [((a + 180) % 360) - 180 for a in best.x]
    return ang, rotation_matrix(*np.radians(ang))


def zone_after_tilt(M, tilts_deg):
    """The crystal direction [uvw] (normalized, lattice coordinates) that is parallel to the beam after the
    tilt."""
    R = rotation_matrix(*np.radians(tilts_deg))
    d = np.linalg.solve(R @ M, np.array([0, 0, 1.0]))
    return d / np.abs(d).max()


__all__ = ["rotate_zone_axis", "zone_after_tilt", "math"]
