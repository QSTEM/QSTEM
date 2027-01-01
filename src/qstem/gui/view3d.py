"""3D view of the model (drawXtal.m / the '3D' button of the main window), with plotly."""
from __future__ import annotations

import numpy as np
import plotly.graph_objects as go

from ..structure import ELEMENTS
from .plots import jet_color
from .windows import PopupWindow


class View3D(PopupWindow):
    kind = "view3d"

    def __init__(self, desktop, coords, M, offset=None, title="3D model"):
        Z = coords[:, 0].astype(int)
        xyz = coords[:, 1:4]
        if len(Z) > 200_000:  # keep the browser responsive
            sel = np.random.default_rng(0).choice(len(Z), 200_000, replace=False)
            Z, xyz = Z[sel], xyz[sel]
        zs = np.unique(Z)
        zmin, zmax = zs.min(), max(zs.max(), zs.min() + 1)
        traces = []
        for z in zs:
            m = Z == z
            traces.append(go.Scatter3d(x=xyz[m, 0], y=xyz[m, 1], z=xyz[m, 2], mode="markers", name=ELEMENTS[z],
                                       marker=dict(size=3 + 4 * (z - zmin) / (zmax - zmin),
                                                   color=jet_color((z - zmin) / (zmax - zmin)), opacity=0.9,
                                                   line=dict(width=0))))
        # outline of the (super) cell
        lo, hi = xyz.min(0), xyz.max(0)
        corners = np.array([[lo[0], lo[1], lo[2]], [hi[0], lo[1], lo[2]], [hi[0], hi[1], lo[2]], [lo[0], hi[1], lo[2]],
                            [lo[0], lo[1], lo[2]], [lo[0], lo[1], hi[2]], [hi[0], lo[1], hi[2]], [hi[0], hi[1], hi[2]],
                            [lo[0], hi[1], hi[2]], [lo[0], lo[1], hi[2]]])
        traces.append(go.Scatter3d(x=corners[:, 0], y=corners[:, 1], z=corners[:, 2], mode="lines",
                                   line=dict(color="gray", width=2), name="box", showlegend=False))
        fig = go.FigureWidget(traces)
        fig.layout.update(width=720, height=620, margin=dict(l=0, r=0, t=10, b=0),
                          scene=dict(aspectmode="data", xaxis_title="x (A)", yaxis_title="y (A)",
                                     zaxis_title="z (A, beam direction)", zaxis=dict(autorange="reversed")),
                          legend=dict(itemsizing="constant"))
        super().__init__(desktop, title or "3D model", fig, 722)
