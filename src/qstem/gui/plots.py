"""Plots of the QSTEM GUI with plotly (interactive in the browser: zoom, pan, box selection, pixel values)."""
from __future__ import annotations

from typing import Callable, Optional

import numpy as np
import plotly.graph_objects as go

# MATLAB's classic "jet" colour map, used by the original GUI for the atom types
JET = [[0.0, "#00008f"], [0.125, "#0000ff"], [0.375, "#00ffff"], [0.625, "#ffff00"], [0.875, "#ff0000"],
       [1.0, "#800000"]]


def jet_color(t: float) -> str:
    t = min(max(t, 0.0), 1.0)
    for (a, ca), (b, cb) in zip(JET[:-1], JET[1:]):
        if t <= b:
            f = (t - a) / (b - a) if b > a else 0
            x = [int(ca[i:i + 2], 16) * (1 - f) + int(cb[i:i + 2], 16) * f for i in (1, 3, 5)]
            return "#%02x%02x%02x" % tuple(int(v) for v in x)
    return JET[-1][1]


def _base_layout(w, h):
    return dict(width=w, height=h, margin=dict(l=40, r=8, t=8, b=30), paper_bgcolor="#ffffff",
                plot_bgcolor="#ffffff", showlegend=False, font=dict(family="Tahoma, Arial", size=10),
                xaxis=dict(showgrid=False, zeroline=False, mirror=True, showline=True, linecolor="#000", ticks="inside"),
                yaxis=dict(showgrid=False, zeroline=False, mirror=True, showline=True, linecolor="#000", ticks="inside"))


class ModelPlot:
    """The model axes of the main window: atoms coloured by element, scan window and slices; a rectangle
    dragged in the top view defines the scan window (MATLAB rbbox)."""

    def __init__(self, width: int, height: int, on_select: Optional[Callable] = None):
        self.on_select = on_select
        self.widget = go.FigureWidget(layout=_base_layout(width, height))
        self.widget.layout.dragmode = "select"
        self.widget.layout.modebar = dict(orientation="v")
        self._sel_cb = None

    def clear(self):
        with self.widget.batch_update():
            self.widget.data = []
            self.widget.layout.shapes = []
            self.widget.layout.xaxis.visible = False
            self.widget.layout.yaxis.visible = False

    def clear_selection(self):
        self.widget.layout.selections = []

    def set_marker_size(self, size):
        for tr in self.widget.data:
            if tr.name and tr.name.startswith("Z="):
                tr.marker.size = max(2, size / 3.0)

    def draw(self, Z, x, y, atom_size, shapes, grid=None, y_reverse=False, xrange=None, yrange=None,
             selectable=True):
        Z = np.asarray(Z)
        zs = np.unique(Z)
        zmin, zmax = float(zs.min()), float(zs.max()) if len(zs) else (0.0, 1.0)
        if zmax == zmin:
            zmax = zmin + 1
        from ..structure import ELEMENTS
        traces = []
        for z in zs:
            m = Z == z
            traces.append(go.Scattergl(x=x[m], y=y[m], mode="markers", name=f"Z={int(z)}",
                                       marker=dict(size=max(2, atom_size / 3.0),
                                                   color=jet_color((z - zmin) / (zmax - zmin)), line=dict(width=0)),
                                       hovertemplate=f"{ELEMENTS[int(z)]} (%{{x:.2f}}, %{{y:.2f}})<extra></extra>"))
        if grid is not None:
            traces.append(go.Scattergl(x=grid[0], y=grid[1], mode="markers", name="scan",
                                       marker=dict(symbol="cross-thin", size=8, line=dict(width=1, color="black")),
                                       hoverinfo="skip"))
        shp = [dict(type="rect", x0=s[1], y0=s[2], x1=s[3], y1=s[4], fillcolor=s[5], line=dict(width=0.5,
                    color="rgba(0,0,0,0.4)"), layer="above") for s in shapes]
        with self.widget.batch_update():
            self.widget.data = []
            self.widget.add_traces(traces)
            self.widget.layout.shapes = shp
            self.widget.layout.selections = []
            xa, ya = self.widget.layout.xaxis, self.widget.layout.yaxis
            xa.visible = ya.visible = True
            ya.scaleanchor = "x"
            ya.scaleratio = 1
            ya.autorange = "reversed" if y_reverse else True
            xa.autorange = True
            if xrange is not None:
                xa.range = list(xrange)
                xa.autorange = False
            if yrange is not None and not y_reverse:
                ya.range = list(yrange)
                ya.autorange = False
            self.widget.layout.dragmode = "select" if selectable else "zoom"
        if selectable and self.on_select is not None and self._sel_cb is None:
            self._sel_cb = True
            for tr in self.widget.data:
                tr.on_selection(self._selected)
        elif selectable and self.on_select is not None:
            for tr in self.widget.data:
                tr.on_selection(self._selected)

    def _selected(self, trace, points, selector):
        try:
            xr, yr = selector.xrange, selector.yrange
        except AttributeError:
            return
        if xr is None or yr is None:
            return
        self.on_select(xr[0], xr[1], yr[0], yr[1])


class ImagePlot:
    """An image (heatmap with pixel values on hover), as MATLAB imagesc with colorbar."""

    def __init__(self, width: int, height: int, colorbar: bool = True):
        self.widget = go.FigureWidget(layout=_base_layout(width, height))
        self.colorbar = colorbar
        self.widget.layout.margin = dict(l=45, r=10 if not colorbar else 60, t=22, b=35)

    def show(self, img, x=None, y=None, title="", cmap="gray", zmin=None, zmax=None, xlabel="", ylabel="",
             reverse_y=True, hover_fmt=".4g"):
        img = np.asarray(img, float)
        ny, nx = img.shape
        x = np.arange(nx) if x is None else x
        y = np.arange(ny) if y is None else y
        z = img
        if np.isnan(img).any():          # NaN (outside an aperture) does not survive the binary transfer: use gaps
            z = np.where(np.isnan(img), None, img).tolist()
        hm = go.Heatmap(z=z, x=x, y=y, colorscale="Greys_r" if cmap == "gray" else cmap, zmin=zmin, zmax=zmax,
                        showscale=self.colorbar,
                        hovertemplate=f"x=%{{x:.3g}} y=%{{y:.3g}}<br>value=%{{z:{hover_fmt}}}<extra></extra>")
        with self.widget.batch_update():
            self.widget.data = []
            self.widget.add_trace(hm)
            self.widget.layout.title = dict(text=title, font=dict(size=11), x=0.5, y=0.98)
            self.widget.layout.xaxis.title = xlabel
            self.widget.layout.yaxis.title = ylabel
            self.widget.layout.yaxis.autorange = "reversed" if reverse_y else True
            self.widget.layout.yaxis.scaleanchor = "x"
            self.widget.layout.xaxis.constrain = "domain"
            self.widget.layout.yaxis.constrain = "domain"

    def surface(self, img, title=""):
        with self.widget.batch_update():
            self.widget.data = []
            self.widget.add_trace(go.Surface(z=np.asarray(img, float), colorscale="Viridis", showscale=False))
            self.widget.layout.title = dict(text=title, font=dict(size=11))

    def line(self, xs, ys, names=None, title="", xlabel="", ylabel=""):
        with self.widget.batch_update():
            self.widget.data = []
            for i, (x, y) in enumerate(zip(xs, ys)):
                self.widget.add_trace(go.Scatter(x=x, y=y, mode="lines", name=(names or [None] * len(xs))[i]))
            self.widget.layout.title = dict(text=title, font=dict(size=11), x=0.5)
            self.widget.layout.xaxis.title = xlabel
            self.widget.layout.yaxis.title = ylabel
            self.widget.layout.yaxis.autorange = True
            self.widget.layout.yaxis.scaleanchor = None
            self.widget.layout.showlegend = bool(names)

    def clear(self):
        self.widget.data = []
