"""Windows built from the layouts of the original MATLAB GUI.

The layouts of the MATLAB GUIDE files (``GUI_Matlab/*.fig``) were converted to JSON (``layouts/*.json``, see
``tools/fig2json.py``).  :class:`FigWindow` places ipywidgets at exactly these positions (MATLAB "characters"
units, converted to pixels) and offers MATLAB-like ``get``/``set`` access by tag, so that the behaviour of the
MATLAB callbacks can be ported line by line::

    win = FigWindow("qstem", controller)
    win.set("edit_HighVoltage", "String", "300")
    win.get("checkbox_TDS", "Value")
    win.set("pushbutton_ImageSim", "Visible", "off")

Callbacks: a method ``<Tag>_Callback(self)`` of the controller is called when the control is used (button
press, edit box changed on Enter or when it loses the focus, check box or radio button clicked, list
selection).  Axes are empty boxes; the controller puts plot widgets into them (``win.axes(tag)``).
"""
from __future__ import annotations

import html
import itertools
import json
import os
from typing import Dict, Optional

import ipywidgets as W

LAYOUTS = os.path.join(os.path.dirname(__file__), "layouts")
CW, CH = 6.0, 14.0          # pixels per MATLAB character unit (x, y)
_ids = itertools.count(1)

BASE_CSS = """
.qfig { position: relative; box-sizing: border-box; font-family: Tahoma, "Segoe UI", Verdana, Arial, sans-serif;
        font-size: 11.5px; color: #000; overflow: hidden; }
.qfig * { box-sizing: border-box; }
.qfig .qc { position: absolute !important; margin: 0 !important; padding: 0 !important; min-width: 0 !important;
            min-height: 0 !important; }
.qfig .qpanel { border: 1px solid #c8c8c8; box-shadow: inset 1px 1px 0 #fff, 1px 1px 0 #fff; overflow: visible; }
.qfig .qpanel-title { position: absolute !important; top: -8px; left: 6px; padding: 0 3px !important;
                      background: inherit; white-space: nowrap; line-height: 14px; font-size: 11.5px; }
.qfig .qtext, .qfig .qtext .widget-html-content { line-height: 1.15; white-space: nowrap; overflow: visible;
                      font-size: 11.5px; }
.qfig button.qbtn { margin: 0 !important;
           padding: 0 2px !important; font-family: inherit; font-size: 11.5px; color: #000;
           background: linear-gradient(#f6f6f6, #dddddd); border: 1px solid #707070; border-radius: 3px;
           box-shadow: none; line-height: 1; white-space: nowrap; overflow: hidden; }
.qfig button.qbtn:hover { background: linear-gradient(#eaf6fd, #bee6fd); border-color: #3c7fb1; }
.qfig button.qbtn:active { background: linear-gradient(#c4e5f6, #98d1ef); }
.qfig button.qbtn:disabled { color: #8d8d8d; background: #f4f4f4; border-color: #adb2b5; }
.qfig .qbtn-bold button, .qfig button.qbtn-bold { font-weight: bold; }
.qfig .qedit input, .qfig .qedit textarea { width: 100% !important; height: 100% !important; padding: 0 3px !important;
           margin: 0 !important; border: 1px solid #abadb3; border-radius: 0; background: #fff; color: #000;
           font-family: inherit; font-size: 11.5px; box-shadow: none; text-align: center; }
.qfig .qedit.qleft input, .qfig .qedit.qleft textarea { text-align: left; }
.qfig .qedit input:disabled { background: #f0f0f0; color: #6d6d6d; }
.qfig .qedit .widget-label { display: none; }
.qfig .qcheck, .qfig .qradio { overflow: visible; }
.qfig .qcheck .widget-checkbox, .qfig .qradio .widget-checkbox { width: auto !important; height: 100%; }
.qfig .qcheck label, .qfig .qradio label { font-size: 11.5px; line-height: 1; white-space: nowrap; color: #000;
           display: flex; align-items: center; gap: 3px; margin: 0; }
.qfig .qcheck input[type=checkbox] { width: 13px; height: 13px; margin: 0 3px 0 0; }
.qfig .qradio input[type=checkbox] { appearance: none; -webkit-appearance: none; width: 13px; height: 13px;
           margin: 0 3px 0 0; border: 1px solid #707070; border-radius: 50%; background: #fff;
           display: inline-block; vertical-align: middle; cursor: pointer; }
.qfig .qradio input[type=checkbox]:checked { background: radial-gradient(circle, #1a1a1a 0 3px, #fff 3.5px); }
.qfig .qlist select { width: 100% !important; height: 100% !important; border: 1px solid #828790; font-family: inherit;
           font-size: 11.5px; background: #fff; }
.qfig .qpopup select { width: 100% !important; height: 100% !important; font-family: inherit; font-size: 11.5px;
           border: 1px solid #707070; }
.qfig .qaxes { background: #fff; overflow: hidden; }
.qfig .qslider .widget-slider { width: 100% !important; }
.qwin { position: fixed; z-index: 1000; background: #f0f0f0; border: 1px solid #6a6a6a;
        box-shadow: 4px 6px 18px rgba(0, 0, 0, 0.35); }
.qwin-inline { position: relative; display: inline-block; background: #f0f0f0; border: 1px solid #6a6a6a;
        box-shadow: 2px 3px 8px rgba(0, 0, 0, 0.25); margin: 4px; vertical-align: top; }
.qtitlebar { height: 24px; background: linear-gradient(#ffffff, #dfe9f5); border-bottom: 1px solid #a0a0a0;
        display: flex; align-items: center; font-family: "Segoe UI", Tahoma, Arial, sans-serif; font-size: 12px;
        padding-left: 6px; }
.qtitlebar .qtitle { flex: 1; white-space: nowrap; overflow: hidden; }
.qtitlebar button { height: 22px !important; width: 38px !important; margin: 0 !important; border: none !important;
        background: transparent !important; font-size: 13px !important; color: #000; box-shadow: none !important; }
.qtitlebar button:hover { background: #e81123 !important; color: #fff !important; }
"""


def load_layout(name: str) -> dict:
    with open(os.path.join(LAYOUTS, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def _rgb(c, default="#f0f0f0"):
    if not isinstance(c, list) or len(c) != 3:
        return default
    return "#%02x%02x%02x" % tuple(int(round(255 * float(v))) for v in c)


def _string(s):
    if isinstance(s, list):
        return [str(x) for x in s]
    if s is None:
        return ""
    if isinstance(s, float):
        return f"{s:g}"
    return str(s)


def fmt(v) -> str:
    """Number as MATLAB's num2str/set(...,'String',x) shows it (up to 5 significant digits, or integers)."""
    if isinstance(v, str):
        return v
    try:
        f = float(v)
    except (TypeError, ValueError):
        return str(v)
    if f == int(f) and abs(f) < 1e15:
        return str(int(f))
    return f"{f:.5g}" if abs(f) >= 1e-4 or f == 0 else f"{f:.4g}"


class Control:
    """One uicontrol (MATLAB properties String, Value, Visible, Enable, Title)."""

    def __init__(self, win: "FigWindow", spec: dict, widget, outer, parent_tag: Optional[str]):
        self.win = win
        self.spec = spec
        self.widget = widget          # the interactive widget
        self.outer = outer            # the positioned box
        self.style = spec.get("Style", "pushbutton" if spec["type"] == "uicontrol" else spec["type"])
        self.tag = spec.get("Tag", "")
        self.parent_tag = parent_tag
        self._visible = spec.get("Visible", "on") != "off"
        self._enable = spec.get("Enable", "on")
        self.user = None
        if not self._visible:
            self._apply_visible()

    # --------------------------------------------------------------- MATLAB properties
    def get(self, prop: str):
        p = prop.lower()
        w = self.widget
        if p == "string":
            if self.style in ("edit",):
                return w.value
            if self.style == "text":
                return self._text
            if self.style in ("listbox", "popupmenu"):
                return list(self._options)
            if self.style in ("pushbutton", "togglebutton"):
                return w.description
            if self.style in ("checkbox", "radiobutton"):
                return w.description
            if self.style in ("uipanel", "uitools.uibuttongroup"):
                return self.get("title")
            return ""
        if p == "value":
            if self.style in ("checkbox", "radiobutton", "togglebutton"):
                return 1 if w.value else 0
            if self.style == "popupmenu":
                return self._options.index(w.value) + 1 if w.value in self._options else 1
            if self.style == "listbox":
                if isinstance(w, W.SelectMultiple):
                    return [self._options.index(v) + 1 for v in w.value]
                return (w.index + 1) if w.index is not None else 1
            if self.style == "slider":
                return w.value
            return 0
        if p == "visible":
            return "on" if self._visible else "off"
        if p == "enable":
            return self._enable
        if p == "title":
            return getattr(self, "_title_text", "")
        raise KeyError(prop)

    def set(self, prop: str, value):
        p = prop.lower()
        w = self.widget
        if p == "string":
            if self.style == "edit":
                with self.win.silent():
                    w.value = fmt(value) if not isinstance(value, str) else value
            elif self.style == "text":
                self._set_text(value)
            elif self.style in ("listbox", "popupmenu"):
                opts = [str(x) for x in (value if isinstance(value, (list, tuple)) else [value])]
                self._options = opts
                with self.win.silent():
                    w.options = [(o, i) for i, o in enumerate(opts)]
                    if opts and self.style == "popupmenu":
                        w.value = 0
            elif self.style in ("pushbutton", "togglebutton", "checkbox", "radiobutton"):
                w.description = str(value)
            elif self.style in ("uipanel", "uitools.uibuttongroup"):
                self.set("title", value)
        elif p == "value":
            with self.win.silent():
                if self.style in ("checkbox", "radiobutton", "togglebutton"):
                    w.value = bool(int(value)) if not isinstance(value, bool) else value
                    if self.style == "radiobutton" and w.value:
                        self.win._radio_exclusive(self)
                elif self.style == "popupmenu":
                    if self._options:
                        w.value = max(0, min(int(value) - 1, len(self._options) - 1))
                elif self.style == "listbox":
                    if isinstance(w, W.SelectMultiple):
                        vals = value if isinstance(value, (list, tuple)) else [value]
                        w.value = tuple(int(v) - 1 for v in vals if 1 <= int(v) <= len(self._options))
                    elif self._options:
                        v = value[0] if isinstance(value, (list, tuple)) and value else value
                        w.value = max(0, min(int(v or 1) - 1, len(self._options) - 1))
                elif self.style == "slider":
                    w.value = float(value)
        elif p == "visible":
            self._visible = str(value).lower() in ("on", "1", "true")
            self._apply_visible()
        elif p == "enable":
            self._enable = str(value).lower()
            dis = self._enable in ("off", "inactive")
            if hasattr(w, "disabled"):
                w.disabled = dis
        elif p == "title":
            self._title_text = str(value)
            if getattr(self, "_title_widget", None) is not None:
                self._title_widget.value = html.escape(str(value))
                self._title_widget.layout.display = "" if str(value) else "none"
        elif p in ("backgroundcolor",):
            pass
        else:
            raise KeyError(prop)

    def _apply_visible(self):
        self.outer.layout.visibility = "visible" if self._visible else "hidden"

    def _set_text(self, value):
        if isinstance(value, (list, tuple)):
            value = "\n".join(str(v) for v in value)
        elif not isinstance(value, str):
            value = fmt(value)
        self._text = value
        self.widget.value = html.escape(value).replace("\n", "<br>")

    @property
    def options(self):
        return list(self._options)


class FigWindow:
    """A MATLAB figure rebuilt from its layout, as ipywidgets."""

    def __init__(self, layout: str, controller=None, title: Optional[str] = None, scale=(CW, CH)):
        self.name = layout
        self.spec = load_layout(layout)
        self.controller = controller
        self.cw, self.ch = scale
        self.uid = f"qf{next(_ids)}"
        self.h: Dict[str, Control] = {}
        self._mute = 0
        self._groups: Dict[str, list] = {}
        self._css = []
        fig = self.spec
        self.width = int(round(fig["Position"][2] * self.cw))
        self.height = int(round(fig["Position"][3] * self.ch))
        self.bg = _rgb(fig.get("Color"), "#f0f0f0")
        self.title = title or fig.get("Name", layout)
        kids = []
        for c in fig.get("children", []):
            kids += self._build(c, fig["Position"][2], fig["Position"][3], None)
        self.body = W.Box(kids, layout=W.Layout(width=f"{self.width}px", height=f"{self.height}px",
                                                overflow="hidden"))
        self.body.add_class("qfig")
        self.body.add_class(self.uid)
        css = "." + self.uid + "{background:" + self.bg + ";}\n" + "\n".join(self._css)
        self.style = W.HTML(f"<style>{BASE_CSS}\n{css}</style>", layout=W.Layout(display="none"))
        self.box = W.VBox([self.style, self.body])
        if controller is not None:
            self.connect(controller)

    # --------------------------------------------------------------- building
    def _px(self, pos, parent_h):
        left, bottom, w, h = pos
        return (int(round(left * self.cw)), int(round((parent_h - bottom - h) * self.ch)),
                max(int(round(w * self.cw)), 1), max(int(round(h * self.ch)), 1))

    def _place(self, widget, pos, parent_h, extra_classes=(), z=None, tag=""):
        x, y, w, h = self._px(pos, parent_h)
        cls = f"{self.uid}-c{next(_ids)}"
        rule = f".{self.uid} .{cls} {{ left:{x}px; top:{y}px; width:{w}px; height:{h}px;"
        if z is not None:
            rule += f" z-index:{z};"
        rule += " }"
        self._css.append(rule)
        widget.add_class("qc")
        widget.add_class(cls)
        for c in extra_classes:
            widget.add_class(c)
        if tag:
            widget.add_class(f"qt-{tag}")           # the MATLAB tag (tests, documentation)
        return widget

    def _build(self, spec, parent_w, parent_h, parent_tag, title_h=0.0):
        t = spec["type"]
        style = spec.get("Style", "pushbutton" if t == "uicontrol" else t)
        tag = spec.get("Tag", "")
        pos = list(spec.get("Position", [0, 0, 1, 1]))
        units = spec.get("Units") or ("characters" if t == "uicontrol" else "normalized")
        if units == "normalized":  # relative to the parent: convert to characters
            inner = parent_h - title_h  # fractions of the inner area of a panel (below its title)
            pos = [pos[0] * parent_w, pos[1] * inner, pos[2] * parent_w, pos[3] * inner]
        elif units == "pixels":
            pos = [pos[0] / 5.0, pos[1] / 13.0, pos[2] / 5.0, pos[3] / 13.0]
        elif units != "characters":
            return []
        spec = dict(spec, Position=pos, Units="characters")
        align = spec.get("HorizontalAlignment", "center")
        if t in ("uipanel", "uitools.uibuttongroup"):
            title = _string(spec.get("Title", ""))
            title = title if isinstance(title, str) else " ".join(title)
            kids = []
            for c in spec.get("children", []):
                kids += self._build(c, pos[2], pos[3], tag, 1.0 if title else 0.0)
            tw = W.HTML(html.escape(title))
            tw.add_class("qpanel-title")
            if not title:
                tw.layout.display = "none"
            box = W.Box([tw] + kids, layout=W.Layout(overflow="visible"))
            self._place(box, pos, parent_h, ("qpanel",), tag=tag)
            ctl = Control(self, spec, box, box, parent_tag)
            ctl._title_widget = tw
            ctl._title_text = title
            if tag:
                self.h[tag] = ctl
            return [box]
        if t == "axes":
            box = W.Box(layout=W.Layout(overflow="hidden"))
            self._place(box, pos, parent_h, ("qaxes",), tag=tag)
            ctl = Control(self, spec, box, box, parent_tag)
            if tag:
                self.h[tag] = ctl
            return [box]
        if t != "uicontrol":
            return []
        s = _string(spec.get("String", ""))
        classes = []
        if style == "pushbutton" or style == "togglebutton":
            label = s if isinstance(s, str) else " ".join(s)
            wdg = (W.ToggleButton if style == "togglebutton" else W.Button)(description=label)
            wdg.add_class("qbtn")
            if spec.get("FontWeight") == "bold":
                wdg.add_class("qbtn-bold")
            outer = wdg
        elif style == "edit":
            multi = float(spec.get("Max", 1)) - float(spec.get("Min", 0)) > 1
            txt = s if isinstance(s, str) else "\n".join(s)
            wdg = (W.Textarea if multi else W.Text)(value=txt, continuous_update=False,
                                                    layout=W.Layout(width="100%", height="100%"))
            outer = W.Box([wdg])
            classes = ["qedit"] + (["qleft"] if align == "left" or multi else [])
        elif style == "text":
            wdg = W.HTML()
            outer = wdg
            color = _rgb(spec.get("ForegroundColor"), "#000000")
            ta = {"left": "left", "right": "right"}.get(align, "center")
            cls = f"{self.uid}-t{next(_ids)}"
            self._css.append(f".{self.uid} .{cls}, .{self.uid} .{cls} .widget-html-content {{ text-align:{ta};"
                             f" color:{color}; }}")
            classes = ["qtext", cls]
        elif style == "checkbox":
            wdg = W.Checkbox(value=bool(spec.get("Value", 0)), description=s if isinstance(s, str) else " ".join(s),
                             indent=False)
            outer = wdg
            classes = ["qcheck"]
        elif style == "radiobutton":
            wdg = W.Checkbox(value=bool(spec.get("Value", 0)), description=s if isinstance(s, str) else " ".join(s),
                             indent=False)
            outer = wdg
            classes = ["qradio"]
            self._groups.setdefault(parent_tag or "", []).append(tag)
        elif style in ("listbox", "popupmenu"):
            opts = s if isinstance(s, list) else ([s] if s else [])
            multi = float(spec.get("Max", 1)) - float(spec.get("Min", 0)) > 1
            if style == "popupmenu":
                wdg = W.Dropdown(options=[(o, i) for i, o in enumerate(opts)], value=0 if opts else None)
                classes = ["qpopup"]
            elif multi:
                wdg = W.SelectMultiple(options=[(o, i) for i, o in enumerate(opts)], rows=4)
                classes = ["qlist"]
            else:
                wdg = W.Select(options=[(o, i) for i, o in enumerate(opts)], rows=4)
                classes = ["qlist"]
            wdg.layout = W.Layout(width="100%", height="100%")
            outer = W.Box([wdg])
        elif style == "slider":
            wdg = W.FloatSlider(min=float(spec.get("Min", 0)), max=float(spec.get("Max", 1)),
                                value=float(spec.get("Value", 0)), readout=False, continuous_update=False,
                                layout=W.Layout(width="100%"))
            outer = W.Box([wdg])
            classes = ["qslider"]
        elif style == "frame":
            wdg = W.Box()
            outer = wdg
            classes = ["qpanel"]
        else:
            return []
        self._place(outer, pos, parent_h, classes, tag=tag)
        ctl = Control(self, spec, wdg, outer, parent_tag)
        if style in ("listbox", "popupmenu"):
            ctl._options = opts
        if style == "text":
            ctl._text = ""
            ctl._set_text(s)
        if spec.get("Enable", "on") != "on" and hasattr(wdg, "disabled"):
            wdg.disabled = True
        if tag:
            self.h[tag] = ctl
        return [outer]

    # --------------------------------------------------------------- callbacks
    class _Silent:
        def __init__(self, win):
            self.win = win

        def __enter__(self):
            self.win._mute += 1

        def __exit__(self, *a):
            self.win._mute -= 1

    def silent(self):
        """Context in which changes of control values do not trigger callbacks (MATLAB set(...))."""
        return FigWindow._Silent(self)

    def connect(self, controller):
        self.controller = controller
        for tag, ctl in self.h.items():
            fn = getattr(controller, f"{tag}_Callback", None)
            style = ctl.style
            w = ctl.widget
            if style == "radiobutton":
                w.observe(lambda ch, c=ctl: self._radio_changed(c, ch), names="value")
                continue
            if fn is None:
                continue
            if style in ("pushbutton",):
                w.on_click(lambda b, f=fn: self._call(f))
            elif style in ("edit", "checkbox", "togglebutton", "slider", "listbox", "popupmenu"):
                w.observe(lambda ch, f=fn: self._call(f), names="value")

    def _call(self, fn):
        if self._mute:
            return
        try:
            fn()
        except Exception as e:  # noqa: BLE001 - show errors like MATLAB's command window
            import traceback
            traceback.print_exc()
            if hasattr(self.controller, "error"):
                self.controller.error(f"{type(e).__name__}: {e}")

    def _radio_exclusive(self, ctl):
        for t in self._groups.get(ctl.parent_tag or "", []):
            if t != ctl.tag and t in self.h:
                with self.silent():
                    self.h[t].widget.value = False

    def _radio_changed(self, ctl, change):
        if self._mute:
            return
        if not change["new"]:
            # a radio button cannot be switched off by clicking it
            with self.silent():
                ctl.widget.value = True
            return
        self._radio_exclusive(ctl)
        fn = getattr(self.controller, f"{ctl.tag}_Callback", None)
        if fn is not None:
            self._call(fn)
        grp = getattr(self.controller, f"{ctl.parent_tag}_SelectionChangeFcn", None)
        if grp is not None:
            self._call(grp)

    # --------------------------------------------------------------- MATLAB-like access
    def get(self, tag: str, prop: str):
        return self.h[tag].get(prop)

    def set(self, tag: str, prop: str, value):
        self.h[tag].set(prop, value)

    def num(self, tag: str, default: float = 0.0) -> float:
        """str2num(get(h.tag,'String'))"""
        try:
            return float(str(self.h[tag].get("String")).strip().split()[0])
        except (ValueError, IndexError):
            return default

    def axes(self, tag: str) -> W.Box:
        return self.h[tag].widget

    def axes_size(self, tag: str):
        x, y, w, h = self._px(self.h[tag].spec["Position"], 0)
        return w, h

    def selected_radio(self, group_tag: str) -> Optional[str]:
        for t in self._groups.get(group_tag, []):
            if self.h[t].widget.value:
                return t
        return None
