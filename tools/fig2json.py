#!/usr/bin/env python3
"""Convert the layout of MATLAB GUIDE .fig files (GUI_Matlab/*.fig) to JSON.

The JSON files (src/qstem/gui/layouts/*.json) define positions, sizes, labels and styles of all controls, so
that the Python GUI looks like the original MATLAB GUI.  Needs scipy (only for this conversion).

    python tools/fig2json.py legacy/GUI_Matlab src/qstem/gui/layouts
"""
import json
import os
import sys

import numpy as np
import scipy.io as sio

KEEP = ("Tag", "Style", "String", "Position", "Units", "Title", "BackgroundColor", "ForegroundColor", "FontSize",
        "FontWeight", "FontName", "FontAngle", "HorizontalAlignment", "Visible", "Enable", "Value", "Min", "Max",
        "Name", "Color", "TooltipString", "Label", "TitlePosition", "BorderType", "SliderStep", "Checked",
        "Separator", "Accelerator")


def conv(v):
    if isinstance(v, np.ndarray):
        if v.dtype.kind in "US":
            return [conv(x) for x in v.tolist()]
        if v.dtype == object:
            return [conv(x) for x in v.ravel().tolist()]
        return [float(x) for x in v.ravel().tolist()] if v.size != 1 else float(v.ravel()[0])
    if isinstance(v, (np.floating, np.integer)):
        return float(v)
    if isinstance(v, (str, bytes)):
        return v if isinstance(v, str) else v.decode("latin-1")
    if isinstance(v, (int, float)):
        return float(v)
    return None


def walk(node):
    out = {"type": str(getattr(node, "type", ""))}
    p = getattr(node, "properties", None)
    if p is not None:
        for f in KEEP:
            if hasattr(p, f):
                c = conv(getattr(p, f))
                if c is not None and c != []:
                    out[f] = c
    ch = getattr(node, "children", [])
    if isinstance(ch, np.ndarray):
        ch = list(ch.ravel())
    elif not isinstance(ch, list):
        ch = [ch]
    kids = [walk(c) for c in ch]
    kids = [k for k in kids if k["type"] in ("uicontrol", "uipanel", "uitools.uibuttongroup", "axes", "uimenu",
                                           "uicontextmenu", "uitable", "uitoolbar", "uipushtool", "uitoggletool")]
    if kids:
        out["children"] = kids[::-1]  # MATLAB stores the children in reverse creation order
    return out


def patch_advanced_settings(tree):
    """QSTEM 3: 'Write TDS trajectory' (CFG file of the displaced atoms of every TDS run) in Advanced Settings."""
    tree["Position"][3] += 2.0
    panel = next(c for c in tree["children"] if c.get("Tag") == "uipanel1")
    panel["Position"][3] += 2.0
    panel["children"] += [
        {"type": "uicontrol", "Tag": "text_TDStrajectory", "Style": "text", "String": "Write TDS trajectory:",
         "Position": [1.6, 14.1, 22.0, 1.153846153846154], "Units": "characters", "HorizontalAlignment": "left",
         "TooltipString": "CFG file of the displaced atoms of every TDS run"},
        {"type": "uicontrol", "Tag": "checkbox_TDStrajectory", "Style": "checkbox",
         "Position": [28.0, 14.2, 3.8, 1.153846153846154], "Units": "characters"}]
    return tree


PATCHES = {"advancedSettings": patch_advanced_settings}


def main(src, dst):
    os.makedirs(dst, exist_ok=True)
    for fn in sorted(os.listdir(src)):
        if not fn.endswith(".fig"):
            continue
        m = sio.loadmat(os.path.join(src, fn), squeeze_me=True, struct_as_record=False)
        root = [v for k, v in m.items() if not k.startswith("__")][0]
        tree = walk(root)
        if fn[:-4] in PATCHES:
            tree = PATCHES[fn[:-4]](tree)
        with open(os.path.join(dst, fn[:-4] + ".json"), "w") as f:
            json.dump(tree, f, indent=1)
        print(fn, "->", fn[:-4] + ".json")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
