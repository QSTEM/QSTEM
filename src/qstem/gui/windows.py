"""Window management for the QSTEM GUI: pop-up windows (like MATLAB figures), file dialogs, message boxes,
the stem3 log window and the file manager (upload / download)."""
from __future__ import annotations

import base64
import html
import io
import itertools
import os
import shutil
import threading
import zipfile
from typing import Callable, List, Optional, Sequence, Tuple

import ipywidgets as W

from .figwin import BASE_CSS, FigWindow

_n = itertools.count(1)

DESKTOP_CSS = """
.qdesktop { position: relative; font-family: Tahoma, "Segoe UI", Arial, sans-serif; }
.qwin { max-height: 96vh; max-width: 99vw; overflow: auto; }
.qwin .qwin-body { overflow: auto; }
.qdlg { font-family: Tahoma, "Segoe UI", Arial, sans-serif; font-size: 12px; padding: 8px; background: #f0f0f0; }
.qdlg .widget-label { font-size: 12px; }
.qdlg button { font-family: inherit; font-size: 12px; background: linear-gradient(#f6f6f6, #dddddd);
               border: 1px solid #707070; border-radius: 3px; }
.qdlg button.mod-primary { background: linear-gradient(#3b8ad6, #1f64a8); color: #fff; border-color: #1a5590; }
.qdlg button.mod-info { background: linear-gradient(#3fb2c2, #23879a); color: #fff; border-color: #1d7283; }
.qdlg button.mod-success { background: linear-gradient(#45ad63, #2b8446); color: #fff; border-color: #246f3a; }
.qdlg button.mod-danger { background: linear-gradient(#e0564f, #b8322c); color: #fff; border-color: #9c2a25; }
.qdlg button:disabled { opacity: 0.5; }
.qrun .widget-html, .qrun .widget-html-content { height: auto !important; line-height: 1.35 !important; }
.qrun .widget-html-content { white-space: normal; }
.qdlg select, .qdlg input, .qdlg textarea { font-family: inherit; font-size: 12px; }
.qlog textarea { font-family: Consolas, "Courier New", monospace !important; font-size: 11px !important;
                 background: #fff; }
"""


class Desktop:
    """Holds the main window and the pop-up windows."""

    def __init__(self):
        self.css = W.HTML(f"<style>{BASE_CSS}{DESKTOP_CSS}</style>", layout=W.Layout(display="none"))
        self.main = W.Box()
        self.float = W.Box(layout=W.Layout(width="0px", height="0px", overflow="visible"))
        self.widget = W.VBox([self.css, self.main, self.float])
        self.widget.add_class("qdesktop")
        self.windows: List["PopupWindow"] = []
        self.title = ""

    def set_main(self, widget, title=""):
        self.title = title
        bar = _titlebar(title, None)
        box = W.VBox([bar, widget])
        box.add_class("qwin-inline")
        self.main.children = [box]

    def add(self, win: "PopupWindow"):
        self.windows.append(win)
        self.float.children = tuple(self.float.children) + (win.widget,)

    def remove(self, win: "PopupWindow"):
        if win in self.windows:
            self.windows.remove(win)
        self.float.children = tuple(c for c in self.float.children if c is not win.widget)

    def windows_of_type(self, kind: str):
        return [w for w in self.windows if getattr(w, "kind", "") == kind]

    def raise_(self, win):
        self.float.children = tuple(c for c in self.float.children if c is not win.widget) + (win.widget,)


def _titlebar(title: str, on_close: Optional[Callable]):
    lab = W.HTML(f"<span class='qtitle'>{html.escape(title)}</span>", layout=W.Layout(flex="1"))
    items = [lab]
    if on_close is not None:
        b = W.Button(description="✕", tooltip="close")
        b.on_click(lambda _: on_close())
        items.append(b)
    bar = W.HBox(items)
    bar.add_class("qtitlebar")
    return bar


class PopupWindow:
    """A pop-up window with title bar and close button (a MATLAB figure)."""
    kind = "window"

    def __init__(self, desktop: Desktop, title: str, body, width: Optional[int] = None, modal: bool = False,
                 on_close: Optional[Callable] = None):
        self.desktop = desktop
        self._on_close = on_close
        k = len(desktop.windows)
        cls = f"qpos{next(_n)}"
        left, top = 60 + 28 * (k % 8), 50 + 26 * (k % 8)
        wpx = (width or 0) + 4
        # cascade the windows, but keep wide windows inside the browser window
        lx = f"max(0px, min({left}px, calc(100vw - {wpx}px)))" if width else f"{left}px"
        self.style = W.HTML(f"<style>.{cls}{{left:{lx}; top:{top}px;}}</style>", layout=W.Layout(display="none"))
        self.title_bar = _titlebar(title, self.close)
        self.body = body
        items = [self.style, self.title_bar, body]
        self.widget = W.VBox(items, layout=W.Layout(width=f"{width + 2}px" if width else "auto"))
        self.widget.add_class("qwin")
        self.widget.add_class(cls)
        desktop.add(self)

    def close(self):
        self.desktop.remove(self)
        if self._on_close:
            self._on_close()


class FigPopup(PopupWindow):
    """Pop-up window with a MATLAB figure layout."""

    def __init__(self, desktop: Desktop, layout: str, controller, title: Optional[str] = None):
        self.fig = FigWindow(layout, controller, title=title)
        super().__init__(desktop, self.fig.title, self.fig.box, self.fig.width)


def _linkify(escaped: str) -> str:
    """web addresses in an html-escaped text as links (opened in a new browser tab)."""
    import re
    return re.sub(r"(https?://[^\s<>\"']+[^\s<>\"'.,;:)])",
                  r'<a href="\1" target="_blank" rel="noopener noreferrer" style="color:#0b63c5">\1</a>', escaped)


class MessageBox(PopupWindow):
    kind = "message"

    def __init__(self, desktop, title, text, buttons: Sequence[str] = ("OK",), on_button: Optional[Callable] = None):
        lab = W.HTML("<div style='white-space:pre-wrap;max-width:560px;font-size:12px;line-height:1.35'>"
                     + _linkify(html.escape(text)) + "</div>")
        btns = []
        for b in buttons:
            bt = W.Button(description=b, layout=W.Layout(width="auto", min_width="80px"))
            bt.on_click(lambda _, name=b: self._press(name))
            btns.append(bt)
        self._cb = on_button
        body = W.VBox([lab, W.HBox(btns, layout=W.Layout(justify_content="flex-end", margin="10px 0 0 0"))])
        body.add_class("qdlg")
        super().__init__(desktop, title, body)

    def _press(self, name):
        self.close()
        if self._cb:
            self._cb(name)


class InputDialog(PopupWindow):
    """inputdlg: several labelled text fields."""

    def __init__(self, desktop, title, prompts, defaults, on_ok):
        self.fields = [W.Text(value=str(d), description=p, layout=W.Layout(width="260px")) for p, d in
                       zip(prompts, defaults)]
        ok = W.Button(description="OK", layout=W.Layout(width="80px"))
        cancel = W.Button(description="Cancel", layout=W.Layout(width="80px"))
        ok.on_click(lambda _: (self.close(), on_ok([f.value for f in self.fields])))
        cancel.on_click(lambda _: self.close())
        body = W.VBox(self.fields + [W.HBox([ok, cancel], layout=W.Layout(justify_content="flex-end"))])
        body.add_class("qdlg")
        super().__init__(desktop, title, body)


class FileDialog(PopupWindow):
    """uigetfile / uiputfile / uigetdir: a file dialog for the folders of the server (the computer that runs the
    app).  With ``root`` the user cannot leave this folder (web server, NOMAD).  Files from the user's computer
    can be uploaded into the current folder."""
    kind = "filedialog"

    def __init__(self, desktop, title, folder, on_ok: Callable, patterns: Optional[List[Tuple]] = None,
                 save: bool = False, file_name: str = "", folder_only: bool = False, root: Optional[str] = None):
        self.on_ok, self.save, self.folder_only = on_ok, save, folder_only
        self.root = os.path.abspath(root) if root else None
        self.patterns = patterns or [("All files (*.*)", None)]
        folder = os.path.abspath(folder if folder and os.path.isdir(folder) else (root or os.getcwd()))
        if self.root and not folder.startswith(self.root):
            folder = self.root
        self.folder = W.Text(value=folder, layout=W.Layout(width="470px"), continuous_update=False)
        self.up = W.Button(description="↑", tooltip="parent folder", layout=W.Layout(width="34px"))
        self.new = W.Button(description="New folder", layout=W.Layout(width="90px"))
        self.list = W.Select(options=[], rows=14, layout=W.Layout(width="600px"))
        self.name = W.Text(value=file_name, description="File name:", layout=W.Layout(width="470px"))
        self.types = W.Dropdown(options=[(p[0], i) for i, p in enumerate(self.patterns)], value=0,
                                description="Files of type:", layout=W.Layout(width="470px"))
        self.upload = W.FileUpload(description="Upload from your computer", multiple=True,
                                   layout=W.Layout(width="230px"))
        ok = W.Button(description="Save" if save else ("Select Folder" if folder_only else "Open"),
                      layout=W.Layout(width="110px"))
        cancel = W.Button(description="Cancel", layout=W.Layout(width="90px"))
        self.msg = W.HTML("")
        self.folder.observe(lambda ch: self.refresh(), names="value")
        self.up.on_click(lambda _: self._go(os.path.dirname(self.folder.value)))
        self.new.on_click(lambda _: self._new_folder())
        self.list.observe(self._picked, names="value")
        self.types.observe(lambda ch: self.refresh(), names="value")
        self.upload.observe(self._uploaded, names="value")
        ok.on_click(lambda _: self._ok())
        cancel.on_click(lambda _: self.close())
        rows = [W.HBox([W.Label("Look in:", layout=W.Layout(width="80px")), self.folder, self.up, self.new]),
                self.list]
        if not folder_only:
            rows += [self.name, self.types]
        rows += [W.HBox([self.upload, W.HBox([ok, cancel], layout=W.Layout(margin="0 0 0 auto"))],
                        layout=W.Layout(width="600px")), self.msg]
        body = W.VBox(rows)
        body.add_class("qdlg")
        super().__init__(desktop, title, body)
        self._last_click = None
        self.refresh()

    def _allowed(self, path):
        return self.root is None or os.path.abspath(path).startswith(self.root)

    def _go(self, folder):
        if os.path.isdir(folder) and self._allowed(folder):
            self.folder.value = os.path.abspath(folder)

    def refresh(self):
        folder = self.folder.value
        try:
            entries = sorted(os.listdir(folder), key=str.lower)
        except OSError as e:
            self.msg.value = f"<small style='color:#b00'>{html.escape(str(e))}</small>"
            return
        exts = self.patterns[self.types.value][1] if not self.folder_only else None
        dirs = [e for e in entries if os.path.isdir(os.path.join(folder, e)) and not e.startswith(".")]
        files = [] if self.folder_only else [e for e in entries if os.path.isfile(os.path.join(folder, e))
                                             and (exts is None or e.lower().endswith(tuple(exts)))]
        with_hold = [("📁 " + d, ("d", d)) for d in dirs] + [("    " + f, ("f", f)) for f in files]
        self.list.unobserve(self._picked, names="value")
        self.list.options = with_hold
        self.list.value = None
        self.list.observe(self._picked, names="value")

    def _picked(self, ch):
        v = ch["new"]
        if not v:
            return
        kind, name = v
        if kind == "d":
            # folders open with a second click (double click is not available)
            if self._last_click == v:
                self._go(os.path.join(self.folder.value, name))
                self._last_click = None
                return
            self._last_click = v
            if self.folder_only:
                return
        else:
            self.name.value = name
            self._last_click = None

    def _new_folder(self):
        def make(vals):
            p = os.path.join(self.folder.value, vals[0])
            if self._allowed(p):
                os.makedirs(p, exist_ok=True)
                self.refresh()
        InputDialog(self.desktop, "New folder", ["Name:"], ["new_folder"], make)

    def _uploaded(self, ch):
        for f in self.upload.value:
            name = os.path.basename(f["name"])
            with open(os.path.join(self.folder.value, name), "wb") as fh:
                fh.write(bytes(f["content"]))
            self.name.value = name
        self.msg.value = f"<small>{len(self.upload.value)} file(s) uploaded</small>"
        self.refresh()

    def _ok(self):
        if self.folder_only:
            sel = self.list.value
            path = os.path.join(self.folder.value, sel[1]) if sel and sel[0] == "d" else self.folder.value
            self.close()
            self.on_ok(path)
            return
        name = self.name.value.strip()
        if not name:
            self.msg.value = "<small style='color:#b00'>Please choose a file</small>"
            return
        path = name if os.path.isabs(name) else os.path.join(self.folder.value, name)
        if not self._allowed(path):
            self.msg.value = "<small style='color:#b00'>not allowed outside the working folder</small>"
            return
        if not self.save and not os.path.exists(path):
            self.msg.value = f"<small style='color:#b00'>{html.escape(name)} does not exist</small>"
            return
        self.close()
        self.on_ok(path)


class LogWindow(PopupWindow):
    """Output of stem3 while it runs."""
    kind = "log"

    def __init__(self, desktop, title):
        self.text = W.Textarea(value="", layout=W.Layout(width="760px", height="380px"))
        self.text.add_class("qlog")
        self.stop = W.Button(description="Stop stem3", layout=W.Layout(width="110px"))
        self.stop.on_click(lambda _: self._stop())
        self.proc = None
        self._lock = threading.Lock()
        body = W.VBox([self.text, self.stop])
        body.add_class("qdlg")
        super().__init__(desktop, title, body)

    def set_process(self, proc):
        self.proc = proc

    def append(self, line: str):
        with self._lock:
            v = self.text.value + line
            if len(v) > 200_000:
                v = v[-150_000:]
            self.text.value = v

    def _stop(self):
        if self.proc and self.proc.poll() is None:
            self.proc.terminate()
            self.append("\n*** stopped by the user ***\n")


def download_link(path: str, label: Optional[str] = None) -> str:
    with open(path, "rb") as f:
        b64 = base64.b64encode(f.read()).decode()
    name = os.path.basename(path)
    return (f"<a download='{html.escape(name)}' href='data:application/octet-stream;base64,{b64}' "
            f"style='font-size:12px'>{html.escape(label or name)}</a>")


class FilesWindow(PopupWindow):
    """Upload files into the working folder and download files or whole result folders (zip)."""
    kind = "files"

    def __init__(self, desktop, folder):
        self.root = os.path.abspath(folder)
        self.cur = self.root
        self.path = W.HTML()
        self.list = W.SelectMultiple(options=[], rows=16, layout=W.Layout(width="560px"))
        self.upload = W.FileUpload(description="Upload files", multiple=True, layout=W.Layout(width="160px"))
        self.open = W.Button(description="Open folder", layout=W.Layout(width="110px"))
        self.up = W.Button(description="↑", layout=W.Layout(width="34px"))
        self.dl = W.Button(description="Download selection", layout=W.Layout(width="150px"))
        self.links = W.HTML()
        self.upload.observe(self._uploaded, names="value")
        self.open.on_click(lambda _: self._open())
        self.up.on_click(lambda _: self._go(os.path.dirname(self.cur)))
        self.dl.on_click(lambda _: self._download())
        body = W.VBox([self.path, self.list, W.HBox([self.up, self.open, self.upload, self.dl]), self.links])
        body.add_class("qdlg")
        super().__init__(desktop, "Files of the working folder", body)
        self.refresh()

    def _go(self, p):
        if os.path.isdir(p) and os.path.abspath(p).startswith(self.root):
            self.cur = os.path.abspath(p)
            self.refresh()

    def refresh(self):
        self.path.value = f"<small>{html.escape(self.cur)}</small>"
        items = []
        for e in sorted(os.listdir(self.cur), key=str.lower):
            p = os.path.join(self.cur, e)
            if os.path.isdir(p):
                items.append((f"📁 {e}", e))
            else:
                items.append((f"    {e}   ({os.path.getsize(p) / 1024:.0f} kB)", e))
        self.list.options = items

    def _open(self):
        sel = [s for s in self.list.value if os.path.isdir(os.path.join(self.cur, s))]
        if sel:
            self._go(os.path.join(self.cur, sel[0]))

    def _uploaded(self, ch):
        for f in self.upload.value:
            with open(os.path.join(self.cur, os.path.basename(f["name"])), "wb") as fh:
                fh.write(bytes(f["content"]))
        self.refresh()

    def _download(self):
        sel = list(self.list.value)
        if not sel:
            return
        if len(sel) == 1 and os.path.isfile(os.path.join(self.cur, sel[0])):
            self.links.value = download_link(os.path.join(self.cur, sel[0]))
            return
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
            for s in sel:
                p = os.path.join(self.cur, s)
                if os.path.isdir(p):
                    for dp, _, fs in os.walk(p):
                        for f in fs:
                            z.write(os.path.join(dp, f), os.path.relpath(os.path.join(dp, f), self.cur))
                else:
                    z.write(p, s)
        tmp = os.path.join(self.root, ".qstem_download.zip")
        with open(tmp, "wb") as f:
            f.write(buf.getvalue())
        self.links.value = download_link(tmp, "qstem_files.zip")
        os.remove(tmp)
