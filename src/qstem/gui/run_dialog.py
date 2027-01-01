# SPDX-License-Identifier: BSD-3-Clause
"""'Start Simulation' pop-up: run stem3 in a terminal window on this computer, or on a remote SLURM cluster with
the HPC block of EMingest."""
from __future__ import annotations

import html
import os
import shlex
import shutil
import subprocess
import sys
from typing import List, Optional

import ipywidgets as W

from .windows import PopupWindow

TERMINALS = (  # Linux: (program, arguments before the command)
    ("x-terminal-emulator", ["-e"]), ("gnome-terminal", ["--"]), ("konsole", ["-e"]), ("xfce4-terminal", ["-x"]),
    ("mate-terminal", ["-x"]), ("lxterminal", ["-e"]), ("alacritty", ["-e"]), ("kitty", []), ("xterm", ["-e"]))


def terminal_argv(exe: str, cfg_path: str, platform: Optional[str] = None) -> Optional[List[str]]:
    """Command that opens a terminal window running ``stem3 <config>`` in the folder of the configuration file; the
    window stays open when stem3 ends.  None if no terminal program is found."""
    platform = platform or sys.platform
    folder, name = os.path.dirname(os.path.abspath(cfg_path)), os.path.basename(cfg_path)
    if platform.startswith("win"):
        return ["cmd.exe", "/k", f'cd /d "{folder}" && "{exe}" "{name}"']       # new console: see run_terminal
    sh = f"cd {shlex.quote(folder)} && {shlex.quote(exe)} {shlex.quote(name)}"
    if platform == "darwin":
        apple = sh.replace("\\", "\\\\").replace('"', '\\"')
        return ["osascript", "-e", f'tell application "Terminal" to do script "{apple}"',
                "-e", 'tell application "Terminal" to activate']
    for prog, args in TERMINALS:
        if shutil.which(prog):
            return [prog] + args + ["bash", "-c", sh + "; echo; read -p 'stem3 finished; press Enter to close' _"]
    return None


def shell_command(exe: str, cfg_path: str) -> str:
    folder, name = os.path.dirname(os.path.abspath(cfg_path)), os.path.basename(cfg_path)
    if sys.platform.startswith("win"):
        return f'cd /d "{folder}" && "{exe}" "{name}"'
    return f"cd {shlex.quote(folder)} && {shlex.quote(exe)} {shlex.quote(name)}"


class RunDialog(PopupWindow):
    """a) stem3 in a terminal window (or in the log window of this GUI), b) on a remote HPC server (EMingest)."""
    kind = "run"

    def __init__(self, app, cfg_path: str, exe: Optional[str]):
        self.app, self.cfg_path, self.exe = app, cfg_path, exe
        self.w_msg = W.HTML()
        self.server = bool(app.restrict or app.nomad is not None)
        cmd = shell_command(exe or "stem3", cfg_path)
        self.w_cmd = W.Textarea(value=cmd, layout=W.Layout(width="700px", height="48px"))
        b_term = W.Button(description="a) Run in a terminal window", icon="terminal", button_style="primary",
                          layout=W.Layout(width="300px"))
        b_term.on_click(lambda _: self.run_terminal())
        b_here = W.Button(description="Run here (log window)", icon="play", layout=W.Layout(width="200px"))
        b_here.on_click(lambda _: (self.close(), app.run_stem3_here(cfg_path)))
        b_hpc = W.Button(description="b) Remote HPC server (SLURM, EMingest)", icon="server",
                         button_style="info", layout=W.Layout(width="300px"))
        b_hpc.on_click(lambda _: self.show_hpc())
        if exe is None:
            b_here.disabled = True
            note = ("stem3 was not found on this computer (set $QSTEM_STEM3 or put it in the PATH); "
                    "the remote HPC server builds it there if needed.")
        elif self.server:
            b_term.disabled = True
            note = ("This GUI runs on a server: a terminal window cannot be opened on your computer. Run stem3 here "
                    "(log window) or on a remote HPC server.")
        else:
            note = ""
        self.hpc_box = W.VBox([])
        body = W.VBox([
            W.HTML(f"<b>Configuration:</b> {html.escape(cfg_path)}"),
            W.HTML("<b>a) On this computer</b> — the command:"), self.w_cmd,
            W.HBox([b_term, b_here]),
            W.HTML(f"<small>{html.escape(note)}</small>") if note else W.HTML(),
            W.HTML("<hr style='margin:6px 0'><b>b) On a remote HPC server</b> — SLURM cluster over SSH with the "
                   "methods of EMingest: the configuration and the model file are sent, stem3 is built there if "
                   "needed, and the job is submitted with sbatch."),
            b_hpc, self.hpc_box, self.w_msg])
        body.add_class("qdlg")
        body.add_class("qrun")
        super().__init__(app.desktop, "Start Simulation", body, width=740)

    # ----------------------------------------------------------------------------------------------- a) terminal
    def run_terminal(self):
        argv = terminal_argv(self.exe or "stem3", self.cfg_path)
        if argv is None:
            self.w_msg.value = ("<span style='color:#b00020'>No terminal program was found. Copy the command above "
                                "into a terminal, or use <i>Run here</i>.</span>")
            return
        try:
            cwd = os.path.dirname(os.path.abspath(self.cfg_path))
            if sys.platform.startswith("win"):
                subprocess.Popen(argv, cwd=cwd, creationflags=getattr(subprocess, "CREATE_NEW_CONSOLE", 0x10))
            else:
                subprocess.Popen(argv, cwd=cwd, start_new_session=True)
        except OSError as e:
            self.w_msg.value = f"<span style='color:#b00020'>{html.escape(str(e))}</span>"
            return
        self.app.say(f"stem3 started in a terminal window: {self.w_cmd.value}")
        self.w_msg.value = "<span style='color:#0a7d2c'>stem3 was started in a terminal window.</span>"

    # ----------------------------------------------------------------------------------------------- b) HPC
    def show_hpc(self):
        try:
            panel = self.app.hpc_panel()
        except ImportError:
            self.hpc_box.children = [W.HTML(
                "<span style='color:#b00020'>EMingest is not installed.</span> Install it with<br><code>pip install "
                "\"qstem[hpc]\"</code> or <code>pip install \"emingest @ git+https://github.com/christophys/EMingest"
                ".git\" paramiko</code><br>and open this window again.")]
            return
        self.hpc_box.children = [panel.widget]


class HpcRun:
    """The HPC block of EMingest (login node, SLURM settings, start/status/cancel/fetch/delete) for stem3 jobs.
    It lives as long as the GUI, so that status, cancel and fetch work after the pop-up was closed."""

    def __init__(self, app):
        from emingest.hpc import HpcPanel
        from .. import hpc as H
        self.app, self.H = app, H
        self.job = None            # name of the last job started
        self.folder = None         # its output folder
        store = None
        try:
            from emingest.browserstore import BrowserStore
            store = BrowserStore(getattr(app, "cookies", None))
        except Exception:  # noqa: BLE001
            store = None
        self.w_cpus = W.BoundedIntText(value=16, min=1, max=512, description="CPU threads",
                                       style={"description_width": "120px"}, layout=W.Layout(width="220px"))
        self.w_hours = W.BoundedFloatText(value=4, min=0.1, max=720, step=0.5, description="time limit (h)",
                                          style={"description_width": "120px"}, layout=W.Layout(width="220px"))
        self.panel = HpcPanel(
            app="qstem", store=store, cluster_cls=H.QstemCluster, server_mode=bool(app.restrict or app.nomad),
            secure=getattr(app, "hpc_secure", True), work_dir=app.cfg.configPath or app.work_dir,
            log=app.say, ssh_host_env="QSTEM_SSH_HOST", slurm_defaults=H.SLURM_DEFAULTS,
            show_slurm=("partition", "gres", "account", "modules", "email"),
            job_name=lambda: self.job or "none", on_submit=self._submit,
            actions={"clean": self._clean}, labels={"submit": "log in, start", "status": "queue, log", "cancel": "cancel job",
                    "clean": "delete job data"})
        p = self.panel
        run = list(p.slurm_run.children)
        for i, w in enumerate(run):     # the note of EMingest, with what the stem3 start command contains
            if isinstance(w, W.HTML) and "never" in w.value:
                run[i] = W.HTML(
                    "<small>The password and one-time code are used for this login only and are never stored. The "
                    "computer that runs this GUI must reach the login node; the start script runs detached there, so "
                    "closing the GUI does not stop the job. <b>Or start it from your computer</b> (ssh key, VPN): "
                    "<i>make the start command</i> and run it in a terminal. It contains the configuration and the "
                    "model file, but no password or token.</small>")
        p.slurm_run.children = run
        p.w_kind.value = "slurm"
        p.w_kind.layout.display = "none"            # stem3 runs on SLURM clusters (no Galaxy tool)
        p.w_slurm["gres"].placeholder = "GPU, e.g. a100 or gpu:a100:1 (empty: CPU only)"
        p.w_slurm["modules"].placeholder = "module load ... (cmake, gcc, fftw, hdf5, opencl)"
        b_fetch = W.Button(description="fetch the results", icon="download", button_style="success",
                           layout=W.Layout(width="200px"))
        b_fetch.on_click(lambda _: p._run(self._fetch, p.w_msg))
        b_cmd = W.Button(description="make the start command", icon="code", layout=W.Layout(width="200px"))
        b_cmd.on_click(lambda _: p._run(self._command, p.w_msg))
        self.w_job = W.HTML()
        self.widget = W.VBox([p.settings_box, W.HBox([self.w_cpus, self.w_hours]), self.w_job,
                              W.HBox([b_fetch, b_cmd]), p.run_box])
        p.w_alias.observe(lambda _c: self.job and p._run(self._command, p.w_msg), names="value")

    def _script(self, new_job=True):
        app = self.app
        app.readAllFields()
        if new_job or not self.job:
            self.job = self.H.job_name(app.cfg)
        _t, _m, self.folder = self.H.remote_config(app.cfg)
        self.w_job.value = (f"<small>job <b>{html.escape(self.job)}</b>: results in {self.H.JOBS_DIR}/"
                            f"{html.escape(self.job)}/{html.escape(self.folder)}</small>")
        return self.H.start_script(app.cfg, self.job, self.panel.slurm(), self.w_cpus.value, self.w_hours.value)

    def _command(self):
        self.panel.w_cmd.value = self.H.ssh_command(self._script(new_job=not self.job), self.panel.w_alias.value)
        self.panel.w_msg.value = "start command ready: run it in a terminal on your computer"

    def _submit(self, cluster, panel):
        script = self._script()
        panel.w_cmd.value = self.H.ssh_command(script, panel.w_alias.value)
        cluster.start(script, self.job, on_line=panel.line)
        panel.w_msg.value = f"<span style='color:#0a7d2c'>job {html.escape(self.job)} submitted</span>"
        self.app.say(f"stem3 job {self.job} submitted to {cluster.label}")

    def _dest(self):
        return self.app.cfg.configPath or self.app.work_dir

    def _fetch(self):
        if not self.job:
            raise self.H.SubmitError("no job was started in this session")
        msg = self.H.fetch_results(self.panel.login(), self.job, self.folder, self._dest(), self.panel.line)
        self.panel.w_msg.value = html.escape(msg)

    def _clean(self):
        if not self.job:
            raise self.H.SubmitError("no job was started in this session")
        self.panel.w_msg.value = html.escape(
            self.H.clean_job(self.panel.login(), self.job, self.folder, self._dest()))
