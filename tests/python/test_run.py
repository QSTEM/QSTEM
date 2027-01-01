"""Start Simulation pop-up: terminal command, start script for a SLURM cluster (run with a fake sbatch on a fake
cluster), fetching and deleting the results; the flag 'write TDS trajectory'."""
import os
import shutil
import stat
import subprocess
import sys

import pytest

from qstem import hpc as H
from qstem.config import QstemConfig, read_qsc, write_qsc

DATA = os.path.join(os.path.dirname(__file__), "..", "data")


def test_tds_trajectory_flag(tmp_path):
    c = QstemConfig()
    assert "write TDS trajectory" not in write_qsc(c)
    c.writeTdsTrajectory = True
    fn = str(tmp_path / "a.qsc")
    with open(fn, "w") as f:
        f.write(write_qsc(c, fn))
    assert "write TDS trajectory: yes" in open(fn).read()
    assert read_qsc(fn).writeTdsTrajectory
    assert not QstemConfig().writeTdsTrajectory


def test_terminal_argv():
    from qstem.gui.run_dialog import terminal_argv
    assert terminal_argv("C:/q/stem3.exe", "C:/sim/a.qsc", "win32")[:2] == ["cmd.exe", "/k"]
    mac = terminal_argv("/usr/local/bin/stem3", "/Users/x/my sim/a.qsc", "darwin")
    assert mac[0] == "osascript" and "my sim" in mac[2]


class FakeCluster:
    """Runs the commands of the HPC block in a local 'home folder'."""
    jobs_dir = "~/qstem_jobs"
    label = "fake"

    def __init__(self, home, path):
        self.env = dict(os.environ, HOME=str(home), PATH=str(path) + os.pathsep + os.environ.get("PATH", ""))

    def run(self, cmd, stdin=b"", timeout=60, on_line=None, stop=None):
        r = subprocess.run(["bash", "-c", cmd], input=stdin, capture_output=True, env=self.env, timeout=timeout)
        return r.returncode, r.stdout.decode()


@pytest.mark.skipif(sys.platform.startswith("win") or not shutil.which("bash"), reason="needs bash")
def test_start_fetch_clean(tmp_path):
    sim = tmp_path / "sim"
    sim.mkdir()
    shutil.copy(os.path.join(DATA, "SrTiO3.cfg"), sim)
    cfg = QstemConfig()
    cfg.configPath, cfg.configFile, cfg.posFileName, cfg.OutputFolder = str(sim), "a.qsc", "SrTiO3.cfg", "out"
    script = H.start_script(cfg, "job1", {"partition": "cpu", "gres": "a100", "modules": "", "account": "",
                                          "email": "me@example.org"}, cpus=4, hours=1.5)
    assert "#SBATCH --gres=gpu:a100:1" in script and "#SBATCH --time=1:30:00" in script
    assert "#SBATCH --mail-user=me@example.org" in script and "password" not in script.lower()
    # fake stem3 and sbatch on the 'cluster'
    fb = tmp_path / "bin"
    fb.mkdir()
    (fb / "stem3").write_text("#!/bin/bash\nf=$(grep -o 'Folder: \"[^\"]*' \"${@: -1}\" | cut -d'\"' -f2)\n"
                              "mkdir -p $f; echo \"$*\" > $f/result.txt\n")
    (fb / "sbatch").write_text("#!/bin/bash\nfor a in \"$@\"; do case $a in --export=*) eval \"export "
                               "${a#--export=ALL,}\";; esac; done\nexport SLURM_SUBMIT_DIR=$PWD "
                               "SLURM_CPUS_PER_TASK=4\nbash \"${@: -1}\" > logs/run.log 2>&1; echo 4711\n")
    for f in fb.iterdir():
        f.chmod(f.stat().st_mode | stat.S_IEXEC)
    home = tmp_path / "home"
    home.mkdir()
    c = FakeCluster(home, fb)
    rc, out = c.run("bash -s", script.encode())
    assert rc == 0, out
    job = home / "qstem_jobs" / "job1"
    assert (job / "SrTiO3.cfg").read_bytes() == (sim / "SrTiO3.cfg").read_bytes()
    assert "filename: SrTiO3.cfg" in (job / "config.qsc").read_text()
    assert (job / "jobs.txt").read_text().strip() == "4711"
    assert "--gpu --threads 4 config.qsc" in (job / "out" / "result.txt").read_text()
    # deleting before fetching keeps the data
    assert "nothing was deleted" in H.clean_job(c, "job1", "out", str(sim))
    H.fetch_results(c, "job1", "out", str(sim))
    assert (sim / "out" / "result.txt").exists() and (sim / "job1_logs" / "run.log").exists()
    (sim / "out" / "result.txt").write_text("changed")
    assert "nothing was deleted" in H.clean_job(c, "job1", "out", str(sim))
    H.fetch_results(c, "job1", "out", str(sim))
    assert "deleted" in H.clean_job(c, "job1", "out", str(sim)) and not job.exists()
    # the start command for the user's own ssh key
    cmd = H.ssh_command(script, "mycluster")
    assert cmd.endswith("| ssh mycluster bash -s")


def test_run_dialog(tmp_path):
    pytest.importorskip("ipywidgets")
    from qstem.gui.main import QstemApp
    from qstem.gui.run_dialog import RunDialog
    app = QstemApp(str(tmp_path))
    d = app.pushbutton_RunStem3_Callback()
    assert isinstance(d, RunDialog) and (tmp_path / "qstem.qsc").exists()
    assert "qstem.qsc" in d.w_cmd.value and not d.server
    d.show_hpc()
    assert d.hpc_box.children
    srv = QstemApp(str(tmp_path / "srv"), restrict_to_work_dir=True, nomad={"api": ""})
    assert srv.pushbutton_RunStem3_Callback().server
    try:
        import emingest.hpc  # noqa: F401
    except ImportError:
        return
    h = app.hpc_panel()
    assert h.panel.w_kind.layout.display == "none" and app.hpc_panel() is h
    h._command()
    assert h.job and "base64 -d | ssh" in h.panel.w_cmd.value


def test_help_links_manual_pdf(tmp_path):
    pytest.importorskip("ipywidgets")
    from qstem.gui.main import QstemApp
    app = QstemApp(str(tmp_path))
    app.show_help()
    box = app.desktop.windows[-1]
    import ipywidgets as W

    def htmls(w):
        if isinstance(w, W.HTML):
            yield w.value
        for c in getattr(w, "children", ()):
            yield from htmls(c)
    text = "".join(htmls(box.body if hasattr(box, "body") else box.widget))
    assert ('href="https://raw.githubusercontent.com/christophys/QSTEM/master/docs/QSTEM_User_Manual.pdf"'
            in text)
