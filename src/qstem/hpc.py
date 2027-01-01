# SPDX-License-Identifier: BSD-3-Clause
"""Running stem3 on a remote SLURM cluster with the HPC block of EMingest (:mod:`emingest.hpc`).

The job folder on the cluster is ``~/qstem_jobs/<job>``.  The start script

* unpacks the configuration file and the model file,
* finds stem3 (``$PATH``, or ``~/qstem_src/build/bin``) or builds it there from github.com/christophys/QSTEM,
* writes ``run.slurm`` and submits it with ``sbatch`` (the SLURM job id goes into ``jobs.txt``).

The results are fetched with :func:`fetch_results` (tar over the SSH session) and deleted on the cluster with
:func:`clean_job` only after all fetched files were compared (SHA-256) with those on the cluster.

No password, one-time code or token is part of the script or stored anywhere.
"""
from __future__ import annotations

import base64
import copy
import hashlib
import io
import os
import re
import shlex
import tarfile
import time
from typing import Callable, Dict, Optional

from .config import QstemConfig, write_qsc

REPO = "https://github.com/christophys/QSTEM.git"
JOBS_DIR = "~/qstem_jobs"
SLURM_DEFAULTS = {"partition": "", "gres": "", "account": "", "modules": "cmake gcc fftw", "venv": "", "email": ""}

try:  # optional: pip install "qstem[hpc]"
    from emingest.hpc_ssh import Cluster as _Cluster
    from emingest.hpc_ssh import SubmitError
    HAVE_EMINGEST = True
except Exception:  # noqa: BLE001
    HAVE_EMINGEST = False

    class SubmitError(RuntimeError):
        pass

    class _Cluster:  # placeholder, so that this module can be imported without EMingest
        jobs_dir = JOBS_DIR
        clean_module = None


def safe_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_\-]", "_", s)[:60] or "job"


def job_name(cfg: QstemConfig) -> str:
    base = os.path.splitext(os.path.basename(cfg.configFile or "qstem.qsc"))[0]
    return safe_name(f"{base}_{time.strftime('%Y%m%d_%H%M%S')}")


class QstemCluster(_Cluster):
    """SSH session to the login node (EMingest), with the job folder of QSTEM."""
    jobs_dir = JOBS_DIR
    clean_module = None

    def cancel(self, job):
        job = safe_name(job)
        return self.run("cd {d}/{j} 2>/dev/null && [ -s jobs.txt ] && scancel $(cat jobs.txt) && echo cancelled "
                        "$(cat jobs.txt) || echo 'no jobs to cancel'".format(d=self.jobs_dir, j=job))[1]


def remote_config(cfg: QstemConfig):
    """Configuration text for the cluster: the model file and the output folder relative to the job folder.
    Returns (qsc text, model file name or None, output folder)."""
    c = copy.copy(cfg)
    model = cfg.posFileName or ""
    if model and not os.path.isabs(model):
        model = os.path.join(cfg.configPath or ".", model)
    c.posFileName = os.path.basename(model) if model else ""
    c.OutputFolder = os.path.basename(os.path.normpath(cfg.OutputFolder or "results")) or "results"
    c.configPath = ""
    text = write_qsc(c, None)
    return text, (model if model and os.path.isfile(model) else None), c.OutputFolder


def _gres(gres: str) -> str:
    gres = gres.strip()
    if not gres:
        return ""
    return gres if gres.startswith("gpu") else f"gpu:{gres}:1"


def start_script(cfg: QstemConfig, job: str, slurm: Dict[str, str], cpus: int = 16, hours: float = 4.0) -> str:
    """bash script that prepares the job folder on the login node and submits the SLURM job."""
    job = safe_name(job)
    text, model, folder = remote_config(cfg)
    qsc = "config.qsc"
    q = shlex.quote
    lines = ["set -e", "umask 077",
             f"J={JOBS_DIR}/{job}", 'mkdir -p "$J/logs"', 'cd "$J"',
             f"echo {q(base64.b64encode(text.encode()).decode())} | base64 -d > {qsc}"]
    if model:
        with open(model, "rb") as f:
            data = base64.b64encode(f.read()).decode()
        lines += [f"base64 -d > {q(os.path.basename(model))} <<'QSTEM_MODEL_EOF'"]
        lines += [data[i:i + 76] for i in range(0, len(data), 76)]
        lines += ["QSTEM_MODEL_EOF"]
    mods = slurm.get("modules", "").strip()
    load = f"module load {mods} 2>/dev/null || true" if mods else ":"
    gres = _gres(slurm.get("gres", ""))
    gpu_opt = "" if (cfg.gpu == "no" or not gres) else " --gpu"
    lines += [
        load,
        'STEM3=$(command -v stem3 || true)',
        '[ -z "$STEM3" ] && [ -x "$HOME/qstem_src/build/bin/stem3" ] && STEM3="$HOME/qstem_src/build/bin/stem3"',
        'if [ -z "$STEM3" ]; then',
        '  echo "stem3 was not found: building it in ~/qstem_src (a few minutes) ..."',
        f'  if [ -d "$HOME/qstem_src/.git" ]; then git -C "$HOME/qstem_src" pull --ff-only; '
        f'else git clone --depth 1 {REPO} "$HOME/qstem_src"; fi',
        '  cmake -S "$HOME/qstem_src" -B "$HOME/qstem_src/build" -DCMAKE_BUILD_TYPE=Release '
        '-DQSTEM_BUILD_TESTS=OFF > logs/build.log 2>&1',
        '  cmake --build "$HOME/qstem_src/build" -j 8 --target stem3 >> logs/build.log 2>&1 || '
        '{ tail -n 30 logs/build.log; exit 1; }',
        '  STEM3="$HOME/qstem_src/build/bin/stem3"',
        'fi',
        'echo "stem3: $STEM3"',
    ]
    h = max(1, int(round(hours * 60)))
    sb = ["#!/bin/bash", f"#SBATCH --job-name={job[:40]}", "#SBATCH --output=logs/%x_%j.log",
          "#SBATCH --nodes=1", "#SBATCH --ntasks=1", f"#SBATCH --cpus-per-task={int(cpus)}",
          f"#SBATCH --time={h // 60:d}:{h % 60:02d}:00"]
    for key, opt in (("partition", "partition"), ("account", "account")):
        if slurm.get(key, "").strip():
            sb.append(f"#SBATCH --{opt}={slurm[key].strip()}")
    if gres:
        sb.append(f"#SBATCH --gres={gres}")
    if slurm.get("email", "").strip():
        sb += [f"#SBATCH --mail-user={slurm['email'].strip()}", "#SBATCH --mail-type=END,FAIL"]
    sb += [load, "export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}", 'cd "$SLURM_SUBMIT_DIR"',
           f'"$STEM3_BIN"{gpu_opt} --threads ${{SLURM_CPUS_PER_TASK:-1}} {qsc}']
    lines += ["cat > run.slurm <<'QSTEM_SLURM_EOF'"] + sb + ["QSTEM_SLURM_EOF",
              'ID=$(sbatch --parsable --export=ALL,STEM3_BIN="$STEM3" run.slurm)', 'echo "$ID" >> jobs.txt',
              f'echo "submitted SLURM job $ID ({job}); results: $J/{folder}"']
    return "\n".join(lines) + "\n"


def ssh_command(script: str, alias: str = "hpc") -> str:
    """Start command for a terminal on the user's computer (own ssh key; no password or token in it)."""
    b64 = base64.b64encode(script.encode()).decode()
    return f"echo {b64} | base64 -d | ssh {shlex.quote(alias or 'hpc')} bash -s"


def _safe_extract(tar: tarfile.TarFile, dest: str):
    dest = os.path.abspath(dest)
    for m in tar.getmembers():
        p = os.path.abspath(os.path.join(dest, m.name))
        if not (p == dest or p.startswith(dest + os.sep)) or m.issym() or m.islnk() or m.isdev():
            raise SubmitError(f"unsafe path in the results: {m.name}")
    try:
        tar.extractall(dest, filter="data")
    except TypeError:  # Python < 3.12
        tar.extractall(dest)


def fetch_results(cluster, job: str, folder: str, dest: str, on_line: Optional[Callable] = None) -> str:
    """Copies <job>/<folder> and the logs from the cluster into ``dest/<folder>`` and ``dest/<job>_logs``."""
    job, folder = safe_name(job), os.path.basename(os.path.normpath(folder))
    rc, out = cluster.run("cd {d}/{j} && tar czf - {f} logs 2>/dev/null | base64 -w0".format(
        d=cluster.jobs_dir, j=job, f=shlex.quote(folder)), timeout=3600)
    if rc or not out.strip():
        raise SubmitError(f"no results of {job} on the cluster yet")
    data = base64.b64decode(out.strip())
    tmp = os.path.join(dest, f".{job}_fetch")
    os.makedirs(tmp, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as t:
        _safe_extract(t, tmp)
    import shutil
    n = 0
    for sub, target in ((folder, os.path.join(dest, folder)), ("logs", os.path.join(dest, f"{job}_logs"))):
        src = os.path.join(tmp, sub)
        if os.path.isdir(src):
            shutil.copytree(src, target, dirs_exist_ok=True)
            n += sum(len(fs) for _r, _d, fs in os.walk(src))
    shutil.rmtree(tmp, ignore_errors=True)
    msg = f"{n} files of {job} fetched into {os.path.join(dest, folder)}"
    if on_line:
        on_line(msg)
    return msg


def _local_sums(root: str) -> Dict[str, str]:
    out = {}
    for r, _d, fs in os.walk(root):
        for f in fs:
            p = os.path.join(r, f)
            with open(p, "rb") as fh:
                out[os.path.relpath(p, root).replace(os.sep, "/")] = hashlib.sha256(fh.read()).hexdigest()
    return out


def clean_job(cluster, job: str, folder: str, dest: str) -> str:
    """Deletes the job folder on the cluster, but only if every result file there was fetched unchanged."""
    job, folder = safe_name(job), os.path.basename(os.path.normpath(folder))
    rc, q = cluster.run("squeue -h -u \"$USER\" -n {j} -o %i 2>/dev/null || true".format(j=job[:40]))
    if q.strip():
        return f"the job is still in the queue ({q.split()[0]}): nothing was deleted"
    rc, out = cluster.run("cd {d}/{j}/{f} && find . -type f -exec sha256sum {{}} +".format(
        d=cluster.jobs_dir, j=job, f=shlex.quote(folder)))
    if rc:
        return f"no results of {job} on the cluster: nothing was deleted"
    remote = {}
    for line in out.splitlines():
        parts = line.strip().split(None, 1)
        if len(parts) == 2:
            remote[parts[1].lstrip("*").removeprefix("./")] = parts[0]
    local = _local_sums(os.path.join(dest, folder))
    missing = [k for k, v in remote.items() if local.get(k) != v]
    if missing or not remote:
        return (f"{len(missing)} of {len(remote)} files were not fetched or differ (e.g. {missing[:3]}): "
                "nothing was deleted. Fetch the results first.")
    cluster.run("rm -rf {d}/{j} {d}/start_{j}.sh {d}/start_{j}.log {d}/start_{j}.rc".format(d=cluster.jobs_dir, j=job))
    return f"all {len(remote)} result files were fetched unchanged; deleted {cluster.jobs_dir}/{job} on the cluster"
