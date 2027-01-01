"""Solara page of the NOMAD dashboard: the QSTEM app plus the user's NOMAD session.

Every session has its own working folder (removed at the end of the session) and the file dialogs cannot leave
it; files are exchanged with the user's computer through upload / download (menu Files).  The NOMAD login of the
user (``Authorization`` cookie of the NOMAD GUI) is used by the structure search.
"""
import os
import shutil
import tempfile
import time
import urllib.parse
import urllib.request

import solara

from qstem.gui.main import QstemApp

STALE_HOURS = float(os.environ.get("DASHBOARD_SESSION_MAX_AGE_H", "24"))


def _h(headers, key):
    v = (headers or {}).get(key) or (headers or {}).get(key.lower())
    return (v[0] if isinstance(v, (list, tuple)) and v else v) or ""


def nomad_token(cookies):
    """Access token of the NOMAD GUI from its ``Authorization`` cookie ('Bearer <token>', URL-encoded)."""
    raw = (cookies or {}).get("Authorization") or ""
    if isinstance(raw, (list, tuple)):
        raw = raw[0] if raw else ""
    tok = urllib.parse.unquote(str(raw)).strip()
    return tok[7:].strip() if tok.lower().startswith("bearer ") else tok


def public_api_url(headers, root_path):
    base = (root_path or "").split("/dashboards/")[0].rstrip("/")
    host = _h(headers, "x-forwarded-host") or _h(headers, "host")
    proto = _h(headers, "x-forwarded-proto") or "http"
    if not host:
        return None
    return f"{proto.split(',')[0].strip()}://{host.split(',')[0].strip()}{base}/api/v1"


def api_candidates(headers, root_path):
    out = []
    if os.environ.get("QSTEM_NOMAD_API"):
        out.append(os.environ["QSTEM_NOMAD_API"].rstrip("/"))
    base = (root_path or "").split("/dashboards/")[0].rstrip("/")
    out.append((os.environ.get("QSTEM_INTERNAL_API") or f"http://localhost:8000{base}/api/v1").rstrip("/"))
    pub = public_api_url(headers, root_path)
    if pub:
        out.append(pub)
    try:
        from nomad.config import config
        out.append(config.api_url(ssl=False, api_host="localhost").rstrip("/") + "/v1")
        out.append(config.api_url().rstrip("/") + "/v1")
    except Exception:  # noqa: BLE001
        pass
    return list(dict.fromkeys(out))


def first_reachable(candidates, timeout=3):
    for c in candidates:
        try:
            with urllib.request.urlopen(c + "/info", timeout=timeout) as r:
                if r.status == 200:
                    return c
        except Exception:  # noqa: BLE001, S112
            continue
    return candidates[0] if candidates else None


def _work_base():
    cands = [os.environ.get("DASHBOARD_WORK_DIR")]
    try:
        from nomad.config import config
        cands.append(os.path.join(config.fs.tmp, "dashboards"))
    except Exception:  # noqa: BLE001
        pass
    for c in [x for x in cands if x]:
        try:
            os.makedirs(c, exist_ok=True)
            if os.access(c, os.W_OK):
                return os.path.abspath(c)
        except OSError:
            continue
    return tempfile.gettempdir()


def remove_stale_sessions(base, prefix, max_age_h=None):
    max_age = 3600 * (STALE_HOURS if max_age_h is None else max_age_h)
    now, out = time.time(), []
    try:
        names = os.listdir(base)
    except OSError:
        return out
    for n in names:
        p = os.path.join(base, n)
        if n.startswith(prefix) and os.path.isdir(p):
            newest = max([os.path.getmtime(p)] + [os.path.getmtime(os.path.join(r, f))
                                                  for r, _d, fs in os.walk(p) for f in fs])
            if now - newest > max_age:
                shutil.rmtree(p, ignore_errors=True)
                out.append(p)
    return out


def session_dir(prefix="qstem_"):
    base = _work_base()
    remove_stale_sessions(base, prefix)
    return tempfile.mkdtemp(prefix=prefix, dir=base)


def make_app(cookies=None, headers=None, root_path=None, work_dir=None):
    api = first_reachable(api_candidates(headers, root_path))
    nomad = {"api": api, "public_api": public_api_url(headers, root_path), "token": nomad_token(cookies)}
    app = QstemApp(work_dir, restrict_to_work_dir=True, nomad=nomad)
    # HPC block (EMingest): a password may only be entered on a page loaded through https; the servers are
    # remembered in the browser's cookies (never the password)
    h = {str(k).lower(): v for k, v in dict(headers or {}).items()}
    proto = str(h.get("x-forwarded-proto", "") or "").split(",")[0].strip().lower()
    app.hpc_secure = proto == "https" or str(api or "").startswith("https")
    app.cookies = cookies
    return app


@solara.component
def Layout(children=[]):  # noqa: B006
    solara.Column(children=children, style={"padding": "4px 8px", "background": "transparent"})


@solara.component
def Page():
    cookies = solara.lab.cookies.value
    headers = solara.lab.headers.value
    from solara.server import settings

    def build():
        wd = session_dir()
        return make_app(cookies, headers, settings.main.root_path, work_dir=wd), wd

    app, wd = solara.use_memo(build, [])

    def cleanup():
        return lambda: shutil.rmtree(wd, ignore_errors=True)
    solara.use_effect(cleanup, [])
    solara.Title("QSTEM")
    solara.display(app.ui)
