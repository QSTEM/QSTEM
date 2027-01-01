"""FastAPI app of the dashboard that NOMAD mounts at ``{api_base_path}/dashboards/qstem``.

The Solara server of the QSTEM app (:mod:`.page`) runs as a child process of the NOMAD app (:mod:`.solara_proxy`);
this app forwards the pages, assets and websockets to it.
"""
PAGE = "qstem_nomad.dashboards.page:Page"


def create_app():
    from fastapi.responses import JSONResponse

    from .solara_proxy import SolaraProcess, proxy_app

    child = SolaraProcess(PAGE, name="qstem").start()

    def healthz():
        import qstem

        return JSONResponse({"status": "ok" if child.ready(0) else "starting", "qstem": qstem.__version__})

    return proxy_app(child, title="QSTEM dashboard", extra_routes={"/healthz": healthz})
