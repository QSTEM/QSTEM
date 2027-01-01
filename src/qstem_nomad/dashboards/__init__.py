"""NOMAD dashboard: the QSTEM GUI (the same windows as the standalone app) inside NOMAD.

Served at ``{api_base_path}/dashboards/qstem/``.  The user's NOMAD login is passed on to the structure search
(NOMAD structures and the CIF files of the user's uploads) without an API token.

Environment variables of the NOMAD app process:

* ``QSTEM_DASHBOARD_URL`` -- serve the app elsewhere and only link it from NOMAD (``external_url``)
* ``QSTEM_NOMAD_API``     -- API URL the app uses for NOMAD (default: this NOMAD)
* ``QSTEM_STEM3``         -- the stem3 program (default: bundled with the package, the build folder or PATH)
* ``DASHBOARD_WORK_DIR``  -- folder for the session folders (default: NOMAD's tmp folder)
"""
import os

from nomad.config.models.plugins import DashboardEntryPoint

MANUAL_URL = "https://raw.githubusercontent.com/christophys/QSTEM/master/docs/QSTEM_User_Manual.pdf"


class QstemDashboardEntryPoint(DashboardEntryPoint):
    def load(self):
        from .server import create_app

        return create_app()


qstem_dashboard = QstemDashboardEntryPoint(
    name="QSTEM image simulation",
    description=f"User manual (PDF): {MANUAL_URL} — Multislice simulation of (S)TEM images, CBED patterns and "
                "HRTEM images: build or search a model (CIF from NOMAD, COD, Materials Project), set up the "
                "microscope, write the stem3 configuration or an abTEM script, run stem3 and view the NXem "
                "(.nxs) results.",
    id_url_safe="qstem",
    launch_modes=["embedded", "tab"],
    external_url=os.environ.get("QSTEM_DASHBOARD_URL") or None,
)
