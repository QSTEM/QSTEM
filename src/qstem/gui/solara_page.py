"""Solara page of the standalone QSTEM web app (``qstem-gui [folder]`` or ``solara run qstem.gui.solara_page``).

The working folder is ``QSTEM_WORK`` (default: the current folder).  Every browser tab gets its own app; the
files stay in the working folder.  With ``QSTEM_RESTRICT=1`` (server installations) the file dialogs cannot leave
the working folder.
"""
import os

import solara

from qstem.gui.main import QstemApp


@solara.component
def Layout(children=[]):  # noqa: B006
    solara.Column(children=children, style={"padding": "4px 8px", "background": "transparent"})


@solara.component
def Page():
    def build():
        return QstemApp(os.environ.get("QSTEM_WORK") or os.getcwd(),
                        restrict_to_work_dir=os.environ.get("QSTEM_RESTRICT", "") in ("1", "true", "yes"))

    app = solara.use_memo(build, [])
    solara.Title("QSTEM")
    solara.display(app.ui)
