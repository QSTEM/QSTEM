"""QSTEM graphical user interface (ipywidgets): the windows of the MATLAB GUI of QSTEM, in Jupyter, Voila, Solara
(``qstem-gui``) or as NOMAD dashboard (package ``qstem_nomad``).

>>> from qstem.gui import QstemApp
>>> QstemApp("my_simulations").ui        # display in a notebook
"""
from .main import QstemApp, main

__all__ = ["QstemApp", "main"]
