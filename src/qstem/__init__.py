"""QSTEM - TEM, STEM and CBED image simulation.

The Python package provides the graphical user interface (layout and behaviour of the original MATLAB GUI), the
reading and writing of stem3 configuration files (.qsc), atomic models (.cfg, .cif, .xyz), the .img and
NeXus/NXem (.nxs) image formats, and the export of a simulation as an abTEM script.  The simulation itself is done
by the separate program stem3 (C++, CPU or GPU) -- or by abTEM, if the generated script is run.
"""
__version__ = "3.0.0"

from .config import QstemConfig, read_qsc, write_qsc, wavelength  # noqa: F401,E402
from .structure import Structure, read_structure  # noqa: F401,E402
