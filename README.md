QSTEM
=====

Multislice simulation of STEM, TEM (HRTEM) and coherent CBED images.

**User manual (PDF):** [docs/QSTEM_User_Manual.pdf](https://github.com/christophys/QSTEM/blob/master/docs/QSTEM_User_Manual.pdf)

QSTEM consists of two parts, as it always did:

1. **The QSTEM GUI** sets up a simulation — model, sample tilt, slicing, probe, microscope, detectors — and only
   *writes a configuration file* (`.qsc`).  Alternatively it writes a Python script for
   [abTEM](https://abtem.readthedocs.io) (QSTEM itself does not need abTEM).
2. **stem3** runs the configuration file: `stem3 config.qsc`.  It can run on another computer (cluster), on the
   CPU (all cores) or on a GPU (OpenCL).

Version 3.0 is a refactoring of the original program:

* the GUI was rebuilt in Python with the layout and the behaviour of the original MATLAB GUI (main window,
  aberration dialogs, model properties, virtual goniometer, TEM image formation `imageSim`, model builder
  `qmb`, result viewer `showimage`, 3D model view).  It runs as a standalone web app (`qstem-gui`, Solara),
  in Jupyter or Voila, and as a **NOMAD dashboard**;
* models can be loaded from `.cfg`, `.cif` and `.xyz` files, and searched in **NOMAD**, the **Crystallography
  Open Database (COD)** and the **Materials Project** (menu *Search Structures…*);
* stem3 builds with CMake on Linux, macOS and Windows without external dependencies (FFTW is used if found,
  otherwise the bundled pocketfft), uses OpenMP threads, and runs STEM, TEM and CBED simulations on GPUs through
  OpenCL + VkFFT;
* stem3 reads CIF files directly (`Model file: SrTiO3.cif`);
* results are written as **NeXus/NXem** files (`.nxs`, HDF5) with a default plot (image or wave function) —
  viewable in NOMAD, H5Web, silx, … .  The old `.img` format is still available (`stem3 --img`, or
  `output format: img` in the configuration file) and is read everywhere.

The original MATLAB GUI is kept in [legacy/](legacy/) for reference.

Install
-------

### GUI and Python tools

```bash
pip install "qstem @ git+https://github.com/christophys/QSTEM"
qstem-gui my_simulations          # opens the GUI in the browser (http://localhost:8765)
```

Optional extras: `qstem[images]` (background images in the model builder), `qstem[structures]` (pymatgen for
Materials Project cells).  In Jupyter: `from qstem.gui import QstemApp; QstemApp("my_simulations").ui`.

For the Materials Project search, get an API key at <https://materialsproject.org/api> and enter it in the search
window or set `MP_API_KEY`.

### stem3

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release -j
ctest --test-dir build -C Release      # regression test against stem3 2.30
```

Options (all `AUTO` by default): `-DQSTEM_FFT=FFTW|POCKETFFT`, `-DQSTEM_OPENCL=ON|OFF` (GPU),
`-DQSTEM_HDF5=ON|OFF` (NeXus output), `-DQSTEM_OPENMP=ON|OFF`.  Dependencies on Ubuntu:
`apt install cmake g++ libfftw3-dev libhdf5-dev ocl-icd-opencl-dev`; macOS: `brew install cmake hdf5 libomp`;
Windows: Visual Studio + `vcpkg install hdf5`.  The GUI finds stem3 in `build/bin`, on the `PATH`, or through
the environment variable `QSTEM_STEM3`.

```
stem3 [options] config.qsc
  --gpu | --cpu          use an OpenCL GPU (default: auto) / only the CPU
  --gpu-device P:D       OpenCL platform P, device D (see --list-devices)
  --gpu-batch N          probe positions propagated at once on the GPU
  --threads N            number of CPU threads
  --nxs | --img          output format (default: .nxs)
```

### abTEM scripts

*Export abTEM Script…* in the GUI, or `qstem-abtem config.qsc`, writes a self-contained script
(`config_abtem.py`) that builds the same model and runs the same simulation with abTEM
(`pip install abtem; python config_abtem.py`); its results are written as NXem `.nxs` files, too.

### NOMAD

`pip install "qstem[nomad]"` into the NOMAD (Oasis) environment adds the dashboard *QSTEM image simulation*
(entry point `qstem_dashboard`).  Each session works in its own folder; files are exchanged with the user's
computer by upload/download, and the structure search uses the NOMAD login of the user.

Repository
----------

| Folder | Content |
| --- | --- |
| `stem3/`, `libs/` | the simulation program (C++17) |
| `gbmaker/`, `qscRg12/` | model tools (grain boundaries, QSC AutoScript) |
| `src/qstem/` | Python package: configuration files, structures (CFG/CIF/XYZ), image I/O (.img/.nxs), structure search, abTEM scripts, GUI |
| `src/qstem_nomad/` | NOMAD plugin (dashboard) |
| `tests/` | regression tests of stem3 (`tests/stem3`), tests of the Python package (`tests/python`) |
| `third_party/` | pocketfft, VkFFT |
| `legacy/` | the original MATLAB GUI |
| `docs/` | user manual |

License
-------

QSTEM is GPL software (GPL-3.0, see [License.txt](License.txt)).  Bundled: pocketfft (BSD-3), VkFFT (MIT).
