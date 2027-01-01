# Legacy MATLAB GUI

The original MATLAB GUI of QSTEM (GUIDE files `*.fig` / `*.m`), kept for reference.  The new GUI
(`src/qstem/gui`, started with `qstem-gui` or as NOMAD dashboard) was built from these layouts
(`tools/fig2json.py` converts the `.fig` files to `src/qstem/gui/layouts/*.json`) and ports their callbacks.

The compiled MEX files and the FFTW DLLs were removed from the repository.  `readCFG_mex.c` can be compiled
with `mex readCFG_mex.c`; the model builder `qmb.m` needs `constructBlock_mex` (set `useMex = 0` in
`pushbutton_constructSuperCell` to use the MATLAB code instead).
