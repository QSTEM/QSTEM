"""Command line tools.

``qstem-abtem config.qsc [-o script.py]``  -- write the abTEM script for a stem3 configuration file (abTEM is only
needed to run the script, not to write it).
"""
from __future__ import annotations

import argparse
import os
import sys

from .abtem_script import write_abtem_script
from .config import read_qsc
from .structure import read_structure


def abtem_main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Write an abTEM script for a QSTEM/stem3 configuration file")
    ap.add_argument("qsc", help="stem3 configuration file (.qsc)")
    ap.add_argument("-o", "--output", help="script file (default: <config>_abtem.py)")
    a = ap.parse_args(argv)
    cfg = read_qsc(a.qsc)
    model = cfg.posFileName
    if not os.path.isabs(model):
        model = os.path.join(os.path.dirname(os.path.abspath(a.qsc)), model)
    st = read_structure(model)
    out = a.output or os.path.splitext(a.qsc)[0] + "_abtem.py"
    write_abtem_script(cfg, st, out)
    print(f"wrote {out}: run it with 'python {os.path.basename(out)}' (needs: pip install abtem)")
    return 0


if __name__ == "__main__":
    sys.exit(abtem_main())
