#!/usr/bin/env python
"""Copy xanes_gui's foil scans into the package (txm_xanes/foils/).

Run after each cycle's calibration, then commit the new files:

    python tools/update_foils.py [~/Software/xanes_gui/Calibrated]

Each <El>_calibrated*.npy becomes txm_xanes/foils/<El>_<YYYY-MM-DD>.txt,
dated by the source file's modification time (the date is put in the name
because git and wheels do not keep file times). Existing files are kept.
"""

import glob
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from txm_xanes import calibration as cal  # noqa: E402
from txm_xanes.io import load_reference  # noqa: E402

src = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else cal.CALIBRATED_DIRS[1])
dst = cal.BUNDLED_DIR
os.makedirs(dst, exist_ok=True)
added = 0
for p in sorted(glob.glob(os.path.join(src, "*_calibrated*"))):
    m = re.match(r"^([A-Z][a-z]?)_calibrated(_.*)?\.(npy|txt|csv|dat)$", os.path.basename(p))
    if not m:
        continue
    el = m.group(1)
    day = time.strftime("%Y-%m-%d", time.localtime(os.path.getmtime(p)))
    out = os.path.join(dst, f"{el}_{day}.txt")
    if os.path.exists(out):
        continue
    e, c = load_reference(p)
    with open(out, "w") as fh:
        fh.write(f"# txm-xanes foil scan\n# element {el}\n# date {day}\n"
                 f"# source {os.path.basename(p)} (xanes_gui Calibrate)\n# energy_eV counts\n")
        for a, b in zip(e, c):
            fh.write(f"{a:.3f} {b:.6g}\n")
    print("added", os.path.basename(out), "from", os.path.basename(p))
    added += 1
print(f"{added} new foil scan(s) in {dst}")
