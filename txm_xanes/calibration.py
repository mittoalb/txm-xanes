"""Energy calibration from the foil scans of xanes_gui (no GUI).

xanes_gui's **Calibrate** steps the monochromator through an edge with a
reference foil in the beam and saves the summed detector counts per energy
as Calibrated/<El>_calibrated[_cycleN].npy (text, energy in keV, counts).
The foil's edge — the first inflection point of −ln(counts) — appears at the
*recorded* energy where the tabulated K edge of the element is, so

    offset = recorded foil edge − tabulated edge,
    calibrated energy = recorded energy − offset.

At 32-ID in 2026 the offset is about +32 eV at Ni and +29 eV at Co, the
same within ±2 eV in every cycle (a small mono angle offset).

The foil scans are read from xanes_gui's Calibrated folder when it is
reachable, otherwise from the copies in txm_xanes/foils/ (update those
with tools/update_foils.py after each cycle's calibration).
"""

from __future__ import annotations

import glob
import os
import re
import time
from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

import numpy as np
from scipy.ndimage import gaussian_filter1d

# Tabulated absorption edges (eV), the first inflection point of the metal
# foil (Bearden & Burr / Deslattes et al.).
EDGES = {
    "Ti": 4966.0, "V": 5465.0, "Cr": 5989.0, "Mn": 6539.0, "Fe": 7112.0, "Co": 7709.0,
    "Ni": 8333.0, "Cu": 8979.0, "Zn": 9659.0, "Ga": 10367.0, "Ge": 11103.0,
    "As": 11867.0, "Se": 12658.0, "Pt": 11564.0, "Au": 11919.0, "Pb": 13035.0,
    "W": 10207.0, "Ce": 5723.0, "Eu": 6977.0,
}
EDGE_NAME = {el: ("L3" if el in ("Pt", "Au", "Pb", "W", "Ce", "Eu") else "K") for el in EDGES}

CALIBRATED_DIRS = ("~/Software/xanes_gui/Calibrated",
                   "/home/beams/USERTXM/Software/xanes_gui/Calibrated")
# Foil scans shipped with the package (tools/update_foils.py), used when the
# beamline folder is not reachable: <El>_<YYYY-MM-DD>.txt.
BUNDLED_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "foils")
MAX_OFFSET = 80.0          # eV: the recorded edge is searched up to this far away


def calibrated_dirs() -> List[str]:
    """Folders searched for foil scans: $TXM_XANES_CALIBRATED first."""
    out = []
    for d in [os.environ.get("TXM_XANES_CALIBRATED")] + list(CALIBRATED_DIRS):
        if d:
            d = os.path.expanduser(d)
            if os.path.isdir(d) and d not in out:
                out.append(d)
    return out


def guess_element(e_min: float, e_max: float) -> Optional[str]:
    """Element whose edge lies in (or up to MAX_OFFSET eV below) the scan's
    recorded energies; the closest to the middle if several."""
    mid = 0.5 * (e_min + e_max)
    cands = [el for el, e0 in EDGES.items() if e_min - MAX_OFFSET <= e0 <= e_max + 5]
    if not cands:
        return None
    return min(cands, key=lambda el: abs(EDGES[el] - mid))


@dataclass
class FoilScan:
    path: str
    element: str
    date: float              # file modification time
    label: str               # e.g. "Ni_calibrated_cycleII (2026-07-06)"


def _day(t: float) -> str:
    return time.strftime("%Y-%m-%d", time.localtime(t))


def foil_scans(element: str, dirs: Optional[Sequence[str]] = None,
               bundled: bool = True) -> List[FoilScan]:
    """Foil scans of an element, newest first: xanes_gui's Calibrated folders
    (dated by file time), then the copies shipped with the package (dated by
    name) for the days not found there."""
    out, seen = [], set()
    for d in (dirs if dirs is not None else calibrated_dirs()):
        for p in glob.glob(os.path.join(d, f"{element}_calibrated*")):
            if not re.match(rf"^{element}_calibrated(_.*)?\.(npy|txt|csv|dat)$", os.path.basename(p)):
                continue
            real = os.path.realpath(p)
            if real in seen:
                continue
            seen.add(real)
            t = os.path.getmtime(p)
            name = os.path.splitext(os.path.basename(p))[0]
            out.append(FoilScan(p, element, t, f"{name} ({_day(t)})"))
    if bundled:
        days = {_day(f.date) for f in out}
        for p in glob.glob(os.path.join(BUNDLED_DIR, f"{element}_*.txt")):
            m = re.match(rf"^{element}_(\d{{4}}-\d{{2}}-\d{{2}})\.txt$", os.path.basename(p))
            if not m or m.group(1) in days:
                continue
            t = time.mktime(time.strptime(m.group(1) + " 12", "%Y-%m-%d %H"))
            out.append(FoilScan(p, element, t, f"{element} foil {m.group(1)} (shipped)"))
    return sorted(out, key=lambda f: f.date, reverse=True)


def pick_foil_scan(scans: Sequence[FoilScan], scan_time: Optional[float]) -> Optional[FoilScan]:
    """The calibration in force when the scan was taken: the newest foil scan
    made before it (or up to a day after); the oldest one if all are later."""
    if not scans:
        return None
    if scan_time is None:
        return scans[0]
    before = [f for f in scans if f.date <= scan_time + 86400]
    return before[0] if before else scans[-1]


def read_foil(path: str) -> Tuple[np.ndarray, np.ndarray]:
    """(energy eV, counts) of a foil scan file (text or .npy, keV or eV)."""
    from .io import load_reference
    return load_reference(path)


def foil_edge(e: np.ndarray, counts: np.ndarray, near: Optional[float] = None,
              frac: float = 0.5) -> float:
    """Recorded energy of the foil's edge, defined like the tabulated E0: the
    first inflection point of the rise of −ln(counts), i.e. the first local
    maximum of the derivative reaching `frac` of the largest one (Ni, Co, Cu
    foils have two derivative peaks of similar height a few eV apart — taking
    the largest would jump between them from scan to scan). Lightly smoothed,
    on a 0.25 eV grid. `near`: only look from 10 eV below to MAX_OFFSET eV
    above it (the tabulated edge) — keeps post-edge oscillations out."""
    e = np.asarray(e, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        mu = -np.log(np.asarray(counts, float))
    ok = np.isfinite(mu)
    e, mu = e[ok], mu[ok]
    g = np.arange(e[0], e[-1], 0.25)
    d = np.gradient(gaussian_filter1d(np.interp(g, e, mu), 4), g)
    if near is not None:
        win = (g >= near - 10) & (g <= near + MAX_OFFSET)
        if win.sum() > 4:
            d = np.where(win, d, -np.inf)
    top = d.max()
    peaks = np.flatnonzero((d[1:-1] >= d[:-2]) & (d[1:-1] > d[2:]) & (d[1:-1] >= frac * top)) + 1
    i = int(peaks[0]) if peaks.size else int(np.argmax(d))
    return float(g[i])


@dataclass
class Calibration:
    offset: float                  # eV, subtracted from the recorded energies
    element: str = ""
    recorded_edge: float = float("nan")
    source: str = ""               # foil-scan file, or "manual"

    def describe(self) -> str:
        if self.source == "manual" or not self.element:
            return f"recorded energy − {self.offset:.2f} eV (set by hand)"
        return (f"recorded energy − {self.offset:.2f} eV: {self.element} foil scan "
                f"{os.path.basename(self.source)} has its edge at {self.recorded_edge:.1f} eV, "
                f"tabulated {self.element} {EDGE_NAME[self.element]} edge {EDGES[self.element]:.1f} eV")


def from_foil(path: str, element: str) -> Calibration:
    e, c = read_foil(path)
    edge = foil_edge(e, c, near=EDGES[element])
    return Calibration(edge - EDGES[element], element, edge, path)


def auto(e_min: float, e_max: float, scan_time: Optional[float] = None,
         dirs: Optional[Sequence[str]] = None, bundled: bool = True) -> Optional[Calibration]:
    """Calibration for a scan from its recorded energy range: element from
    the range, foil scan in force at scan_time. None if there is none."""
    el = guess_element(e_min, e_max)
    if el is None:
        return None
    f = pick_foil_scan(foil_scans(el, dirs, bundled), scan_time)
    if f is None:
        return None
    try:
        return from_foil(f.path, el)
    except (OSError, ValueError):
        return None
