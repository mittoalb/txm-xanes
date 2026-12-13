"""Catalogue of the datasets in a beamline data folder (no GUI).

One entry per thing you can analyse:

- XANES 2D file (images + references, any file name, with or without .h5);
- 3D XANES series: tomography scans <sample>_<n>.h5 with the same <sample>
  at two or more energies; their reconstructions are looked up in the recon
  folder (<data folder>_rec by default) as <sample>_<n>_rec.h5;
- aligned stack saved by xanes2d-analysis (2D or 3D);
- reconstructions without their raw scans (when the recon folder itself is
  opened, or the raw files are elsewhere), grouped into series the same way;
- other tomography scans (one energy only) — listed as "Tomography",
  not openable here.

Only HDF5 headers are read (a few ms per file).
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional

import h5py
import numpy as np

from .io import ENERGY_PATHS, _energy_ev

HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"
SKIP_EXT = {".config", ".json", ".txt", ".log", ".csv", ".png", ".jpg", ".tif", ".tiff",
            ".py", ".sh", ".md", ".npy", ".xdi", ".dat"}
_NUM_RE = re.compile(r"^(?P<prefix>.*)_(?P<num>\d+)$")

KIND_LABEL = {"xanes2d": "XANES 2D", "xanes3d": "XANES 3D", "aligned2d": "Aligned 2D",
              "aligned3d": "Aligned 3D", "tomo": "Tomography"}


@dataclass
class Dataset:
    name: str
    kind: str                       # xanes2d | xanes3d | aligned2d | aligned3d | tomo
    path: str                       # what to open (3D: a written reconstruction)
    n_energies: int = 0
    e_min: float = float("nan")     # eV
    e_max: float = float("nan")
    size: str = ""                  # e.g. "3232×2426" or "3232×3232×2426 (x×y×z)"
    status: str = ""
    state: str = "ready"            # ready (green) | partial (orange) | missing (red) | other (grey)
    mtime: float = 0.0
    nbytes: int = 0
    files: List[str] = field(default_factory=list)
    detail: str = ""                # longer status (tooltip)

    @property
    def label(self) -> str:
        return KIND_LABEL.get(self.kind, self.kind)

    @property
    def openable(self) -> bool:
        return self.kind != "tomo" and self.state != "missing"


def is_hdf5(path: str) -> bool:
    """HDF5 by content (some XANES 2D files have no extension)."""
    if os.path.splitext(path)[1].lower() in SKIP_EXT:
        return False
    try:
        with open(path, "rb") as fh:
            return fh.read(8) == HDF5_MAGIC
    except OSError:
        return False


def _energy(f) -> Optional[float]:
    for p in ENERGY_PATHS:
        if p in f:
            try:
                return _energy_ev(f[p][()])
            except (TypeError, ValueError, IndexError):
                pass
    return None


def _xy(shape) -> str:
    return "×".join(str(int(s)) for s in shape[::-1])


_CACHE: Dict[str, tuple] = {}        # path → ((mtime, size), probe result)


def _probe(path: str) -> Optional[dict]:
    """Kind and header facts of one HDF5 file, or None if not a dataset.
    Cached by (modification time, size), so a refresh only re-reads files
    that changed (a reconstruction being written, a scan finishing)."""
    try:
        st = os.stat(path)
    except OSError:
        return None
    key = (st.st_mtime, st.st_size)
    hit = _CACHE.get(path)
    if hit is not None and hit[0] == key:
        return hit[1]
    res = _probe_uncached(path)
    _CACHE[path] = (key, res)
    return res


def _probe_uncached(path: str) -> Optional[dict]:
    try:
        with h5py.File(path, "r") as f:
            if "exchange/data_od" in f:
                d = f["exchange/data_od"]
                e = np.asarray(f["exchange/energy"][:], float) if "exchange/energy" in f else np.array([])
                return {"kind": "aligned3d" if d.ndim == 4 else "aligned2d",
                        "energies": e, "shape": d.shape[1:]}
            if "exchange/data_flat" in f and "exchange/data" in f:
                d = f["exchange/data"]
                e = (np.asarray(f["exchange/energy"][:], float) if "exchange/energy" in f
                     else np.arange(d.shape[0], dtype=float))
                n = min(d.shape[0], len(e))
                return {"kind": "xanes2d", "energies": e[:n], "shape": d.shape[1:]}
            if "exchange/data_white" in f and "exchange/data" in f:
                return {"kind": "tomo", "energy": _energy(f), "shape": f["exchange/data"].shape}
            if "exchange/data" in f and f["exchange/data"].ndim == 3:
                d = f["exchange/data"]
                return {"kind": "recon", "energy": _energy(f), "shape": d.shape,
                        "written": d.id.get_storage_size() > 0}
    except (OSError, KeyError, ValueError):
        return None
    return None


def _recon_state(rec: str) -> Optional[dict]:
    if not os.path.exists(rec):
        return None
    p = _probe(rec)
    return p if p and p["kind"] == "recon" else None


def _series(name: str, members: List[tuple], recon_dir: str, from_recon: bool) -> List[Dataset]:
    """members: [(path, number, probe)] of one prefix. Returns a XANES 3D
    entry when two or more energies are present, else Tomography rows."""
    energies = [m[2].get("energy") for m in members]
    distinct = {round(e, 2) for e in energies if e is not None}
    mt = max(os.path.getmtime(m[0]) for m in members)
    nbytes = sum(os.path.getsize(m[0]) for m in members)
    if len(distinct) < 2:
        out = []
        if from_recon:
            return out
        for path, num, pr in members:
            e = pr.get("energy")
            out.append(Dataset(
                name=os.path.basename(path), kind="tomo", path=path, n_energies=1,
                e_min=e if e else float("nan"), e_max=e if e else float("nan"),
                size=_xy(pr["shape"][1:]) + f" × {pr['shape'][0]} proj.", status="one energy",
                state="other", mtime=os.path.getmtime(path), nbytes=os.path.getsize(path),
                files=[path]))
        return out
    recs = []
    for path, num, pr in members:
        if from_recon:
            recs.append((path, pr))
        else:
            stem = os.path.splitext(os.path.basename(path))[0]
            recs.append((os.path.join(recon_dir, stem + "_rec.h5"),
                         _recon_state(os.path.join(recon_dir, stem + "_rec.h5"))))
    written = [(p, r) for p, r in recs if r is not None and r.get("written")]
    n = len(members)
    exist = sum(1 for _, r in recs if r is not None)
    status = f"{len(written)}/{n} recon"
    detail = (f"{len(written)} of {n} scans reconstructed"
              + (f", {exist - len(written)} empty (reconstruction not written)"
                 if exist > len(written) else "")
              + ("" if from_recon else f", {n - exist} without a reconstruction file"
                 if n > exist else ""))
    state = "ready" if len(written) == n else ("partial" if len(written) >= 2 else "missing")
    if written:
        shapes = [r["shape"] for _, r in written]
        shape = max(set(shapes), key=shapes.count)
        size = _xy(shape) + " (x×y×z)"
    else:
        size = _xy(members[0][2]["shape"][1:]) + f" × {members[0][2]['shape'][0]} proj."
    e = [x for x in energies if x is not None]
    return [Dataset(name=name, kind="xanes3d", path=written[0][0] if written else members[0][0],
                    n_energies=len(distinct), e_min=min(e), e_max=max(e), size=size,
                    status=status, state=state, mtime=mt, nbytes=nbytes,
                    files=[m[0] for m in members], detail=detail)]


def scan_folder(folder: str, recon_folder: Optional[str] = None,
                progress: Optional[Callable[[int, int], None]] = None,
                stop: Optional[Callable[[], bool]] = None) -> List[Dataset]:
    """All datasets in `folder`, newest first. `recon_folder` defaults to
    <folder>_rec (where tomocupy writes)."""
    folder = os.path.abspath(folder)
    recon_dir = recon_folder or folder.rstrip("/") + "_rec"
    names = sorted(os.listdir(folder))
    paths = [os.path.join(folder, n) for n in names if not n.startswith(".")]
    paths = [p for p in paths if os.path.isfile(p)]
    out: List[Dataset] = []
    tomo: Dict[str, list] = {}
    recon: Dict[str, list] = {}
    for i, p in enumerate(paths):
        if stop and stop():
            raise InterruptedError
        if progress:
            progress(i + 1, len(paths))
        if not is_hdf5(p):
            continue
        pr = _probe(p)
        if pr is None:
            continue
        stem = os.path.splitext(os.path.basename(p))[0]
        k = pr["kind"]
        if k in ("xanes2d", "aligned2d", "aligned3d"):
            e = pr["energies"]
            size = _xy(pr["shape"]) + (" (x×y×z)" if k == "aligned3d" else "")
            out.append(Dataset(
                name=os.path.basename(p), kind=k, path=p, n_energies=len(e),
                e_min=float(np.min(e)) if len(e) else float("nan"),
                e_max=float(np.max(e)) if len(e) else float("nan"),
                size=size, status="ready" if len(e) else "no energies",
                state="ready" if len(e) else "missing",
                mtime=os.path.getmtime(p), nbytes=os.path.getsize(p), files=[p]))
        elif k == "tomo":
            m = _NUM_RE.match(stem)
            key, num = (m.group("prefix"), int(m.group("num"))) if m else (stem, -1)
            tomo.setdefault(key, []).append((p, num, pr))
        elif k == "recon":
            s = stem[:-4] if stem.endswith("_rec") else stem
            m = _NUM_RE.match(s)
            key, num = (m.group("prefix"), int(m.group("num"))) if m else (s, -1)
            recon.setdefault(key, []).append((p, num, pr))
    for key, members in tomo.items():
        out += _series(key, sorted(members, key=lambda m: m[1]), recon_dir, False)
    for key, members in recon.items():
        if key not in tomo:
            out += _series(key, sorted(members, key=lambda m: m[1]), recon_dir, True)
    out.sort(key=lambda d: d.mtime, reverse=True)
    return out


def format_bytes(n: int) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1024.0
    return f"{n:.1f} TB"
