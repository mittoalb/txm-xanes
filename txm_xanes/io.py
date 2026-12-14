"""Reading XANES 2D scans, 3D XANES volume series and reference spectra.

XANES 2D files (written by the XANES 2D GUI, and by pystream's DataMap):

  /exchange/data        (N, H, W)  sample images, one per energy
  /exchange/data_flat   (M, H, W)  reference (flat) images
  /exchange/flat_index  (N,)       optional: data_flat index for each image
                                   (present when references were taken only
                                   every k-th energy; otherwise M == N, 1:1)
  /exchange/energy      (N,)       energies, eV

3D XANES: one tomography scan per energy, reconstructed (tomocupy) into one
file per energy, <prefix>_<scan number>_rec.h5:

  /exchange/data        (Z, Y, X)  float32 reconstructed absorption
  /measurement/instrument/monochromator/energy   (1,) keV, copied from the
                                   raw scan (also read from the raw file
                                   <prefix>_<n>.h5 next to the _rec folder)

Volumes are ~100 GB at full size, so they are read cropped and binned.
"""

from __future__ import annotations

import glob
import os
import re
from dataclasses import dataclass, field
from typing import Callable, List, Optional, Sequence, Tuple

import h5py
import numpy as np


@dataclass
class Scan:
    path: str
    energy: np.ndarray            # (N,) eV, increasing — calibrated if
                                  # energy_offset ≠ 0 (see set_energy_offset)
    od: np.ndarray                # (N, H, W) or (N, Z, Y, X) float32 absorption.
                                  # 2D: flat-field corrected -ln(I/I0), each
                                  # image ÷ its own reference (computed BEFORE
                                  # any shift). 3D: reconstructed absorption.
    raw: Optional[np.ndarray] = None   # 2D only: (N, H, W) raw intensity I (- dark)
    flat_index: Optional[np.ndarray] = None  # (N,) reference used per image
    binning: int = 1
    dark: float = 0.0
    shifts: Optional[np.ndarray] = None    # (N, ndim) applied by registration
                                           # (dy, dx) or (dz, dy, dx), binned px
    info: dict = field(default_factory=dict)
    energy_offset: float = 0.0    # eV subtracted from the recorded energies
                                  # (foil calibration, see calibration.py)
    use: Optional[np.ndarray] = None  # (N,) bool: energies used in spectra and
                                      # maps (False = excluded, e.g. noise only)

    def __post_init__(self):
        if self.use is None or len(self.use) != len(self.energy):
            self.use = np.ones(len(self.energy), bool)
        else:
            self.use = np.asarray(self.use, bool)

    @property
    def recorded_energy(self) -> np.ndarray:
        """Energies as recorded in the data files (mono set points)."""
        return self.energy + self.energy_offset

    def set_energy_offset(self, offset: float) -> None:
        """energy = recorded energy − offset (0 = as recorded)."""
        rec = self.recorded_energy
        self.energy_offset = float(offset)
        self.energy = rec - self.energy_offset

    @property
    def n(self) -> int:
        return len(self.energy)

    @property
    def ndim(self) -> int:
        """Spatial dimensions: 2 (images) or 3 (volumes)."""
        return self.od.ndim - 1

    @property
    def is3d(self) -> bool:
        return self.ndim == 3


def _bin2d(img: np.ndarray, b: int) -> np.ndarray:
    if b <= 1:
        return img
    h, w = (img.shape[0] // b) * b, (img.shape[1] // b) * b
    return img[:h, :w].reshape(h // b, b, w // b, b).mean(axis=(1, 3))


def load_scan(path: str, binning: int = 1, dark: float = 0.0,
              progress: Optional[Callable[[int, int], None]] = None,
              stop: Optional[Callable[[], bool]] = None) -> Scan:
    """Read a XANES 2D file.

    Returns both the raw images I = data - dark and the flat-field corrected
    absorption OD = -ln(I / I0), where I0 = flat - dark is each image's own
    reference (flat_index; the reference with the same index in older
    files). The correction is done here, in camera coordinates, before any
    registration: the reference is the beam profile, which does not move
    with the sample. Pixels where either value is <= 0 give NaN.
    """
    with h5py.File(path, "r") as f:
        if "exchange/data" not in f or "exchange/data_flat" not in f:
            raise ValueError(f"{os.path.basename(path)} is not a XANES 2D file "
                             "(needs /exchange/data and /exchange/data_flat)")
        data, flat = f["exchange/data"], f["exchange/data_flat"]
        energy = np.asarray(f["exchange/energy"][:], dtype=float) \
            if "exchange/energy" in f else np.arange(data.shape[0], dtype=float)
        # A stopped scan can have one more image than energies (or the
        # reverse); keep only complete energy points.
        n = min(data.shape[0], len(energy))
        if "exchange/flat_index" in f:
            fidx = np.asarray(f["exchange/flat_index"][:n], dtype=int)
            n = min(n, len(fidx))
        else:
            fidx = np.minimum(np.arange(n), flat.shape[0] - 1)
        if n == 0:
            raise ValueError("the file has no complete energy points")

        info = {k: (v.decode() if isinstance(v, bytes) else v)
                for k, v in f.attrs.items() if k != "scan_config"}
        info["n_flats"] = int(flat.shape[0])
        # Pixel size recorded at scan time (32id:TXMOptics:ImagePixelSize) —
        # shown for reference only; it is not always right.
        zp = f.get("measurement/instrument/zone_plate_and_optics")
        if zp is not None and "image_pixel_size_nm" in zp.attrs:
            try:
                info["file_pixel_nm"] = float(zp.attrs["image_pixel_size_nm"])
            except (TypeError, ValueError):
                pass

        flats = {}                       # cache: a reference may serve many images
        out = raw = None
        for i in range(n):
            if stop and stop():
                raise InterruptedError
            j = int(fidx[i])
            if j not in flats:
                flats[j] = _bin2d(flat[j].astype(np.float32) - dark, binning)
            d = _bin2d(data[i].astype(np.float32) - dark, binning)
            with np.errstate(divide="ignore", invalid="ignore"):
                od = -np.log(d / flats[j])
            od[~np.isfinite(od)] = np.nan
            if out is None:
                out = np.empty((n,) + od.shape, dtype=np.float32)
                raw = np.empty((n,) + od.shape, dtype=np.float32)
            out[i] = od
            raw[i] = d
            if progress:
                progress(i + 1, n)

    order = np.argsort(energy[:n], kind="stable")
    fidx = np.asarray(fidx[:n])
    if np.any(order != np.arange(n)):
        out, raw, energy, fidx = out[order], raw[order], energy[:n][order], fidx[order]
    return Scan(path=path, energy=energy[:n].copy(), od=out, raw=raw,
                flat_index=fidx, binning=binning, dark=dark, info=info)


def save_aligned(scan: Scan, path: str) -> None:
    """Write the (aligned) stacks and energies to HDF5: data_od (absorption)
    and, for 2D scans, data_raw (raw intensity, same shifts). The file can
    be opened again with load_aligned / the GUI."""
    with h5py.File(path, "w") as f:
        stacks = [("data_od", scan.od)] + ([("data_raw", scan.raw)] if scan.raw is not None else [])
        for name, arr in stacks:
            if scan.is3d:     # one chunk per slice (HDF5 chunks must be < 4 GB)
                f.create_dataset(f"exchange/{name}", data=arr, chunks=(1, 1) + arr.shape[2:])
            else:
                f.create_dataset(f"exchange/{name}", data=arr,
                                 chunks=(1,) + arr.shape[1:], compression="gzip",
                                 compression_opts=3)
        f["exchange/data_od"].attrs["content"] = (
            "reconstructed absorption, one volume per energy" if scan.is3d
            else "-ln(I/I0), each image ÷ its own reference")
        if scan.raw is not None:
            f["exchange/data_raw"].attrs["content"] = "raw intensity I (minus dark), not flat-field corrected"
        f["exchange/energy"] = scan.energy
        f["exchange/energy"].attrs["units"] = "eV"
        # energy = recorded − energy_offset: kept so the file is not
        # calibrated a second time when opened again
        f["exchange/energy"].attrs["energy_offset"] = scan.energy_offset
        f["exchange/energy"].attrs["calibration"] = scan.info.get("calibration", "")
        f["exchange/use"] = np.asarray(scan.use, np.uint8)
        f["exchange/use"].attrs["content"] = "1 = energy used, 0 = excluded (noise only or by hand)"
        if scan.shifts is not None:
            f["registration/shifts"] = scan.shifts
            f["registration/shifts"].attrs["columns"] = \
                "dz, dy, dx (voxels, binned)" if scan.is3d else "dy, dx (pixels, binned)"
        if scan.info.get("nonrigid"):
            f.require_group("registration").attrs["nonrigid"] = \
                "; ".join(scan.info["nonrigid"]) + " (data warped; shifts are the rigid part)"
        f.attrs["source"] = scan.path
        f.attrs["binning"] = scan.binning
        f.attrs["dark"] = scan.dark
        if "crop" in scan.info:
            f.attrs["crop"] = np.asarray(scan.info["crop"])
        if scan.info.get("inverted"):
            f["exchange/data_od"].attrs["sign"] = "multiplied by -1 at load (reconstruction was negative)"
        f.attrs["content"] = ("XANES 3D volumes" if scan.is3d else "XANES 2D stacks") + \
            " aligned by txm-xanes"


def load_aligned(path: str, progress=None, stop=None) -> Scan:
    """Open a file written by save_aligned (2D or 3D)."""
    with h5py.File(path, "r") as f:
        d = f["exchange/data_od"]
        n = d.shape[0]
        od = np.empty(d.shape, np.float32)
        for i in range(n):
            if stop and stop():
                raise InterruptedError
            od[i] = d[i]
            if progress:
                progress(i + 1, n)
        raw = f["exchange/data_raw"][:] if "exchange/data_raw" in f else None
        energy = np.asarray(f["exchange/energy"][:], float)
        ea = f["exchange/energy"].attrs
        shifts = f["registration/shifts"][:] if "registration/shifts" in f else None
        use = f["exchange/use"][:].astype(bool) if "exchange/use" in f else None
        info = {"use_saved": use is not None, "aligned_file": True, "source": str(f.attrs.get("source", ""))}
        if "energy_offset" in ea:       # written by a version that knows calibration
            info["energy_offset_saved"] = float(ea["energy_offset"])
            if ea.get("calibration", ""):
                info["calibration"] = str(ea["calibration"])
        if "crop" in f.attrs:
            info["crop"] = tuple(int(v) for v in f.attrs["crop"])
        if "registration" in f and "nonrigid" in f["registration"].attrs:
            info["nonrigid"] = [str(f["registration"].attrs["nonrigid"])]
        return Scan(path=path, energy=energy, od=od, raw=raw,
                    binning=int(f.attrs.get("binning", 1)), dark=float(f.attrs.get("dark", 0.0)),
                    shifts=shifts, info=info,
                    energy_offset=info.get("energy_offset_saved", 0.0), use=use)


def file_kind(path: str) -> str:
    """'xanes2d' (images + references), 'aligned' (save_aligned output),
    'recon' (one reconstructed volume), 'tomo' (raw tomography scan) or
    'unknown'."""
    try:
        with h5py.File(path, "r") as f:
            if "exchange/data_od" in f:
                return "aligned"
            if "exchange/data_flat" in f:
                return "xanes2d"
            if "exchange/data_white" in f:
                return "tomo"
            if "exchange/data" in f and f["exchange/data"].ndim == 3:
                return "recon"
    except OSError:
        pass
    return "unknown"


# ── 3D XANES: series of reconstructed volumes ───────────────────────────────

ENERGY_PATHS = ("measurement/instrument/monochromator/energy", "exchange/energy")
_REC_RE = re.compile(r"^(?P<prefix>.*)_(?P<num>\d+)_rec\.h5$")


@dataclass
class Volume:
    path: str
    energy: float                  # eV
    shape: Tuple[int, int, int]    # (Z, Y, X)
    number: int = -1               # scan number from the file name


def _energy_ev(v) -> float:
    v = float(np.ravel(v)[0])
    return v * 1000.0 if v < 100 else v           # keV → eV


def _raw_file_for(rec_path: str) -> str:
    """<dir>_rec/<name>_rec.h5 → <dir>/<name>.h5 (where tomocupy reads it)."""
    d, b = os.path.split(os.path.abspath(rec_path))
    name = b[:-len("_rec.h5")] + ".h5" if b.endswith("_rec.h5") else b
    raw_dir = d[:-len("_rec")] if d.endswith("_rec") else d
    return os.path.join(raw_dir, name)


def volume_info(path: str) -> Tuple[Optional[Volume], str]:
    """(Volume, "") or (None, reason it can't be used)."""
    m = _REC_RE.match(os.path.basename(path))
    num = int(m.group("num")) if m else -1
    try:
        with h5py.File(path, "r") as f:
            if "exchange/data" not in f or f["exchange/data"].ndim != 3:
                return None, "no 3D /exchange/data"
            d = f["exchange/data"]
            if d.id.get_storage_size() == 0:
                return None, "reconstruction not written (empty)"
            shape = tuple(int(x) for x in d.shape)
            e = next((_energy_ev(f[p][()]) for p in ENERGY_PATHS if p in f), None)
    except OSError as ex:
        return None, f"cannot open ({ex})"
    if e is None:
        raw = _raw_file_for(path)
        try:
            with h5py.File(raw, "r") as f:
                e = next((_energy_ev(f[p][()]) for p in ENERGY_PATHS if p in f), None)
        except OSError:
            pass
    if e is None or not np.isfinite(e):
        return None, "no energy recorded"
    return Volume(path, e, shape, num), ""


def find_series(path: str) -> List[str]:
    """All files of the series `path` belongs to: <prefix>_<n>_rec.h5 in the
    same folder (just `path` if the name does not follow that pattern)."""
    m = _REC_RE.match(os.path.basename(path))
    if not m:
        return [path]
    d = os.path.dirname(os.path.abspath(path))
    pre = m.group("prefix")
    out = []
    for p in glob.glob(os.path.join(glob.escape(d), glob.escape(pre) + "_*_rec.h5")):
        mm = _REC_RE.match(os.path.basename(p))
        if mm and mm.group("prefix") == pre:
            out.append(p)
    return sorted(out)


def scan_series(paths: Sequence[str]) -> Tuple[List[Volume], List[str]]:
    """Usable volumes sorted by energy, and notes about the files left out:
    not written, no energy, a different size than the rest, or an energy
    measured twice (the later scan is kept — usually a repeat)."""
    vols, notes = [], []
    for p in paths:
        v, why = volume_info(p)
        if v is None:
            notes.append(f"{os.path.basename(p)}: {why}")
        else:
            vols.append(v)
    if not vols:
        return [], notes
    shapes = [v.shape for v in vols]
    common = max(set(shapes), key=shapes.count)
    for v in [v for v in vols if v.shape != common]:
        notes.append(f"{os.path.basename(v.path)}: size {v.shape} differs from {common}")
    vols = [v for v in vols if v.shape == common]
    by_e = {}
    for v in sorted(vols, key=lambda v: (v.number, v.path)):
        k = round(v.energy, 2)
        if k in by_e:
            notes.append(f"{os.path.basename(by_e[k].path)}: same energy {v.energy:.2f} eV as "
                         f"{os.path.basename(v.path)} (kept the later one)")
        by_e[k] = v
    return sorted(by_e.values(), key=lambda v: v.energy), notes


def read_preview(path: str, step: int = 4, z: Optional[int] = None,
                 y: Optional[int] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Quick look at one volume: the XY slice at z and the XZ slice at y
    (middle by default), every `step`-th voxel. Zeros (outside the
    reconstruction circle) become NaN."""
    with h5py.File(path, "r") as f:
        d = f["exchange/data"]
        nz, ny, nx = d.shape
        z = nz // 2 if z is None else int(np.clip(z, 0, nz - 1))
        y = ny // 2 if y is None else int(np.clip(y, 0, ny - 1))
        xy = np.asarray(d[z, ::step, ::step], np.float32)
        xz = np.asarray(d[::step, y, ::step], np.float32)
    for a in (xy, xz):
        a[a == 0] = np.nan
    return xy, xz


def _bin_nd(a: np.ndarray, b: int) -> np.ndarray:
    """Mean over b×b(×b) blocks ignoring NaN (shape must be multiples of b)."""
    if b <= 1:
        return a
    shp = []
    for s in a.shape:
        shp += [s // b, b]
    with np.errstate(invalid="ignore"), _quiet():
        return np.nanmean(a.reshape(shp), axis=tuple(range(1, 2 * a.ndim, 2))).astype(np.float32)


class _quiet:
    """Silence 'Mean of empty slice' warnings (all-NaN blocks → NaN)."""
    def __enter__(self):
        import warnings
        self._w = warnings.catch_warnings()
        self._w.__enter__()
        warnings.simplefilter("ignore", RuntimeWarning)

    def __exit__(self, *a):
        self._w.__exit__(*a)


def crop_for_binning(crop: Sequence[int], shape: Sequence[int], b: int) -> Tuple[int, ...]:
    """Clip (z0, z1, y0, y1, x0, x1) to the volume and shorten each range to
    a multiple of the binning."""
    out = []
    for k, n in enumerate(shape):
        lo = int(np.clip(crop[2 * k], 0, n))
        hi = int(np.clip(crop[2 * k + 1], lo, n))
        hi = lo + ((hi - lo) // b) * b
        if hi <= lo:
            raise ValueError("the crop is smaller than the binning")
        out += [lo, hi]
    return tuple(out)


def read_volume(path: str, crop: Sequence[int], binning: int = 1,
                stop: Optional[Callable[[], bool]] = None,
                block_bytes: int = 256 << 20) -> np.ndarray:
    """One reconstructed volume, cropped (full-resolution z0, z1, y0, y1, x0,
    x1, already multiples of `binning`) and binned. Zeros → NaN.

    Reads whole rows (all X) and crops in memory: in a contiguous dataset
    rows y0..y1 of a slice are one byte range, while an X-cropped read
    turns into one small request per row — several times slower on NFS."""
    z0, z1, y0, y1, x0, x1 = crop
    b = binning
    out = np.empty(((z1 - z0) // b, (y1 - y0) // b, (x1 - x0) // b), np.float32)
    with h5py.File(path, "r") as f:
        d = f["exchange/data"]
        slice_bytes = (y1 - y0) * d.shape[2] * 4
        block = max(b, (block_bytes // max(1, slice_bytes)) // b * b)
        for z in range(z0, z1, block):
            if stop and stop():
                raise InterruptedError
            ze = min(z1, z + block)
            a = np.asarray(d[z:ze, y0:y1, :], np.float32)[:, :, x0:x1]
            a[a == 0] = np.nan
            out[(z - z0) // b:(ze - z0) // b] = _bin_nd(a, b)
    return out


def _read_volume_job(args):
    """Process-pool entry point (top level so it can be pickled)."""
    path, crop, binning = args
    return read_volume(path, crop, binning)


READ_WORKERS = 4      # parallel files: ~2.7× faster than 1 on the 32-ID NFS


def load_volume_series(vols: Sequence[Volume], crop: Optional[Sequence[int]] = None,
                       binning: int = 1,
                       progress: Optional[Callable[[int, int], None]] = None,
                       stop: Optional[Callable[[], bool]] = None,
                       workers: int = READ_WORKERS, invert: bool = False) -> Scan:
    """A 3D XANES scan from reconstructed volumes (see scan_series): od is
    (N, Z, Y, X) float32. `crop` (z0, z1, y0, y1, x0, x1) in full-resolution
    voxels (default: everything). `workers` volumes are read at the same
    time, in separate processes. Volumes that are all zero / NaN inside the
    crop (a reconstruction that stopped early) are left out and listed in
    info['skipped']. `invert`: multiply by −1, for reconstructions where
    the sample comes out negative (see sign_looks_inverted)."""
    if not vols:
        raise ValueError("no volumes to load")
    shape = vols[0].shape
    crop = crop_for_binning(crop if crop is not None else (0, shape[0], 0, shape[1], 0, shape[2]),
                            shape, binning)
    zs = (crop[1] - crop[0]) // binning, (crop[3] - crop[2]) // binning, (crop[5] - crop[4]) // binning
    od = np.empty((len(vols),) + zs, np.float32)
    n = len(vols)
    if workers > 1 and n > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor, as_completed
        ex = ProcessPoolExecutor(min(workers, n), mp_context=mp.get_context("spawn"))
        try:
            futs = {ex.submit(_read_volume_job, (v.path, crop, binning)): i
                    for i, v in enumerate(vols)}
            for done, fut in enumerate(as_completed(futs)):
                if stop and stop():
                    for f_ in futs:
                        f_.cancel()
                    raise InterruptedError
                od[futs[fut]] = fut.result()
                if progress:
                    progress(done + 1, n)
        finally:
            ex.shutdown(wait=True)
    else:
        for i, v in enumerate(vols):
            od[i] = read_volume(v.path, crop, binning, stop)
            if progress:
                progress(i + 1, n)
    good = np.array([np.isfinite(od[i]).any() for i in range(n)])
    if not good.any():
        raise ValueError("all volumes are empty inside the crop")
    skipped = [f"{os.path.basename(v.path)}: empty inside the crop"
               for v, g in zip(vols, good) if not g]
    keep = [v for v, g in zip(vols, good) if g]
    if not good.all():
        od = od[good]
    if invert:
        for i in range(len(od)):                  # in place, frame by frame
            np.negative(od[i], out=od[i])
    first = keep[0].path
    m = _REC_RE.match(os.path.basename(first))
    name = m.group("prefix") if m else os.path.splitext(os.path.basename(first))[0]
    info = {"crop": crop, "files": [v.path for v in keep], "skipped": skipped,
            "full_shape": shape, "series": name, "inverted": bool(invert)}
    return Scan(path=os.path.join(os.path.dirname(first), name + "_3d.h5"),
                energy=np.array([v.energy for v in keep]), od=od, raw=None,
                binning=binning, info=info)


def sign_looks_inverted(high, low=None) -> bool:
    """True if a reconstruction series should be multiplied by −1 to be
    absorption (some tomocupy settings give the sample negative values).

    `high`, `low`: arrays (or lists of arrays, e.g. the XY and XZ previews)
    of the highest- and lowest-energy volume. Across the edge an absorber's
    signal grows, so the strongest 1 % of voxels of `high` must have
    increased in absolute value: if they are negative *and* got more
    negative, the sign is inverted. Without `low`, or if the edge changes
    them by less than 10 %, it falls back to the shape of the histogram
    (the strongest values clearly — 2× — on the negative side)."""
    def flat(x):
        xs = x if isinstance(x, (list, tuple)) else [x]
        return np.concatenate([np.asarray(a, np.float32).ravel() for a in xs])
    hi = flat(high)
    if low is not None:
        lo = flat(low)
        if lo.shape == hi.shape:
            ok = np.isfinite(hi) & np.isfinite(lo)
            if ok.sum() >= 100:
                h, l_ = hi[ok], lo[ok]
                sel = np.abs(h) >= np.percentile(np.abs(h), 99)
                val, change = np.median(h[sel]), np.median(h[sel] - l_[sel])
                if abs(change) >= 0.1 * abs(val) and np.sign(change) == np.sign(val):
                    return bool(val < 0)
    v = hi[np.isfinite(hi)]
    if v.size < 100:
        return False
    lo_p, hi_p = np.percentile(v, [0.2, 99.8])
    med = np.median(v)
    return bool((med - lo_p) > 2.0 * (hi_p - med))


def read_estimate(shape: Sequence[int], crop: Sequence[int], n: int, binning: int,
                  workers: int = READ_WORKERS) -> Tuple[float, float, float]:
    """(GB read from disk, GB in memory, rough seconds) for loading n volumes
    with this crop — from measured 32-ID NFS rates (0.33 GB/s one file at a
    time, ~0.85 GB/s with 4 at once)."""
    z0, z1, y0, y1, x0, x1 = crop
    read = n * (z1 - z0) * (y1 - y0) * shape[2] * 4 / 1e9
    mem = n * ((z1 - z0) // binning) * ((y1 - y0) // binning) * ((x1 - x0) // binning) * 4 / 1e9
    rate = 0.33 if workers <= 1 else min(1.0, 0.33 * min(workers, 4) * 0.65)
    return read, mem, read / rate


def load_reference(path: str):
    """Reference spectrum from a 2-column file (energy, intensity).

    Accepts real .npy files and text files (space/comma/tab separated, with
    or without header lines — the XANES GUI 'Calibrated' curves are text
    files with a .npy name). Energies below 100 are taken as keV and
    converted to eV. XDI files (e.g. from the IXAS XAS Data Library) are
    read with their column names, see refs.read_xdi.
    Returns (energy_eV, mu) sorted by energy.
    """
    from . import refs
    if refs.is_xdi(path):
        d = refs.read_xdi(path)
        return d["energy"], d["mu"]
    arr = None
    if path.endswith(".npy"):
        try:
            arr = np.load(path, allow_pickle=False)
        except (ValueError, OSError):
            arr = None
    if arr is None:
        rows = []
        with open(path) as fh:
            for line in fh:
                parts = line.replace(",", " ").replace(";", " ").split()
                try:
                    vals = [float(p) for p in parts]
                except ValueError:
                    continue                    # header / comment line
                if len(vals) >= 2:
                    rows.append(vals[:2])
        arr = np.asarray(rows, dtype=float)
    arr = np.asarray(arr, dtype=float)
    if arr.ndim != 2 or 2 not in arr.shape:
        raise ValueError(f"expected 2 columns (energy, intensity), got shape {arr.shape}")
    if arr.shape[1] != 2 and arr.shape[0] == 2:
        arr = arr.T
    e, mu = arr[:, 0], arr[:, 1]
    if np.nanmax(e) < 100:                      # keV
        e = e * 1000.0
    order = np.argsort(e)
    return e[order], mu[order]


SHIFT_AXES = {2: ("dy_px", "dx_px"), 3: ("dz_px", "dy_px", "dx_px")}


def save_shifts(path: str, energy: np.ndarray, shifts_binned: np.ndarray,
                binning: int, header: Sequence[str] = ()) -> None:
    """Registration shifts as CSV: energy_eV, [dz_px,] dy_px, dx_px in
    FULL-resolution pixels (binned shifts × binning), so they can be reused
    on scans loaded with any binning."""
    full = np.asarray(shifts_binned, float) * binning
    cols = SHIFT_AXES[full.shape[1]]
    with open(path, "w") as fh:
        fh.write("# txm-xanes registration shifts\n")
        fh.write(f"# {', '.join(cols)}: shift applied to each "
                 f"{'volume' if full.shape[1] == 3 else 'image'}, in full-resolution "
                 "pixels (" + ("slices, " if full.shape[1] == 3 else "") + "rows, columns)\n")
        for line in header:
            fh.write(f"# {line}\n")
        fh.write("energy_eV," + ",".join(cols) + "\n")
        for e, row in zip(energy, full):
            fh.write(f"{e:.4f}," + ",".join(f"{v:.4f}" for v in row) + "\n")


def load_shifts(path: str):
    """Read a shifts CSV written by save_shifts. Returns (energy_eV, (N, 2)
    or (N, 3) full-resolution shifts)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            parts = line.strip().split(",")
            if len(parts) < 3:
                continue
            try:
                rows.append([float(p) for p in parts[:4]])
            except ValueError:
                continue                         # header / comment
    if not rows or len({len(r) for r in rows}) != 1:
        raise ValueError(f"no shifts found in {os.path.basename(path)}")
    a = np.array(rows, float)
    order = np.argsort(a[:, 0])
    return a[order, 0], a[order, 1:]


def shifts_for_scan(scan_energy: np.ndarray, binning: int, e_saved: np.ndarray,
                    shifts_full: np.ndarray):
    """Saved full-resolution shifts → shifts for a scan's energies at its
    binning. Energies are matched by linear interpolation; outside the saved
    range the nearest saved value is used. Returns (shifts (N, ndim) in the
    scan's binned pixels, number of scan energies outside the saved range)."""
    out = np.column_stack([np.interp(scan_energy, e_saved, shifts_full[:, k])
                           for k in range(shifts_full.shape[1])]) / float(binning)
    outside = int(np.sum((scan_energy < e_saved[0] - 1e-6) | (scan_energy > e_saved[-1] + 1e-6)))
    return out, outside
