"""Registration for XANES stacks of images (2D) or volumes (3D):
sub-pixel phase correlation.

Phase correlation with upsampled-DFT refinement (Guizar-Sicairos et al.,
Opt. Lett. 33, 156 (2008)) — the same method as scikit-image's
phase_cross_correlation, implemented with NumPy / SciPy only. Works in any
number of dimensions; FFTs use scipy.fft in single precision on all cores.

Rigid: one shift per frame (register_stack, apply_shifts). Non-rigid: a
smooth field of local shifts on top of it, measured patch by patch with
the same phase correlation (register_nonrigid, apply_nonrigid).
"""

from __future__ import annotations

import os
import warnings
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from functools import lru_cache
from typing import Callable, Optional, Sequence, Tuple

import numpy as np
from scipy import fft as sfft
from scipy import ndimage


def _upsampled_dft(data, region, factor, offsets):
    """Upsampled DFT of `data` on a `region`×`region` grid around `offsets`."""
    im2pi = 2j * np.pi
    for n_items, ax_offset in list(zip(data.shape, offsets))[::-1]:
        kernel = ((np.arange(region) - ax_offset)[:, None]
                  * np.fft.fftfreq(n_items, factor))
        data = np.tensordot(np.exp(-im2pi * kernel), data, axes=(1, -1))
    return data


def _prepare(img: np.ndarray) -> np.ndarray:
    """NaN-free, zero-mean, Hann-windowed float32 copy (limits edge artefacts)."""
    a = np.array(img, dtype=np.float32)
    bad = ~np.isfinite(a)
    if bad.any():
        a[bad] = np.nanmean(a) if (~bad).any() else 0.0
    a -= a.mean()
    for ax, n in enumerate(a.shape):
        shape = [1] * a.ndim
        shape[ax] = n
        a *= np.hanning(n).astype(np.float32).reshape(shape)
    return a


@lru_cache(maxsize=16)
def _band_weight(shape, smooth: float) -> np.ndarray:
    """Frequency weight for the phase-normalized cross-power spectrum.

    Pure phase correlation weighs all frequencies equally, so pixel noise can
    outvote real structure (pre-edge frames have little contrast). Filtering
    the images first does not help — the normalization undoes it — so the
    band-pass is applied here instead: a Gaussian low-pass (like blurring
    the images by `smooth` px) and a gentle high-pass that ignores slow
    background (beam profile, overall absorption change across the edge)."""
    f2 = np.zeros(shape, np.float32)
    for ax, n in enumerate(shape):
        sh = [1] * len(shape)
        sh[ax] = n
        f2 = f2 + (np.fft.fftfreq(n).astype(np.float32) ** 2).reshape(sh)
    low = np.exp(-2 * (np.pi * smooth) ** 2 * f2)
    f_hp = 1.0 / max(20.0 * smooth, 8.0)
    high = 1.0 - np.exp(-f2 / (2 * f_hp ** 2))
    return low * high


def _search_mask(shape, guess, radius):
    """Boolean mask of correlation-array positions within `radius` px of
    `guess` (both in wrapped shift coordinates)."""
    m = np.ones(shape, bool)
    for ax, (n, g) in enumerate(zip(shape, guess)):
        k = np.arange(n, dtype=float)
        k[k > n // 2] -= n
        d = np.abs(k - g)
        d = np.minimum(d, n - d)
        sh = [1] * len(shape)
        sh[ax] = n
        m &= (d <= radius).reshape(sh)
    return m


def phase_correlation(reference: np.ndarray, moving: np.ndarray,
                      upsample: int = 20, smooth: float = 1.5,
                      guess=None, radius: Optional[float] = None) -> np.ndarray:
    """Shift ((dz,) dy, dx) that, applied to `moving` (scipy.ndimage.shift),
    registers it with `reference`. Precision 1/upsample pixel; `smooth`
    (px) sets the noise filtering (0 = plain phase correlation). With
    `guess` and `radius`, only shifts within `radius` px of `guess` are
    considered."""
    return _phase_correlation_f(_spectrum(reference), moving, upsample, smooth, guess, radius)


def _spectrum(img: np.ndarray, workers: int = -1) -> np.ndarray:
    """FFT of the prepared image (reusable as the reference of many comparisons)."""
    return sfft.fftn(_prepare(img), workers=workers)


def _phase_correlation_f(ref_f: np.ndarray, moving: np.ndarray, upsample: int = 20,
                         smooth: float = 1.5, guess=None,
                         radius: Optional[float] = None, workers: int = -1,
                         parabolic: bool = False) -> np.ndarray:
    """phase_correlation with the reference given as _spectrum(reference).
    `workers`: FFT threads (1 when many small patches run in parallel).
    parabolic: sub-pixel peak from a 3-point parabola per axis (~0.1 px)
    instead of the upsampled DFT — much cheaper, for many small patches."""
    mov_f = sfft.fftn(_prepare(moving), workers=workers)
    cross = ref_f * mov_f.conj()
    del mov_f
    cross /= np.abs(cross) + 1e-12                       # phase only
    if smooth > 0:
        cross *= _band_weight(tuple(cross.shape), float(smooth))
    corr = np.abs(sfft.ifftn(cross, workers=workers))
    if radius is not None:
        corr[~_search_mask(corr.shape, guess if guess is not None else
                           (0,) * corr.ndim, radius)] = -1.0
    shape = np.array(corr.shape)
    ipk = np.unravel_index(np.argmax(corr), corr.shape)
    peak = np.array(ipk, float)
    if parabolic:
        for ax, n in enumerate(corr.shape):
            if n < 3:
                continue
            idx = list(ipk)
            vals = []
            for d in (-1, 0, 1):
                idx[ax] = (ipk[ax] + d) % n
                vals.append(corr[tuple(idx)])
            cm, c0, cp = vals
            den = cm - 2 * c0 + cp
            if cm >= 0 and cp >= 0 and den < 0:          # neighbours not masked out
                peak[ax] += float(np.clip(0.5 * (cm - cp) / den, -0.5, 0.5))
    del corr
    mid = np.fix(shape / 2)
    peak[peak > mid] -= shape[peak > mid]
    if upsample > 1 and not parabolic:
        peak = np.round(peak * upsample) / upsample
        region = int(np.ceil(upsample * 1.5))
        dftshift = np.fix(region / 2.0)
        offsets = dftshift - peak * upsample
        up = _upsampled_dft(cross.conj(), region, upsample, offsets).conj()
        fine = np.array(np.unravel_index(np.argmax(np.abs(up)), up.shape), float)
        peak = peak + (fine - dftshift) / upsample
    return peak


def _half(a: np.ndarray) -> np.ndarray:
    """2× smaller along every axis (mean of 2×2(×2) blocks, NaN ignored)."""
    a = a[tuple(slice(0, (n // 2) * 2) for n in a.shape)]
    shp = []
    for n in a.shape:
        shp += [n // 2, 2]
    axes = tuple(range(1, 2 * a.ndim, 2))
    bad = np.isnan(a)
    if not bad.any():
        return a.reshape(shp).mean(axis=axes, dtype=np.float32)
    total = np.where(bad, 0, a).reshape(shp).sum(axis=axes, dtype=np.float32)
    count = (~bad).reshape(shp).sum(axis=axes)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(count > 0, total / np.maximum(count, 1), np.nan).astype(np.float32)


def pyramid(a: np.ndarray, levels: int):
    """[a, a/2, a/4, ...] with `levels` entries (finest first)."""
    out = [np.asarray(a, np.float32)]
    for _ in range(levels - 1):
        out.append(_half(out[-1]))
    return out


def auto_levels(shape, coarsest: int = 48, max_levels: int = 5) -> int:
    """Number of pyramid levels so that the coarsest level is still about
    `coarsest` px along its shortest axis."""
    n, lv = min(shape), 1
    while lv < max_levels and n // 2 >= coarsest:
        n //= 2
        lv += 1
    return lv


def _window(shape, size):
    """Central window: per axis (lo, hi) of at most `size` px."""
    return [((n - min(n, size)) // 2, (n - min(n, size)) // 2 + min(n, size)) for n in shape]


def phase_correlation_multiscale(reference, moving, upsample: int = 20,
                                 smooth: float = 1.5, levels: Optional[int] = None,
                                 window: Optional[int] = None, radius: float = 3.0,
                                 ref_pyramid=None) -> np.ndarray:
    """Coarse-to-fine phase correlation (same result convention as
    phase_correlation).

    The full search is done on the coarsest level of a 2× pyramid only; each
    finer level refines the doubled estimate within `radius` px, on a
    central window of at most `window` px per axis (moving window offset by
    the current integer estimate). So the expensive full-resolution FFT
    covers only the window — much faster for big images / volumes — and the
    coarse search, done on averaged data, is less easily fooled by noise.
    Sub-pixel refinement (1/upsample) is done on the finest level."""
    ndim = np.ndim(reference)
    if levels is None:
        levels = auto_levels(np.shape(reference))
    if window is None:
        window = 256 if ndim == 2 else 128
    rp = ref_pyramid if ref_pyramid is not None else pyramid(reference, levels)
    mp = pyramid(moving, levels)
    s = phase_correlation(rp[-1], mp[-1], upsample if levels == 1 else 1, smooth)
    for lv in range(levels - 2, -1, -1):
        ref, mov = rp[lv], mp[lv]
        s = s * 2.0
        si = np.round(s).astype(int)
        # windows: ref[w], mov[w - si] (mov(x - s) ≈ ref(x)), clipped to both
        ref_sl, mov_sl = [], []
        for (lo, hi), n_r, n_m, d in zip(_window(ref.shape, window), ref.shape, mov.shape, si):
            lo2, hi2 = max(lo, d, 0), min(hi, n_m + d, n_r)
            if hi2 - lo2 < 8:                       # no overlap left: give up refining
                return s
            ref_sl.append(slice(lo2, hi2))
            mov_sl.append(slice(lo2 - d, hi2 - d))
        res = phase_correlation(ref[tuple(ref_sl)], mov[tuple(mov_sl)],
                                upsample if lv == 0 else 1, smooth,
                                guess=s - si, radius=radius)
        s = si + res
    return s


def region_slices(region, ndim: int):
    """Region as a tuple of slices. Accepts None (everything), slices, or
    bounds (lo0, hi0, lo1, hi1, ...) — e.g. (y0, y1, x0, x1) in 2D."""
    if region is None:
        return (slice(None),) * ndim
    if all(isinstance(r, slice) for r in region):
        return tuple(region)
    if len(region) != 2 * ndim:
        raise ValueError(f"region needs {2 * ndim} bounds for {ndim}D data")
    return tuple(slice(int(region[2 * k]), int(region[2 * k + 1])) for k in range(ndim))


def register_stack(stack: np.ndarray, ref_index: int,
                   region: Optional[Sequence[int]] = None, upsample: int = 20,
                   smooth: float = 1.5, mode: str = "reference",
                   progress: Optional[Callable[[int, int], None]] = None,
                   stop: Optional[Callable[[], bool]] = None,
                   multiscale: bool = True, levels: Optional[int] = None,
                   window: Optional[int] = None,
                   use: Optional[np.ndarray] = None) -> np.ndarray:
    """Shifts (N, ndim) that register every frame (image or volume) to frame
    `ref_index`.

    mode "reference": each frame is compared directly with the reference
    frame. mode "neighbour": each frame is compared with the next one
    towards the reference and the shifts are added up — for scans where the
    image changes a lot across the edge (neighbouring energies look alike),
    at the cost of small errors accumulating.

    `region` = (y0, y1, x0, x1) (2D), (z0, z1, y0, y1, x0, x1) (3D) or a
    tuple of slices restricts the comparison to that part of the frame
    (faster, and avoids areas that change with energy or have no
    structure).

    multiscale (default): coarse-to-fine, see phase_correlation_multiscale
    (`levels`: pyramid levels, None = automatic; `window`: largest window
    per axis at the finer levels). Otherwise one full-resolution phase
    correlation per frame.

    `use` (N,) bool: frames marked False (noise only) are not compared;
    they get the shift of the nearest used frame, and in "neighbour" mode
    the chain skips them."""
    n = stack.shape[0]
    use = np.ones(n, bool) if use is None else np.asarray(use, bool).copy()
    use[ref_index] = True
    sl = region_slices(region, stack.ndim - 1)
    if multiscale:
        lv = levels if levels is not None else auto_levels(stack[0][sl].shape)

        def corr(a, b, ref_pyr=None):
            return phase_correlation_multiscale(a, b, upsample, smooth, lv, window,
                                                ref_pyramid=ref_pyr)
    else:
        def corr(a, b, ref_pyr=None):
            return phase_correlation(a, b, upsample, smooth)
    shifts = np.zeros((n, stack.ndim - 1))
    done = 0
    if mode == "neighbour":
        # walk outwards from the reference in both directions
        for order in (range(ref_index - 1, -1, -1), range(ref_index + 1, n)):
            j = ref_index                                    # last used frame towards ref
            for i in order:
                if stop and stop():
                    raise InterruptedError
                if use[i]:
                    shifts[i] = shifts[j] + corr(stack[j][sl], stack[i][sl])
                    j = i
                else:
                    shifts[i] = shifts[j]
                done += 1
                if progress:
                    progress(done, n - 1)
        return shifts
    ref = stack[ref_index][sl]
    ref_pyr = pyramid(ref, lv) if multiscale else None       # built once
    for i in range(n):
        if stop and stop():
            raise InterruptedError
        if i != ref_index and use[i]:
            shifts[i] = corr(ref, stack[i][sl], ref_pyr)
        if progress:
            progress(i + 1, n)
    good = np.flatnonzero(use)
    for i in np.flatnonzero(~use):                           # nearest used frame
        shifts[i] = shifts[good[np.argmin(np.abs(good - i))]]
    return shifts


def apply_shifts(stack: np.ndarray, shifts: np.ndarray,
                 progress: Optional[Callable[[int, int], None]] = None) -> None:
    """Shift every frame in place (linear interpolation; edges repeat).
    Invalid (NaN) pixels move with the frame and stay NaN."""
    n = stack.shape[0]
    for i in range(n):
        if np.any(shifts[i]):
            sh = tuple(shifts[i])
            frame = stack[i]
            bad = ~np.isfinite(frame)
            if bad.any():
                frame = frame.copy()
                frame[bad] = np.nanmedian(frame) if (~bad).any() else 0.0
            out = ndimage.shift(frame, sh, order=1, mode="nearest")
            if bad.any():
                out[ndimage.shift(bad, sh, order=0, mode="nearest")] = np.nan
            stack[i] = out
        if progress:
            progress(i + 1, n)


# ── non-rigid registration ──────────────────────────────────────────────
#
# Translation alone cannot follow a sample that deforms or rotates a little
# between energies (thermal drift of a holder, a particle that settles, a
# slight change of magnification). Non-rigid registration measures, after
# the rigid shift, a local shift in overlapping patches with the same phase
# correlation (so it copes with the absorption change across the edge),
# discards patches without structure and outliers, smooths the resulting
# field and warps each frame with it — rigid shift and local field in one
# interpolation.

@dataclass
class Grid:
    """Patch centres of a displacement field: per axis, first centre, step
    between centres and number of centres (full-frame pixel coordinates)."""
    start: Tuple[float, ...]
    step: Tuple[float, ...]
    count: Tuple[int, ...]


@dataclass
class NonRigid:
    """Result of register_nonrigid.

    shifts (N, ndim): rigid shift of every frame (as register_stack).
    fields (N, *grid.count, ndim): local shift on top of it at every patch
    centre, same convention (applied to the frame, registers it with the
    reference). valid (N, *grid.count) bool: patches actually measured (the
    others were filled in from their neighbours)."""
    shifts: np.ndarray
    fields: np.ndarray
    valid: np.ndarray
    grid: Grid
    patch: Tuple[int, ...]

    def local_size(self) -> np.ndarray:
        """(N,) largest local shift of each frame (px)."""
        n = len(self.fields)
        return np.sqrt((self.fields.reshape(n, -1, self.fields.shape[-1]) ** 2).sum(-1)).max(1)

    def local_rms(self) -> np.ndarray:
        """(N,) rms local shift of each frame (px)."""
        n = len(self.fields)
        return np.sqrt((self.fields.reshape(n, -1, self.fields.shape[-1]) ** 2).sum(-1).mean(1))


def patch_grid(shape, patch, region=None) -> Tuple[Grid, Tuple[int, ...]]:
    """Grid of half-overlapping patches of `patch` px (int, or one per axis)
    covering `region` (default: the whole frame). Along an axis shorter than
    the patch, a single patch covers it all."""
    sl = region_slices(region, len(shape))
    if np.ndim(patch) == 0:
        patch = (int(patch),) * len(shape)
    start, step, count, sizes = [], [], [], []
    for s, n, p in zip(sl, shape, patch):
        lo, hi, _ = s.indices(n)
        p = max(4, min(int(p), hi - lo))
        k = max(1, int(np.ceil((hi - lo - p) / (p / 2))) + 1)
        st = (hi - lo - p) / (k - 1) if k > 1 else 0.0
        start.append(lo + p / 2.0)
        step.append(float(st))
        count.append(k)
        sizes.append(p)
    return Grid(tuple(start), tuple(step), tuple(count)), tuple(sizes)


def _patch_slices(grid: Grid, patch, idx):
    return tuple(slice(int(round(c - p / 2.0 + i * s)), int(round(c - p / 2.0 + i * s)) + p)
                 for c, s, p, i in zip(grid.start, grid.step, patch, idx))


def _structure(a: np.ndarray, smooth: float) -> float:
    """Contrast of a patch at the scale registration uses (std of the
    band-passed patch; NaN treated as the mean)."""
    a = np.where(np.isfinite(a), a, np.nanmean(a) if np.isfinite(a).any() else 0.0)
    g = ndimage.gaussian_filter(a, max(smooth, 0.5))
    return float(np.std(g - ndimage.gaussian_filter(a, max(8.0, 4 * smooth))))


def _clean_field(field: np.ndarray, valid: np.ndarray, sigma: float,
                 outlier: float, max_shift: float) -> Tuple[np.ndarray, np.ndarray]:
    """Drop outliers (more than `outlier` px from the median of the valid
    neighbours), fill missing patches from the nearest valid one, smooth
    (Gaussian of `sigma` patch spacings) and limit to `max_shift` px."""
    ndim = field.shape[-1]
    valid = valid & np.isfinite(field).all(-1)
    if valid.sum() >= 3 and outlier > 0:
        f = np.where(valid[..., None], field, np.nan)
        med = np.empty_like(field)
        foot = np.ones((3,) * valid.ndim, bool)
        with warnings.catch_warnings():             # all-NaN neighbourhoods → NaN
            warnings.simplefilter("ignore", RuntimeWarning)
            for c in range(ndim):
                med[..., c] = ndimage.generic_filter(f[..., c], np.nanmedian, footprint=foot,
                                                     mode="nearest")
        dev = np.sqrt(np.nansum((field - med) ** 2, -1))
        valid = valid & ~(np.isfinite(dev) & (dev > outlier))
    if not valid.any():
        return np.zeros_like(field), valid
    out = field.copy()
    if not valid.all():
        idx = ndimage.distance_transform_edt(~valid, return_distances=False, return_indices=True)
        out = out[tuple(idx)]
    if sigma > 0:
        for c in range(ndim):
            out[..., c] = ndimage.gaussian_filter(out[..., c], sigma, mode="nearest")
    norm = np.sqrt((out ** 2).sum(-1, keepdims=True))
    out = np.where(norm > max_shift, out * (max_shift / np.maximum(norm, 1e-12)), out)
    return out, valid


def _filled(frame: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """(frame with NaN → median, NaN mask)."""
    bad = ~np.isfinite(frame)
    if bad.any():
        frame = np.where(bad, np.nanmedian(frame) if (~bad).any() else 0.0, frame)
    return frame, bad


def register_nonrigid(stack: np.ndarray, ref_index: int, shifts: Optional[np.ndarray] = None,
                      patch=None, max_shift: Optional[float] = None, field_smooth: float = 1.0,
                      outlier: float = 1.5, upsample: int = 10, smooth: float = 1.5,
                      region: Optional[Sequence[int]] = None, min_valid: float = 0.7,
                      min_structure: float = 0.25, parabolic: bool = True,
                      progress: Optional[Callable[[int, int], None]] = None,
                      stop: Optional[Callable[[], bool]] = None,
                      use: Optional[np.ndarray] = None) -> NonRigid:
    """Local displacement fields that, on top of the rigid `shifts`
    (register_stack; zeros if None), register every frame with frame
    `ref_index`. The frames themselves are not changed (see apply_nonrigid).

    patch: patch size in px (default 128 for images, 48 for volumes;
    half-overlapping, inside `region` if given). max_shift: largest local
    shift searched for, px (default patch / 4). A patch is measured only if
    at least `min_valid` of it is data (not NaN) and its contrast is at
    least `min_structure` × the median contrast of the reference patches
    (empty background gives random shifts). field_smooth: smoothing of the
    field in patch spacings. outlier: px from the neighbours' median above
    which a patch is rejected. parabolic (default): sub-pixel peak by a
    parabola fit, ~0.1 px, plenty for a field that is smoothed anyway and
    several times faster; False: upsampled DFT at 1/upsample px. `use` (N,)
    bool: frames marked False get the field of the nearest used frame."""
    n, shape = stack.shape[0], stack.shape[1:]
    ndim = len(shape)
    shifts = np.zeros((n, ndim)) if shifts is None else np.asarray(shifts, float)
    use = np.ones(n, bool) if use is None else np.asarray(use, bool).copy()
    use[ref_index] = True
    if patch is None:
        patch = 128 if ndim == 2 else 48
    grid, psize = patch_grid(shape, patch, region)
    if max_shift is None:
        max_shift = max(1.0, min(psize) / 4.0)
    ref = stack[ref_index]
    cells = list(np.ndindex(*grid.count))
    pool = ThreadPoolExecutor(min(16, os.cpu_count() or 1))   # FFTs release the GIL

    def ref_contrast(c):
        p = ref[_patch_slices(grid, psize, c)]
        return _structure(p, smooth) if np.isfinite(p).mean() >= min_valid else 0.0

    try:
        contrast = np.zeros(grid.count)
        for c, v in zip(cells, pool.map(ref_contrast, cells)):
            contrast[c] = v
        good_c = contrast[contrast > 0]
        floor = min_structure * np.median(good_c) if good_c.size else np.inf
        ok = [c for c in cells if 0 < contrast[c] >= floor]
        ref_f = dict(zip(ok, pool.map(
            lambda c: _spectrum(ref[_patch_slices(grid, psize, c)], workers=1), ok)))
        fields = np.zeros((n,) + grid.count + (ndim,))
        valid = np.zeros((n,) + grid.count, bool)
        for i in range(n):
            if stop and stop():
                raise InterruptedError
            if i != ref_index and use[i]:
                frame, bad = _filled(stack[i])
                moved = ndimage.shift(frame, shifts[i], order=1, mode="nearest")
                if bad.any():
                    moved[ndimage.shift(bad, shifts[i], order=0, mode="nearest")] = np.nan

                def local(c):
                    m = moved[_patch_slices(grid, psize, c)]
                    if np.isfinite(m).mean() < min_valid:
                        return None
                    return _phase_correlation_f(ref_f[c], m, upsample, smooth,
                                                guess=(0,) * ndim, radius=max_shift, workers=1,
                                                parabolic=parabolic)

                f = np.full(grid.count + (ndim,), np.nan)
                v = np.zeros(grid.count, bool)
                for c, r in zip(ok, pool.map(local, ok)):
                    if r is not None:
                        f[c], v[c] = r, True
                fields[i], valid[i] = _clean_field(f, v, field_smooth, outlier, max_shift)
            if progress:
                progress(i + 1, n)
    finally:
        pool.shutdown(wait=True)
    good = np.flatnonzero(use)
    for i in np.flatnonzero(~use):
        fields[i] = fields[good[np.argmin(np.abs(good - i))]]
    return NonRigid(shifts, fields, valid, grid, psize)


def _lerp_axis(a: np.ndarray, axis: int, u: np.ndarray) -> np.ndarray:
    """Linear interpolation of `a` along `axis` at fractional indices `u`
    (clipped to the ends: constant beyond the outer samples)."""
    n = a.shape[axis]
    if n == 1:
        return np.repeat(a, len(u), axis=axis)
    u = np.clip(u, 0, n - 1)
    i0 = np.minimum(np.floor(u).astype(int), n - 2)
    w = (u - i0).astype(np.float32)
    sh = [1] * a.ndim
    sh[axis] = len(u)
    w = w.reshape(sh)
    return np.take(a, i0, axis=axis) * (1 - w) + np.take(a, i0 + 1, axis=axis) * w


def displacement(grid: Grid, field: np.ndarray, axes: Sequence[np.ndarray]) -> np.ndarray:
    """Local shift on the pixel grid spanned by the 1D coordinate arrays
    `axes` (one per axis), shape (len(axes[0]), …, ndim): linear between patch
    centres, constant beyond the outer ones. Separable, so cheap."""
    out = np.asarray(field, np.float32)
    for k in range(len(axes) - 1, -1, -1):
        x = np.asarray(axes[k], np.float64)
        u = np.zeros_like(x) if grid.step[k] == 0 else (x - grid.start[k]) / grid.step[k]
        out = _lerp_axis(out, k, u)
    return out


def warp(frame: np.ndarray, shift, grid: Grid, field: np.ndarray,
         block_bytes: int = 64 << 20) -> np.ndarray:
    """frame moved by the rigid `shift` plus the local `field` (linear
    interpolation, edges repeat; NaN pixels move with the frame and stay
    NaN). Works through blocks along the first axis to limit memory."""
    src, bad = _filled(np.asarray(frame, np.float32))
    shape = frame.shape
    out = np.empty(shape, np.float32)
    per_row = int(np.prod(shape[1:])) * 4 * (2 * len(shape) + 2)
    rows = max(1, block_bytes // max(1, per_row))
    tail = [np.arange(s, dtype=np.float32) for s in shape[1:]]
    for a in range(0, shape[0], rows):
        b = min(shape[0], a + rows)
        ax = [np.arange(a, b, dtype=np.float32)] + tail
        x = np.meshgrid(*ax, indexing="ij")
        d = displacement(grid, field, ax)
        src_x = [xk - np.float32(shift[k]) - d[..., k] for k, xk in enumerate(x)]
        del d
        out[a:b] = ndimage.map_coordinates(src, src_x, order=1, mode="nearest")
        if bad.any():
            out[a:b][ndimage.map_coordinates(bad, src_x, order=0, mode="nearest")] = np.nan
    return out


def apply_nonrigid(stack: np.ndarray, result: NonRigid,
                   progress: Optional[Callable[[int, int], None]] = None) -> None:
    """Warp every frame of `stack` in place with result.shifts + result.fields."""
    n = stack.shape[0]
    for i in range(n):
        if np.any(result.fields[i]):
            stack[i] = warp(stack[i], result.shifts[i], result.grid, result.fields[i])
        elif np.any(result.shifts[i]):
            apply_shifts(stack[i:i + 1], result.shifts[i:i + 1])
        if progress:
            progress(i + 1, n)
