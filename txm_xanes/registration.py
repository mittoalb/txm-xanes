"""Registration for XANES stacks of images (2D) or volumes (3D):
sub-pixel phase correlation.

Phase correlation with upsampled-DFT refinement (Guizar-Sicairos et al.,
Opt. Lett. 33, 156 (2008)) — the same method as scikit-image's
phase_cross_correlation, implemented with NumPy / SciPy only. Works in any
number of dimensions; FFTs use scipy.fft in single precision on all cores.
"""

from __future__ import annotations

from typing import Callable, Optional, Sequence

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
    ref_f = sfft.fftn(_prepare(reference), workers=-1)
    mov_f = sfft.fftn(_prepare(moving), workers=-1)
    cross = ref_f * mov_f.conj()
    del ref_f, mov_f
    cross /= np.abs(cross) + 1e-12                       # phase only
    if smooth > 0:
        cross *= _band_weight(cross.shape, smooth)
    corr = np.abs(sfft.ifftn(cross, workers=-1))
    if radius is not None:
        corr[~_search_mask(corr.shape, guess if guess is not None else
                           (0,) * corr.ndim, radius)] = -1.0
    shape = np.array(corr.shape)
    peak = np.array(np.unravel_index(np.argmax(corr), corr.shape), float)
    del corr
    mid = np.fix(shape / 2)
    peak[peak > mid] -= shape[peak > mid]
    if upsample > 1:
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
