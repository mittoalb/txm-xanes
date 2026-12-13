"""Find frames (energies) that hold only noise.

A frame is "noise only" when it has no image structure: a dead detector
read-out, a closed shutter, a failed reconstruction, a beam dump... Such
frames ruin the spectra and the edge maps, so they are excluded (they can
be included again by hand).

Two scores are computed per frame on a reduced copy (2D: the image; 3D:
the middle z and y slices):

* structure: std of the smoothed frame ÷ std of what the smoothing removed.
  Real images have structure at scales larger than a few pixels; white
  noise has almost none (≈ 0.3 for a 2-pixel gaussian on pure noise).
* similarity: correlation of the smoothed frame with the median frame of
  the series. A sample imaged at another energy still looks like the
  sample (absorption changes, the shape does not).

A frame is flagged when its similarity is far below the series median, or
when it has almost no structure at all (close to pure noise, and well below
the series median). Below the edge the sample has less contrast, so the
structure score alone is not used relative to the median. Empty frames
(no finite value, or constant: e.g. a volume that was never reconstructed)
are always flagged and do not take part in the median.

2D scans also have the raw counts: a frame whose mean intensity is below
INTENSITY_FRAC of the series median had no beam (shutter closed, beam
lost) and is flagged too — after flat-field correction such a frame can
still show a faint pattern.
"""
from typing import Optional, Tuple

import numpy as np
from scipy import ndimage

MAX_SIDE = 256          # frames are reduced to about this size first
STRUCT_ABS = 0.6        # flagged if structure < STRUCT_ABS and < STRUCT_FRAC × median
STRUCT_FRAC = 0.4
CORR_ABS = 0.3          # flagged if similarity < min(CORR_ABS, CORR_FRAC × median)
CORR_FRAC = 0.5
EMPTY = 1e-6            # structure of a constant (empty) frame
INTENSITY_FRAC = 0.1    # flagged if mean raw counts < INTENSITY_FRAC × median


def _reduce(img: np.ndarray) -> np.ndarray:
    img = np.asarray(img, np.float32)
    b = max(1, int(np.ceil(max(img.shape) / MAX_SIDE)))
    if b > 1:
        h, w = (img.shape[0] // b) * b, (img.shape[1] // b) * b
        img = img[:h, :w].reshape(h // b, b, w // b, b).mean(axis=(1, 3))
    bad = ~np.isfinite(img)
    if bad.any():
        img = np.where(bad, np.nanmedian(img) if (~bad).any() else 0.0, img)
    return img


def _planes(stack: np.ndarray, i: int):
    """The 2D planes used to score frame i of a (N, H, W) or (N, Z, Y, X) stack."""
    f = stack[i]
    if f.ndim == 2:
        return [_reduce(f)]
    return [_reduce(f[f.shape[0] // 2]), _reduce(f[:, f.shape[1] // 2])]


def _structure(p: np.ndarray) -> float:
    g = ndimage.gaussian_filter(p, 2.0)
    s_noise = float(np.std(p - g))
    s_sig = float(np.std(g - g.mean()))
    return s_sig / s_noise if s_noise > 0 else (np.inf if s_sig > 0 else 0.0)


def _corr(a: np.ndarray, b: np.ndarray) -> float:
    a, b = a - a.mean(), b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else 0.0


def frame_scores(stack: np.ndarray, raw: Optional[np.ndarray] = None
                 ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(structure, similarity, intensity) per frame, each (N,). intensity =
    mean raw counts ÷ the series median (NaN without raw images)."""
    n = stack.shape[0]
    planes = [_planes(stack, i) for i in range(n)]
    struct = np.array([np.mean([_structure(p) for p in ps]) for ps in planes])
    smooth = [[ndimage.gaussian_filter(p, 4.0) for p in ps] for ps in planes]
    full = [s for s, st in zip(smooth, struct) if st > EMPTY] or smooth
    ref = [np.median(np.stack([s[k] for s in full]), axis=0) for k in range(len(smooth[0]))]
    corr = np.array([np.mean([_corr(s[k], ref[k]) for k in range(len(s))]) for s in smooth])
    level = np.full(n, np.nan)
    if raw is not None:
        m = np.array([np.nanmean(_reduce(raw[i])) for i in range(n)])
        med = np.nanmedian(m) if np.isfinite(m).any() else 0.0
        if med > 0:
            level = m / med
    return struct, corr, level


def noise_frames(stack: np.ndarray, scores=None) -> np.ndarray:
    """Boolean (N,) — True for frames that look like noise only.
    `scores` = frame_scores(stack) if already computed."""
    struct, corr, level = scores if scores is not None else frame_scores(stack)
    struct, corr = np.asarray(struct, float), np.asarray(corr, float)
    dark = np.nan_to_num(np.asarray(level, float), nan=1.0) < INTENSITY_FRAC
    empty = ~(struct > EMPTY)                 # constant / no data (NaN-safe)
    ok = ~empty
    n = int(ok.sum())
    if n < 3:
        return empty | dark
    fin = ok & np.isfinite(struct)
    s_med = np.median(struct[fin]) if fin.any() else np.inf
    c_med = float(np.median(corr[ok]))
    bad = ok & (((struct < STRUCT_ABS) & (struct < STRUCT_FRAC * s_med))
                | (corr < min(CORR_ABS, CORR_FRAC * c_med)))
    if bad.sum() > n // 2:        # most of the series: no reliable reference
        bad[:] = False
    return empty | bad | dark
