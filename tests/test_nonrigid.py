"""Non-rigid registration: rigid shift + smooth local deformation."""
import os
import sys

import h5py
import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from txm_xanes import io, registration   # noqa: E402


def _deform(img, shift, amp):
    """img moved by `shift` plus a smooth sinusoidal deformation of `amp` px."""
    x = np.meshgrid(*[np.arange(n, dtype=float) for n in img.shape], indexing="ij")
    nd = img.ndim
    d = [amp * np.sin(2 * np.pi * x[(k + 1) % nd] / img.shape[(k + 1) % nd]) for k in range(nd)]
    return ndimage.map_coordinates(img, [x[k] - shift[k] - d[k] for k in range(nd)],
                                   order=3, mode="nearest")


def _misfit(a, ref, m):
    c = (slice(m, -m),) * ref.ndim
    a = (a[c] - a[c].mean()) / a[c].std()
    b = (ref[c] - ref[c].mean()) / ref[c].std()
    return float(np.abs(a - b).mean())


def test_nonrigid_2d_beats_rigid_with_contrast_change():
    rng = np.random.default_rng(0)
    img = ndimage.gaussian_filter(rng.random((384, 384)), 3)
    mov = 1.7 * _deform(img, (3.2, -2.1), 2.5) + 0.3        # absorption changes too
    stack = np.stack([img, mov]).astype(np.float32)
    sh = registration.register_stack(stack, 0)
    res = registration.register_nonrigid(stack, 0, sh, patch=96)
    assert res.fields.shape == (2,) + res.grid.count + (2,)
    assert not res.fields[0].any()                           # the reference does not move
    assert 1.5 < res.local_size()[1] < 4.0
    rigid = stack.copy()
    registration.apply_shifts(rigid, sh)
    registration.apply_nonrigid(stack, res)
    assert _misfit(stack[1], img, 40) < 0.4 * _misfit(rigid[1], img, 40)


def test_nonrigid_3d_and_nan_kept():
    rng = np.random.default_rng(1)
    vol = ndimage.gaussian_filter(rng.random((48, 96, 96)), 2.5)
    mov = _deform(vol, (1.0, 2.0, -1.5), 1.5).astype(np.float32)
    mov[:, :, :6] = np.nan                                   # outside the reconstruction
    stack = np.stack([vol.astype(np.float32), mov])
    sh = registration.register_stack(stack, 0)
    res = registration.register_nonrigid(stack, 0, sh, patch=32)
    rigid = stack.copy()
    registration.apply_shifts(rigid, sh)
    registration.apply_nonrigid(stack, res)
    assert np.isnan(stack[1]).any() and np.isnan(stack[1]).mean() < 0.15
    a, r = np.nan_to_num(stack[1]), np.nan_to_num(rigid[1])
    assert _misfit(a, vol, 12) < 0.7 * _misfit(r, vol, 12)


def test_rigid_motion_gives_no_local_field():
    rng = np.random.default_rng(2)
    img = ndimage.gaussian_filter(rng.random((256, 256)), 3)
    stack = np.stack([img, ndimage.shift(img, (2.4, -1.3), order=3, mode="nearest")])
    stack = stack.astype(np.float32)
    sh = registration.register_stack(stack, 0)
    res = registration.register_nonrigid(stack, 0, sh, patch=64)
    assert res.local_size()[1] < 0.3


def test_empty_patches_follow_neighbours_and_excluded_frames():
    rng = np.random.default_rng(3)
    img = ndimage.gaussian_filter(rng.random((256, 256)), 3)
    img[:, :96] = 0.5                                        # flat area: no structure
    stack = np.stack([img, ndimage.shift(img, (1.5, 0.0), order=3, mode="nearest"),
                      rng.random((256, 256))]).astype(np.float32)
    use = np.array([True, True, False])
    res = registration.register_nonrigid(stack, 0, np.zeros((3, 2)), patch=64, use=use)
    assert not res.valid[1][:, 0].any()                      # flat column not measured
    assert np.allclose(res.fields[1][..., 0], -1.5, atol=0.3)  # but filled from neighbours
    assert np.array_equal(res.fields[2], res.fields[1])      # excluded: nearest used frame


def test_patch_grid_covers_region():
    g, p = registration.patch_grid((100, 300), 64, region=(0, 100, 50, 250))
    assert p == (64, 64)
    assert g.start[1] == 50 + 32 and g.start[1] + (g.count[1] - 1) * g.step[1] == 250 - 32
    g, p = registration.patch_grid((20, 300), 64)            # short axis: one patch
    assert p[0] == 20 and g.count[0] == 1


def test_nonrigid_recorded_in_aligned_file(tmp_path):
    s = io.Scan(path="x.h5", energy=np.array([8300.0, 8400.0]),
                od=np.zeros((2, 8, 8), np.float32), shifts=np.zeros((2, 2)),
                info={"nonrigid": ["patches 64x64 px"]})
    p = str(tmp_path / "a.h5")
    io.save_aligned(s, p)
    with h5py.File(p, "r") as f:
        assert "64x64" in f["registration"].attrs["nonrigid"]
    assert "64x64" in io.load_aligned(p).info["nonrigid"][0]
