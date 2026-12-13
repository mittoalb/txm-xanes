"""3D XANES: series of reconstructed volumes."""
import os
import sys

import numpy as np
import pytest
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from synth import make_volume_series                                # noqa: E402
from txm_xanes import background as bgm                      # noqa: E402
from txm_xanes import io, registration, spectra              # noqa: E402

N_E = 21


@pytest.fixture(scope="module")
def series(tmp_path_factory):
    d = tmp_path_factory.mktemp("exp_rec")
    truth = make_volume_series(str(d), n_e=N_E, empty=(3,), duplicate=7)
    return str(d), truth


def _load(folder, **kw):
    vols, notes = io.scan_series(io.find_series(os.path.join(folder, "synth_000_rec.h5")))
    return io.load_volume_series(vols, **kw), vols, notes


def test_file_kind_and_series(series):
    folder, (energies, *_rest) = series
    p = os.path.join(folder, "synth_000_rec.h5")
    assert io.file_kind(p) == "recon"
    files = io.find_series(p)
    assert len(files) == N_E + 1
    vols, notes = io.scan_series(files)
    # empty file left out; duplicate energy keeps the later scan
    assert len(vols) == N_E - 1
    assert any("not written" in n and "synth_003" in n for n in notes)
    assert any("synth_007" in n and "same energy" in n for n in notes)
    assert [v.number for v in vols if abs(v.energy - energies[7]) < 1e-6] == [N_E]
    assert np.allclose([v.energy for v in vols], np.delete(energies, 3))   # keV → eV, sorted


def test_load_crop_binning_and_nan_outside(series):
    folder, (energies, drifts, sph_a, sph_b, circle) = series
    s, vols, _ = _load(folder)
    assert s.is3d and s.od.shape == (N_E - 1, 40, 48, 48) and s.raw is None
    assert np.isnan(s.od[0][~circle]).all()           # outside circle → NaN
    s2, _, _ = _load(folder, crop=(4, 37, 8, 41, 6, 43), binning=2)
    # ranges shortened to multiples of the binning
    assert s2.info["crop"] == (4, 36, 8, 40, 6, 42)
    assert s2.od.shape == (N_E - 1, 16, 16, 18)
    full = s.od[-1, 4:36, 8:40, 6:42]
    expect = np.nanmean(full.reshape(16, 2, 16, 2, 18, 2), axis=(1, 3, 5))
    assert np.allclose(s2.od[-1], expect, equal_nan=True, atol=1e-7)


def test_phase_correlation_3d_subpixel():
    rng = np.random.default_rng(0)
    vol = ndimage.gaussian_filter(rng.random((40, 48, 56)), 2)
    moved = ndimage.shift(vol, (1.6, -2.3, 0.7), order=3, mode="nearest")
    sh = registration.phase_correlation(vol, moved, upsample=20)
    assert np.allclose(sh, (-1.6, 2.3, -0.7), atol=0.15), sh


def test_register_3d_recovers_drift_and_edge_maps(series):
    folder, (energies, drifts, sph_a, sph_b, circle) = series
    s, vols, _ = _load(folder)
    keep = np.delete(np.arange(N_E), 3)
    shifts = registration.register_stack(s.od, s.n - 1, region=(4, 36, 6, 42, 6, 42))
    assert shifts.shape == (s.n, 3)
    assert np.abs(shifts + drifts[keep]).max() < 0.4
    registration.apply_shifts(s.od, shifts)
    assert np.isnan(s.od[0][~circle]).mean() > 0.9      # NaN stays NaN after shifting
    step, e_half = spectra.edge_maps(s.energy, s.od, (8310, 8322), (8355, 8370), block=5000)
    assert step.shape == s.od.shape[1:]
    a = ndimage.binary_erosion(sph_a, iterations=2)
    b = ndimage.binary_erosion(sph_b, iterations=2)
    assert abs(np.nanmedian(e_half[a]) - 8333) < 3
    assert abs(np.nanmedian(e_half[b]) - 8345) < 3
    # whole-block and small-block evaluation agree
    step2, e2 = spectra.edge_maps(s.energy, s.od, (8310, 8322), (8355, 8370))
    assert np.allclose(step, step2, equal_nan=True) and np.allclose(e_half, e2, equal_nan=True)


def test_segmentation_3d(series):
    folder, (energies, drifts, sph_a, sph_b, circle) = series
    s, vols, _ = _load(folder)
    registration.apply_shifts(s.od, registration.register_stack(s.od, s.n - 1))
    img = bgm.contrast_image(s.energy, s.od, (8355, 8370))
    mask = bgm.segment_sample(img, bgm.otsu_threshold(img), smooth=1.0)
    truth = sph_a | sph_b
    assert (mask & truth).sum() / (mask | truth).sum() > 0.8
    levels = bgm.background_levels(s.od, bgm.background_pixels(mask, margin=2) & circle)
    assert levels.shape == (s.n,) and np.isfinite(levels).all()


def test_save_and_reopen_aligned_3d(series, tmp_path):
    folder = series[0]
    s, _, _ = _load(folder, binning=2)
    s.shifts = np.zeros((s.n, 3))
    p = str(tmp_path / "aligned.h5")
    io.save_aligned(s, p)
    assert io.file_kind(p) == "aligned"
    t = io.load_aligned(p)
    assert t.is3d and t.raw is None and t.binning == 2
    assert np.array_equal(t.od, s.od, equal_nan=True) and np.allclose(t.energy, s.energy)
    assert t.shifts.shape == (s.n, 3) and t.info["crop"] == s.info["crop"]


def test_shifts_csv_3d(tmp_path):
    e = np.array([8300.0, 8310.0, 8320.0])
    sh = np.array([[0.5, -1.0, 2.0], [0.0, 0.0, 0.0], [1.0, 0.25, -0.5]])
    p = str(tmp_path / "s.csv")
    io.save_shifts(p, e, sh, binning=2)
    assert "energy_eV,dz_px,dy_px,dx_px" in open(p).read()
    e2, full = io.load_shifts(p)
    assert full.shape == (3, 3) and np.allclose(full, sh * 2)
    out, n_out = io.shifts_for_scan(e, 4, e2, full)
    assert n_out == 0 and np.allclose(out, sh / 2)


def test_save_maps_hdf5(tmp_path):
    import h5py
    step = np.random.default_rng(0).random((4, 5, 6)).astype(np.float32)
    e_half = np.full_like(step, 8340.0)
    p = str(tmp_path / "maps.h5")
    spectra.save_maps(p, step, e_half, (8310, 8320), (8355, 8370), mask_frac=0.5)
    with h5py.File(p, "r") as f:
        assert f["maps/edge_step"].shape == (4, 5, 6)
        m = f["maps/edge_energy_masked"][:]
        assert np.isnan(m[step < 0.5 * np.percentile(step, 99)]).all()


def test_parallel_and_serial_loading_agree(series):
    folder = series[0]
    vols, _ = io.scan_series(io.find_series(os.path.join(folder, "synth_000_rec.h5")))
    a = io.load_volume_series(vols, (0, 40, 0, 48, 0, 48), 2, workers=1)
    b = io.load_volume_series(vols, (0, 40, 0, 48, 0, 48), 2, workers=3)
    assert np.array_equal(a.od, b.od, equal_nan=True) and np.allclose(a.energy, b.energy)


def test_region_bounds_and_shifts_dims():
    st = np.zeros((3, 10, 12, 14), np.float32)
    assert registration.region_slices((1, 5, 2, 6, 3, 7), 3) == (slice(1, 5), slice(2, 6), slice(3, 7))
    with pytest.raises(ValueError):
        registration.region_slices((1, 5, 2, 6), 3)
    registration.apply_shifts(st, np.zeros((3, 3)))          # no-op, no error


@pytest.mark.parametrize("shape,true", [((200, 240), (6.3, -11.4)), ((64, 96, 112), (3.2, -7.6, 12.3))])
def test_multiscale_matches_truth(shape, true):
    rng = np.random.default_rng(3)
    img = ndimage.gaussian_filter(rng.random(shape), 2)
    moved = ndimage.shift(img, true, order=3, mode="nearest")
    sh = registration.phase_correlation_multiscale(img, moved, upsample=20, levels=2,
                                                   window=48)
    assert np.allclose(sh, -np.array(true), atol=0.15), sh


def test_multiscale_and_single_scale_agree_on_series(series):
    folder, (energies, drifts, *_r) = series
    s, vols, _ = _load(folder)
    keep = np.delete(np.arange(N_E), 3)
    a = registration.register_stack(s.od, s.n - 1, multiscale=False)
    b = registration.register_stack(s.od, s.n - 1, multiscale=True, levels=2, window=24)
    assert np.abs(a + drifts[keep]).max() < 0.4 and np.abs(b + drifts[keep]).max() < 0.4


def test_sign_detection_and_invert(tmp_path):
    from synth import make_volume_series
    make_volume_series(str(tmp_path), n_e=6, shape=(24, 40, 40))
    vols, _ = io.scan_series(io.find_series(str(tmp_path / "synth_000_rec.h5")))
    hi, lo = io.read_preview(vols[-1].path, 1), io.read_preview(vols[0].path, 1)
    assert not io.sign_looks_inverted(list(hi), list(lo))
    assert io.sign_looks_inverted([-a for a in hi], [-a for a in lo])
    a = io.load_volume_series(vols, binning=1, workers=1)
    b = io.load_volume_series(vols, binning=1, workers=1, invert=True)
    assert b.info["inverted"] and np.allclose(a.od, -b.od, equal_nan=True)
