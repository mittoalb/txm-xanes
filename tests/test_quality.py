import numpy as np

from txm_xanes import io, quality, registration, spectra


def _series(n=20, noise=0.2, low_contrast_below=0, seed=0):
    """Disc whose absorption grows with energy; frames below
    `low_contrast_below` have 1/3 of the contrast (like below the edge)."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[:160, :160]
    disc = (((yy - 80) ** 2 + (xx - 70) ** 2) < 45 ** 2).astype(float)
    st = []
    for i in range(n):
        c = (1 + 0.05 * i) / (3 if i < low_contrast_below else 1)
        st.append(c * disc + rng.normal(0, noise, disc.shape))
    return np.stack(st).astype(np.float32), rng


def test_noise_frames_flagged():
    st, rng = _series()
    st[3] = rng.normal(0, 0.2, st[3].shape)            # dead read-out
    st[11] = rng.normal(5, 2, st[11].shape)            # offset + noise
    st[15] = 0.3                                       # flat (shutter closed)
    st[15] += rng.normal(0, 0.01, st[15].shape)
    assert list(np.where(quality.noise_frames(st))[0]) == [3, 11, 15]


def test_empty_frames_always_flagged():
    st, _ = _series(n=10)
    st[[0, 2, 3, 5, 6, 8]] = np.nan                    # most volumes not reconstructed
    assert list(np.where(quality.noise_frames(st))[0]) == [0, 2, 3, 5, 6, 8]


def test_beam_off_frame_flagged_from_raw_counts():
    st, rng = _series(n=10)
    raw = np.full(st.shape, 7000.0, np.float32)
    raw[0] = 11.0                                      # no beam
    flags = quality.noise_frames(st, quality.frame_scores(st, raw))
    assert list(np.where(flags)[0]) == [0]


def test_clean_series_flags_nothing():
    st, _ = _series(low_contrast_below=8)              # pre-edge frames: less contrast
    assert not quality.noise_frames(st).any()


def test_noise_frames_3d():
    rng = np.random.default_rng(1)
    zz, yy, xx = np.mgrid[:40, :64, :64]
    ball = (((zz - 20) ** 2 + (yy - 32) ** 2 + (xx - 30) ** 2) < 15 ** 2).astype(np.float32)
    st = np.stack([ball * (1 + 0.1 * i) + rng.normal(0, 0.1, ball.shape) for i in range(8)])
    st[6] = rng.normal(0, 0.1, ball.shape)
    assert list(np.where(quality.noise_frames(st))[0]) == [6]


def test_edge_maps_ignore_excluded_frames():
    e = np.linspace(8300, 8400, 41)
    mu = 0.1 + 1.0 / (1 + np.exp(-(e - 8350) / 2.0))
    stack = np.repeat(mu[:, None, None], 4, axis=1).repeat(4, axis=2).astype(np.float32)
    bad = stack.copy()
    bad[25] = 50.0                                     # one garbage frame after the edge
    use = np.ones(len(e), bool)
    use[25] = False
    ref_step, ref_e = spectra.edge_maps(e, stack, (8300, 8330), (8370, 8400))
    step, eh = spectra.edge_maps(e, bad, (8300, 8330), (8370, 8400), frames=use)
    np.testing.assert_allclose(eh, ref_e, atol=0.3)
    np.testing.assert_allclose(step, ref_step, rtol=0.05)


def test_registration_skips_excluded_frames():
    st, rng = _series(n=8, noise=0.05)
    true = np.array([[0, 0], [1, 2], [2, 4], [3, 6], [4, 8], [5, 10], [6, 12], [7, 14]], float)
    moved = np.stack([np.roll(st[i], (-int(true[i, 0]), -int(true[i, 1])), axis=(0, 1))
                      for i in range(8)])
    moved[4] = rng.normal(0, 0.05, moved[4].shape)     # noise frame in the chain
    use = np.ones(8, bool)
    use[4] = False
    sh = registration.register_stack(moved, 0, mode="neighbour", use=use)
    good = [0, 1, 2, 3, 5, 6, 7]
    np.testing.assert_allclose(np.abs(sh[good]), true[good], atol=0.6)
    np.testing.assert_allclose(sh[4], sh[3])


def test_aligned_file_keeps_selection(tmp_path):
    st, _ = _series(n=6)
    use = np.array([1, 1, 0, 1, 1, 1], bool)
    scan = io.Scan(path="x", energy=np.arange(6.0) + 8330, od=st, use=use)
    p = str(tmp_path / "a.h5")
    io.save_aligned(scan, p)
    back = io.load_aligned(p)
    assert back.info["use_saved"]
    np.testing.assert_array_equal(back.use, use)
    assert io.Scan(path="x", energy=np.arange(6.0), od=st).use.all()
