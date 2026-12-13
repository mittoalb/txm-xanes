import os
import time

import numpy as np

from txm_xanes import calibration as cal


def _foil(path, edge, step=1.0, second=12.0):
    """Synthetic foil scan: two-step rise (like Ni/Co), counts = exp(-mu)."""
    e = np.arange(edge - 40, edge + 120, step)
    mu = 0.2 + 0.6 / (1 + np.exp(-(e - edge) / 1.2)) + 0.6 / (1 + np.exp(-(e - edge - second) / 1.2))
    np.savetxt(path, np.c_[e / 1000, 1e10 * np.exp(-mu)])


def test_first_inflection_not_steepest(tmp_path):
    p = str(tmp_path / "Ni_calibrated.npy")
    _foil(p, 8365.0)                   # second rise as steep as the first
    c = cal.from_foil(p, "Ni")
    assert abs(c.recorded_edge - 8365.0) < 1.0
    assert abs(c.offset - 32.0) < 1.0


def test_pick_by_date(tmp_path):
    for name, edge, t in (("Ni_calibrated_cycleI.npy", 8360.0, "2026-04-20"),
                          ("Ni_calibrated.npy", 8366.0, "2026-11-17")):
        p = str(tmp_path / name)
        _foil(p, edge)
        ts = time.mktime(time.strptime(t, "%Y-%m-%d"))
        os.utime(p, (ts, ts))
    d = [str(tmp_path)]
    jun = time.mktime(time.strptime("2026-06-01", "%Y-%m-%d"))
    assert abs(cal.auto(8300, 8400, jun, d, bundled=False).offset - 27.0) < 1.0
    assert abs(cal.auto(8300, 8400, None, d, bundled=False).offset - 33.0) < 1.0
    early = time.mktime(time.strptime("2026-01-01", "%Y-%m-%d"))
    assert abs(cal.auto(8300, 8400, early, d, bundled=False).offset - 27.0) < 1.0


def test_guess_element():
    assert cal.guess_element(8300, 8400) == "Ni"
    assert cal.guess_element(7680, 7780) == "Co"
    assert cal.guess_element(100, 200) is None


def test_shipped_foils():
    for el in ("Mn", "Fe", "Co", "Ni"):
        scans = cal.foil_scans(el, dirs=[])
        assert len(scans) >= 4, el
        for f in scans:
            assert f.path.startswith(cal.BUNDLED_DIR)
            assert 10 < cal.from_foil(f.path, el).offset < cal.MAX_OFFSET


def test_scan_offset_and_aligned_roundtrip(tmp_path):
    from txm_xanes import io
    e = np.linspace(8340, 8400, 7)
    sc = io.Scan(path="x.h5", energy=e.copy(), od=np.zeros((7, 4, 5), np.float32))
    sc.set_energy_offset(32.25)
    assert np.allclose(sc.energy, e - 32.25) and np.allclose(sc.recorded_energy, e)
    sc.set_energy_offset(30.0)                     # changing it starts from recorded
    assert np.allclose(sc.energy, e - 30.0)
    sc.info["calibration"] = "test"
    p = str(tmp_path / "a.h5")
    io.save_aligned(sc, p)
    back = io.load_aligned(p)
    assert back.energy_offset == 30.0 and back.info["energy_offset_saved"] == 30.0
    assert np.allclose(back.energy, e - 30.0) and np.allclose(back.recorded_energy, e)
    sc.set_energy_offset(0.0)                      # saved uncalibrated: stays so
    io.save_aligned(sc, p)
    back = io.load_aligned(p)
    assert back.energy_offset == 0.0 and "energy_offset_saved" in back.info
