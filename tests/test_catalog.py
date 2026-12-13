"""Dataset table: what a data folder contains."""
import os
import shutil
import sys

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from synth import make_file, make_volume_series                     # noqa: E402
from xanes2d_analysis import catalog, io                             # noqa: E402


def _tomo(path, e_kev, shape=(6, 8, 10)):
    with h5py.File(path, "w") as f:
        f["exchange/data"] = np.zeros(shape, np.uint16)
        f["exchange/data_white"] = np.zeros((2,) + shape[1:], np.uint16)
        f["measurement/instrument/monochromator/energy"] = np.array([e_kev])


def make_beamline_folder(tmp):
    data = os.path.join(tmp, "exp")
    rec = data + "_rec"
    os.makedirs(data)
    make_file(os.path.join(data, "s2d_001.h5"), n_e=5, shape=(20, 24))
    make_file(os.path.join(data, "noext_2D_001"), n_e=4, shape=(20, 24))   # no extension
    # 3D series: 4 raw scans, reconstructions for 3 (one empty)
    make_volume_series(rec, n_e=4, shape=(8, 10, 12), empty=(1,))
    for i, e in enumerate(np.linspace(8.310, 8.370, 4)):
        _tomo(os.path.join(data, f"synth_{i:03d}.h5"), e)
    os.remove(os.path.join(rec, "synth_003_rec.h5"))                       # not reconstructed
    _tomo(os.path.join(data, "single_tomo_007.h5"), 8.333)                 # one energy
    open(os.path.join(data, "synth_000.config"), "w").write("x")            # ignored
    return data, rec


def test_scan_folder_kinds_and_status(tmp_path):
    data, rec = make_beamline_folder(str(tmp_path))
    ds = {d.name: d for d in catalog.scan_folder(data)}
    assert ds["s2d_001.h5"].kind == "xanes2d" and ds["s2d_001.h5"].n_energies == 5
    assert ds["noext_2D_001"].kind == "xanes2d"
    s3 = ds["synth"]
    assert s3.kind == "xanes3d" and s3.n_energies == 4 and len(s3.files) == 4
    assert s3.status == "2/4 recon" and "1 empty" in s3.detail and "1 without" in s3.detail
    assert s3.state == "partial" and s3.openable
    assert s3.path.endswith("_rec.h5") and io.file_kind(s3.path) == "recon"
    assert abs(s3.e_min - 8310) < 1e-6 and abs(s3.e_max - 8370) < 1e-6
    assert ds["single_tomo_007.h5"].kind == "tomo" and not ds["single_tomo_007.h5"].openable
    assert "synth_000.config" not in ds


def test_recon_folder_alone_and_custom_recon_location(tmp_path):
    data, rec = make_beamline_folder(str(tmp_path))
    only = catalog.scan_folder(rec)                    # the _rec folder itself
    assert [d.name for d in only] == ["synth"] and only[0].status == "2/3 recon"
    moved = os.path.join(str(tmp_path), "elsewhere")
    shutil.move(rec, moved)
    s3 = {d.name: d for d in catalog.scan_folder(data)}["synth"]
    assert s3.state == "missing" and not s3.openable                 # recon folder not found
    s3 = {d.name: d for d in catalog.scan_folder(data, moved)}["synth"]
    assert s3.state == "partial"


def test_aligned_stack_listed(tmp_path):
    data, rec = make_beamline_folder(str(tmp_path))
    s = io.load_scan(os.path.join(data, "s2d_001.h5"))
    io.save_aligned(s, os.path.join(data, "s2d_001_aligned.h5"))
    ds = {d.name: d for d in catalog.scan_folder(data)}
    assert ds["s2d_001_aligned.h5"].kind == "aligned2d"
