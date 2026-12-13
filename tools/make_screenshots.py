#!/usr/bin/env python
"""Regenerate the user-guide screenshots (docs/images/) from synthetic data.

    python tools/make_screenshots.py [output folder, default docs/images]

Runs Qt off screen, with its own temporary settings (your QSettings are not
touched) and synthetic scans only (no user data in the docs). The synthetic
energies are shifted up by 32 eV, like the recorded energies at 32-ID, so
the automatic Ni foil calibration brings the edges back to 8333 / 8345 eV.
"""

import os
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TMP = tempfile.mkdtemp(prefix="txm_xanes_shots_")
os.environ["XDG_CONFIG_HOME"] = os.path.join(TMP, "config")     # private QSettings
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["TXM_XANES_NO_AUTO_DOWNLOAD"] = "1"
sys.path[:0] = [ROOT, os.path.join(ROOT, "tests")]

import h5py  # noqa: E402
import pyqtgraph as pg  # noqa: E402
from PyQt5 import QtCore, QtWidgets  # noqa: E402

from synth import make_file, make_volume_series  # noqa: E402
from test_catalog import make_beamline_folder  # noqa: E402
from txm_xanes import gui, io, refs, registration, theme  # noqa: E402

RECORDED_OFFSET = 32.0       # eV added to the synthetic energies


def shift_energies(path, key="exchange/energy", scale=1.0):
    with h5py.File(path, "r+") as f:
        e = f[key][...]
        f[key][...] = e + RECORDED_OFFSET * scale


def click_point(w, r, c):
    """What a left click on the image does: the Point spectrum at (r, c)."""
    marker = pg.ScatterPlotItem(size=12, brush=None, symbol="+")
    w.vb.addItem(marker)
    sp = w._add_spectrum(gui.Spectrum("Point", w._next_color(), point=w._voxel(r, c), marker=marker))
    w.point_spec = sp
    w._place_marker(sp)
    sp.marker.setPen(pg.mkPen(sp.color, width=2))
    w._update_spectrum(sp)


def main():
    out = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "docs", "images"))
    os.makedirs(out, exist_ok=True)
    app = QtWidgets.QApplication([])
    theme.apply(app, "dark")        # the default look
    pg.setConfigOptions(antialias=True)

    def pump(t=0.3):
        t0 = time.time()
        while time.time() - t0 < t:
            app.processEvents()
            time.sleep(0.01)

    def wait(w):
        while w.job is not None and w.job.isRunning():
            pump(0.05)
        pump()

    def shot(widget, name):
        pump()
        widget.grab().save(os.path.join(out, name))
        print("wrote", name)

    # synthetic beamline folder for the Datasets table
    data, rec = make_beamline_folder(TMP)
    p2 = os.path.join(TMP, "demo_Ni_2D_001.h5")
    make_file(p2, n_e=41, shape=(240, 320), drift_px=4.0, flux_jitter=0.01)
    shift_energies(p2)

    w = gui.MainWindow()
    w.resize(2000, 1000)
    w.show()
    pump()
    w.resizeDocks([w.dock], [620], QtCore.Qt.Horizontal)
    MAP_E, MAP_STEP = w.display.findText("Edge energy map"), w.display.findText("Edge step map")
    w.datasets.set_folder(data)
    pump(1.0)
    while w.datasets._job is not None and w.datasets._job.isRunning():
        pump(0.1)
    w.binning.setCurrentText("1")
    w.open_file(p2)
    wait(w)

    # registration dialog and shift plot
    dlg = gui.RegisterDialog(w, w.scan, w.slider.value(), False)
    dlg.resize(560, dlg.sizeHint().height())
    dlg.show()
    shot(dlg, "register_dialog.png")
    dlg.close()
    sh = registration.register_stack(w.scan.od, w.scan.n - 1)
    sd = gui.ShiftsDialog(w, w.scan.energy, sh)
    sd.show()
    shot(sd, "shifts_preview.png")
    sd.close()
    gui.ShiftsDialog.exec_ = lambda self: QtWidgets.QDialog.Accepted
    w._preview_and_apply(sh, "Registered")
    wait(w)

    # spectra: a point, two regions, a reference
    h, wd = w.scan.od.shape[1:]
    click_point(w, int(h * 0.5), int(wd * 0.3))
    w.add_roi("rect")
    w.spectra[-1].roi.setPos([wd * 0.62, h * 0.38])
    w.spectra[-1].roi.setSize([wd * 0.14, h * 0.2])
    w.add_roi("ellipse")
    w.spectra[-1].roi.setPos([wd * 0.22, h * 0.4])
    w.spectra[-1].roi.setSize([wd * 0.14, h * 0.18])
    pump()
    w.norm_chk.setChecked(True)
    idx = refs.load_index()
    ni = [r for r in idx if r.get("element") == "Ni" and "foil" in
          (r.get("sample", "") + r.get("file", "")).lower()] or \
         [r for r in idx if r.get("element") == "Ni"]
    if ni:
        w.load_reference(os.path.join(refs.library_dir(), ni[0]["file"]))
    w.slider.setValue(w.scan.n - 1)
    shot(w, "main_window.png")

    # energy calibration dialog
    ed = gui.EnergyDialog(w, w.scan)
    ed.show()
    shot(ed, "energy_dialog.png")
    ed.close()

    # Datasets table alone
    dock = w.findChild(QtWidgets.QDockWidget)
    if dock is not None:
        shot(dock, "datasets_panel.png")

    # background
    w.find_sample()
    w.bg_sub.setChecked(True)
    w.bg_hide.setChecked(True)
    pump()
    shot(w, "background.png")

    # maps
    w.display.setCurrentIndex(MAP_E)
    pump(0.6)
    shot(w.centralWidget(), "edge_energy_map.png")
    w.display.setCurrentIndex(MAP_STEP)
    pump(0.6)
    shot(w.centralWidget(), "edge_step_map.png")
    w.display.setCurrentIndex(0)

    # reference library, scale bar, SAM 3 settings
    if idx:
        rd = gui.ReferenceDialog(w, (w.scan.energy[0], w.scan.energy[-1]))
        rd.show()
        shot(rd, "reference_library.png")
        rd.close()
    s3 = gui.Sam3Dialog(w)
    s3.show()
    shot(s3, "sam3_settings.png")
    s3.close()

    # 3D: open dialog and the window with a volume
    folder = os.path.join(TMP, "demo3d_rec")
    make_volume_series(folder, n_e=21, shape=(64, 96, 96), drift_px=2.0)
    for p in os.listdir(folder):
        shift_energies(os.path.join(folder, p), "measurement/instrument/monochromator/energy", 1e-3)
    vd = gui.Volume3DDialog(w, os.path.join(folder, "synth_000_rec.h5"), binning=1)
    vd.spins["zlo"].setValue(8)
    vd.spins["zhi"].setValue(56)
    vd.show()
    shot(vd, "open_3d_dialog.png")
    vols, crop, b, nw, inv = vd.values()
    vd.close()
    w._open_with(vols[0].path, lambda p, s: io.load_volume_series(vols, crop, b, p, s, workers=1,
                                                                  invert=inv))
    wait(w)
    sh3 = registration.register_stack(w.scan.od, w.scan.n - 1)
    w._preview_and_apply(sh3, "Registered")
    wait(w)
    w.find_sample()
    w.bg_sub.setChecked(True)
    w.add_roi("ellipse")
    w.display.setCurrentIndex(MAP_E)
    pump(0.8)
    shot(w, "window_3d.png")
    w.close()
    print("screenshots in", out)


if __name__ == "__main__":
    main()
