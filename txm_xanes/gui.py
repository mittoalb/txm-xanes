"""XANES analysis window: open a XANES 2D scan or a 3D XANES series of
reconstructed volumes, register the frames, pick points / regions and look
at, normalise, compare and export spectra and edge maps.

3D scans are shown one plane at a time (XY, XZ or YZ slice); masks, maps,
points and regions live in the full volume and are cut to the plane shown."""

from __future__ import annotations

import argparse
import os
import sys
import time
from typing import List, Optional

import numpy as np
import pyqtgraph as pg
from PyQt5 import QtCore, QtGui, QtWidgets

from . import background as bgm
from . import sam3_backend
from . import calibration, catalog, io, quality, refs, registration, spectra, theme

pg.setConfigOptions(imageAxisOrder="row-major", antialias=True)

APP = "txm-xanes"
COLORS = ["#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2",
          "#17becf", "#bcbd22", "#1f77b4", "#7f7f7f"]
XANES_GUI_CURVES = [os.path.expanduser(p) for p in (
    "~/Software/xanes_gui/Calibrated", "/home/beams/USERTXM/Software/xanes_gui/Calibrated",
    "/home/beams0/AMITTONE/Software/xanes_gui/Calibrated")]


# ── background work ───────────────────────────────────────────────────────

class Job(QtCore.QThread):
    """Run fn(progress, stop) in a thread; emits progress and the result."""
    progress = QtCore.pyqtSignal(int, int)
    result = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(str)

    def __init__(self, fn, parent=None):
        super().__init__(parent)
        self.fn = fn
        self._stop = False

    def stop(self):
        self._stop = True

    def run(self):
        try:
            self.result.emit(self.fn(self.progress.emit, lambda: self._stop))
        except InterruptedError:
            self.failed.emit("Cancelled.")
        except Exception as e:                        # shown to the user
            self.failed.emit(f"{type(e).__name__}: {e}")


# ── one spectrum on the plot ──────────────────────────────────────────────

AXES = ("z", "y", "x")
VIEWS = ("XY (z slice)", "XZ (y slice)", "YZ (x slice)")


class Spectrum:
    def __init__(self, name, color, roi=None, point=None, marker=None):
        self.name, self.color = name, color
        self.roi = roi                 # pg ROI (regions) or None
        self.point = point             # (row, col) / (z, y, x) for points
        self.marker = marker           # scatter item on the image for points
        # 3D regions: the shape drawn on a plane perpendicular to `axis`,
        # extruded through `depth` slices centred on slice `center`
        self.axis, self.center, self.depth = 0, 0, 1
        self.values: Optional[np.ndarray] = None
        self.curve: Optional[pg.PlotDataItem] = None
        self.item: Optional[QtWidgets.QListWidgetItem] = None

    def slab(self):
        """(first, last + 1) slice of a 3D region along its axis."""
        lo = self.center - (self.depth - 1) // 2
        return lo, lo + self.depth

    def describe(self, is3d: bool = False, avg: int = 1) -> str:
        if self.point is not None:
            if is3d:
                z, y, x = self.point
                return f"{self.name}: voxel z {z}, y {y}, x {x} (mean of {avg}×{avg}×{avg})"
            return f"{self.name}: point row {self.point[0]}, col {self.point[1]} (mean of {avg}×{avg})"
        r = self.roi
        p, s = r.pos(), r.size()
        kind = type(r).__name__.replace("ROI", "").lower() or "region"
        if is3d:
            rows, cols = [a for k, a in enumerate(AXES) if k != self.axis]
            lo, hi = self.slab()
            where = (f" on the {VIEWS[self.axis].split()[0]} plane, slices "
                     f"{AXES[self.axis]} {lo}–{hi - 1}; plane row = {rows}, col = {cols}")
        else:
            where = ""
        if isinstance(r, pg.PolyLineROI):
            pts = [(round(h.pos().x() + p.x(), 1), round(h.pos().y() + p.y(), 1))
                   for h in r.getHandles()]
            return f"{self.name}: polygon (col,row) {pts}{where}"
        return (f"{self.name}: {kind} col {p.x():.1f}, row {p.y():.1f}, "
                f"width {s.x():.1f}, height {s.y():.1f}{where}")


# ── registration settings + result ────────────────────────────────────────

class RegisterDialog(QtWidgets.QDialog):
    def __init__(self, parent, scan: io.Scan, current: int, has_region: bool):
        super().__init__(parent)
        self.setWindowTitle("Register images")
        f = QtWidgets.QFormLayout(self)
        self.ref = QtWidgets.QSpinBox()
        self.ref.setRange(1, scan.n)
        self.ref.setValue(current + 1)
        self.ref_lbl = QtWidgets.QLabel()
        self.ref.valueChanged.connect(
            lambda v: self.ref_lbl.setText(f"{scan.energy[v - 1]:.2f} eV"))
        self.ref.valueChanged.emit(self.ref.value())
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.ref)
        row.addWidget(self.ref_lbl)
        f.addRow("Reference image:", row)
        self.mode = QtWidgets.QComboBox()
        self.mode.addItems(["Each image to the reference",
                            "Each image to its neighbour (chained)"])
        self.mode.setToolTip("Chained: for scans whose images change a lot across "
                             "the edge — neighbouring energies look alike. Small "
                             "errors add up along the chain.")
        f.addRow("Compare:", self.mode)
        self.kind = QtWidgets.QComboBox()
        self.kind.addItems(["Rigid (one shift per image)",
                            "Non-rigid (shift, then local deformation)"])
        self.kind.setToolTip(
            "Non-rigid: after the shift, local shifts are measured in overlapping patches "
            "and smoothed into a deformation field. For samples that deform, rotate "
            "slightly or change magnification between energies. Slower.")
        f.addRow("Type:", self.kind)
        nr = QtWidgets.QHBoxLayout()
        self.patch = QtWidgets.QSpinBox()
        self.patch.setRange(16, 1024)
        self.patch.setSingleStep(16)
        self.patch.setValue(48 if scan.is3d else 128)
        self.patch.setSuffix(" px")
        self.patch.setToolTip("Size of the patches (half-overlapping). Smaller follows finer "
                              "deformations but needs structure in every patch.")
        self.max_local = QtWidgets.QDoubleSpinBox()
        self.max_local.setRange(0.5, 100)
        self.max_local.setSingleStep(0.5)
        self.max_local.setValue(12.0 if scan.is3d else 32.0)
        self.max_local.setSuffix(" px")
        self.max_local.setToolTip("Largest local shift searched for, on top of the rigid shift.")
        self.field_smooth = QtWidgets.QDoubleSpinBox()
        self.field_smooth.setRange(0, 5)
        self.field_smooth.setSingleStep(0.5)
        self.field_smooth.setValue(1.0)
        self.field_smooth.setToolTip("Smoothing of the deformation field, in patch spacings "
                                     "(0 = none). Higher = stiffer.")
        for lbl, w in (("patch", self.patch), ("max", self.max_local),
                       ("smoothing", self.field_smooth)):
            nr.addWidget(QtWidgets.QLabel(lbl))
            nr.addWidget(w)
        nr.addStretch()
        self.nr_box = QtWidgets.QWidget()
        self.nr_box.setLayout(nr)
        nr.setContentsMargins(0, 0, 0, 0)
        f.addRow("Non-rigid:", self.nr_box)
        self.kind.currentIndexChanged.connect(lambda i: self.nr_box.setEnabled(i == 1))
        self.nr_box.setEnabled(False)
        self.smooth = QtWidgets.QDoubleSpinBox()
        self.smooth.setRange(0, 10)
        self.smooth.setSingleStep(0.5)
        self.smooth.setValue(1.5)
        self.smooth.setSuffix(" px")
        self.smooth.setToolTip("Noise filter: higher for noisy images, 0 = none.")
        f.addRow("Noise filter:", self.smooth)
        self.upsample = QtWidgets.QSpinBox()
        self.upsample.setRange(1, 200)
        self.upsample.setValue(20)
        self.upsample.setToolTip("Sub-pixel precision = 1 / this value.")
        f.addRow("Sub-pixel factor:", self.upsample)
        row = QtWidgets.QHBoxLayout()
        self.multiscale = QtWidgets.QCheckBox("Multi-scale")
        self.multiscale.setChecked(True)
        self.multiscale.setToolTip(
            "Coarse to fine: the full search is done on a 2×-binned pyramid level; finer "
            "levels only refine near that estimate, on a limited window. Faster on big "
            "images and volumes, and less easily fooled by noise.")
        row.addWidget(self.multiscale)
        row.addWidget(QtWidgets.QLabel("levels"))
        self.levels = QtWidgets.QSpinBox()
        self.levels.setRange(0, 6)
        self.levels.setSpecialValueText("auto")
        self.levels.setToolTip("Pyramid levels (auto: coarsest level about 48 px on its "
                               "shortest side)")
        self.multiscale.toggled.connect(self.levels.setEnabled)
        row.addWidget(self.levels)
        row.addStretch()
        f.addRow("Speed:", row)
        if scan.is3d:
            tip = QtWidgets.QLabel("3D: pick as reference a volume where the sample is sharp "
                                   "(a badly reconstructed one makes every shift wrong).")
            tip.setWordWrap(True)
            tip.setStyleSheet("color: #888;")
            f.addRow(tip)
        self.use_region = QtWidgets.QCheckBox("Only inside the registration region")
        self.use_region.setChecked(has_region)
        self.use_region.setEnabled(has_region)
        if not has_region:
            self.use_region.setToolTip("Tick 'Registration region' in the main window "
                                       "and place it on a feature first.")
        f.addRow("", self.use_region)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok |
                                        QtWidgets.QDialogButtonBox.Cancel)
        bb.button(QtWidgets.QDialogButtonBox.Ok).setText("Compute shifts")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        f.addRow(bb)


class ShiftsDialog(QtWidgets.QDialog):
    """Show the computed shifts; Apply or Discard."""
    def __init__(self, parent, energy, shifts, local=None):
        super().__init__(parent)
        self.setWindowTitle("Registration shifts")
        self.resize(560, 380 if local is None else 460)
        v = QtWidgets.QVBoxLayout(self)
        pw = pg.PlotWidget()
        pw.addLegend()
        pw.setLabel("bottom", "Energy", "eV")
        pw.getAxis("bottom").enableAutoSIPrefix(False)
        pw.setLabel("left", "Shift", "px")
        pw.plot(energy, shifts[:, -1], pen="#1f77b4", symbol="o", symbolSize=5,
                symbolBrush="#1f77b4", name="x (columns)")
        pw.plot(energy, shifts[:, -2], pen="#ff7f0e", symbol="o", symbolSize=5,
                symbolBrush="#ff7f0e", name="y (rows)")
        if shifts.shape[1] == 3:
            pw.plot(energy, shifts[:, 0], pen="#2ca02c", symbol="o", symbolSize=5,
                    symbolBrush="#2ca02c", name="z (slices)")
        if local is not None:          # non-rigid: size of the local deformation
            pw.plot(energy, local.local_size(), pen=pg.mkPen("#d62728", style=QtCore.Qt.DashLine),
                    symbol="t", symbolSize=6, symbolBrush="#d62728", name="local, largest")
            pw.plot(energy, local.local_rms(), pen=pg.mkPen("#9467bd", style=QtCore.Qt.DashLine),
                    symbol="t", symbolSize=6, symbolBrush="#9467bd", name="local, rms")
        v.addWidget(pw)
        mx = np.abs(shifts).max() if len(shifts) else 0
        text = (f"Largest shift {mx:.2f} px. Jumps far from the rest usually mean a "
                "wrong match: try a registration region or the chained mode.")
        if local is not None:
            used = local.valid[np.any(local.valid.reshape(len(local.valid), -1), 1)]
            frac = used.mean() * 100 if used.size else 0.0
            text += (f"\nNon-rigid: {int(np.prod(local.grid.count))} patches of "
                     f"{'×'.join(map(str, local.patch))} px; largest local shift "
                     f"{local.local_size().max():.2f} px; {frac:.0f}% of the patches measured "
                     "(the others, without structure, follow their neighbours). Local shifts "
                     "that jump between energies mean a poor match: use larger patches or "
                     "more smoothing.")
        lab = QtWidgets.QLabel(text)
        lab.setWordWrap(True)
        v.addWidget(lab)
        bb = QtWidgets.QDialogButtonBox()
        bb.addButton("Apply", QtWidgets.QDialogButtonBox.AcceptRole)
        bb.addButton("Discard", QtWidgets.QDialogButtonBox.RejectRole)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)


SCALEBAR_DEFAULTS = {"pixel_nm": 16.0, "length": 1.0, "unit": "µm", "color": "#ffffff",
                     "thickness": 6, "font": 12, "position": "Bottom right"}
POSITIONS = {"Bottom right": (-30, -30), "Bottom left": (30, -30),
             "Top right": (-30, 30), "Top left": (30, 30)}


class ScaleBarItem(pg.GraphicsWidgetAnchor, pg.GraphicsObject):
    """Scale bar anchored to a corner of the view; its length is a fixed
    distance in image pixels, so it follows zooming."""

    def __init__(self):
        pg.GraphicsObject.__init__(self)
        pg.GraphicsWidgetAnchor.__init__(self)
        self.setFlag(self.GraphicsItemFlag.ItemHasNoContents)
        self.setAcceptedMouseButtons(QtCore.Qt.MouseButton.NoButton)
        self.size_px, self.thickness, self.right, self.bottom = 100.0, 6, True, True
        self.bar = QtWidgets.QGraphicsRectItem(self)
        self.text = pg.TextItem(anchor=(0.5, 1))
        self.text.setParentItem(self)

    def boundingRect(self):
        return QtCore.QRectF()

    def attach(self, view):
        self.setParentItem(view)
        view.sigRangeChanged.connect(self.update_bar)

    def configure(self, size_px, label, color, thickness, font_pt, position):
        self.size_px, self.thickness = float(size_px), int(thickness)
        c = QtGui.QColor(color)
        self.bar.setPen(pg.mkPen(c))
        self.bar.setBrush(pg.mkBrush(c))
        self.text.setText(label)
        self.text.setColor(c)
        f = QtGui.QFont()
        f.setPointSize(int(font_pt))
        self.text.setFont(f)
        off = POSITIONS.get(position, (-30, -30))
        self.right, self.bottom = off[0] <= 0, off[1] <= 0
        a = (1 if self.right else 0, 1 if self.bottom else 0)
        if self.parentItem() is not None:
            self.anchor(itemPos=a, parentPos=a, offset=off)
        self.update_bar()

    def update_bar(self, *_):
        view = self.parentItem()
        if view is None:
            return
        p1 = view.mapFromViewToItem(self, QtCore.QPointF(0, 0))
        p2 = view.mapFromViewToItem(self, QtCore.QPointF(self.size_px, 0))
        w = abs((p2 - p1).x())
        x0 = -w if self.right else 0.0
        y0 = -self.thickness if self.bottom else 0.0
        self.bar.setRect(QtCore.QRectF(x0, y0, w, self.thickness))
        self.text.setAnchor((0.5, 1) if self.bottom else (0.5, 0))
        self.text.setPos(x0 + w / 2.0, y0 if self.bottom else y0 + self.thickness)


def _settings() -> QtCore.QSettings:
    st = QtCore.QSettings("txm-xanes", "txm-xanes")
    if not st.allKeys():                 # first start after the rename: keep the settings
        old = QtCore.QSettings("xanes2d-analysis", "xanes2d-analysis")
        for k in old.allKeys():
            st.setValue(k, old.value(k))
    return st


def load_scalebar_settings() -> dict:
    st, out = _settings(), dict(SCALEBAR_DEFAULTS)
    for k, v in SCALEBAR_DEFAULTS.items():
        val = st.value(f"scalebar/{k}", v)
        out[k] = type(v)(val) if not isinstance(v, str) else str(val)
    return out


class ScaleBarDialog(QtWidgets.QDialog):
    def __init__(self, parent, cfg: dict, binning: int, file_pixel_nm=None):
        super().__init__(parent)
        self.setWindowTitle("Scale bar")
        self.cfg = dict(cfg)
        f = QtWidgets.QFormLayout(self)
        self.pixel = QtWidgets.QDoubleSpinBox()
        self.pixel.setRange(0.01, 100000)
        self.pixel.setDecimals(3)
        self.pixel.setSuffix(" nm")
        self.pixel.setValue(cfg["pixel_nm"])
        self.eff = QtWidgets.QLabel()
        self.pixel.valueChanged.connect(lambda v: self.eff.setText(
            f"= {v * binning:g} nm per displayed pixel (binning {binning})"))
        self.pixel.valueChanged.emit(self.pixel.value())
        f.addRow("Pixel size (full resolution):", self.pixel)
        f.addRow("", self.eff)
        if file_pixel_nm:
            note = QtWidgets.QLabel(f"The file recorded {file_pixel_nm:g} nm "
                                    "(32id:TXMOptics:ImagePixelSize) — not used.")
            note.setStyleSheet("color: #888;")
            f.addRow("", note)
        row = QtWidgets.QHBoxLayout()
        self.length = QtWidgets.QDoubleSpinBox()
        self.length.setRange(0.001, 100000)
        self.length.setDecimals(3)
        self.length.setValue(cfg["length"])
        self.unit = QtWidgets.QComboBox()
        self.unit.addItems(["nm", "µm", "mm"])
        self.unit.setCurrentText(cfg["unit"])
        row.addWidget(self.length)
        row.addWidget(self.unit)
        f.addRow("Length:", row)
        self.color_btn = QtWidgets.QPushButton()
        self._set_color(cfg["color"])
        self.color_btn.clicked.connect(self._pick_color)
        f.addRow("Colour:", self.color_btn)
        self.thick = QtWidgets.QSpinBox()
        self.thick.setRange(1, 50)
        self.thick.setValue(cfg["thickness"])
        self.thick.setSuffix(" px")
        f.addRow("Thickness:", self.thick)
        self.font = QtWidgets.QSpinBox()
        self.font.setRange(6, 72)
        self.font.setValue(cfg["font"])
        self.font.setSuffix(" pt")
        f.addRow("Text size:", self.font)
        self.pos = QtWidgets.QComboBox()
        self.pos.addItems(list(POSITIONS))
        self.pos.setCurrentText(cfg["position"])
        f.addRow("Position:", self.pos)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok |
                                        QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        f.addRow(bb)

    def _set_color(self, c):
        self.cfg["color"] = c
        self.color_btn.setText(c)
        self.color_btn.setStyleSheet(f"background: {c}; color: {'#000' if QtGui.QColor(c).lightness() > 128 else '#fff'};")

    def _pick_color(self):
        c = QtWidgets.QColorDialog.getColor(QtGui.QColor(self.cfg["color"]), self)
        if c.isValid():
            self._set_color(c.name())

    def values(self) -> dict:
        return {"pixel_nm": self.pixel.value(), "length": self.length.value(),
                "unit": self.unit.currentText(), "color": self.cfg["color"],
                "thickness": self.thick.value(), "font": self.font.value(),
                "position": self.pos.currentText()}


class Sam3Dialog(QtWidgets.QDialog):
    """Where SAM 3 lives and how its result is used."""
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("SAM 3 settings")
        st = _settings()
        f = QtWidgets.QFormLayout(self)
        row = QtWidgets.QHBoxLayout()
        self.python = QtWidgets.QLineEdit(st.value("sam3/python", "") or "")
        self.python.setPlaceholderText(sam3_backend.find_python() or "path to the SAM 3 environment's python")
        browse = QtWidgets.QPushButton("…")
        browse.clicked.connect(self._browse)
        row.addWidget(self.python, 1)
        row.addWidget(browse)
        f.addRow("SAM 3 Python:", row)
        self.score = QtWidgets.QDoubleSpinBox()
        self.score.setRange(0, 1)
        self.score.setSingleStep(0.05)
        self.score.setValue(float(st.value("sam3/min_score", 0.5)))
        f.addRow("Keep objects with score ≥", self.score)
        self.ckpt = QtWidgets.QLineEdit(st.value("sam3/checkpoint", "") or "")
        self.ckpt.setPlaceholderText("blank = download from Hugging Face (needs access)")
        f.addRow("Checkpoint (optional):", self.ckpt)
        self.timeout = QtWidgets.QSpinBox()
        self.timeout.setRange(10, 7200)
        self.timeout.setSuffix(" s")
        self.timeout.setValue(int(st.value("sam3/timeout", 600)))
        f.addRow("Timeout:", self.timeout)
        help_lbl = QtWidgets.QLabel(sam3_backend.SETUP_HELP)
        help_lbl.setStyleSheet("color: #888; font-family: monospace;")
        help_lbl.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        f.addRow(help_lbl)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self._save)
        bb.rejected.connect(self.reject)
        f.addRow(bb)

    def _browse(self):
        p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "SAM 3 environment's python",
                                                     os.path.expanduser("~"))
        if p:
            self.python.setText(p)

    def _save(self):
        st = _settings()
        st.setValue("sam3/python", self.python.text().strip())
        st.setValue("sam3/min_score", self.score.value())
        st.setValue("sam3/checkpoint", self.ckpt.text().strip())
        st.setValue("sam3/timeout", self.timeout.value())
        self.accept()


class ReferenceDialog(QtWidgets.QDialog):
    """Pick a reference spectrum from the local library (IXAS XAS Data
    Library copy), download / update it, or open any file."""

    def __init__(self, parent, scan_range=None):
        super().__init__(parent)
        self.setWindowTitle("Reference spectra")
        self.resize(900, 560)
        self.scan_range = scan_range
        self.chosen: Optional[str] = None
        v = QtWidgets.QVBoxLayout(self)
        top = QtWidgets.QHBoxLayout()
        top.addWidget(QtWidgets.QLabel("Element"))
        self.element = QtWidgets.QComboBox()
        self.element.currentIndexChanged.connect(self._fill)
        top.addWidget(self.element)
        self.in_range = QtWidgets.QCheckBox("Only spectra covering this scan's energies")
        self.in_range.setChecked(scan_range is not None)
        self.in_range.setEnabled(scan_range is not None)
        self.in_range.toggled.connect(self._fill)
        top.addWidget(self.in_range)
        top.addStretch()
        v.addLayout(top)
        self.table = QtWidgets.QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["Element", "Edge", "Sample", "Beamline", "File"])
        self.table.horizontalHeader().setSectionResizeMode(2, QtWidgets.QHeaderView.Stretch)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.doubleClicked.connect(lambda _: self._accept_selected())
        v.addWidget(self.table, 1)
        self.info = QtWidgets.QLabel("")
        self.info.setWordWrap(True)
        v.addWidget(self.info)
        row = QtWidgets.QHBoxLayout()
        self.dl_btn = QtWidgets.QPushButton("Download / update library")
        self.dl_btn.setToolTip(f"Copy the IXAS XAS Data Library ({refs.IXAS_URL}, public domain) "
                               f"into {refs.library_dir()}. Files already there are skipped.")
        self.dl_btn.clicked.connect(self._download)
        row.addWidget(self.dl_btn)
        self.dl_prog = QtWidgets.QProgressBar()
        self.dl_prog.hide()
        row.addWidget(self.dl_prog, 1)
        row.addStretch()
        b_file = QtWidgets.QPushButton("From file…")
        b_file.clicked.connect(self._from_file)
        row.addWidget(b_file)
        b_ok = QtWidgets.QPushButton("Load selected")
        b_ok.setDefault(True)
        b_ok.clicked.connect(self._accept_selected)
        row.addWidget(b_ok)
        b_cancel = QtWidgets.QPushButton("Cancel")
        b_cancel.clicked.connect(self.reject)
        row.addWidget(b_cancel)
        v.addLayout(row)
        self._job = None
        self._reload()

    def _reload(self):
        self._entries = refs.entries()
        self._ranges = {}
        cur = self.element.currentText()
        self.element.blockSignals(True)
        self.element.clear()
        self.element.addItem("All")
        self.element.addItems(sorted({e["element"] for e in self._entries}))
        if cur:
            self.element.setCurrentText(cur)
        self.element.blockSignals(False)
        self._fill()

    def _range(self, e):
        key = e["file"]
        if key not in self._ranges:
            try:
                d = refs.read_xdi(refs.entry_path(e))
                self._ranges[key] = (d["energy"][0], d["energy"][-1])
            except Exception:
                self._ranges[key] = (np.nan, np.nan)
        return self._ranges[key]

    def _fill(self):
        el = self.element.currentText()
        rows = [e for e in self._entries if el in ("", "All") or e["element"] == el]
        if self.in_range.isChecked() and self.scan_range is not None:
            lo, hi = self.scan_range
            rows = [e for e in rows if self._range(e)[0] <= lo and self._range(e)[1] >= hi]
        self._rows = rows
        self.table.setRowCount(len(rows))
        for r, e in enumerate(rows):
            for c, txt in enumerate((e["element"], e["edge"], " ".join(e["sample"].split()),
                                     e["beamline"], os.path.basename(e["file"]))):
                self.table.setItem(r, c, QtWidgets.QTableWidgetItem(txt))
        self.table.resizeColumnsToContents()
        if not self._entries:
            self.info.setText("The library is empty. Press 'Download / update library' "
                              f"(about 6 MB from {refs.IXAS_URL}), or use 'From file…'.")
        else:
            self.info.setText(f"{len(rows)} of {len(self._entries)} spectra shown — local "
                              f"library {refs.library_dir()} (IXAS XAS Data Library, public domain).")

    def _accept_selected(self):
        r = self.table.currentRow()
        if 0 <= r < len(self._rows):
            self.chosen = refs.entry_path(self._rows[r])
            self.accept()

    def _from_file(self):
        start = next((d for d in XANES_GUI_CURVES if os.path.isdir(d)), os.getcwd())
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Load reference spectrum", start,
            "Spectra (*.xdi *.npy *.txt *.dat *.csv *.xmu *.nor);;All files (*)")
        if path:
            self.chosen = path
            self.accept()

    def _download(self):
        if self._job is not None and self._job.isRunning():
            return
        self.dl_btn.setEnabled(False)
        self.dl_prog.show()
        self._job = Job(lambda p, s: refs.download_ixas(log=lambda m: None, progress=p, stop=s), self)
        self._job.progress.connect(lambda i, n: (self.dl_prog.setMaximum(n), self.dl_prog.setValue(i)))
        self._job.result.connect(lambda n: self.info.setText(f"Downloaded {n} new spectra."))
        self._job.failed.connect(lambda m: self.info.setText(f"Download failed: {m}"))
        self._job.finished.connect(lambda: (self.dl_btn.setEnabled(True), self.dl_prog.hide(),
                                            self._reload()))
        self._job.start()

    def reject(self):
        if self._job is not None and self._job.isRunning():
            self._job.stop()
            self._job.wait(5000)
        super().reject()


class Volume3DDialog(QtWidgets.QDialog):
    """Open a 3D XANES series: the reconstructed volumes of one sample, one
    per energy. Shows which files are used, a quick XY / XZ preview of the
    highest-energy volume, and lets you choose the crop and binning (full
    volumes are ~100 GB each)."""

    PREVIEW = 400            # preview size (px) of the longest side

    def __init__(self, parent, path: str, binning: int = 4):
        super().__init__(parent)
        self.setWindowTitle("Open 3D XANES series")
        self.resize(1150, 780)
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            self.vols, self.notes = io.scan_series(io.find_series(path))
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if not self.vols:
            raise ValueError("no usable volumes:\n" + "\n".join(self.notes[:20]))
        self.shape = self.vols[0].shape
        nz, ny, nx = self.shape
        self.step = max(1, int(np.ceil(max(nx, ny, nz) / self.PREVIEW)))
        v = QtWidgets.QVBoxLayout(self)
        e = [x.energy for x in self.vols]
        head = QtWidgets.QLabel(
            f"<b>{len(self.vols)} volumes</b>, {e[0]:.1f}–{e[-1]:.1f} eV, each "
            f"{nx}×{ny}×{nz} (x×y×z) — {os.path.dirname(path)}")
        head.setWordWrap(True)
        v.addWidget(head)
        if self.notes:
            nl = QtWidgets.QPlainTextEdit("Left out:\n" + "\n".join(self.notes))
            nl.setReadOnly(True)
            nl.setMaximumHeight(90)
            v.addWidget(nl)

        # previews: XY (top view) and XZ (side view), linked through x
        glw = pg.GraphicsLayoutWidget()
        self.vb_xy = glw.addViewBox(row=0, col=0)
        self.vb_xz = glw.addViewBox(row=0, col=1)
        for vb, title in ((self.vb_xy, "XY"), (self.vb_xz, "XZ")):
            vb.setAspectLocked(True)
            vb.invertY(True)
        self.im_xy, self.im_xz = pg.ImageItem(), pg.ImageItem()
        self.vb_xy.addItem(self.im_xy)
        self.vb_xz.addItem(self.im_xz)
        pen = pg.mkPen("y", width=2)
        s = self.step
        self.roi_xy = pg.RectROI([0, 0], [nx / s, ny / s], pen=pen)
        self.roi_xz = pg.RectROI([0, 0], [nx / s, nz / s], pen=pen)
        for r in (self.roi_xy, self.roi_xz):
            r.addScaleHandle([0, 0], [1, 1])
        self.vb_xy.addItem(self.roi_xy)
        self.vb_xz.addItem(self.roi_xz)
        v.addWidget(glw, 1)
        cap = QtWidgets.QLabel("Left: XY slice (top view). Right: XZ slice (side view). Drag the "
                               "yellow boxes to the part of the sample to analyse.")
        cap.setStyleSheet("color: #888;")
        v.addWidget(cap)

        g = QtWidgets.QGridLayout()
        self.spins = {}
        for row, (ax, n) in enumerate((("z", nz), ("y", ny), ("x", nx))):
            g.addWidget(QtWidgets.QLabel(f"{ax} from"), row, 0)
            for col, end in ((1, "lo"), (3, "hi")):
                sb = QtWidgets.QSpinBox()
                sb.setRange(0, n)
                sb.setValue(0 if end == "lo" else n)
                sb.setKeyboardTracking(False)
                sb.valueChanged.connect(self._spins_changed)
                self.spins[ax + end] = sb
                g.addWidget(sb, row, col)
            g.addWidget(QtWidgets.QLabel("to"), row, 2)
        g.addWidget(QtWidgets.QLabel("Binning"), 0, 5)
        self.binning = QtWidgets.QComboBox()
        self.binning.addItems(["1", "2", "4", "8"])
        self.binning.setCurrentText(str(binning if binning in (1, 2, 4, 8) else 4))
        self.binning.setToolTip("Average b×b×b voxels while reading.")
        self.binning.currentIndexChanged.connect(lambda _: self._estimate())
        g.addWidget(self.binning, 0, 6)
        g.addWidget(QtWidgets.QLabel("Files read at once"), 1, 5)
        self.workers = QtWidgets.QSpinBox()
        self.workers.setRange(1, 16)
        self.workers.setValue(io.READ_WORKERS)
        self.workers.setToolTip("Volumes read in parallel (separate processes). 4 is about "
                                "2.7× faster than 1 on the beamline NFS; more helps little.")
        self.workers.valueChanged.connect(lambda _: self._estimate())
        g.addWidget(self.workers, 1, 6)
        self.zprev = QtWidgets.QPushButton("XY preview at crop centre")
        self.zprev.setToolTip("Re-read the XY preview in the middle of the z range, "
                              "and the XZ preview through the middle of the y range")
        self.zprev.clicked.connect(self._load_preview)
        g.addWidget(self.zprev, 2, 5, 1, 2)
        self.invert = QtWidgets.QCheckBox("Invert sign (sample reconstructed negative)")
        self.invert.setToolTip(
            "Multiply the volumes by −1 while loading. Some reconstructions give the sample "
            "negative values; absorption must be positive and grow across the edge.\n"
            "Ticked automatically when the strongest voxels of the highest-energy volume are "
            "negative and became more negative from the lowest energy.")
        self.invert.toggled.connect(lambda _: self._show_preview())
        g.addWidget(self.invert, 3, 0, 1, 5)
        g.setColumnStretch(4, 1)
        v.addLayout(g)
        self.est = QtWidgets.QLabel("")
        v.addWidget(self.est)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok |
                                        QtWidgets.QDialogButtonBox.Cancel)
        bb.button(QtWidgets.QDialogButtonBox.Ok).setText("Load")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.roi_xy.sigRegionChangeFinished.connect(lambda _: self._roi_changed("xy"))
        self.roi_xz.sigRegionChangeFinished.connect(lambda _: self._roi_changed("xz"))
        self._preview = None
        self._load_preview(check_sign=True)
        self._estimate()

    def _load_preview(self, check_sign=False):
        c = self.crop()
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            xy, xz = io.read_preview(self.vols[-1].path, self.step, z=(c[0] + c[1]) // 2,
                                     y=(c[2] + c[3]) // 2)
            if check_sign and len(self.vols) > 1:
                low = io.read_preview(self.vols[0].path, self.step)
                inv = io.sign_looks_inverted([xy, xz], list(low))
                self.invert.blockSignals(True)
                self.invert.setChecked(inv)
                self.invert.blockSignals(False)
                if inv:
                    self.invert.setText("Invert sign (sample reconstructed negative) — "
                                        "detected in this series")
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._preview = (xy, xz)
        self._show_preview()

    def _show_preview(self):
        if self._preview is None:
            return
        sign = -1.0 if self.invert.isChecked() else 1.0
        for im, a in ((self.im_xy, sign * self._preview[0]), (self.im_xz, sign * self._preview[1])):
            fin = a[np.isfinite(a)]
            lo, hi = np.percentile(fin, (1, 99)) if fin.size else (0, 1)
            im.setImage(np.nan_to_num(a, nan=lo), levels=(lo, hi), autoLevels=False)
        self.vb_xy.autoRange()
        self.vb_xz.autoRange()

    def crop(self):
        return tuple(self.spins[a + e].value() for a in "zyx" for e in ("lo", "hi"))

    def _spins_changed(self, *_):
        z0, z1, y0, y1, x0, x1 = self.crop()
        s = self.step
        for r, (a0, a1, b0, b1) in ((self.roi_xy, (x0, x1, y0, y1)),
                                    (self.roi_xz, (x0, x1, z0, z1))):
            r.blockSignals(True)
            r.setPos([a0 / s, b0 / s], update=False)
            r.setSize([max(1, a1 - a0) / s, max(1, b1 - b0) / s])
            r.blockSignals(False)
        self._estimate()

    def _roi_changed(self, which):
        s = self.step
        r = self.roi_xy if which == "xy" else self.roi_xz
        p, sz = r.pos(), r.size()
        x0, x1 = int(round(p.x() * s)), int(round((p.x() + sz.x()) * s))
        b0, b1 = int(round(p.y() * s)), int(round((p.y() + sz.y()) * s))
        vals = {"xlo": x0, "xhi": x1}
        vals.update({"ylo": b0, "yhi": b1} if which == "xy" else {"zlo": b0, "zhi": b1})
        for k, val in vals.items():
            sb = self.spins[k]
            sb.blockSignals(True)
            sb.setValue(int(np.clip(val, 0, sb.maximum())))
            sb.blockSignals(False)
        self._spins_changed()

    def _estimate(self):
        b = int(self.binning.currentText())
        try:
            c = io.crop_for_binning(self.crop(), self.shape, b)
        except ValueError as ex:
            self.est.setText(str(ex))
            return
        read, mem, sec = io.read_estimate(self.shape, c, len(self.vols), b, self.workers.value())
        dims = ((c[5] - c[4]) // b, (c[3] - c[2]) // b, (c[1] - c[0]) // b)
        warn = "  — <b>more than half of this computer's free memory</b>" \
            if mem > 0.5 * _free_memory_gb() else ""
        self.est.setText(
            f"Loaded volumes: {dims[0]}×{dims[1]}×{dims[2]} voxels (x×y×z) × {len(self.vols)} "
            f"energies = <b>{mem:.1f} GB</b> in memory{warn}. Reads {read:.0f} GB from disk, "
            f"roughly {sec / 60:.0f} min." if sec >= 90 else
            f"Loaded volumes: {dims[0]}×{dims[1]}×{dims[2]} voxels (x×y×z) × {len(self.vols)} "
            f"energies = <b>{mem:.1f} GB</b> in memory{warn}. Reads {read:.1f} GB from disk, "
            f"roughly {sec:.0f} s.")

    def values(self):
        b = int(self.binning.currentText())
        return (self.vols, io.crop_for_binning(self.crop(), self.shape, b), b,
                self.workers.value(), self.invert.isChecked())


def _free_memory_gb() -> float:
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1e6
    except OSError:
        pass
    return float("inf")


def scan_time(scan: io.Scan) -> float:
    """When the data were taken (file time of the data, or of the first
    volume of a 3D series; the source of an aligned stack)."""
    for p in (scan.info.get("files") or [])[:1] + [scan.info.get("source"), scan.path]:
        if p and os.path.exists(p):
            return os.path.getmtime(p)
    return time.time()


def auto_calibrate_enabled() -> bool:
    return _settings().value("calibration/auto", True, type=bool)


def auto_exclude_enabled() -> bool:
    return _settings().value("frames/auto_exclude", True, type=bool)


class FramesDialog(QtWidgets.QDialog):
    """Tick the energies used in spectra, maps and export. Frames that
    hold only noise (no structure, or nothing like the other frames) are
    unticked automatically when a scan is opened."""

    def __init__(self, parent, scan: io.Scan):
        super().__init__(parent)
        self.setWindowTitle("Energies used")
        self.resize(460, 520)
        self.scan = scan
        scores = scan.info.get("frame_scores")
        self.noisy = scan.info.get("frames_noisy")
        if self.noisy is None:
            self.noisy = np.zeros(scan.n, bool)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(QtWidgets.QLabel(
            "Unticked energies are left out of the spectra, edge maps, background "
            "and export.\n'noise' = the frame looks like noise only: little structure, "
            "little resemblance to the other frames, or (2D) almost no beam."))
        self.list = QtWidgets.QListWidget()
        for i, e in enumerate(scan.energy):
            txt = f"{i + 1:3d}   {e:9.2f} eV"
            if scores is not None:
                txt += f"    structure {scores[0][i]:5.2f}   similarity {scores[1][i]:5.2f}"
                if np.isfinite(scores[2][i]):
                    txt += f"   beam {100 * scores[2][i]:4.0f}%"
            if self.noisy[i]:
                txt += "   noise"
            it = QtWidgets.QListWidgetItem(txt)
            it.setFlags(it.flags() | QtCore.Qt.ItemIsUserCheckable)
            it.setCheckState(QtCore.Qt.Checked if scan.use[i] else QtCore.Qt.Unchecked)
            if self.noisy[i]:
                it.setForeground(QtGui.QColor("#e8a33d"))
            self.list.addItem(it)
        f = self.list.font()
        f.setFamily("monospace")
        self.list.setFont(f)
        lay.addWidget(self.list, 1)
        row = QtWidgets.QHBoxLayout()
        for label, fn in (("Select all", lambda: self._set(np.ones(scan.n, bool))),
                          ("Select none", lambda: self._set(np.zeros(scan.n, bool))),
                          ("Exclude noise", lambda: self._set(~self.noisy))):
            b = QtWidgets.QPushButton(label)
            b.clicked.connect(fn)
            row.addWidget(b)
        row.addStretch(1)
        lay.addLayout(row)
        self.auto = QtWidgets.QCheckBox("Untick noise-only energies automatically when opening data")
        self.auto.setChecked(auto_exclude_enabled())
        lay.addWidget(self.auto)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok |
                                        QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)

    def _set(self, use):
        for i in range(self.list.count()):
            self.list.item(i).setCheckState(QtCore.Qt.Checked if use[i] else QtCore.Qt.Unchecked)

    def selection(self) -> np.ndarray:
        return np.array([self.list.item(i).checkState() == QtCore.Qt.Checked
                         for i in range(self.list.count())])


class EnergyDialog(QtWidgets.QDialog):
    """Energy calibration of the open scan: as recorded, from a foil scan of
    the XANES GUI (Calibrate), or a manual offset. Shows the foil scan's
    derivative with its detected and tabulated edge."""

    def __init__(self, parent, scan: io.Scan):
        super().__init__(parent)
        self.setWindowTitle("Energy calibration")
        self.resize(720, 560)
        self.scan = scan
        rec = scan.recorded_energy
        self.t_scan = scan_time(scan)
        lay = QtWidgets.QVBoxLayout(self)
        intro = QtWidgets.QLabel(
            f"Recorded energies {rec[0]:.1f}–{rec[-1]:.1f} eV (monochromator set points, "
            f"data taken {time.strftime('%Y-%m-%d', time.localtime(self.t_scan))}). "
            "Calibrated energy = recorded − offset, the offset being where a reference foil "
            "has its edge in the recorded energies minus the tabulated edge.")
        intro.setWordWrap(True)
        lay.addWidget(intro)

        self.r_none = QtWidgets.QRadioButton("As recorded (no correction)")
        self.r_foil = QtWidgets.QRadioButton("From a foil scan")
        self.r_man = QtWidgets.QRadioButton("Offset set by hand")
        grid = QtWidgets.QGridLayout()
        grid.addWidget(self.r_none, 0, 0, 1, 4)
        grid.addWidget(self.r_foil, 1, 0)
        self.el = QtWidgets.QComboBox()
        self.el.addItems([f"{el} {calibration.EDGE_NAME[el]} ({e0:.0f} eV)"
                          for el, e0 in sorted(calibration.EDGES.items(), key=lambda kv: kv[1])])
        self._els = [el for el, _ in sorted(calibration.EDGES.items(), key=lambda kv: kv[1])]
        grid.addWidget(self.el, 1, 1)
        self.foil = QtWidgets.QComboBox()
        self.foil.setMinimumWidth(300)
        grid.addWidget(self.foil, 1, 2, 1, 2)
        grid.addWidget(self.r_man, 2, 0)
        self.man = QtWidgets.QDoubleSpinBox()
        self.man.setRange(-200, 200)
        self.man.setDecimals(2)
        self.man.setSuffix(" eV")
        grid.addWidget(self.man, 2, 1)
        lay.addLayout(grid)

        self.pw = pg.PlotWidget()
        self.pw.setLabel("bottom", "recorded energy (eV)")
        self.pw.setLabel("left", "d/dE of −ln(counts), foil scan")
        self.pw.addLegend(offset=(-10, 10))
        lay.addWidget(self.pw, 1)
        self.result = QtWidgets.QLabel("")
        self.result.setWordWrap(True)
        lay.addWidget(self.result)
        self.auto = QtWidgets.QCheckBox("Calibrate automatically when a dataset is opened "
                                        "(foil of the element, scan in force at that date)")
        self.auto.setChecked(auto_calibrate_enabled())
        lay.addWidget(self.auto)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)

        self._cal: Optional[calibration.Calibration] = None
        el = calibration.guess_element(rec[0], rec[-1]) or "Ni"
        src = scan.info.get("calibration_source", "")
        if scan.info.get("calibration_element"):
            el = scan.info["calibration_element"]
        self.el.setCurrentIndex(self._els.index(el))
        self._fill_foils(prefer=src)
        if scan.energy_offset == 0:
            self.r_none.setChecked(True)
        elif src and src != "manual":
            self.r_foil.setChecked(True)
        else:
            self.r_man.setChecked(True)
        self.man.setValue(scan.energy_offset)
        for w in (self.r_none, self.r_foil, self.r_man):
            w.toggled.connect(self._update)
        self.el.currentIndexChanged.connect(lambda _: (self._fill_foils(), self._update()))
        self.foil.currentIndexChanged.connect(lambda _: self._update())
        self.man.valueChanged.connect(lambda _: self._update())
        self._update()

    def _fill_foils(self, prefer=""):
        el = self._els[self.el.currentIndex()]
        self._scans = calibration.foil_scans(el)
        in_force = calibration.pick_foil_scan(self._scans, self.t_scan)
        self.foil.blockSignals(True)
        self.foil.clear()
        sel = 0
        for k, f in enumerate(self._scans):
            self.foil.addItem(f.label + ("  ← in force for this scan" if f is in_force else ""))
            if (prefer and os.path.realpath(f.path) == os.path.realpath(prefer)) or \
                    (not prefer and f is in_force):
                sel = k
        if not self._scans:
            self.foil.addItem(f"no {el} foil scan found")
        self.foil.setCurrentIndex(sel)
        self.foil.blockSignals(False)

    def _update(self):
        self.pw.clear()
        self._cal = None
        el = self._els[self.el.currentIndex()]
        e0 = calibration.EDGES[el]
        self.pw.addItem(pg.InfiniteLine(e0, pen=pg.mkPen("#aaaaaa", style=QtCore.Qt.DashLine),
                                        label=f"tabulated {e0:.0f}", labelOpts={"position": 0.9}))
        if self._scans and self.foil.currentIndex() < len(self._scans):
            f = self._scans[self.foil.currentIndex()]
            try:
                e, c = calibration.read_foil(f.path)
                g = np.arange(e[0], e[-1], 0.25)
                with np.errstate(divide="ignore", invalid="ignore"):
                    mu = np.interp(g, e, -np.log(c))
                from scipy.ndimage import gaussian_filter1d
                d = np.gradient(gaussian_filter1d(mu, 4), g)
                self.pw.plot(g, d, pen="#1f77b4", name=f.label)
                self._cal = calibration.from_foil(f.path, el)
                self.pw.addItem(pg.InfiniteLine(
                    self._cal.recorded_edge, pen=pg.mkPen("#d62728"),
                    label=f"foil edge {self._cal.recorded_edge:.1f}", labelOpts={"position": 0.75}))
            except Exception as ex:      # unreadable file
                self.result.setText(f"Cannot read {f.path}: {ex}")
        rec = self.scan.recorded_energy
        for x in (rec[0], rec[-1]):
            self.pw.addItem(pg.InfiniteLine(x, pen=pg.mkPen("#2ca02c", style=QtCore.Qt.DotLine)))
        foil = self.r_foil.isChecked()
        self.el.setEnabled(foil)
        self.foil.setEnabled(foil)
        self.man.setEnabled(self.r_man.isChecked())
        off, desc, _ = self.values()
        if self.r_none.isChecked():
            self.result.setText("Energies as recorded.")
        elif foil and self._cal is None:
            self.result.setText("No usable foil scan for this element.")
        else:
            self.result.setText(f"<b>Offset {off:+.2f} eV</b>: energies {rec[0] - off:.1f}–"
                                f"{rec[-1] - off:.1f} eV. {desc}")

    def values(self):
        """(offset eV, description, source path / 'manual' / '')."""
        if self.r_foil.isChecked() and self._cal is not None:
            return self._cal.offset, self._cal.describe(), self._cal.source
        if self.r_man.isChecked():
            c = calibration.Calibration(self.man.value(), source="manual")
            return c.offset, c.describe(), "manual"
        return 0.0, "", ""

    def element(self) -> str:
        return self._els[self.el.currentIndex()] if self.r_foil.isChecked() else ""


STATE_COLORS = {"ready": "#2ca02c", "partial": "#ff7f0e", "missing": "#d62728", "other": "#888888"}
STATE_TIPS = {"ready": "ready to analyse", "partial": "some reconstructions missing — the "
              "series opens with the ones there", "missing": "not reconstructed yet",
              "other": "not a XANES dataset"}


class _SortItem(QtWidgets.QTableWidgetItem):
    """Table item sorted by a number (UserRole) instead of its text."""
    def __lt__(self, other):
        a, b = self.data(QtCore.Qt.UserRole), other.data(QtCore.Qt.UserRole)
        if a is not None and b is not None:
            return a < b
        return super().__lt__(other)


class DatasetPanel(QtWidgets.QWidget):
    """Datasets of a beamline data folder in a table (like tomogui): XANES
    2D files, 3D XANES series (with their reconstructions in the recon
    folder) and aligned stacks. Double-click or Open → the 2D or 3D
    workflow, depending on the row."""

    open_requested = QtCore.pyqtSignal(object)        # catalog.Dataset
    COLS = ["", "Dataset", "Type", "Pts", "Range (eV)", "Status", "Size", "Modified", ""]
    SHORT = {"xanes2d": "2D", "xanes3d": "3D", "aligned2d": "Aligned 2D",
             "aligned3d": "Aligned 3D", "tomo": "Tomo"}

    def __init__(self, parent=None):
        super().__init__(parent)
        self.datasets: List[catalog.Dataset] = []
        self.current_path: Optional[str] = None
        self._job: Optional[Job] = None
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(4, 4, 4, 4)
        g = QtWidgets.QGridLayout()
        g.addWidget(QtWidgets.QLabel("Data Folder:"), 0, 0)
        self.data_path = QtWidgets.QLineEdit()
        self.data_path.returnPressed.connect(self.refresh)
        g.addWidget(self.data_path, 0, 1)
        b = QtWidgets.QPushButton("Browse")
        b.setToolTip("Pick the experiment's data folder")
        b.clicked.connect(self.browse)
        g.addWidget(b, 0, 2)
        self.refresh_btn = QtWidgets.QPushButton("Refresh")
        self.refresh_btn.setToolTip("Scan the folder again (only changed files are re-read)")
        self.refresh_btn.clicked.connect(self.refresh)
        g.addWidget(self.refresh_btn, 0, 3)
        g.addWidget(QtWidgets.QLabel("Recon Folder:"), 1, 0)
        self.recon_path = QtWidgets.QLineEdit()
        self.recon_path.setPlaceholderText("autofilled to <data folder>_rec — edit if recons live elsewhere")
        self.recon_path.setToolTip("Where the reconstructions of 3D XANES scans are looked up "
                                   "(<scan>_rec.h5)")
        self.recon_path.returnPressed.connect(self.refresh)
        g.addWidget(self.recon_path, 1, 1)
        b2 = QtWidgets.QPushButton("Browse")
        b2.clicked.connect(self.browse_recon)
        g.addWidget(b2, 1, 2)
        g.setColumnStretch(1, 1)
        v.addLayout(g)
        f = QtWidgets.QHBoxLayout()
        self.filter = QtWidgets.QLineEdit()
        self.filter.setPlaceholderText("Filter by name…")
        self.filter.textChanged.connect(lambda _: self._apply_filter())
        f.addWidget(self.filter, 1)
        self.kind = QtWidgets.QComboBox()
        self.kind.addItems(["All XANES", "XANES 2D", "XANES 3D", "Aligned"])
        self.kind.currentIndexChanged.connect(lambda _: self._apply_filter())
        f.addWidget(self.kind)
        self.show_tomo = QtWidgets.QCheckBox("Tomography")
        self.show_tomo.setToolTip("Also list tomography scans at one energy (not XANES)")
        self.show_tomo.toggled.connect(lambda _: self._apply_filter())
        f.addWidget(self.show_tomo)
        v.addLayout(f)
        self.table = QtWidgets.QTableWidget(0, len(self.COLS))
        self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        hdr = self.table.horizontalHeader()
        hdr.setSectionResizeMode(QtWidgets.QHeaderView.Interactive)
        hdr.setSectionResizeMode(0, QtWidgets.QHeaderView.Fixed)
        hdr.setStretchLastSection(False)
        hdr.setMinimumSectionSize(8)
        for c, w in enumerate((8, 200, 40, 36, 104, 110, 130, 88, 52)):
            self.table.setColumnWidth(c, w)
        self.table.cellDoubleClicked.connect(lambda r, _c: self._open_row(r))
        v.addWidget(self.table, 1)
        self.info = QtWidgets.QLabel("")
        self.info.setStyleSheet("color: #888;")
        self.info.setWordWrap(True)
        v.addWidget(self.info)
        self.progress = QtWidgets.QProgressBar()
        self.progress.hide()
        v.addWidget(self.progress)

    # folder
    def browse(self):
        start = self.data_path.text().strip() or os.getcwd()
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Select data folder", start)
        if d:
            self.set_folder(d)

    def browse_recon(self):
        start = self.recon_path.text().strip() or self.data_path.text().strip() or os.getcwd()
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Select recon folder", start)
        if d:
            self.recon_path.setText(d)
            self.refresh()

    def set_folder(self, folder: str):
        self.data_path.setText(folder)
        cur = self.recon_path.text().strip()
        if not cur or cur.endswith("_rec"):          # keep a custom recon folder
            self.recon_path.setText(folder.rstrip("/") + "_rec")
        self.refresh()

    def recon_folder(self) -> Optional[str]:
        return self.recon_path.text().strip() or None

    def refresh(self):
        folder = self.data_path.text().strip()
        if not folder or not os.path.isdir(folder):
            self.info.setText("Choose a data folder (Browse).")
            return
        if self._job is not None and self._job.isRunning():
            return
        _settings().setValue("datasets/folder", folder)
        _settings().setValue("datasets/recon", self.recon_path.text().strip())
        recon = self.recon_folder()
        self.refresh_btn.setEnabled(False)
        self.progress.setValue(0)
        self.progress.show()
        self.info.setText(f"Scanning {folder}…")
        t0 = time.time()
        self._job = Job(lambda p, s: catalog.scan_folder(folder, recon, p, s), self)
        self._job.progress.connect(lambda i, n: (self.progress.setMaximum(n), self.progress.setValue(i)))
        self._job.result.connect(lambda ds: self._fill(ds, time.time() - t0))
        self._job.failed.connect(lambda m: self.info.setText(f"Scan failed: {m}"))
        self._job.finished.connect(lambda: (self.progress.hide(), self.refresh_btn.setEnabled(True)))
        self._job.start()

    def stop(self):
        if self._job is not None and self._job.isRunning():
            self._job.stop()
            self._job.wait(5000)

    # table
    def _fill(self, datasets, dt):
        self.datasets = datasets
        t = self.table
        t.setSortingEnabled(False)
        t.setRowCount(0)
        for d in datasets:
            r = t.rowCount()
            t.insertRow(r)
            mark = QtWidgets.QTableWidgetItem("")
            mark.setBackground(QtGui.QColor(STATE_COLORS.get(d.state, "#888")))
            mark.setToolTip(STATE_TIPS.get(d.state, ""))
            mark.setData(QtCore.Qt.UserRole + 1, d)
            t.setItem(r, 0, mark)
            name = QtWidgets.QTableWidgetItem(d.name)
            name.setToolTip(f"{d.name}\n{d.path}" + (f"\n{len(d.files)} scans" if len(d.files) > 1 else ""))
            t.setItem(r, 1, name)
            ty = QtWidgets.QTableWidgetItem(self.SHORT.get(d.kind, d.kind))
            ty.setToolTip(d.label)
            ty.setTextAlignment(QtCore.Qt.AlignCenter)
            t.setItem(r, 2, ty)
            n = _SortItem(str(d.n_energies))
            n.setData(QtCore.Qt.UserRole, d.n_energies)
            n.setTextAlignment(QtCore.Qt.AlignCenter)
            t.setItem(r, 3, n)
            rng = _SortItem(f"{d.e_min:.0f}–{d.e_max:.0f}" if np.isfinite(d.e_min) else "?")
            rng.setData(QtCore.Qt.UserRole, float(d.e_min) if np.isfinite(d.e_min) else 0.0)
            t.setItem(r, 4, rng)
            st = QtWidgets.QTableWidgetItem(d.status)
            st.setForeground(QtGui.QColor(STATE_COLORS.get(d.state, "#888")))
            st.setToolTip(d.detail or STATE_TIPS.get(d.state, ""))
            t.setItem(r, 5, st)
            size = QtWidgets.QTableWidgetItem(d.size.replace(" (x×y×z)", ""))
            size.setToolTip(f"{d.size}, {catalog.format_bytes(d.nbytes)} on disk")
            t.setItem(r, 6, size)
            mt = _SortItem(time.strftime("%m-%d %H:%M", time.localtime(d.mtime)))
            mt.setData(QtCore.Qt.UserRole, d.mtime)
            t.setItem(r, 7, mt)
            btn = QtWidgets.QPushButton("Open")
            btn.setEnabled(d.openable)
            btn.setToolTip({"xanes2d": "Load the XANES 2D file",
                            "xanes3d": "Choose crop and binning, then load the reconstructed volumes",
                            }.get(d.kind, "Open"))
            btn.clicked.connect(lambda _c, d=d: self.open_requested.emit(d))
            t.setCellWidget(r, 8, btn)
        t.setSortingEnabled(True)
        self._apply_filter()
        self.mark_current(self.current_path, getattr(self, "_current_series", None))
        kinds = {}
        for d in datasets:
            kinds[d.label] = kinds.get(d.label, 0) + 1
        self.info.setText(f"{len(datasets)} datasets ({', '.join(f'{v} {k}' for k, v in kinds.items())}) "
                          f"— scanned in {dt:.1f} s. Double-click or Open to analyse.")

    def _row_dataset(self, r) -> Optional["catalog.Dataset"]:
        it = self.table.item(r, 0)
        return it.data(QtCore.Qt.UserRole + 1) if it is not None else None

    def _apply_filter(self):
        text = self.filter.text().strip().lower()
        want = {0: ("xanes2d", "xanes3d", "aligned2d", "aligned3d"), 1: ("xanes2d",),
                2: ("xanes3d",), 3: ("aligned2d", "aligned3d")}[self.kind.currentIndex()]
        for r in range(self.table.rowCount()):
            d = self._row_dataset(r)
            if d is None:
                continue
            ok = (d.kind in want or (d.kind == "tomo" and self.show_tomo.isChecked())) and \
                (not text or text in d.name.lower())
            self.table.setRowHidden(r, not ok)

    def _open_row(self, r):
        d = self._row_dataset(r)
        if d is not None and d.openable:
            self.open_requested.emit(d)

    def mark_current(self, path: Optional[str], series: Optional[str] = None):
        """Bold the row of the dataset open in the window (2D: by file; 3D:
        by series name)."""
        self.current_path, self._current_series = path, series
        for r in range(self.table.rowCount()):
            d = self._row_dataset(r)
            bold = d is not None and (
                (series is not None and d.kind == "xanes3d" and d.name == series) or
                (series is None and path is not None and (path == d.path or path in d.files)))
            for c in range(1, 8):
                it = self.table.item(r, c)
                if it is not None:
                    f = it.font()
                    f.setBold(bold)
                    it.setFont(f)


# ── main window ───────────────────────────────────────────────────────────

class MainWindow(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP)
        self.resize(1900, 950)
        self.scan: Optional[io.Scan] = None
        self._reload_fn = None                     # how the current scan was opened
        self.spectra: List[Spectrum] = []
        self.point_spec: Optional[Spectrum] = None
        self.ref: Optional[tuple] = None            # (energy, mu, name)
        self.ref_curve = None
        self.job: Optional[Job] = None
        self._levels_set = False
        self._n_roi = 0
        self._maps = None                          # (step, edge energy) cache
        self.sample_mask: Optional[np.ndarray] = None
        self._contrast = None                      # post-edge mean used to segment
        self._bg_cache = {}                        # flat-field on/off → (N,) levels
        self.scalebar = None
        self.sb_cfg = load_scalebar_settings()
        self._build()
        self._build_datasets()
        self._set_enabled(False)

    # ── layout ──────────────────────────────────────────────────────────
    def _build(self):
        tb = self.addToolBar("Main")
        tb.setMovable(False)
        self.act_open = tb.addAction("Open…", self.open_dialog)
        self.act_open.setToolTip("XANES 2D file, a reconstructed volume of a 3D XANES series "
                                 "(*_rec.h5 — the whole series is found), or a saved aligned stack")
        tb.addWidget(QtWidgets.QLabel("  Binning "))
        self.binning = QtWidgets.QComboBox()
        self.binning.addItems(["1", "2", "4"])
        self.binning.setCurrentIndex(1)
        self.binning.setToolTip("Average N×N pixels when loading: faster, less memory, "
                                "less noise per pixel.")
        tb.addWidget(self.binning)
        tb.addWidget(QtWidgets.QLabel("  Dark "))
        self.dark = QtWidgets.QDoubleSpinBox()
        self.dark.setRange(0, 65535)
        self.dark.setDecimals(1)
        self.dark.setToolTip("Camera dark level (counts) subtracted from images and "
                             "references. XANES 2D files contain no dark images.")
        tb.addWidget(self.dark)
        self.act_reload = tb.addAction("Reload", self.reload)
        tb.addSeparator()
        self.energy_btn = QtWidgets.QToolButton()
        self.energy_btn.setText("Energy: —")
        self.energy_btn.setToolTip("Energy calibration (foil scans of the XANES GUI): "
                                   "click to change")
        self.energy_btn.clicked.connect(self.energy_dialog)
        tb.addWidget(self.energy_btn)
        self.frames_btn = QtWidgets.QToolButton()
        self.frames_btn.setText("Energies —")
        self.frames_btn.setToolTip("Energies used in spectra and maps: tick / untick them. "
                                   "Noise-only frames are unticked automatically.")
        self.frames_btn.clicked.connect(self.frames_dialog)
        tb.addWidget(self.frames_btn)
        tb.addSeparator()
        self.flat_chk = QtWidgets.QCheckBox("Flat-field correction")
        self.flat_chk.setChecked(True)
        self.flat_chk.setToolTip(
            "On: every image is divided by its own reference image (done at load, "
            "before any registration), shown as −ln(I/I0).\n"
            "Off: the raw images (minus dark), shown as −ln(I) or counts.\n"
            "Registration shifts are applied to both, so you can switch at any time.")
        self.flat_chk.toggled.connect(self._toggle_flat)
        tb.addWidget(self.flat_chk)
        tb.addSeparator()
        self.act_register = tb.addAction("Register…", self.register_dialog)
        self.act_save_shifts = tb.addAction("Save shifts…", self.save_shifts_dialog)
        self.act_save_shifts.setToolTip("Save the registration shifts (full-resolution pixels "
                                        "vs energy) to reuse them on other scans")
        self.act_load_shifts = tb.addAction("Load shifts…", self.load_shifts_dialog)
        self.act_load_shifts.setToolTip("Apply shifts saved from another scan (matched by "
                                        "energy, converted to this binning)")
        self.act_save = tb.addAction("Save aligned stack…", self.save_aligned)
        tb.addSeparator()
        self.act_ref = tb.addAction("Load reference…", self.load_reference_dialog)
        self.act_export = tb.addAction("Export spectra…", self.export_dialog)
        self.act_maps = tb.addAction("Save maps…", self.save_maps_dialog)
        self.act_maps.setToolTip("Edge-step and edge-energy maps of the whole image / volume "
                                 "(pre/post-edge ranges from the plot) to HDF5 or TIFF")

        split = QtWidgets.QSplitter(QtCore.Qt.Horizontal)
        self.setCentralWidget(split)

        # image side
        left = QtWidgets.QWidget()
        lv = QtWidgets.QVBoxLayout(left)
        self.glw = pg.GraphicsLayoutWidget()
        self.vb = self.glw.addViewBox()
        self.vb.setAspectLocked(True)
        self.vb.invertY(True)
        self.img = pg.ImageItem()
        self.vb.addItem(self.img)
        self.hist = pg.HistogramLUTItem()
        self.hist.setImageItem(self.img)
        self.glw.addItem(self.hist)
        self.img.scene().sigMouseClicked.connect(self._on_click)
        self.img.scene().sigMouseMoved.connect(self._on_hover)
        lv.addWidget(self.glw, 1)

        srow = QtWidgets.QHBoxLayout()
        self.slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.slider.valueChanged.connect(self._show_frame)
        self.e_lbl = QtWidgets.QLabel("—")
        self.e_lbl.setMinimumWidth(190)
        srow.addWidget(QtWidgets.QLabel("Energy"))
        srow.addWidget(self.slider, 1)
        srow.addWidget(self.e_lbl)
        lv.addLayout(srow)

        # 3D: which plane through the volume is shown
        self.slice_box = QtWidgets.QWidget()
        zrow = QtWidgets.QHBoxLayout(self.slice_box)
        zrow.setContentsMargins(0, 0, 0, 0)
        self.view_combo = QtWidgets.QComboBox()
        self.view_combo.addItems(VIEWS)
        self.view_combo.setToolTip("Plane through the volume shown in the image")
        self.view_combo.currentIndexChanged.connect(self._view_changed)
        zrow.addWidget(self.view_combo)
        self.slice_slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.slice_slider.valueChanged.connect(lambda _: self._slice_changed())
        zrow.addWidget(self.slice_slider, 1)
        self.slice_lbl = QtWidgets.QLabel("—")
        self.slice_lbl.setMinimumWidth(190)
        zrow.addWidget(self.slice_lbl)
        lv.addWidget(self.slice_box)
        self.slice_box.hide()

        crow = QtWidgets.QHBoxLayout()
        self.display = QtWidgets.QComboBox()
        self.display.addItems(["Absorption (−ln I/I0)", "Transmission (I/I0)",
                               "Edge energy map", "Edge step map"])
        self.display.setToolTip(
            "Edge energy map: each pixel coloured by the energy where its spectrum "
            "reaches half the edge step (pre/post-edge ranges from the plot).\n"
            "Edge step map: size of the edge jump — where the element is.\n"
            "Run them after registration.")
        self.display.currentIndexChanged.connect(self._display_changed)
        crow.addWidget(self.display)
        self.cmap = QtWidgets.QComboBox()
        self.cmap.addItems(["turbo", "viridis", "plasma", "inferno", "CET-R4"])
        self.cmap.setToolTip("Colour scale of the maps")
        self.cmap.currentIndexChanged.connect(lambda _: self._show_frame(relevel=True))
        crow.addWidget(self.cmap)
        self.mask_lbl = QtWidgets.QLabel("  Mask step <")
        crow.addWidget(self.mask_lbl)
        self.mask = QtWidgets.QDoubleSpinBox()
        self.mask.setRange(0, 100)
        self.mask.setValue(15)
        self.mask.setSuffix(" % of max")
        self.mask.setToolTip("Pixels whose edge step is below this fraction of the largest "
                             "step (99th percentile) are left blank in the edge-energy map.")
        self.mask.valueChanged.connect(lambda _: self._show_frame(relevel=True))
        crow.addWidget(self.mask)
        crow.addWidget(QtWidgets.QLabel("  Point average"))
        self.pt_size = QtWidgets.QSpinBox()
        self.pt_size.setRange(1, 51)
        self.pt_size.setSingleStep(2)
        self.pt_size.setValue(3)
        self.pt_size.setSuffix(" px")
        self.pt_size.setToolTip("A clicked point averages an N×N square around it.")
        self.pt_size.valueChanged.connect(lambda _: (self._update_spectrum(self.point_spec),
                                                     self._refresh_overlays()))
        crow.addWidget(self.pt_size)
        crow.addStretch()
        lv.addLayout(crow)
        crow = QtWidgets.QHBoxLayout()            # second row: overlays
        self.reg_region_chk = QtWidgets.QCheckBox("Registration region")
        self.reg_region_chk.setToolTip("A dashed box: registration compares only what "
                                       "is inside it. Put it on a sharp feature that is "
                                       "visible at all energies.")
        self.reg_region_chk.toggled.connect(self._toggle_reg_region)
        crow.addWidget(self.reg_region_chk)
        self.sb_chk = QtWidgets.QCheckBox("Scale bar")
        self.sb_chk.toggled.connect(lambda _: self._update_scalebar())
        crow.addWidget(self.sb_chk)
        self.sb_btn = QtWidgets.QToolButton()
        self.sb_btn.setText("…")
        self.sb_btn.setToolTip("Scale bar settings: pixel size, length, colour, size, position")
        self.sb_btn.clicked.connect(self.scalebar_dialog)
        crow.addWidget(self.sb_btn)
        crow.addStretch()
        lv.addLayout(crow)

        brow = QtWidgets.QHBoxLayout()
        brow.addWidget(QtWidgets.QLabel("Background:"))
        self.seg_method = QtWidgets.QComboBox()
        self.seg_method.addItems(["Threshold", "SAM 3"])
        self.seg_method.setToolTip("How Find sample segments the sample in the post-edge image:\n"
                                   "Threshold — automatic (Otsu) threshold, editable;\n"
                                   "SAM 3 — Meta's Segment Anything 3 with a text prompt "
                                   "(needs a SAM 3 environment, see …).")
        self.seg_method.currentIndexChanged.connect(lambda _: self._bg_controls())
        brow.addWidget(self.seg_method)
        self.sam_prompt = QtWidgets.QLineEdit("particle")
        self.sam_prompt.setMaximumWidth(140)
        self.sam_prompt.setToolTip("What SAM 3 should find (text prompt), e.g. particle, cell, grain")
        brow.addWidget(self.sam_prompt)
        self.sam_btn = QtWidgets.QToolButton()
        self.sam_btn.setText("…")
        self.sam_btn.setToolTip("SAM 3 settings (environment, score, checkpoint)")
        self.sam_btn.clicked.connect(lambda: Sam3Dialog(self).exec_())
        brow.addWidget(self.sam_btn)
        self.btn_find = QtWidgets.QPushButton("Find sample")
        self.btn_find.setToolTip("Segment the sample in the mean of the post-edge images (red "
                                 "range on the plot) with an automatic (Otsu) threshold.")
        self.btn_find.clicked.connect(self.find_sample)
        brow.addWidget(self.btn_find)
        brow.addWidget(QtWidgets.QLabel("Threshold"))
        self.thr = QtWidgets.QDoubleSpinBox()
        self.thr.setRange(-100, 100)
        self.thr.setDecimals(3)
        self.thr.setSingleStep(0.01)
        self.thr.setToolTip("Pixels above this (post-edge mean absorption, lightly smoothed) "
                            "are sample. Set automatically by Find sample.")
        self.thr.setKeyboardTracking(False)        # 3D segmentation takes seconds
        self.thr.valueChanged.connect(lambda _: self._segment())
        brow.addWidget(self.thr)
        brow.addStretch()
        lv.addLayout(brow)
        brow = QtWidgets.QHBoxLayout()            # second row: what to do with it
        self.bg_sub = QtWidgets.QCheckBox("Subtract background")
        self.bg_sub.setToolTip("At every energy subtract the median absorption of the background "
                               "(away from the sample): empty areas become 0, and beam-intensity "
                               "changes between image and reference are removed.")
        self.bg_sub.toggled.connect(lambda _: self._bg_changed())
        brow.addWidget(self.bg_sub)
        self.bg_hide = QtWidgets.QCheckBox("Hide background")
        self.bg_hide.setToolTip("Blank everything outside the sample in the image and the maps.")
        self.bg_hide.toggled.connect(lambda _: self._bg_changed(spectra_too=False))
        brow.addWidget(self.bg_hide)
        self.bg_outline = QtWidgets.QCheckBox("Outline")
        self.bg_outline.setChecked(True)
        self.bg_outline.toggled.connect(lambda _: self._draw_outline())
        brow.addWidget(self.bg_outline)
        self.bg_info = QtWidgets.QLabel("")
        self.bg_info.setStyleSheet("color: #888;")
        self.bg_info.setSizePolicy(QtWidgets.QSizePolicy.Ignored, QtWidgets.QSizePolicy.Preferred)
        brow.addWidget(self.bg_info)
        brow.addStretch()
        lv.addLayout(brow)
        self.outline_img = pg.ImageItem()
        self.outline_img.setZValue(5)
        self.vb.addItem(self.outline_img)

        rrow = QtWidgets.QHBoxLayout()
        for text, kind in (("+ Rectangle", "rect"), ("+ Ellipse", "ellipse"),
                           ("+ Polygon", "polygon")):
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(lambda _, k=kind: self.add_roi(k))
            rrow.addWidget(b)
            setattr(self, f"btn_{kind}", b)
        self.btn_keep = QtWidgets.QPushButton("Keep point")
        self.btn_keep.setToolTip("Turn the clicked point into a permanent entry, so the "
                                 "next click adds a new one.")
        self.btn_keep.clicked.connect(self.keep_point)
        rrow.addWidget(self.btn_keep)
        self.depth_lbl = QtWidgets.QLabel("  Region depth")
        rrow.addWidget(self.depth_lbl)
        self.depth = QtWidgets.QSpinBox()
        self.depth.setRange(1, 10000)
        self.depth.setValue(5)
        self.depth.setSuffix(" slices")
        self.depth.setToolTip("3D: a region is the shape drawn on the plane, extended through "
                              "this many slices centred on the slice shown when it is placed "
                              "or moved.")
        rrow.addWidget(self.depth)
        lv.addLayout(rrow)
        hint = QtWidgets.QLabel("Click the image for the spectrum of a point. Add regions "
                                "with the buttons; drag them, their spectrum follows. 3D: "
                                "regions outside the slab of the slice shown are dashed.")
        hint.setStyleSheet("color: #888;")
        hint.setWordWrap(True)
        lv.addWidget(hint)
        split.addWidget(left)

        # spectrum side
        right = QtWidgets.QWidget()
        rv = QtWidgets.QVBoxLayout(right)
        self.plot = pg.PlotWidget()
        self.plot.addLegend(offset=(10, 10))
        self.plot.setLabel("bottom", "Energy", "eV")
        self.plot.getAxis("bottom").enableAutoSIPrefix(False)    # stay in eV
        self.plot.setLabel("left", "Absorption −ln(I/I0)")
        self.plot.showGrid(x=True, y=True, alpha=0.2)
        self.e_line = pg.InfiniteLine(angle=90, pen=pg.mkPen("#888", style=QtCore.Qt.DashLine))
        self.plot.addItem(self.e_line)
        self.pre_region = pg.LinearRegionItem(brush=(80, 80, 255, 40))
        self.post_region = pg.LinearRegionItem(brush=(255, 80, 80, 40))
        for r in (self.pre_region, self.post_region):
            r.sigRegionChangeFinished.connect(self._ranges_changed)
        rv.addWidget(self.plot, 3)

        nrow = QtWidgets.QHBoxLayout()
        self.norm_chk = QtWidgets.QCheckBox("Normalize (edge step)")
        self.norm_chk.setToolTip("Subtract a line fitted in the blue (pre-edge) range and "
                                 "divide by the edge step, using a line fitted in the red "
                                 "(post-edge) range. Drag the ranges on the plot.")
        self.norm_chk.toggled.connect(self._toggle_norm)
        nrow.addWidget(self.norm_chk)
        self.e0_lbl = QtWidgets.QLabel("")
        nrow.addWidget(self.e0_lbl)
        nrow.addStretch()
        rv.addLayout(nrow)

        refbox = QtWidgets.QGroupBox("Reference spectrum")
        rf = QtWidgets.QHBoxLayout(refbox)
        self.ref_lbl = QtWidgets.QLabel("none — Load reference…")
        rf.addWidget(self.ref_lbl, 1)
        rf.addWidget(QtWidgets.QLabel("Energy shift"))
        self.ref_shift = QtWidgets.QDoubleSpinBox()
        self.ref_shift.setRange(-500, 500)
        self.ref_shift.setDecimals(2)
        self.ref_shift.setSuffix(" eV")
        self.ref_shift.valueChanged.connect(lambda _: self._replot_all())
        rf.addWidget(self.ref_shift)
        self.ref_clear = QtWidgets.QPushButton("Remove")
        self.ref_clear.clicked.connect(self.clear_reference)
        rf.addWidget(self.ref_clear)
        rv.addWidget(refbox)

        listbox = QtWidgets.QGroupBox("Spectra")
        lb = QtWidgets.QVBoxLayout(listbox)
        self.list = QtWidgets.QListWidget()
        self.list.itemChanged.connect(self._on_item_changed)
        self.list.currentItemChanged.connect(lambda *_: self._update_rfactor())
        lb.addWidget(self.list)
        brow = QtWidgets.QHBoxLayout()
        self.btn_remove = QtWidgets.QPushButton("Remove selected")
        self.btn_remove.clicked.connect(self.remove_selected)
        brow.addWidget(self.btn_remove)
        brow.addStretch()
        self.rf_lbl = QtWidgets.QLabel("")
        brow.addWidget(self.rf_lbl)
        lb.addLayout(brow)
        rv.addWidget(listbox, 2)
        split.addWidget(right)
        split.setSizes([800, 700])

        self.progress = QtWidgets.QProgressBar()
        self.progress.setMaximumWidth(260)
        self.progress.hide()
        self.cancel_btn = QtWidgets.QPushButton("Cancel")
        self.cancel_btn.hide()
        self.cancel_btn.clicked.connect(lambda: self.job and self.job.stop())
        self.statusBar().addPermanentWidget(self.progress)
        self.statusBar().addPermanentWidget(self.cancel_btn)
        self.reg_roi = None

    def _build_datasets(self):
        """Datasets of a data folder (table, like tomogui), docked on the left."""
        self.datasets = DatasetPanel(self)
        self.datasets.open_requested.connect(self.open_dataset)
        self.dock = QtWidgets.QDockWidget("Datasets", self)
        self.dock.setObjectName("datasets")
        self.dock.setWidget(self.datasets)
        self.dock.setFeatures(QtWidgets.QDockWidget.DockWidgetMovable |
                              QtWidgets.QDockWidget.DockWidgetFloatable |
                              QtWidgets.QDockWidget.DockWidgetClosable)
        self.addDockWidget(QtCore.Qt.LeftDockWidgetArea, self.dock)
        self.datasets.setMinimumWidth(360)
        # sizes only stick once the window is laid out
        QtCore.QTimer.singleShot(0, lambda: self.resizeDocks([self.dock], [760], QtCore.Qt.Horizontal))
        act = self.dock.toggleViewAction()
        act.setText("Datasets")
        act.setToolTip("Show / hide the table of datasets in the data folder")
        tb = self.findChild(QtWidgets.QToolBar)
        tb.insertAction(self.act_open, act)
        st = _settings()
        if st.value("datasets/recon", ""):
            self.datasets.recon_path.setText(st.value("datasets/recon", ""))

    def open_dataset(self, d):
        """Open a row of the dataset table with the workflow of its kind."""
        if d.kind == "xanes3d":
            self.open_series_dialog(d.path)         # a written reconstruction
        else:
            self.open_file(d.path)

    def closeEvent(self, ev):
        self.datasets.stop()
        super().closeEvent(ev)

    def _set_enabled(self, on: bool):
        for w in (self.act_reload, self.energy_btn, self.frames_btn, self.act_register, self.act_save, self.act_export,
                  self.act_save_shifts, self.act_load_shifts, self.btn_find,
                  self.btn_rect, self.btn_ellipse, self.btn_polygon, self.btn_keep,
                  self.btn_remove, self.reg_region_chk, self.norm_chk, self.slider,
                  self.sb_chk, self.sb_btn, self.act_maps, self.view_combo, self.slice_slider):
            w.setEnabled(on)
        self._bg_controls()
        self._map_controls()

    # ── jobs ────────────────────────────────────────────────────────────
    def _run(self, label, fn, done):
        if self.job is not None and self.job.isRunning():
            return
        self.statusBar().showMessage(label)
        self.progress.setValue(0)
        self.progress.show()
        self.cancel_btn.show()
        self.job = Job(fn, self)
        self.job.progress.connect(lambda i, n: (self.progress.setMaximum(n),
                                                self.progress.setValue(i)))
        self.job.result.connect(done)
        self.job.failed.connect(lambda m: QtWidgets.QMessageBox.warning(self, APP, m))
        self.job.finished.connect(lambda: (self.progress.hide(), self.cancel_btn.hide()))
        self.job.start()

    # ── loading ─────────────────────────────────────────────────────────
    def open_dialog(self):
        start = os.path.dirname(self.scan.path) if self.scan else os.getcwd()
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Open XANES 2D file, 3D reconstruction or aligned stack", start,
            "HDF5 (*.h5 *.hdf5 *.hdf);;All files (*)")
        if path:
            self.open_file(path)

    def open_file(self, path):
        """Open by content: XANES 2D file, aligned stack (2D/3D), or one
        reconstructed volume of a 3D series (then the whole series)."""
        kind = io.file_kind(path)
        if kind == "tomo":
            # tomocupy writes <folder>_rec/<name>_rec.h5
            rec = os.path.join(os.path.dirname(os.path.abspath(path)) + "_rec",
                               os.path.splitext(os.path.basename(path))[0] + "_rec.h5")
            if os.path.exists(rec):
                path, kind = rec, "recon"
            else:
                QtWidgets.QMessageBox.information(
                    self, APP, f"{os.path.basename(path)} is a raw tomography scan. Reconstruct "
                    "the scans of the series (tomocupy) and open one of the *_rec.h5 files.")
                return
        if kind == "recon":
            self.open_series_dialog(path)
        elif kind == "aligned":
            self._open_with(path, lambda p, s: io.load_aligned(path, p, s))
        elif kind == "xanes2d":
            b, dark = int(self.binning.currentText()), self.dark.value()
            self._open_with(path, lambda p, s: io.load_scan(path, b, dark, p, s))
        else:
            QtWidgets.QMessageBox.warning(self, APP, f"{os.path.basename(path)}: not a XANES 2D "
                                          "file, a reconstruction or an aligned stack.")

    def open_series_dialog(self, path):
        try:
            dlg = Volume3DDialog(self, path, int(self.binning.currentText()) * 2)
        except Exception as ex:
            QtWidgets.QMessageBox.warning(self, APP, f"Cannot open the series of "
                                          f"{os.path.basename(path)}:\n{ex}")
            return
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        vols, crop, b, workers, invert = dlg.values()
        self._open_with(vols[0].path, lambda p, s: io.load_volume_series(
            vols, crop, b, p, s, workers=workers, invert=invert))

    def _open_with(self, path, loader):
        t0 = time.time()

        def done(scan):
            self._reload_fn = (path, loader)
            self._set_scan(scan)
            self.datasets.mark_current(path, scan.info.get("series") if scan.is3d and
                                       "files" in scan.info else None)
            sh = scan.od.shape
            if scan.is3d:
                c = scan.info.get("crop")
                msg = (f"{scan.info.get('series', os.path.basename(path))}: {scan.n} volumes "
                       f"{scan.energy[0]:.1f}–{scan.energy[-1]:.1f} eV, {sh[3]}×{sh[2]}×{sh[1]} "
                       f"voxels (x×y×z, binning {scan.binning}"
                       + (f", crop z {c[0]}–{c[1]} y {c[2]}–{c[3]} x {c[4]}–{c[5]}" if c else "")
                       + ")")
                if scan.info.get("inverted"):
                    msg += "; sign inverted"
                if scan.info.get("skipped"):
                    msg += f"; left out: {'; '.join(scan.info['skipped'])}"
            else:
                msg = (f"{os.path.basename(path)}: {scan.n} energies "
                       f"{scan.energy[0]:.1f}–{scan.energy[-1]:.1f} eV, images "
                       f"{sh[2]}×{sh[1]} (binning {scan.binning})"
                       + (f", {scan.info['n_flats']} references" if "n_flats" in scan.info else ""))
            ex = ~scan.use
            if ex.any():
                why = ("noise only" if scan.info.get("frames_auto") else "as saved")
                msg += (f"; {ex.sum()} energies excluded ({why}): "
                        + ", ".join(f"{v:.1f}" for v in scan.energy[ex]) + " eV")
            self.statusBar().showMessage(f"{msg} — {time.time() - t0:.1f} s")
        self._run(f"Loading {os.path.basename(path)}…", loader, done)

    def reload(self):
        if self._reload_fn:
            self._open_with(*self._reload_fn)

    def _calibrate_on_open(self, scan: io.Scan):
        """Aligned stacks saved with a calibration keep it; otherwise, if
        enabled, the foil scan in force when the data were taken."""
        if "energy_offset_saved" in scan.info:
            if scan.energy_offset and not scan.info.get("calibration"):
                scan.info["calibration"] = f"recorded energy − {scan.energy_offset:.2f} eV"
            return
        if not auto_calibrate_enabled():
            return
        rec = scan.recorded_energy
        try:
            cal = calibration.auto(rec[0], rec[-1], scan_time(scan))
        except Exception:
            cal = None
        if cal is not None:
            scan.set_energy_offset(cal.offset)
            scan.info.update(calibration=cal.describe(), calibration_source=cal.source,
                             calibration_element=cal.element)

    def _update_energy_btn(self):
        sc = self.scan
        if sc is None:
            self.energy_btn.setText("Energy: —")
            return
        if sc.energy_offset:
            el = sc.info.get("calibration_element", "")
            self.energy_btn.setText(f"Energy: −{sc.energy_offset:.2f} eV" + (f" ({el} foil)" if el else ""))
            self.energy_btn.setStyleSheet("")
        else:
            self.energy_btn.setText("Energy: as recorded")
            self.energy_btn.setStyleSheet("color: #d62728;")
        self.energy_btn.setToolTip("Energy calibration — click to change.\n"
                                   + (sc.info.get("calibration") or
                                      "Energies as recorded (monochromator set points, "
                                      "about 30 eV too high at 32-ID)."))

    def energy_dialog(self):
        if self.scan is None:
            return
        dlg = EnergyDialog(self, self.scan)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        _settings().setValue("calibration/auto", dlg.auto.isChecked())
        off, desc, src = dlg.values()
        delta = off - self.scan.energy_offset
        self.scan.set_energy_offset(off)
        self.scan.info.update(calibration=desc, calibration_source=src,
                              calibration_element=dlg.element())
        self.scan.info.pop("energy_offset_saved", None)
        # keep the pre/post-edge ranges on the same frames
        for r in (self.pre_region, self.post_region):
            a, b = r.getRegion()
            r.setRegion((a - delta, b - delta))
        self._maps = None
        self._update_energy_btn()
        self._show_frame()
        self._replot_all()
        self.statusBar().showMessage(f"Energy calibration: {desc or 'energies as recorded'}")

    # ── energies used (noise-only frames excluded) ─────────────────────
    def _check_frames(self, scan: io.Scan):
        """Score every frame; untick the noise-only ones (unless the file
        is an aligned stack that saved its own selection, or automatic
        exclusion is switched off)."""
        try:
            scores = quality.frame_scores(scan.od, scan.raw)
            noisy = quality.noise_frames(scan.od, scores)
        except Exception:
            scores, noisy = None, np.zeros(scan.n, bool)
        scan.info["frame_scores"] = scores
        scan.info["frames_noisy"] = noisy
        if scan.info.get("use_saved"):
            return
        if auto_exclude_enabled():
            scan.use = ~noisy
            scan.info["frames_auto"] = bool(noisy.any())

    def _used(self) -> np.ndarray:
        return self.scan.use

    def _e_used(self) -> np.ndarray:
        """Energies with NaN for the excluded frames (never in a range)."""
        return np.where(self.scan.use, self.scan.energy, np.nan)

    def _update_frames_btn(self):
        sc = self.scan
        if sc is None:
            self.frames_btn.setText("Energies —")
            return
        k = int(sc.use.sum())
        self.frames_btn.setText(f"Energies {k}/{sc.n}…")
        self.frames_btn.setStyleSheet("" if k == sc.n else "color: #e8a33d;")

    def frames_dialog(self):
        if self.scan is None:
            return
        dlg = FramesDialog(self, self.scan)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        _settings().setValue("frames/auto_exclude", dlg.auto.isChecked())
        use = dlg.selection()
        if use.sum() < 2:
            QtWidgets.QMessageBox.warning(self, "Energies", "Keep at least 2 energies.")
            return
        if np.array_equal(use, self.scan.use):
            return
        self.scan.use = use
        self.scan.info["frames_auto"] = False
        self._maps = None
        self._update_frames_btn()
        if self.sample_mask is not None:
            self._reset_background(keep_threshold=True)
        self._show_frame()
        self._replot_all()
        ex = self.scan.energy[~use]
        self.statusBar().showMessage(
            f"{use.sum()} of {self.scan.n} energies used"
            + (f"; excluded: {', '.join(f'{v:.1f}' for v in ex)} eV" if len(ex) else ""))

    def _set_scan(self, scan: io.Scan):
        self._calibrate_on_open(scan)
        self._check_frames(scan)
        self.scan = scan
        self._update_energy_btn()
        self._update_frames_btn()
        self.setWindowTitle(f"{APP} — {scan.info.get('series') or os.path.basename(scan.path)}"
                            + (" (3D)" if scan.is3d else ""))
        is3d = scan.is3d
        # 3D: reconstructed absorption only — no references, no raw images
        self.flat_chk.blockSignals(True)
        self.flat_chk.setChecked(True if is3d else self.flat_chk.isChecked())
        self.flat_chk.blockSignals(False)
        self.flat_chk.setEnabled(scan.raw is not None)
        self.dark.setEnabled(not is3d)
        self.display.setItemText(0, "Absorption (reconstructed)" if is3d else
                                 ("Absorption (−ln I/I0)" if self._flat_on() else "Absorption (−ln I), raw"))
        self.display.model().item(1).setEnabled(not is3d)
        if is3d and self.display.currentIndex() == 1:
            self.display.setCurrentIndex(0)
        self.seg_method.model().item(1).setEnabled(not is3d)      # SAM 3 is 2D only
        if is3d:
            self.seg_method.setCurrentIndex(0)
        self.slice_box.setVisible(is3d)
        self.depth_lbl.setVisible(is3d)
        self.depth.setVisible(is3d)
        if is3d:
            self.view_combo.blockSignals(True)
            self.view_combo.setCurrentIndex(0)
            self.view_combo.blockSignals(False)
            self._config_slice_slider(center=True)
        for sp in list(self.spectra):
            self._remove_spectrum(sp)
        self.point_spec = None
        self._n_roi = 0
        self._levels_set = False
        self._maps = None
        self._reset_background()
        self.slider.blockSignals(True)
        self.slider.setRange(0, scan.n - 1)
        self.slider.setValue(scan.n - 1)
        self.slider.blockSignals(False)
        e = scan.energy
        span = e[-1] - e[0] if scan.n > 1 else 1.0
        self.pre_region.setRegion((e[0], e[0] + 0.2 * span))
        self.post_region.setRegion((e[-1] - 0.3 * span, e[-1]))
        self._set_enabled(True)
        if self.reg_roi is not None:
            self.reg_region_chk.setChecked(False)
        self._show_frame(relevel=True)
        self.vb.autoRange()
        self._update_scalebar()
        self._replot_all()

    # ── 3D: plane shown ─────────────────────────────────────────────────
    def _axis(self) -> int:
        return self.view_combo.currentIndex()

    def _cut(self, a):
        """The plane shown of a frame-shaped array (image / volume / mask /
        map). 2D: unchanged."""
        if a is None or not self.scan.is3d:
            return a
        idx = [slice(None)] * 3
        idx[self._axis()] = self.slice_slider.value()
        return a[tuple(idx)]

    def _cut_stack(self, stack):
        """(N, ...) → (N, h, w) for the plane shown."""
        if not self.scan.is3d:
            return stack
        idx = [slice(None)] * 4
        idx[self._axis() + 1] = self.slice_slider.value()
        return stack[tuple(idx)]

    def _plane_shape(self):
        sh = self.scan.od.shape[1:]
        if not self.scan.is3d:
            return sh
        return tuple(n for k, n in enumerate(sh) if k != self._axis())

    def _voxel(self, r, c):
        """Plane (row, col) → frame index tuple."""
        if not self.scan.is3d:
            return (r, c)
        v = [r, c]
        v.insert(self._axis(), self.slice_slider.value())
        return tuple(v)

    def _config_slice_slider(self, center=False):
        n = self.scan.od.shape[1 + self._axis()]
        cur = self.slice_slider.value()
        self.slice_slider.blockSignals(True)
        self.slice_slider.setRange(0, n - 1)
        self.slice_slider.setValue(n // 2 if center else min(cur, n - 1))
        self.slice_slider.blockSignals(False)
        self._slice_label()

    def _slice_label(self):
        if self.scan is None or not self.scan.is3d:
            return
        ax, i = self._axis(), self.slice_slider.value()
        n = self.scan.od.shape[1 + ax]
        txt = f"{AXES[ax]} {i + 1}/{n}"
        c = self.scan.info.get("crop")
        if c:
            txt += f"  (full res. {c[2 * ax] + int((i + 0.5) * self.scan.binning)})"
        self.slice_lbl.setText(txt)

    def _view_changed(self, _=None):
        if self.scan is None or not self.scan.is3d:
            return
        self._config_slice_slider(center=True)
        if self.reg_roi is not None:
            self.reg_region_chk.setChecked(False)      # it was drawn on the other plane
        self._maps = None
        self._draw_outline()
        self._show_frame(relevel=True)
        self._refresh_overlays()
        self.vb.autoRange()

    def _slice_changed(self):
        self._slice_label()
        self._maps = None
        self._draw_outline()
        self._show_frame()
        self._refresh_overlays()

    def _refresh_overlays(self):
        """3D: show regions drawn on this kind of plane (dashed when the slice
        is outside their slab) and points near the slice shown."""
        if self.scan is None:
            return
        for sp in self.spectra:
            checked = sp.item.checkState() == QtCore.Qt.Checked
            if sp.roi is not None:
                if not self.scan.is3d:
                    sp.roi.setVisible(checked)
                    continue
                same = sp.axis == self._axis()
                sp.roi.setVisible(checked and same)
                lo, hi = sp.slab()
                inside = lo <= self.slice_slider.value() < hi
                sp.roi.setPen(pg.mkPen(sp.color, width=2,
                                       style=QtCore.Qt.SolidLine if inside else QtCore.Qt.DashLine))
            if sp.marker is not None:
                self._place_marker(sp)
                sp.marker.setVisible(checked and self._marker_near(sp))

    def _marker_near(self, sp) -> bool:
        if not self.scan.is3d:
            return True
        k = self.pt_size.value() // 2
        return abs(sp.point[self._axis()] - self.slice_slider.value()) <= k

    def _place_marker(self, sp):
        pt = sp.point
        if self.scan.is3d:
            pt = [v for k, v in enumerate(pt) if k != self._axis()]
        sp.marker.setData([pt[1] + 0.5], [pt[0] + 0.5])

    # ── image ───────────────────────────────────────────────────────────
    def _flat_on(self) -> bool:
        return self.flat_chk.isChecked() or self.scan is None or self.scan.raw is None

    def _frame(self, i):
        """Image i as displayed: flat-field corrected or raw, as absorption
        or transmission / intensity."""
        trans = self.display.currentIndex() == 1
        b = self._bg_levels()
        b = 0.0 if b is None else float(b[i])
        with np.errstate(divide="ignore", invalid="ignore"):
            if self._flat_on():
                f = self._cut(self.scan.od[i]) - b
                out = np.exp(-f) if trans else f
            elif trans:
                out = self.scan.raw[i] * np.exp(b)      # I / I_background when subtracting
            else:
                out = -np.log(self.scan.raw[i]) - b
        if self.bg_hide.isChecked() and self.sample_mask is not None:
            out = np.where(self._cut(self.sample_mask), out, np.nan)
        return out

    def _toggle_flat(self, on):
        self.display.setItemText(0, "Absorption (−ln I/I0)" if on else "Absorption (−ln I), raw")
        self.display.setItemText(1, "Transmission (I/I0)" if on else "Intensity (counts), raw")
        if self.scan is None or self.scan.raw is None:
            return
        self._maps = None
        if self.sample_mask is not None and not self._sam_mode():
            self.find_sample()           # other quantity → new threshold and mask
        self._show_frame(relevel=True)
        for sp in self.spectra:
            self._update_spectrum(sp)
        self._set_plot_label()

    def _set_plot_label(self):
        base = ("Absorption (reconstructed)" if self.scan is not None and self.scan.is3d else
                "Absorption −ln(I/I0)" if self._flat_on() else "−ln(I), no flat-field correction")
        self.plot.setLabel("left", ("Normalized " + base[0].lower() + base[1:])
                           if self.norm_chk.isChecked() else base)

    def _map_mode(self) -> int:
        """0 = image, 1 = edge-energy map, 2 = edge-step map."""
        return max(0, self.display.currentIndex() - 1) if self.display.currentIndex() >= 2 else 0

    def _map_controls(self):
        m = self._map_mode()
        self.cmap.setVisible(m > 0)
        self.mask_lbl.setVisible(m == 1)
        self.mask.setVisible(m == 1)
        self.slider.setEnabled(self.scan is not None and m == 0)

    def _display_changed(self, _=None):
        self._map_controls()
        # the maps use the pre/post-edge ranges: show them on the plot
        show = self._map_mode() > 0 or self.norm_chk.isChecked()
        for r in (self.pre_region, self.post_region):
            if show and r.scene() is None:
                self.plot.addItem(r)
            elif not show and r.scene() is not None:
                self.plot.removeItem(r)
        self._show_frame(relevel=True)

    def _ranges_changed(self):
        self._maps = None
        self._replot_all()
        if self._map_mode():
            self._show_frame(relevel=True)

    def _get_maps(self):
        """Edge maps of the plane shown (3D: computed per slice, instantly;
        Save maps… does the whole volume)."""
        if self._maps is None and self.scan is not None:
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
            try:
                self._maps = spectra.edge_maps(self.scan.energy,
                                               self._cut_stack(self._active_abs_stack()),
                                               self.pre_region.getRegion(),
                                               self.post_region.getRegion(),
                                               offset=self._bg_levels(),
                                               frames=self.scan.use)
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        return self._maps

    def _map_image(self):
        step, e_half = self._get_maps()
        hide = self.bg_hide.isChecked() and self.sample_mask is not None
        mask = self._cut(self.sample_mask) if hide else None
        if self._map_mode() == 2:
            return np.where(mask, step, np.nan) if hide else step
        ref = np.nanpercentile(step, 99) if np.isfinite(step).any() else 0
        out = e_half.copy()
        out[~(step >= ref * self.mask.value() / 100.0)] = np.nan
        if hide:
            out[~mask] = np.nan
        return out

    def _show_frame(self, i=None, relevel=False):
        if self.scan is None:
            return
        i = self.slider.value() if i is None or isinstance(i, bool) else i
        mode = self._map_mode()
        if mode:
            frame = self._map_image()
            try:
                self.hist.gradient.setColorMap(pg.colormap.get(self.cmap.currentText()))
            except Exception:
                self.hist.gradient.loadPreset("viridis")
            finite = frame[np.isfinite(frame)]
            lo, hi = (np.percentile(finite, (2, 98)) if finite.size else (0, 1))
            self.img.setImage(frame, levels=(lo, hi), autoLevels=False)
            self._levels_set = False
            what = "edge energy (eV)" if mode == 1 else "edge step"
            self.e_lbl.setText(f"map: {what}")
            self.e_line.hide()
            return
        if relevel or not self._levels_set:
            self.hist.gradient.loadPreset("grey")
        frame = self._frame(i)
        if relevel or not self._levels_set:
            lo, hi = np.nanpercentile(frame, (1, 99))
            self.img.setImage(frame, levels=(lo, hi), autoLevels=False)
            self._levels_set = True
        else:
            self.img.setImage(frame, autoLevels=False)
        self.e_lbl.setText(f"{self.scan.energy[i]:.2f} eV  ({i + 1}/{self.scan.n})"
                           + ("" if self.scan.use[i] else "  — excluded"))
        tip = (f"recorded {self.scan.recorded_energy[i]:.2f} eV, calibrated "
               f"− {self.scan.energy_offset:.2f} eV" if self.scan.energy_offset
               else "energy as recorded (no calibration)")
        if "files" in self.scan.info:
            tip += "\n" + os.path.basename(self.scan.info["files"][i])
        self.e_lbl.setToolTip(tip)
        self.e_line.show()
        self.e_line.setValue(self.scan.energy[i])

    # ── background ──────────────────────────────────────────────────────
    def _sam_mode(self) -> bool:
        return self.seg_method.currentIndex() == 1

    def _bg_controls(self):
        has = self.sample_mask is not None
        for wdg in (self.bg_sub, self.bg_hide, self.bg_outline):
            wdg.setEnabled(has)
        sam = self._sam_mode()
        self.thr.setEnabled(has and not sam)
        self.sam_prompt.setVisible(sam)
        self.sam_btn.setVisible(sam)

    def _active_abs_stack(self):
        """The absorption stack currently in use: -ln(I/I0) or -ln(I)."""
        if self._flat_on():
            return self.scan.od
        with np.errstate(divide="ignore", invalid="ignore"):
            return -np.log(self.scan.raw)

    def find_sample(self):
        if self.scan is None:
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            self._contrast = bgm.contrast_image(self._e_used(), self._active_abs_stack(),
                                                self.post_region.getRegion())
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if self._sam_mode():
            self._find_sample_sam3()
            return
        t = bgm.otsu_threshold(self._contrast)
        self.thr.blockSignals(True)
        self.thr.setValue(t)
        self.thr.blockSignals(False)
        self._segment()

    def _find_sample_sam3(self):
        st = _settings()
        img, prompt = self._contrast, self.sam_prompt.text().strip() or "particle"
        py = st.value("sam3/python", "") or None
        score = float(st.value("sam3/min_score", 0.5))
        ckpt = st.value("sam3/checkpoint", "") or None
        timeout = float(st.value("sam3/timeout", 600))

        def run(p, s):
            return sam3_backend.segment(img, prompt, py, score, timeout, ckpt)

        def done(res):
            mask, n, scores = res
            if not mask.any():
                QtWidgets.QMessageBox.information(
                    self, "SAM 3", f"SAM 3 found nothing for '{prompt}' with score ≥ {score:g} "
                    f"(scores: {', '.join(f'{x:.2f}' for x in scores) or 'none'}). Try another "
                    "prompt or a lower score in SAM 3 settings.")
                return
            self._set_mask(mask, f"SAM 3 '{prompt}': {n} object(s)")
        self._run(f"SAM 3: segmenting '{prompt}' (loading the model can take a minute)…",
                  run, done)

    def _segment(self):
        if self.scan is None or self._contrast is None or self._sam_mode():
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        try:
            mask = bgm.segment_sample(self._contrast, self.thr.value())
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._set_mask(mask, "threshold")

    def _set_mask(self, mask, how: str):
        self.sample_mask = mask
        self._bg_cache = {}
        frac = 100.0 * self.sample_mask.mean()
        nbg = int(self._background_px().sum())
        what = "volume" if self.scan.is3d else "image"
        self.bg_info.setText(f"{how}: sample {frac:.0f}% of {what}, {nbg} background "
                             f"{'voxels' if self.scan.is3d else 'px'}")
        self._bg_controls()
        self._draw_outline()
        self._bg_changed()

    def _draw_outline(self):
        if self.sample_mask is None or not self.bg_outline.isChecked():
            self.outline_img.clear()
            return
        from scipy import ndimage
        m = self._cut(self.sample_mask)
        edge = m & ~ndimage.binary_erosion(m)
        rgba = np.zeros(m.shape + (4,), np.ubyte)
        rgba[edge] = (0, 255, 255, 255)
        self.outline_img.setImage(rgba, levels=(0, 255))

    def _bg_levels(self) -> Optional[np.ndarray]:
        """Per-energy background absorption when 'Subtract background' is on."""
        if self.sample_mask is None or not self.bg_sub.isChecked():
            return None
        key = self._flat_on()
        if key not in self._bg_cache:
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
            try:
                self._bg_cache[key] = bgm.background_levels(self._active_abs_stack(),
                                                            self._background_px())
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        return self._bg_cache[key]

    def _background_px(self):
        """Background = away from the sample; in 3D also inside the
        reconstruction circle (outside it there is no data)."""
        bg = bgm.background_pixels(self.sample_mask)
        if self.scan.is3d and self._contrast is not None:
            bg &= np.isfinite(self._contrast)
        return bg

    def _bg_changed(self, spectra_too=True):
        if self.scan is None:
            return
        self._maps = None
        self._show_frame(relevel=True)
        if spectra_too:
            for sp in self.spectra:
                self._update_spectrum(sp)

    def _reset_background(self, keep_threshold=False):
        """Mask and levels are stale (new scan / registration): drop them, or
        re-segment with the same threshold."""
        self._bg_cache = {}
        if keep_threshold and self.sample_mask is not None and self._sam_mode():
            keep_threshold = False
            self.statusBar().showMessage("Sample moved: press Find sample again for a new SAM 3 mask.", 8000)
        if keep_threshold and self.sample_mask is not None and self.scan is not None:
            self._contrast = bgm.contrast_image(self._e_used(), self._active_abs_stack(),
                                                self.post_region.getRegion())
            self._segment()
            return
        self.sample_mask = None
        self._contrast = None
        self.outline_img.clear()
        self.bg_info.setText("")
        self._bg_controls()

    # ── scale bar ───────────────────────────────────────────────────────
    def scalebar_dialog(self):
        if self.scan is None:
            return
        dlg = ScaleBarDialog(self, self.sb_cfg, self.scan.binning,
                             self.scan.info.get("file_pixel_nm"))
        if dlg.exec_() == QtWidgets.QDialog.Accepted:
            self.sb_cfg = dlg.values()
            st = _settings()
            for k, v in self.sb_cfg.items():
                st.setValue(f"scalebar/{k}", v)
            self.sb_chk.setChecked(True)
            self._update_scalebar()

    def _update_scalebar(self):
        on = self.sb_chk.isChecked() and self.scan is not None
        if self.scalebar is None:
            if not on:
                return
            self.scalebar = ScaleBarItem()
            self.scalebar.attach(self.vb)
        self.scalebar.setVisible(on)
        if not on:
            return
        c = self.sb_cfg
        nm = c["length"] * {"nm": 1.0, "µm": 1e3, "mm": 1e6}[c["unit"]]
        px = nm / (c["pixel_nm"] * self.scan.binning)          # in displayed pixels
        self.scalebar.configure(px, f"{c['length']:g} {c['unit']}", c["color"],
                                c["thickness"], c["font"], c["position"])

    def _on_hover(self, pos):
        if self.scan is None:
            return
        p = self.img.mapFromScene(pos)
        r, c = int(p.y()), int(p.x())
        h, w = self._plane_shape()
        if 0 <= r < h and 0 <= c < w:
            where = (", ".join(f"{a} {v}" for a, v in zip(AXES, self._voxel(r, c)))
                     if self.scan.is3d else f"row {r}, col {c}")
            mode = self._map_mode()
            if mode:
                v = self._map_image()[r, c]
                txt = (f"edge energy {v:.1f} eV" if mode == 1 else f"edge step {v:.3f}") \
                    if np.isfinite(v) else "masked"
                self.statusBar().showMessage(f"{where}: {txt}")
            else:
                v = self._frame(self.slider.value())[r, c]
                self.statusBar().showMessage(f"{where}: {v:.4g}")

    def _on_click(self, ev):
        if self.scan is None or ev.button() != QtCore.Qt.LeftButton or ev.double():
            return
        p = self.img.mapFromScene(ev.scenePos())
        r, c = int(p.y()), int(p.x())
        h, w = self._plane_shape()
        if not (0 <= r < h and 0 <= c < w):
            return
        # clicks on a region / its handles belong to the region
        for it in self.img.scene().items(ev.scenePos()):
            if isinstance(it, (pg.ROI, pg.graphicsItems.ROI.Handle)):
                return
        if self.point_spec is None:
            marker = pg.ScatterPlotItem(size=12, pen=pg.mkPen("w", width=1.5),
                                        brush=None, symbol="+")
            self.vb.addItem(marker)
            self.point_spec = self._add_spectrum(Spectrum("Point", self._next_color(),
                                                          point=self._voxel(r, c), marker=marker))
        sp = self.point_spec
        sp.point = self._voxel(r, c)
        self._place_marker(sp)
        sp.marker.setPen(pg.mkPen(sp.color, width=2))
        sp.marker.setVisible(True)
        self._update_spectrum(sp)

    def _toggle_reg_region(self, on):
        if on and self.scan is not None:
            h, w = self._plane_shape()
            self.reg_roi = pg.RectROI([w * 0.25, h * 0.25], [w * 0.5, h * 0.5],
                                      pen=pg.mkPen("y", width=2, style=QtCore.Qt.DashLine))
            self.vb.addItem(self.reg_roi)
        elif self.reg_roi is not None:
            self.vb.removeItem(self.reg_roi)
            self.reg_roi = None

    def _reg_region(self):
        """Registration region as bounds per frame axis: the dashed box on
        the image (3D: the box on the plane shown × all slices)."""
        if self.reg_roi is None:
            return None
        h, w = self._plane_shape()
        p, s = self.reg_roi.pos(), self.reg_roi.size()
        x0, y0 = int(max(0, p.x())), int(max(0, p.y()))
        x1, y1 = int(min(w, p.x() + s.x())), int(min(h, p.y() + s.y()))
        if not (y1 - y0 > 8 and x1 - x0 > 8):
            return None
        if not self.scan.is3d:
            return (y0, y1, x0, x1)
        bounds = [(y0, y1), (x0, x1)]
        bounds.insert(self._axis(), (0, self.scan.od.shape[1 + self._axis()]))
        return tuple(v for pair in bounds for v in pair)

    # ── spectra ─────────────────────────────────────────────────────────
    def _next_color(self):
        used = {s.color for s in self.spectra}
        return next((c for c in COLORS if c not in used), COLORS[len(self.spectra) % len(COLORS)])

    def _add_spectrum(self, sp: Spectrum) -> Spectrum:
        sp.curve = self.plot.plot([], [], pen=pg.mkPen(sp.color, width=2), name=sp.name)
        sp.item = QtWidgets.QListWidgetItem(sp.name)
        sp.item.setFlags(sp.item.flags() | QtCore.Qt.ItemIsUserCheckable | QtCore.Qt.ItemIsEditable)
        sp.item.setCheckState(QtCore.Qt.Checked)
        sp.item.setForeground(QtGui.QColor(sp.color))
        self.list.blockSignals(True)
        self.list.addItem(sp.item)
        self.list.blockSignals(False)
        self.list.setCurrentItem(sp.item)
        self.spectra.append(sp)
        return sp

    def add_roi(self, kind):
        if self.scan is None:
            return
        h, w = self._plane_shape()
        self._n_roi += 1
        color = self._next_color()
        pen = pg.mkPen(color, width=2)
        cx, cy, s = w / 2, h / 2, min(h, w) / 8
        if kind == "rect":
            roi = pg.RectROI([cx - s, cy - s], [2 * s, 2 * s], pen=pen)
        elif kind == "ellipse":
            roi = pg.EllipseROI([cx - s, cy - s], [2 * s, 2 * s], pen=pen)
        else:
            roi = pg.PolyLineROI([[cx - s, cy - s], [cx + s, cy - s], [cx, cy + s]],
                                 closed=True, pen=pen)
        self.vb.addItem(roi)
        sp = self._add_spectrum(Spectrum(f"Region {self._n_roi}", color, roi=roi))
        if self.scan.is3d:
            sp.axis, sp.center, sp.depth = self._axis(), self.slice_slider.value(), self.depth.value()
        roi.sigRegionChangeFinished.connect(lambda _r, sp=sp: self._region_moved(sp))
        self._update_spectrum(sp)
        self._refresh_overlays()

    def _region_moved(self, sp):
        """3D: a region moved on a slice is re-centred on that slice."""
        if self.scan is not None and self.scan.is3d and sp.axis == self._axis():
            sp.center, sp.depth = self.slice_slider.value(), self.depth.value()
            self._refresh_overlays()
        self._update_spectrum(sp)

    def keep_point(self):
        if self.point_spec is None:
            return
        sp = self.point_spec
        n = sum(1 for s in self.spectra if s.point is not None)
        sp.name = f"Point {n}"
        sp.item.setText(sp.name)
        self._rename_curve(sp)
        self.point_spec = None

    def _rename_curve(self, sp):
        legend = self.plot.plotItem.legend
        if legend is not None:
            legend.removeItem(sp.curve)
            if sp.item.checkState() == QtCore.Qt.Checked:
                legend.addItem(sp.curve, sp.name)

    def _roi_plane_mask(self, roi) -> np.ndarray:
        """Pixels of the plane inside a region (pixel centre inside the
        shape): the ROI outline painted into an image the size of the plane."""
        h, w = self._plane_shape()
        path = self.img.mapFromItem(roi, roi.shape())
        qimg = QtGui.QImage(w, h, QtGui.QImage.Format_Grayscale8)
        qimg.fill(0)
        painter = QtGui.QPainter(qimg)
        painter.setPen(QtCore.Qt.NoPen)
        painter.setBrush(QtGui.QColor(255, 255, 255))
        painter.drawPath(path)
        painter.end()
        ptr = qimg.constBits()
        ptr.setsize(qimg.byteCount())
        arr = np.frombuffer(ptr, np.uint8).reshape(h, qimg.bytesPerLine())[:, :w]
        return arr > 127

    def _extract(self, sp: Spectrum) -> np.ndarray:
        """Absorption spectrum: mean over the point / region of -ln(I/I0)
        (flat-field corrected), of -ln(I) (raw), or of the reconstructed
        absorption (3D)."""
        flat = self._flat_on()
        stack = self.scan.od if flat else self.scan.raw
        to_abs = (lambda v: v) if flat else (lambda v: -np.log(v))
        n = stack.shape[0]
        if sp.point is not None:
            k = self.pt_size.value() // 2
            sl = tuple(slice(max(0, v - k), v + k + 1) for v in sp.point)
            block = stack[(slice(None),) + sl]
            return np.nanmean(to_abs(block.reshape(n, -1)), axis=1)
        mask = self._roi_plane_mask(sp.roi)
        if not mask.any():
            return np.full(n, np.nan)
        if not self.scan.is3d:
            return np.nanmean(to_abs(stack[:, mask]), axis=1)
        lo, hi = sp.slab()
        lo, hi = max(0, lo), min(stack.shape[1 + sp.axis], hi)
        idx = [slice(None)] * 4
        idx[1 + sp.axis] = slice(lo, hi)
        sub = np.moveaxis(stack[tuple(idx)], 1 + sp.axis, 1)       # (N, depth, rows, cols)
        if sub.shape[2:] != mask.shape:                            # drawn on another plane size
            return np.full(n, np.nan)
        return np.nanmean(sub[:, :, mask].reshape(n, -1), axis=1)

    def _update_spectrum(self, sp: Optional[Spectrum]):
        if sp is None or self.scan is None:
            return
        with np.errstate(all="ignore"):
            sp.values = self._extract(sp)
            b = self._bg_levels()
            if b is not None:
                sp.values = sp.values - b
        self._replot(sp)
        self._update_rfactor()

    def _shown(self, values):
        """(values to plot, E0 or None) — normalised if requested."""
        if values is None:
            return None, None
        if not self.norm_chk.isChecked():
            return values, None
        u = self._used()
        norm, e0, _ = spectra.normalize(self.scan.energy[u], values[u],
                                        self.pre_region.getRegion(),
                                        self.post_region.getRegion())
        out = np.full(len(values), np.nan)
        out[u] = norm
        return out, e0

    def _replot(self, sp: Spectrum):
        y, e0 = self._shown(sp.values)
        if y is None:
            return
        u = self._used()
        sp.curve.setData(self.scan.energy[u], y[u], connect="finite")
        sp.curve.setVisible(sp.item.checkState() == QtCore.Qt.Checked)
        if e0 is not None and sp.item is self.list.currentItem():
            self.e0_lbl.setText(f"E0 ({sp.name}) = {e0:.1f} eV")

    def _ref_shown(self):
        """Reference energies (shifted) and values, cropped near the scan and
        normalised like the spectra when requested."""
        e_ref, mu_ref, _ = self.ref
        e_ref = e_ref + self.ref_shift.value()
        if self.scan is not None:
            e = self.scan.energy
            margin = max(20.0, 0.25 * (e[-1] - e[0]))
            m = (e_ref >= e[0] - margin) & (e_ref <= e[-1] + margin)
            if m.sum() >= 2:
                e_ref, mu_ref = e_ref[m], mu_ref[m]
        if self.norm_chk.isChecked():
            mu_ref, _, _ = spectra.normalize(e_ref, mu_ref, self.pre_region.getRegion(),
                                             self.post_region.getRegion())
        return e_ref, mu_ref

    def _replot_all(self):
        self.e0_lbl.setText("")
        for sp in self.spectra:
            self._replot(sp)
        if self.ref is not None:
            e, mu = self._ref_shown()
            if self.ref_curve is None:
                self.ref_curve = self.plot.plot([], [], name=f"Reference: {self.ref[2]}",
                                                pen=pg.mkPen("w", width=2, style=QtCore.Qt.DashLine))
            self.ref_curve.setData(e, mu)
        self._update_rfactor()

    def _toggle_norm(self, on):
        show = on or self._map_mode() > 0
        for r in (self.pre_region, self.post_region):
            if show and r.scene() is None:
                self.plot.addItem(r)
            elif not show and r.scene() is not None:
                self.plot.removeItem(r)
        self._set_plot_label()
        self._replot_all()
        self.plot.enableAutoRange()

    def _on_item_changed(self, item):
        sp = next((s for s in self.spectra if s.item is item), None)
        if sp is None:
            return
        if item.text() != sp.name:
            sp.name = item.text()
            self._rename_curve(sp)
        visible = item.checkState() == QtCore.Qt.Checked
        sp.curve.setVisible(visible)
        self._refresh_overlays()

    def _remove_spectrum(self, sp: Spectrum):
        self.plot.removeItem(sp.curve)
        if sp.roi is not None:
            self.vb.removeItem(sp.roi)
        if sp.marker is not None:
            self.vb.removeItem(sp.marker)
        self.list.takeItem(self.list.row(sp.item))
        self.spectra.remove(sp)
        if sp is self.point_spec:
            self.point_spec = None

    def remove_selected(self):
        item = self.list.currentItem()
        sp = next((s for s in self.spectra if s.item is item), None)
        if sp:
            self._remove_spectrum(sp)
            self._update_rfactor()

    def _update_rfactor(self):
        item = self.list.currentItem()
        sp = next((s for s in self.spectra if s.item is item), None)
        if self.ref is None or sp is None or sp.values is None:
            self.rf_lbl.setText("")
            return
        y, _ = self._shown(sp.values)
        e_ref, mu_ref = self._ref_shown()
        u = self._used()
        rf = spectra.r_factor(self.scan.energy[u], y[u], e_ref, mu_ref)
        self.rf_lbl.setText(f"R-factor {sp.name} vs reference: {rf:.4g}")

    # ── reference ───────────────────────────────────────────────────────
    def load_reference_dialog(self):
        rng = (self.scan.energy[0], self.scan.energy[-1]) if self.scan is not None else None
        dlg = ReferenceDialog(self, rng)
        if dlg.exec_() == QtWidgets.QDialog.Accepted and dlg.chosen:
            self.load_reference(dlg.chosen)

    def start_auto_download(self):
        """First start: fetch the reference library in the background if the
        local copy is empty (TXM_XANES_NO_AUTO_DOWNLOAD=1 turns this off)."""
        if refs.load_index() or os.environ.get("TXM_XANES_NO_AUTO_DOWNLOAD") or \
                os.environ.get("XANES2D_NO_AUTO_DOWNLOAD"):
            return
        self.dl_job = Job(lambda p, s: refs.download_ixas(log=lambda m: None, progress=p, stop=s), self)
        self.dl_job.progress.connect(lambda i, n: self.statusBar().showMessage(
            f"Downloading the reference spectra library (first start): {i}/{n}", 3000))
        self.dl_job.result.connect(lambda n: self.statusBar().showMessage(
            f"Reference library ready: {n} spectra in {refs.library_dir()}", 8000))
        self.dl_job.failed.connect(lambda m: self.statusBar().showMessage(
            f"Reference library download failed ({m}) — use Load reference… → Download later.", 8000))
        self.dl_job.start()

    def load_reference(self, path):
        try:
            e, mu = io.load_reference(path)
        except Exception as ex:
            QtWidgets.QMessageBox.warning(self, "Reference", f"Cannot read {path}:\n{ex}")
            return
        self.clear_reference()
        name = os.path.basename(path)
        if refs.is_xdi(path):
            meta = refs.read_xdi(path)["meta"]
            sample = " ".join((meta.get("Sample.name") or meta.get("Sample.formula") or "").split())
            if sample:
                name = f"{meta.get('Element.symbol', '')} {meta.get('Element.edge', '')} {sample}".strip()
        self.ref = (e, mu, name)
        self.ref_lbl.setText(f"{name}  ({e[0]:.0f}–{e[-1]:.0f} eV, {len(e)} points)")
        self._replot_all()

    def clear_reference(self):
        if self.ref_curve is not None:
            self.plot.removeItem(self.ref_curve)
            self.ref_curve = None
        self.ref = None
        self.ref_lbl.setText("none — Load reference…")
        self._update_rfactor()

    # ── registration ────────────────────────────────────────────────────
    def register_dialog(self):
        if self.scan is None:
            return
        region = self._reg_region()
        cur = self.slider.value()
        good = np.flatnonzero(self.scan.use)          # never default to an excluded frame
        cur = int(good[np.argmin(np.abs(good - cur))]) if len(good) else cur
        dlg = RegisterDialog(self, self.scan, cur, region is not None)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        ref_i = dlg.ref.value() - 1
        mode = "neighbour" if dlg.mode.currentIndex() == 1 else "reference"
        region = region if dlg.use_region.isChecked() else None
        smooth, up = dlg.smooth.value(), dlg.upsample.value()
        ms, lv = dlg.multiscale.isChecked(), (dlg.levels.value() or None)
        od, raw = self.scan.od, self.scan.raw
        # Compare the images as shown (corrected or raw); the shifts are then
        # applied to both stacks so the toggle stays consistent.
        compare = od if self._flat_on() else raw
        use = self.scan.use.copy()
        if self.scan.is3d:
            self.statusBar().showMessage("Registering volumes (3D phase correlation) — "
                                         "a registration region makes it much faster.")

        nonrigid = dlg.kind.currentIndex() == 1
        nr_opts = dict(patch=dlg.patch.value(), max_shift=dlg.max_local.value(),
                       field_smooth=dlg.field_smooth.value())

        def compute(p, s):
            n = len(use)
            k = 2 if nonrigid else 1
            shifts = registration.register_stack(compare, ref_i, region, up, smooth, mode,
                                                 lambda i, _n: p(i, k * n), s,
                                                 multiscale=ms, levels=lv, use=use)
            if not nonrigid:
                return shifts
            return registration.register_nonrigid(compare, ref_i, shifts,
                                                  smooth=smooth, region=region,
                                                  progress=lambda i, _n: p(n + i, 2 * n),
                                                  stop=s, use=use, **nr_opts)

        def computed(res):
            what = f"Registered to image {ref_i + 1} ({self.scan.energy[ref_i]:.1f} eV)"
            if nonrigid:
                self._preview_and_apply(res.shifts, what + ", non-rigid", local=res)
            else:
                self._preview_and_apply(res, what)
        self._run("Registering…", compute, computed)

    def _preview_and_apply(self, shifts, what: str, local=None):
        """Show the shifts; on Apply, shift both stacks (corrected and raw).
        `local` (registration.NonRigid): also warp with its local fields."""
        if ShiftsDialog(self, self.scan.energy, shifts, local).exec_() != QtWidgets.QDialog.Accepted:
            self.statusBar().showMessage("Shifts discarded.")
            return
        od, raw = self.scan.od, self.scan.raw

        def apply(p, s):
            n = len(shifts)
            k = 1 if raw is None else 2
            for j, st in enumerate([od] + ([raw] if raw is not None else [])):
                prog = (lambda j_: lambda i, _n: p(j_ * n + i, k * n))(j)
                if local is not None:
                    registration.apply_nonrigid(st, local, prog)
                else:
                    registration.apply_shifts(st, shifts, prog)
            return shifts

        def applied(sh):
            prev = self.scan.shifts
            self.scan.shifts = sh if prev is None else prev + sh
            if local is not None:
                self.scan.info.setdefault("nonrigid", []).append(
                    f"patches {'x'.join(map(str, local.patch))} px, grid "
                    f"{'x'.join(map(str, local.grid.count))}, largest local shift "
                    f"{local.local_size().max():.2f} px")
            self._maps = None
            self._reset_background(keep_threshold=True)   # sample moved: re-segment
            self._show_frame()
            for sp in self.spectra:
                self._update_spectrum(sp)
            self.statusBar().showMessage(f"{what}; largest shift {np.abs(sh).max():.2f} px.")
        self._run("Applying shifts…", apply, applied)

    def save_shifts_dialog(self):
        if self.scan is None or self.scan.shifts is None:
            QtWidgets.QMessageBox.information(self, "Save shifts",
                                              "No shifts yet: register the images first.")
            return
        if self.scan.info.get("nonrigid") and QtWidgets.QMessageBox.question(
                self, "Save shifts", "A non-rigid registration was applied: the file can hold "
                "only its rigid part (one shift per energy), not the local deformation.\n\n"
                "Save the rigid shifts anyway?") != QtWidgets.QMessageBox.Yes:
            return
        base = os.path.splitext(self.scan.path)[0] + "_shifts.csv"
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save shifts", base,
                                                        "CSV (*.csv);;Text (*.txt)")
        if not path:
            return
        io.save_shifts(path, self.scan.recorded_energy, self.scan.shifts, self.scan.binning,
                       [f"source: {self.scan.path}",
                        "energies as recorded (no calibration), so they match other scans",
                        f"registered at binning {self.scan.binning} (values here are full resolution)"])
        self.statusBar().showMessage(f"Saved shifts to {path}")

    def load_shifts_dialog(self):
        if self.scan is None:
            return
        start = os.path.dirname(self.scan.path)
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Load shifts", start,
                                                        "CSV (*.csv *.txt);;All files (*)")
        if path:
            self.load_shifts(path)

    def load_shifts(self, path):
        try:
            e_saved, full = io.load_shifts(path)
        except Exception as ex:
            QtWidgets.QMessageBox.warning(self, "Load shifts", f"Cannot read {path}:\n{ex}")
            return
        if full.shape[1] != self.scan.ndim:
            QtWidgets.QMessageBox.warning(
                self, "Load shifts", f"{os.path.basename(path)} has {full.shape[1]}D shifts; "
                f"this scan is {self.scan.ndim}D.")
            return
        shifts, outside = io.shifts_for_scan(self.scan.recorded_energy, self.scan.binning, e_saved, full)
        what = f"Applied shifts from {os.path.basename(path)}"
        if outside:
            what += f" ({outside} energies outside the saved range used the nearest value)"
        self._preview_and_apply(shifts, what)

    def save_aligned(self):
        if self.scan is None:
            return
        base = os.path.splitext(self.scan.path)[0] + "_aligned.h5"
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save aligned stack", base, "HDF5 (*.h5)")
        if not path:
            return
        self._run("Saving…", lambda p, s: io.save_aligned(self.scan, path) or path,
                  lambda pth: self.statusBar().showMessage(f"Saved {pth}"))

    def save_maps_dialog(self):
        if self.scan is None:
            return
        base = os.path.splitext(self.scan.path)[0] + "_maps.h5"
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save edge maps", base, "HDF5 (*.h5);;TIFF (*.tif)")
        if not path:
            return
        e, pre, post = self.scan.energy, self.pre_region.getRegion(), self.post_region.getRegion()
        use = self.scan.use.copy()
        stack, offset = self._active_abs_stack(), self._bg_levels()
        hide = self.sample_mask if (self.bg_hide.isChecked() and self.sample_mask is not None) else None
        frac = self.mask.value() / 100.0
        attrs = {"source": self.scan.path, "binning": self.scan.binning,
                 "background_subtracted": offset is not None,
                 "energy_offset": self.scan.energy_offset,
                 "energy_calibration": self.scan.info.get("calibration") or "as recorded",
                 "energies_excluded": e[~use]}
        if "crop" in self.scan.info:
            attrs["crop"] = np.asarray(self.scan.info["crop"])

        def run(p, s):
            step, e_half = spectra.edge_maps(e, stack, pre, post, p, s, offset=offset,
                                             frames=use)
            if hide is not None:
                step[~hide] = np.nan
                e_half[~hide] = np.nan
            spectra.save_maps(path, step, e_half, pre, post, frac, attrs)
            return path
        self._run("Computing edge maps of the whole " + ("volume" if self.scan.is3d else "image") + "…",
                  run, lambda pth: self.statusBar().showMessage(f"Saved edge maps to {pth}"))

    # ── export ──────────────────────────────────────────────────────────
    def export_dialog(self):
        shown = [s for s in self.spectra
                 if s.values is not None and s.item.checkState() == QtCore.Qt.Checked]
        if not shown:
            QtWidgets.QMessageBox.information(self, "Export", "No spectra to export: click "
                                              "the image or add a region first.")
            return
        base = os.path.splitext(self.scan.path)[0] + "_spectra.csv"
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export spectra", base,
                                                        "CSV (*.csv);;Text (*.txt)")
        if path:
            self.export(path, shown)

    def export(self, path, shown=None):
        shown = shown if shown is not None else [s for s in self.spectra if s.values is not None]
        e = self.scan.energy
        if self.scan.is3d:
            c = self.scan.info.get("crop")
            cols, header = {}, [
                f"source: 3D XANES series {self.scan.info.get('series', '')} "
                f"({os.path.dirname(self.scan.path)}), {self.scan.n} reconstructed volumes",
                f"binning: {self.scan.binning}" + (f", crop (full-resolution voxels) z {c[0]}-{c[1]}, "
                                                   f"y {c[2]}-{c[3]}, x {c[4]}-{c[5]}" if c else ""),
                "coordinates below are loaded voxels: full resolution = crop start + "
                "binning × (index + 0.5)",
                "absorption = reconstructed value (tomocupy)"
                + (" × -1 (sign inverted at load)" if self.scan.info.get("inverted") else "")]
            if "files" in self.scan.info:
                header.append("files: " + ", ".join(os.path.basename(f) for f in self.scan.info["files"]))
        else:
            cols, header = {}, [f"source: {self.scan.path}",
                                f"binning: {self.scan.binning}, dark: {self.scan.dark}",
                                ("flat-field correction: on, each image divided by its own reference; "
                                 "absorption = -ln(I/I0)") if self._flat_on() else
                                "flat-field correction: OFF (raw images); absorption = -ln(I)"]
        header.append("energy: " + (f"calibrated, {self.scan.info.get('calibration') or ''}"
                                    f" (offset {self.scan.energy_offset:.2f} eV)"
                                    if self.scan.energy_offset else
                                    "as recorded (monochromator set points, no calibration)"))
        axes = "dz,dy,dx" if self.scan.is3d else "dy,dx"
        header.append("registration: " + (f"applied, shifts ({axes} px) per energy: " +
                      "; ".join(",".join(f"{v:.2f}" for v in row) for row in self.scan.shifts)
                      if self.scan.shifts is not None else "none"))
        for nr in self.scan.info.get("nonrigid", []):
            header.append(f"registration: non-rigid deformation also applied ({nr}); the shifts "
                          "above are its rigid part")
        b = self._bg_levels()
        if b is not None:
            nbg = int(self._background_px().sum())
            how = (f"SAM 3 prompt '{self.sam_prompt.text()}'" if self._sam_mode()
                   else f"threshold {self.thr.value():.4g}")
            header.append(f"background: subtracted per energy (median of {nbg} background px; "
                          f"sample from {how} on the post-edge mean); "
                          "column 'background' = subtracted level")
        norm = self.norm_chk.isChecked()
        if norm:
            header.append(f"normalization: pre-edge {self.pre_region.getRegion()}, "
                          f"post-edge {self.post_region.getRegion()} eV")
        for sp in shown:
            header.append(sp.describe(self.scan.is3d, self.pt_size.value()))
            cols[sp.name] = sp.values
            if norm:
                cols[f"{sp.name} (normalized)"] = self._shown(sp.values)[0]
        if self.ref is not None:
            e_ref, mu_ref = self._ref_shown()
            header.append(f"reference: {self.ref[2]}, energy shift {self.ref_shift.value():.2f} eV"
                          + (" (normalized)" if norm else ""))
            cols["reference"] = np.interp(e, e_ref, mu_ref, left=np.nan, right=np.nan)
        if b is not None:
            cols["background"] = b
        u = self._used()
        if not u.all():
            header.append("energies excluded (noise only / unticked), rows left out: "
                          + ", ".join(f"{v:.2f}" for v in e[~u]) + " eV")
            cols = {k: np.asarray(v)[u] for k, v in cols.items()}
            e = e[u]
        spectra.write_csv(path, e, cols, header)
        self.statusBar().showMessage(f"Exported {len(shown)} spectra to {path}")


def main(argv=None):
    ap = argparse.ArgumentParser(description="XANES analysis (2D and 3D): registration, "
                                 "spectra and edge maps")
    ap.add_argument("file", nargs="?", help="data folder (listed in the Datasets table), a "
                    "XANES 2D HDF5 file, a reconstructed volume (*_rec.h5) of a 3D XANES "
                    "series, or a saved aligned stack")
    ap.add_argument("--bin", type=int, choices=(1, 2, 4), default=None,
                    help="binning when loading (default 2)")
    ap.add_argument("--theme", choices=("dark", "light"), default=None,
                    help="colours: dark (black, default) or light; remembered")
    args = ap.parse_args(argv)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    app.setApplicationName("txm-xanes")      # task bar / window class, also with python -m
    st = _settings()
    if args.theme:
        st.setValue("ui/theme", args.theme)
    theme.apply(app, st.value("ui/theme", "dark"))
    w = MainWindow()
    if args.bin:
        w.binning.setCurrentText(str(args.bin))
    w.show()
    if args.file and os.path.isdir(args.file):
        w.datasets.set_folder(os.path.abspath(args.file))
    else:
        last = _settings().value("datasets/folder", "")
        if args.file:
            folder = os.path.dirname(os.path.abspath(args.file))
            w.datasets.set_folder(folder[:-4] if folder.endswith("_rec") else folder)
            w.open_file(args.file)
        elif last and os.path.isdir(last):
            w.datasets.set_folder(last)
    w.start_auto_download()
    return app.exec_()


if __name__ == "__main__":
    sys.exit(main())
