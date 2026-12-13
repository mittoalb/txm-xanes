"""Colour themes: "dark" (true black, the default) and "light" (Qt's own)."""

import os
import tempfile

from PyQt5 import QtCore, QtGui, QtWidgets

DARK = {
    "bg": "#000000",        # windows, panels, fields, table: real black
    "alt": "#0c0c0c",       # alternate table rows
    "button": "#111111",
    "border": "#3a3a3a",
    "text": "#e6e6e6",
    "dim": "#7a7a7a",       # disabled text
    "accent": "#2f7fd8",
}

_DARK_QSS = """
QWidget {{ background: {bg}; color: {text}; }}
QToolTip {{ background: {bg}; color: {text}; border: 1px solid {border}; }}
QLineEdit, QPlainTextEdit, QTextEdit, QListWidget, QTableWidget, QTreeView {{
    background: {bg}; border: 1px solid {border}; selection-background-color: {accent}; }}
QLineEdit {{ padding: 1px 3px; }}
QSpinBox, QDoubleSpinBox {{ background: {bg}; border: 1px solid {border};
    padding: 1px 16px 1px 3px; }}
QSpinBox::up-button, QDoubleSpinBox::up-button,
QSpinBox::down-button, QDoubleSpinBox::down-button {{
    subcontrol-origin: border; width: 14px; background: {button}; border-left: 1px solid {border}; }}
QSpinBox::up-button, QDoubleSpinBox::up-button {{ subcontrol-position: top right; }}
QSpinBox::down-button, QDoubleSpinBox::down-button {{ subcontrol-position: bottom right; }}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow {{ image: url({up}); width: 8px; height: 5px; }}
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow {{ image: url({down}); width: 8px; height: 5px; }}
QSpinBox::up-arrow:disabled, QDoubleSpinBox::up-arrow:disabled {{ image: url({up_dim}); }}
QSpinBox::down-arrow:disabled, QDoubleSpinBox::down-arrow:disabled {{ image: url({down_dim}); }}
QSpinBox:disabled, QDoubleSpinBox:disabled, QLineEdit:disabled, QComboBox:disabled {{
    color: {dim}; border-color: #262626; }}
QComboBox {{ background: {button}; border: 1px solid {border}; padding: 1px 20px 1px 4px; }}
QComboBox::drop-down {{ subcontrol-origin: padding; subcontrol-position: top right; width: 16px;
    border-left: 1px solid {border}; }}
QComboBox::down-arrow {{ image: url({down}); width: 8px; height: 5px; }}
QComboBox::down-arrow:disabled {{ image: url({down_dim}); }}
QComboBox QAbstractItemView {{ background: {bg}; border: 1px solid {border};
    selection-background-color: {accent}; }}
QPushButton {{ background: {button}; border: 1px solid {border}; padding: 2px 8px; }}
QToolButton {{ background: {button}; border: 1px solid {border}; padding: 1px 4px; }}
QToolBar QToolButton {{ background: transparent; border: 1px solid transparent; }}
QPushButton:hover, QToolButton:hover {{ border-color: {accent}; }}
QPushButton:pressed, QToolButton:pressed, QToolButton:checked {{ background: #1c2a3a; }}
QPushButton:disabled, QToolButton:disabled {{ color: {dim}; }}
QToolBar {{ background: {bg}; border: none; border-bottom: 1px solid {border}; spacing: 2px; }}
QToolBar::separator {{ background: {border}; width: 1px; margin: 4px 3px; }}
QHeaderView::section {{ background: {bg}; color: {text}; border: none;
    border-right: 1px solid {border}; border-bottom: 1px solid {border}; padding: 3px; }}
QTableWidget {{ gridline-color: #1e1e1e; alternate-background-color: {alt}; }}
QDockWidget::title {{ background: {bg}; padding: 4px; border-bottom: 1px solid {border}; }}
QSplitter::handle {{ background: #1a1a1a; }}
QStatusBar {{ background: {bg}; border-top: 1px solid {border}; }}
QCheckBox::indicator, QListWidget::indicator {{ width: 12px; height: 12px;
    border: 1px solid #707070; background: {bg}; }}
QCheckBox::indicator:checked, QListWidget::indicator:checked {{ background: {accent};
    border-color: {accent}; }}
QCheckBox::indicator:disabled {{ border-color: #333333; }}
QCheckBox::indicator:checked:disabled {{ background: #2a3a4a; border-color: #2a3a4a; }}
QRadioButton::indicator {{ width: 12px; height: 12px; border: 1px solid #707070;
    border-radius: 7px; background: {bg}; }}
QRadioButton::indicator:checked {{ background: {accent}; border-color: {accent}; }}
QSlider::groove:horizontal {{ height: 4px; background: #2a2a2a; }}
QSlider::handle:horizontal {{ width: 12px; margin: -5px 0; background: {text}; border-radius: 6px; }}
QSlider::sub-page:horizontal {{ background: {accent}; }}
QSlider::handle:horizontal:disabled {{ background: #444444; }}
QScrollBar:horizontal {{ height: 10px; background: {bg}; }}
QScrollBar:vertical {{ width: 10px; background: {bg}; }}
QScrollBar::handle {{ background: #333333; border-radius: 4px; min-width: 20px; min-height: 20px; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QMenu {{ background: {bg}; border: 1px solid {border}; }}
QMenu::item:selected {{ background: {accent}; }}
QProgressBar {{ border: 1px solid {border}; text-align: center; }}
QProgressBar::chunk {{ background: {accent}; }}
"""


def _arrows(color: str, dim: str) -> dict:
    """Small triangle images for spin box / combo box arrows (Qt style
    sheets cannot draw them), written once to a temporary folder."""
    d = os.path.join(tempfile.gettempdir(), f"txm_xanes_theme_{os.getuid() if hasattr(os, 'getuid') else 0}")
    os.makedirs(d, exist_ok=True)
    out = {}
    for name, col in (("up", color), ("down", color), ("up_dim", dim), ("down_dim", dim)):
        path = os.path.join(d, f"{name}.png")
        if not os.path.exists(path):
            img = QtGui.QImage(16, 10, QtGui.QImage.Format_ARGB32)
            img.fill(QtCore.Qt.transparent)
            p = QtGui.QPainter(img)
            p.setRenderHint(QtGui.QPainter.Antialiasing)
            p.setPen(QtCore.Qt.NoPen)
            p.setBrush(QtGui.QColor(col))
            pts = [QtCore.QPointF(1, 9), QtCore.QPointF(15, 9), QtCore.QPointF(8, 1)] \
                if name.startswith("up") else \
                [QtCore.QPointF(1, 1), QtCore.QPointF(15, 1), QtCore.QPointF(8, 9)]
            p.drawPolygon(QtGui.QPolygonF(pts))
            p.end()
            img.save(path)
        out[name] = path.replace(os.sep, "/")
    return out


def apply(app: QtWidgets.QApplication, theme: str = "dark") -> None:
    """Set the application's style. "light" leaves Qt's defaults."""
    app.setStyle("Fusion")
    if theme != "dark":
        return
    c = DARK
    pal = QtGui.QPalette()
    roles = {
        QtGui.QPalette.Window: c["bg"], QtGui.QPalette.Base: c["bg"],
        QtGui.QPalette.AlternateBase: c["alt"], QtGui.QPalette.Button: c["button"],
        QtGui.QPalette.ToolTipBase: c["bg"], QtGui.QPalette.ToolTipText: c["text"],
        QtGui.QPalette.WindowText: c["text"], QtGui.QPalette.Text: c["text"],
        QtGui.QPalette.ButtonText: c["text"], QtGui.QPalette.BrightText: "#ff5555",
        QtGui.QPalette.Highlight: c["accent"], QtGui.QPalette.HighlightedText: "#ffffff",
        QtGui.QPalette.Link: "#5aa9ff", QtGui.QPalette.PlaceholderText: c["dim"],
        QtGui.QPalette.Light: "#2a2a2a", QtGui.QPalette.Midlight: "#1e1e1e",
        QtGui.QPalette.Mid: "#161616", QtGui.QPalette.Dark: "#080808",
        QtGui.QPalette.Shadow: "#000000",
    }
    for role, col in roles.items():
        pal.setColor(role, QtGui.QColor(col))
    for role in (QtGui.QPalette.WindowText, QtGui.QPalette.Text, QtGui.QPalette.ButtonText):
        pal.setColor(QtGui.QPalette.Disabled, role, QtGui.QColor(c["dim"]))
    app.setPalette(pal)
    app.setStyleSheet(_DARK_QSS.format(**c, **_arrows(c["text"], "#555555")))
