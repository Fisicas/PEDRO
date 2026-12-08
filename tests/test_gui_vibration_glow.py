"""Exercise the bond glow with real key events and pixel checks in an isolated Qt process."""

import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.skipif(importlib.util.find_spec("PySide6") is None or importlib.util.find_spec("matplotlib") is None,
                    reason="GUI extras not installed")
def test_vibration_bond_glow():
    root = Path(__file__).resolve().parents[1]
    process = subprocess.run([sys.executable, "-X", "utf8", str(Path(__file__).resolve())],
                             cwd=root, env=dict(os.environ, QT_QPA_PLATFORM="offscreen"),
                             capture_output=True, encoding="utf-8", timeout=30)
    assert process.returncode == 0, process.stdout + process.stderr


def verify_glow():
    from types import SimpleNamespace

    import matplotlib
    import numpy as np
    from PySide6 import QtCore, QtGui, QtTest, QtWidgets

    from pedro.constants import BOHR_TO_ANG
    from pedro.gui.vibrations import BOND_GLOW_MS, BOND_PULSE_MS, VibrationView

    app = QtWidgets.QApplication([])
    app.setStyle("Fusion")
    font = Path(matplotlib.get_data_path()) / "fonts" / "ttf" / "DejaVuSans.ttf"
    QtGui.QFontDatabase.addApplicationFont(str(font))
    app.setFont(QtGui.QFont("DejaVu Sans", 9))

    # Two spatially separate C–O bonds. Each of the first two modes stretches just one.
    xyz = np.array([[-0.61, 0., 0.], [0.61, 0., 0.], [-0.61, 3.5, 0.], [0.61, 3.5, 0.]])
    job = SimpleNamespace(xyz_bohr=xyz / BOHR_TO_ANG, elements=("C", "O", "C", "O"), natoms=4,
                          layers=("H", "H", "L", "L"), frozen=[], kind="test")
    vectors = np.zeros((4, 3, 3))
    vectors[:2, 0, 0] = [-1.0, 1.0]
    vectors[2:, 0, 1] = [-1.0, 1.0]
    freqs = np.array([1000., 1200., 1300.])
    modes = SimpleNamespace(freqs=freqs, ir_km_mol=None, Lx=vectors.reshape(12, 3), mobile=None)

    view = VibrationView()
    view.resize(900, 600)
    view.set_result(SimpleNamespace(job=job, modes=modes, scaled=freqs))
    view.play_button.setChecked(False)
    view.show()
    app.processEvents()
    viewport = view.viewport
    glow = view.glow_style
    assert glow.currentText() == "Brief"

    def bond_pixel(first, second):
        pixmap = viewport.grab()
        center = viewport._screen[[first, second]].mean(axis=0) * pixmap.devicePixelRatio()
        return pixmap.toImage().pixelColor(round(center[0]), round(center[1]))

    base_low = bond_pixel(2, 3)
    assert viewport.glow_strength == 0.0

    # A mode picked with the molecule focused flashes its bond even during paused playback.
    QtTest.QTest.keyClick(viewport, QtCore.Qt.Key_Down)
    assert view.mode_index == 1
    assert viewport.glow_strength == 1.0
    assert not view._timer.isActive()
    assert bond_pixel(2, 3).red() > base_low.red() + 80

    # An invisible layer contributes no overlay, even before the current pulse ends.
    viewport.set_layer_visible("L", False)
    hidden = bond_pixel(2, 3)
    assert hidden == QtGui.QColor("#182127")
    viewport.set_layer_visible("L", True)

    # Use the actual clickable spinbox arrow, then the keyboard to reselect the original mode.
    option = QtWidgets.QStyleOptionSpinBox()
    view.mode_number.initStyleOption(option)
    down = view.mode_number.style().subControlRect(QtWidgets.QStyle.CC_SpinBox, option,
                                                   QtWidgets.QStyle.SC_SpinBoxDown, view.mode_number)
    QtTest.QTest.mouseClick(view.mode_number, QtCore.Qt.LeftButton, pos=down.center())
    assert view.mode_index == 0
    assert viewport.glow_strength == 1.0
    assert bond_pixel(0, 1).red() > 220
    assert bond_pixel(2, 3) == base_low
    QtTest.QTest.keyClick(view.mode_number, QtCore.Qt.Key_Up)
    assert view.mode_index == 1
    view._bond_glow.setCurrentTime(BOND_GLOW_MS * 3 // 4)
    assert 0.0 < viewport.glow_strength < 0.5
    dimmed = bond_pixel(2, 3)
    assert base_low.red() < dimmed.red() < 220
    QtTest.QTest.qWait(BOND_GLOW_MS // 2)
    assert viewport.glow_strength == 0.0
    assert bond_pixel(2, 3) == base_low

    view.hide()
    view.set_mode(0)
    assert viewport.glow_strength == 0.0
    view.show()
    assert viewport.glow_strength == 1.0
    # Moving to a mode without local deformation retires the previous overlay immediately.
    view.set_mode(2)
    assert viewport.glow_strength == 0.0
    assert not viewport.highlighted_bonds.size

    view.set_mode(0)
    glow.setCurrentIndex(glow.findText("Static"))
    assert viewport.glow_strength == 1.0 and bond_pixel(0, 1).red() > 220
    assert view._bond_glow.state() == QtCore.QAbstractAnimation.Stopped
    QtTest.QTest.keyClick(viewport, QtCore.Qt.Key_Down)
    assert view.mode_index == 1 and bond_pixel(2, 3).red() > 220
    assert view._bond_glow.state() == QtCore.QAbstractAnimation.Stopped
    view.hide()
    assert viewport.glow_strength == 0.0
    view.show()
    assert viewport.glow_strength == 1.0 and bond_pixel(2, 3).red() > 220

    glow.setCurrentIndex(glow.findText("Pulsing"))
    assert view._bond_glow.state() == QtCore.QAbstractAnimation.Running
    view._bond_glow.setCurrentTime(BOND_PULSE_MS // 2)
    assert 0.25 < viewport.glow_strength < 0.35
    dimmed = bond_pixel(2, 3)
    assert base_low.red() < dimmed.red() < 220
    view._bond_glow.setCurrentTime(BOND_PULSE_MS)
    assert viewport.glow_strength == 1.0 and bond_pixel(2, 3).red() > 220
    assert view._bond_glow.state() == QtCore.QAbstractAnimation.Running
    view.set_mode(2)
    assert viewport.glow_strength == 0.0 and not viewport.highlighted_bonds.size
    assert view._bond_glow.state() == QtCore.QAbstractAnimation.Stopped
    view.set_mode(1)
    assert view._bond_glow.state() == QtCore.QAbstractAnimation.Running
    view.hide()
    assert view._bond_glow.state() == QtCore.QAbstractAnimation.Stopped
    view.show()
    assert view._bond_glow.state() == QtCore.QAbstractAnimation.Running

    glow.setCurrentIndex(glow.findText("Brief"))
    assert view._bond_glow.loopCount() == 1
    view._bond_glow.setCurrentTime(BOND_GLOW_MS)
    assert viewport.glow_strength == 0.0 and bond_pixel(2, 3) == base_low
    view.close()


if __name__ == "__main__":
    verify_glow()
