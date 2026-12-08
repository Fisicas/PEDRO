"""Exercise vibration-view box zoom using Qt pointer events and projected atom positions."""

import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.skipif(importlib.util.find_spec("PySide6") is None, reason="GUI extras not installed")
def test_vibration_box_zoom():
    root = Path(__file__).resolve().parents[1]
    process = subprocess.run([sys.executable, "-X", "utf8", str(Path(__file__).resolve())],
                             cwd=root, env=dict(os.environ, QT_QPA_PLATFORM="offscreen"),
                             capture_output=True, encoding="utf-8", timeout=30)
    assert process.returncode == 0, process.stdout + process.stderr


def verify_box_zoom():
    from types import SimpleNamespace

    import numpy as np
    from PySide6 import QtCore, QtTest, QtWidgets
    from PySide6.QtCore import Qt

    from pedro.gui.vibrations import _MoleculeViewport

    app = QtWidgets.QApplication([])
    viewport = _MoleculeViewport(None)
    viewport.resize(900, 600)
    xyz = np.array([[-2.0, 0.0, 0.0], [-0.6, 0.0, 0.0], [0.4, 1.2, 0.2], [1.7, 0.7, 0.0]])
    viewport.set_data(SimpleNamespace(xyz_angstrom=xyz, elements=("C",) * 4, layers=None,
                                     bonds=np.array([[0, 1], [1, 2], [2, 3]])))
    viewport.show()
    app.processEvents()

    def drag(button, start, end):
        QtTest.QTest.mousePress(viewport, button, Qt.NoModifier, start)
        QtTest.QTest.mouseMove(viewport, end)
        QtTest.QTest.mouseRelease(viewport, button, Qt.NoModifier, end)

    # The existing rotation and pan should still work before a box drag.
    initial_rotation = viewport._rotation.copy()
    drag(Qt.LeftButton, QtCore.QPoint(410, 290), QtCore.QPoint(429, 299))
    assert not np.allclose(initial_rotation, viewport._rotation)
    drag(Qt.RightButton, QtCore.QPoint(410, 290), QtCore.QPoint(437, 308))
    np.testing.assert_allclose(viewport._pan, [27, 18])

    before = viewport.grab().toImage()
    initial_projection = viewport._screen.copy()
    rotation = viewport._rotation.copy()
    # Release below the widget, and drag right-to-left so the rectangle must be normalized.
    start, end = QtCore.QPoint(660, 150), QtCore.QPoint(365, 633)
    QtTest.QTest.mousePress(viewport, Qt.RightButton, Qt.ControlModifier, start)
    QtTest.QTest.mouseMove(viewport, end)
    assert viewport.grab().toImage() != before, "The selection rectangle was not rendered"
    np.testing.assert_allclose(viewport._screen, initial_projection)
    QtTest.QTest.mouseRelease(viewport, Qt.RightButton, Qt.NoModifier, end)

    viewport.grab()
    center = np.array([450, 300])
    selected_center = np.array([(660 + 365) / 2, (150 + 600) / 2])
    zoom = min((900 - 24) / (660 - 365), (600 - 24) / (600 - 150))
    np.testing.assert_allclose(viewport._screen, center + zoom * (initial_projection - selected_center))
    np.testing.assert_allclose(viewport._rotation, rotation)
    assert viewport._box_rect.isEmpty()

    # A later gesture can be cancelled or ignored without changing the current framing.
    frame = viewport.grab().toImage()
    QtTest.QTest.mousePress(viewport, Qt.RightButton, Qt.ControlModifier, QtCore.QPoint(500, 350))
    QtTest.QTest.mouseMove(viewport, QtCore.QPoint(400, 250))
    QtTest.QTest.keyClick(viewport, Qt.Key_Escape)
    QtTest.QTest.mouseRelease(viewport, Qt.RightButton, Qt.NoModifier, QtCore.QPoint(400, 250))
    assert viewport.grab().toImage() == frame
    QtTest.QTest.mouseClick(viewport, Qt.RightButton, Qt.ControlModifier, QtCore.QPoint(450, 300))
    assert viewport.grab().toImage() == frame

    # Repeated selection is bounded by the existing camera's maximum zoom.
    for _ in range(3):
        QtTest.QTest.mousePress(viewport, Qt.RightButton, Qt.ControlModifier, QtCore.QPoint(400, 250))
        QtTest.QTest.mouseMove(viewport, QtCore.QPoint(500, 350))
        QtTest.QTest.mouseRelease(viewport, Qt.RightButton, Qt.NoModifier, QtCore.QPoint(500, 350))
    assert viewport._zoom == 12.0
    viewport.fit()
    assert viewport._zoom == 1.0
    np.testing.assert_allclose(viewport._pan, [0, 0])
    viewport.close()


if __name__ == "__main__":
    verify_box_zoom()
