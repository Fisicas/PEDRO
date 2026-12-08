"""Verify the spectrum's line shape, units, controls and export in Qt."""

import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.skipif(importlib.util.find_spec("PySide6") is None or importlib.util.find_spec("matplotlib") is None,
                    reason="GUI extras not installed")
def test_spectrum_controls_and_export(tmp_path):
    process = subprocess.run([sys.executable, "-X", "utf8", str(Path(__file__).resolve()), str(tmp_path)],
                             env=dict(os.environ, QT_QPA_PLATFORM="offscreen"), capture_output=True,
                             encoding="utf-8", timeout=45)
    assert process.returncode == 0, process.stdout + process.stderr


def verify_spectrum(output_dir):
    from types import SimpleNamespace

    import numpy as np
    from PySide6 import QtCore, QtTest, QtWidgets

    from pedro.gui.spectrum import SpectrumView

    app = QtWidgets.QApplication([])
    view = SpectrumView()
    view.resize(840, 560)
    view.show()
    app.processEvents()
    frequencies = np.array([-350., 0., 1000.])
    intensities = np.array([1000., 2000., 40.])
    modes = SimpleNamespace(freqs=frequencies, ir_km_mol=intensities, n=3)
    options = SimpleNamespace(scale=0.98, ted_threshold=10.)
    result = SimpleNamespace(modes=modes, scaled=frequencies * options.scale, options=options,
                             ted=np.zeros((3, 1)), subsystem_ted=np.zeros(3),
                             basis=SimpleNamespace(n_internal=1))
    view.set_result(result)
    view.canvas.draw()
    raw_markers = np.column_stack((result.scaled, intensities))

    assert view.broadened.isChecked() and view.hwhm.value() == 2.0
    assert view.ax.get_xlim()[0] > view.ax.get_xlim()[1]
    assert len(view.ax.collections[0].get_segments()) == 3
    np.testing.assert_array_equal(view.ax.collections[1].get_offsets(), raw_markers)
    x, left_y = view.ax.lines[0].get_data()
    np.testing.assert_allclose(left_y, 40 / (1 + ((x - 980) / 2) ** 2))
    np.testing.assert_allclose(np.interp([978, 980, 982], x, left_y), [20, 40, 20])
    np.testing.assert_allclose(view.ax.child_axes[0].get_ylim(), np.array(view.ax.get_ylim()) / (2 * np.pi))
    verify_box_zoom(view)

    view.ax.set_xlim(999, 963)
    view.hwhm.setValue(3.0)
    view.canvas.draw()
    assert view.ax.get_xlim() == (999., 963.)
    x, left_y = view.ax.lines[0].get_data()
    np.testing.assert_allclose(np.interp([977, 980, 983], x, left_y), [20, 40, 20])
    assert 40 < view.ax.get_ylim()[1] < 60

    view.set_selected_mode(0)
    assert view.ax.get_xlim() == (999., 963.) and "outside view" in view._mode_readout.text()
    view.set_selected_mode(0, reveal=True)
    assert np.mean(view.ax.get_xlim()) == result.scaled[0] and np.ptp(view.ax.get_xlim()) == 36
    assert view.mode_indices == (0, 1, 2)
    steps = []
    view.mode_step_requested.connect(steps.append)
    for key in (QtCore.Qt.Key_Left, QtCore.Qt.Key_Right, QtCore.Qt.Key_Up, QtCore.Qt.Key_Down):
        QtTest.QTest.keyClick(view.canvas, key)
    assert steps == [1, -1, -1, 1]
    QtTest.QTest.keyClick(view.hwhm, QtCore.Qt.Key_Up)
    assert view.hwhm.value() == 3.5 and steps == [1, -1, -1, 1]

    view.fit_xy()
    path = output_dir / "broadened.svg"
    view.export_region(path)
    svg = path.read_text(encoding="utf-8")
    assert "IR density" in svg and "3.5 cm⁻¹ HWHM" in svg
    view.broadened.setChecked(False)
    assert not view.hwhm.isEnabled() and not view.ax.lines and not view.ax.child_axes
    np.testing.assert_array_equal(view.ax.collections[1].get_offsets(), raw_markers)

    modes.ir_km_mol = None
    view.broadened.setChecked(True)
    view.set_result(result)
    assert not view.broadened.isEnabled() and not view.hwhm.isEnabled() and not view.ax.lines
    assert "IR intensity unavailable" in view.ax.get_ylabel()
    verify_mode_picking(view)
    view.close()


def verify_box_zoom(view):
    import numpy as np
    from PySide6 import QtCore, QtTest

    ax, canvas = view.ax, view.canvas
    qt = QtCore.Qt
    original = ax.get_xlim(), ax.get_ylim()
    left, bottom, right, top = ax.bbox.extents
    ratio = canvas.device_pixel_ratio

    def widget_point(x, y):
        return QtCore.QPoint(round(x / ratio), round(canvas.get_width_height()[1] - y / ratio))

    start = widget_point((left + 3 * right) / 4, (bottom + 3 * top) / 4)
    end = widget_point((3 * left + right) / 4, bottom - 8 * ratio)
    screen_points = [tuple(map(int, canvas.mouseEventCoords(point))) for point in (end, start)]
    (x_left, y_bottom), (x_right, y_top) = ax.transData.inverted().transform(
        np.clip(screen_points, ax.bbox.min, ax.bbox.max)
    )

    before = canvas.grab().toImage()
    QtTest.QTest.mousePress(canvas, qt.RightButton, qt.ControlModifier, start)
    QtTest.QTest.mouseMove(canvas, end)
    assert not view.context_menu.isVisible(), "Ctrl+right drag opened the context menu"
    assert canvas.grab().toImage() != before, "The zoom box was not visible while dragging"
    assert (ax.get_xlim(), ax.get_ylim()) == original, "The axes changed before mouse release"
    QtTest.QTest.mouseRelease(canvas, qt.RightButton, qt.NoModifier, end)
    np.testing.assert_allclose(ax.get_xlim(), (x_left, x_right))
    np.testing.assert_allclose(ax.get_ylim(), (y_bottom, y_top), atol=1e-12)
    assert ax.get_xlim()[0] > ax.get_xlim()[1], "The box changed the wavenumber orientation"

    view.fit_xy()
    canvas.draw()
    QtTest.QTest.mouseClick(canvas, qt.RightButton, qt.ControlModifier, start)
    assert (ax.get_xlim(), ax.get_ylim()) == original, "A Ctrl+right click without a drag changed the axes"
    assert not view.context_menu.isVisible()

    QtTest.QTest.mousePress(canvas, qt.RightButton, qt.ControlModifier, start)
    QtTest.QTest.mouseMove(canvas, end)
    QtTest.QTest.keyClick(canvas, qt.Key_Escape)
    QtTest.QTest.mouseRelease(canvas, qt.RightButton, qt.NoModifier, end)
    assert (ax.get_xlim(), ax.get_ylim()) == original, "Escape failed to cancel the box zoom"

    QtTest.QTest.mouseClick(canvas, qt.RightButton, qt.NoModifier, start)
    assert view.context_menu.isVisible(), "An unmodified right-click no longer opens the spectrum menu"
    view.context_menu.close()


def verify_mode_picking(view):
    from types import SimpleNamespace

    import numpy as np
    from PySide6 import QtCore, QtTest

    frequencies = np.array([980., 1000., 1003., 1003., 1020.])
    intensities = np.array([12., 100., 30., 30., 25.])
    result = SimpleNamespace(
        modes=SimpleNamespace(freqs=frequencies, ir_km_mol=intensities, n=5),
        scaled=frequencies, options=SimpleNamespace(scale=1., ted_threshold=10.),
        ted=np.zeros((5, 1)), subsystem_ted=np.zeros(5), basis=SimpleNamespace(n_internal=1),
    )
    view.hwhm.setValue(2.0)
    view.set_result(result)
    view.ax.set_xlim(1011, 995)
    view.scale_y()
    view.canvas.draw()

    canvas = view.canvas
    ratio = canvas.device_pixel_ratio
    qt = QtCore.Qt

    def at(x, y):
        px, py = view.ax.transData.transform((x, y))
        return QtCore.QPoint(round(px / ratio), round(canvas.height() - py / ratio))

    def envelope_at(x):
        return np.interp(x, *view.ax.lines[0].get_data())

    picked = []
    view.modePicked.connect(picked.append)
    view.modePicked.connect(view.set_selected_mode)
    QtTest.QTest.mouseClick(canvas, qt.LeftButton, pos=at(1000, 60))
    assert picked == [1], "A click on the stick body did not select Mode 2"
    np.testing.assert_array_equal(view._selection_stick.get_segments(), [[[1000, 0], [1000, 100]]])

    QtTest.QTest.mouseClick(canvas, qt.LeftButton, pos=at(1003, 30))
    assert picked[-1] == 2, "Coincident marker clicks should select the first mode by number"
    QtTest.QTest.mouseClick(canvas, qt.RightButton, pos=at(1003, 30))
    assert [item.text().split(" · ")[0] for item in view.nearby_modes.actions()] == ["Mode 3", "Mode 4"]
    view.context_menu.close()

    # Mode 2 contributes 50 km/mol in the plot coordinates here, more than either
    # coincident 1003 cm⁻¹ mode contributes individually, even though both are nearer.
    QtTest.QTest.mouseClick(canvas, qt.LeftButton, pos=at(1002, envelope_at(1002)))
    assert picked[-1] == 1, "A blended-band click should select its strongest local contributor"
    QtTest.QTest.mouseClick(canvas, qt.RightButton, pos=at(1002, envelope_at(1002)))
    assert [item.text().split(" · ")[0] for item in view.nearby_modes.actions()] == ["Mode 2", "Mode 3", "Mode 4"]
    view.context_menu.close()
    QtTest.QTest.mouseClick(canvas, qt.LeftButton, pos=at(1004.5, envelope_at(1004.5)))
    assert picked[-1] == 2, "Tied contributions should select the first mode by number"

    count = len(picked)
    QtTest.QTest.mouseClick(canvas, qt.LeftButton, pos=at(1008, 60))
    assert len(picked) == count, "A click in blank plot space selected a mode"
    point = at(1002, envelope_at(1002))
    QtTest.QTest.mousePress(canvas, qt.LeftButton, pos=point)
    QtTest.QTest.mouseMove(canvas, point + QtCore.QPoint(45, 0))
    QtTest.QTest.mouseRelease(canvas, qt.LeftButton, pos=point + QtCore.QPoint(45, 0))
    assert len(picked) == count, "A pan starting on the broadened line selected a mode"


if __name__ == "__main__":
    verify_spectrum(Path(sys.argv[1]))
