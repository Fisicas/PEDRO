"""Test the controls for harmonic and GVPT2 results in an isolated Qt process."""

import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.skipif(importlib.util.find_spec("PySide6") is None or importlib.util.find_spec("matplotlib") is None,
                    reason="GUI extras not installed")
def test_resonance_tab_exposes_filters_for_the_available_results():
    root = Path(__file__).resolve().parents[1]
    proc = subprocess.run([sys.executable, "-X", "utf8", str(Path(__file__).resolve())], cwd=root,
                          env=dict(os.environ, QT_QPA_PLATFORM="offscreen"), capture_output=True,
                          encoding="utf-8", timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def verify_controls():
    from PySide6 import QtCore, QtGui, QtTest, QtWidgets
    import matplotlib

    from pedro import Options, analyze
    from pedro.gui.app import Main

    input_file = Path("examples") / "benzaldehyde_gvpt2_b3lyp_gaussian.log"
    app = QtWidgets.QApplication([])
    font = Path(matplotlib.get_data_path()) / "fonts" / "ttf" / "DejaVuSans.ttf"
    QtGui.QFontDatabase.addApplicationFont(str(font))
    app.setFont(QtGui.QFont("DejaVu Sans", 9))
    window = Main()
    window.tabs.setCurrentIndex(window.tabs.count() - 1)
    window.show()
    app.processEvents()
    assert window.harmonic_controls.isHidden() and window.anh_controls.isHidden()

    window.res = analyze(input_file, Options(anharmonic="off", scale=0.97))
    window._fill_anh()
    screen = window.res.resonance_screen
    table = window.anh_table
    assert window.harmonic_controls.isVisible() and window.anh_controls.isHidden()
    assert table.rowCount() == screen["n_candidates"]
    assert table.horizontalHeaderItem(5).text() == "Unscaled Δ (cm⁻¹)"

    for kind in ("overtone", "combination"):
        window.harmonic_view.setCurrentIndex(window.harmonic_view.findData(kind))
        expected = sum(c["partner_kind"] == kind for c in screen["candidates"])
        assert 0 < expected < screen["n_candidates"]
        assert table.rowCount() == expected

    window.harmonic_view.setCurrentIndex(window.harmonic_view.findData("all"))
    window.harmonic_delta.setValue(2.0)
    expected = sum(abs(c["delta_cm1"]) <= 2.0 for c in screen["candidates"])
    assert 0 < expected < screen["n_candidates"]
    assert table.rowCount() == expected

    window.harmonic_view.setCurrentIndex(window.harmonic_view.findData("estimates"))
    assert window.harmonic_delta.isHidden()
    assert table.rowCount() == len(screen["overtones"])
    assert table.item(0, 2).text() == f"{screen['overtones'][-1]['scaled_2omega_cm1']:.1f}"

    window.res = analyze(input_file)
    window._fill_anh()
    assert window.anh_controls.isVisible() and window.harmonic_controls.isHidden()
    default_count = table.rowCount()
    QtTest.QTest.mouseClick(window.anh_strong, QtCore.Qt.LeftButton, pos=QtCore.QPoint(6, 8))
    assert not window.anh_strong.isChecked()
    assert table.rowCount() == len(window.res.anharmonic["states"]) > default_count
    window.anh_kind.setCurrentText("overtone")
    assert table.rowCount() == window.res.anharmonic["counts"]["overtone"]
    window.anh_verdict.setCurrentText("failed")
    assert table.rowCount() == window.res.anharmonic["verdicts"]["failed"] == 0


if __name__ == "__main__":
    verify_controls()
