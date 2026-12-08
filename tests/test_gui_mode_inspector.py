"""Test signed distribution readouts and sorted selection in the side panel."""

import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.skipif(importlib.util.find_spec("PySide6") is None, reason="GUI extras not installed")
def test_mode_inspector():
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run([sys.executable, "-X", "utf8", str(Path(__file__).resolve())],
                            cwd=root, env=dict(os.environ, QT_QPA_PLATFORM="offscreen"),
                            capture_output=True, encoding="utf-8", timeout=30)
    assert result.returncode == 0, result.stdout + result.stderr


def verify_inspector():
    from types import SimpleNamespace

    import numpy as np
    from PySide6 import QtWidgets
    from PySide6.QtCore import Qt

    from pedro.gui.mode_inspector import ModeInspector

    app = QtWidgets.QApplication([])
    inspector = ModeInspector()
    inspector.resize(330, 560)
    picked = []
    inspector.modePicked.connect(picked.append)
    n = 90
    freqs = np.linspace(-70, 2500, n)
    ted = np.tile([114.25, -42.25, 8., 20.], (n, 1))
    ped = np.tile([129.125, 2.5, 5., 10.], (n, 1))
    ped[0] = np.nan
    coordinates = ["ν(C4–O5)", "δ(N3–C4–O5)", "rigid", "environment"]
    modes = SimpleNamespace(n=n, freqs=freqs, ir_km_mol=np.full(n, 50.))
    basis = SimpleNamespace(case="Fprime", n_internal=2, environment_start=3, labels=coordinates)
    result = SimpleNamespace(modes=modes, basis=basis, ted=ted, ped_diag=ped, veda_ped=None,
                             scaled=freqs * 0.95, descriptions=[f"Mode {k + 1} assignment" for k in range(n)],
                             subsystem_ted=ted[:, :2].sum(1), subsystem_amplitude=np.full(n, 75.))

    inspector.set_result(result)
    inspector.set_mode(0)
    inspector.show()
    app.processEvents()
    assert picked == []
    assert inspector.table.model().index(0, 0).data() == "90"
    assert inspector.table.currentIndex().siblingAtColumn(0).data() == "1"
    assert inspector.table.viewport().rect().contains(inspector.table.visualRect(inspector.table.currentIndex()).center())
    detail = inspector.contributions.model()
    assert detail.columnCount() == 3 and detail.rowCount() == 2
    assert detail.headerData(2, Qt.Horizontal) == "Diag. PED %"
    assert detail.index(0, 0).data() == coordinates[0]
    assert detail.index(1, 1).data() == "-42.25"
    assert detail.index(0, 2).data() == "—"
    assert "Internal TED 72.00%" in inspector.summary.text()
    assert "Subsystem rigid motion 8.00%" in inspector.summary.text()
    assert "Environment 20.00%" in inspector.summary.text()
    assert "can exceed 100%" not in inspector.summary.text()

    inspector.table.sortByColumn(0, Qt.AscendingOrder)
    inspector.table.selectRow(13)
    assert inspector.mode_index == 13 and picked == [13]
    assert "can exceed 100%" in inspector.summary.text()
    assert detail.index(1, 2).data() == "2.50"
    assert inspector.table.currentIndex().siblingAtColumn(0).data() == "14"

    basis = SimpleNamespace(case="isolated", n_internal=2, environment_start=2, labels=coordinates[:2])
    veda = np.tile([18., -33.], (n, 1))
    result.basis, result.veda_ped = basis, veda
    inspector.set_result(result)
    inspector.set_mode(11)
    assert picked == [13]
    assert detail.columnCount() == 4 and detail.index(1, 3).data() == "-33.00"
    assert "Environment" not in inspector.summary.text()
    assert "can exceed 100%" in inspector.summary.text()
    inspector.close()


if __name__ == "__main__":
    verify_inspector()
