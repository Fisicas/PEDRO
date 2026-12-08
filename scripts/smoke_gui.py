"""Exercise the installed GUI's worker, reports and tabs without opening a visible window.

Run from a checkout after installing PEDRO, for example:
python scripts/smoke_gui.py --input examples/acetone_2h2o_b3lyp_orca.hess --outdir /new/output
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys


def check_mode_sorting(window):
    from PySide6 import QtCore, QtTest

    table = window.table
    table_model = table.model()
    header = table.horizontalHeader()

    def column(column_index):
        return [table_model.index(row, column_index).data() for row in range(table_model.rowCount())]

    def click_header(column_index):
        x = header.sectionViewportPosition(column_index) + header.sectionSize(column_index) // 2
        QtTest.QTest.mouseClick(header.viewport(), QtCore.Qt.LeftButton,
                               pos=QtCore.QPoint(x, header.height() // 2))
        QtCore.QCoreApplication.processEvents()

    def check_detail(mode):
        title = window.detail.fig.axes[0].get_title()
        assert title.startswith(f"Mode {mode}:"), f"Expected mode {mode} in the detail plot, got {title!r}"

    assert header.isSortIndicatorShown(), "The Modes header has no visible sort indicator"
    assert header.sortIndicatorSection() == 2, "Expected the scaled column as the initial sort"
    assert header.sortIndicatorOrder() == QtCore.Qt.DescendingOrder, "Expected descending initial sort"
    assert column(2) == sorted(column(2), key=float, reverse=True), "Initial scaled values are out of order"
    window.only_s.setChecked(False)
    expected = list(range(1, window.res.modes.n + 1))
    assert len(expected) > 10, "Sorting fixture needs both one- and two-digit mode numbers"

    click_header(0)
    numbers = [int(value) for value in column(0)]
    assert numbers == expected[::-1], f"Expected descending numerical order on the first click, got {numbers}"
    click_header(0)
    assert [int(value) for value in column(0)] == expected, "A repeated header click did not reverse rows"

    window.only_s.setChecked(True)
    assert header.sortIndicatorSection() == 0 and header.sortIndicatorOrder() == QtCore.Qt.AscendingOrder, (
        "Changing a filter did not preserve the selected sort"
    )
    window.only_s.setChecked(False)
    assert [int(value) for value in column(0)] == expected, "Filtered rows did not preserve ascending order"

    # With ascending mode numbers, a visual row has a different source row.
    table.selectRow(2)
    check_detail(expected[2])
    window.spec.modePicked.emit(1)
    assert table_model.index(table.currentIndex().row(), 0).data() == "2", "Spectrum pick selected the wrong row"
    check_detail(2)


def check_spectrum_view(window, export_dir):
    import math
    import numpy as np
    from PySide6 import QtCore, QtGui, QtTest

    window.tabs.setCurrentIndex(2)
    QtCore.QCoreApplication.processEvents()
    view = window.spec
    ax, canvas = view.ax, view.canvas

    def point_at(frequency, intensity):
        x, y = ax.transData.transform((frequency, intensity))
        scale = canvas.devicePixelRatioF()
        return QtCore.QPointF(x / scale, canvas.height() - y / scale)

    def zoom(frequency):
        local = point_at(frequency, sum(ax.get_ylim()) / 2)
        event = QtGui.QWheelEvent(local, QtCore.QPointF(canvas.mapToGlobal(local.toPoint())),
                                 QtCore.QPoint(), QtCore.QPoint(0, 120), QtCore.Qt.NoButton,
                                 QtCore.Qt.ControlModifier, QtCore.Qt.ScrollUpdate, False)
        QtCore.QCoreApplication.sendEvent(canvas, event)
        QtCore.QCoreApplication.processEvents()

    full_x, full_y = ax.get_xlim(), ax.get_ylim()
    assert full_x[0] > full_x[1], "Expected descending wavenumber"
    assert not ax.texts, "Peak labels should start off"
    bend = float(window.res.scaled[0])
    ax.set_xlim(bend + 80, bend - 40)
    span_before = ax.get_xlim()[0] - ax.get_xlim()[1]
    cursor_before = point_at(bend, sum(full_y) / 2).x()
    zoom(bend)
    cropped_x = ax.get_xlim()
    assert 0 < cropped_x[0] - cropped_x[1] < span_before, "Ctrl+wheel did not zoom X"
    assert abs(point_at(bend, sum(full_y) / 2).x() - cursor_before) < 2, "Zoom moved the cursor's wavenumber"
    assert ax.get_ylim() == full_y, "The X zoom changed the Y limits"

    view.scale_y()
    cropped_y = ax.get_ylim()
    assert ax.get_xlim() == cropped_x, "Scaling Y changed the X limits"
    bend_intensity = max(window.res.modes.ir_km_mol[:2])
    assert cropped_y[0] <= 0 < bend_intensity < cropped_y[1] < full_y[1], "Y did not scale to the visible peaks"
    assert not list(Path(window.out).glob("spectrum*")), "The default PED/TED workflow wrote a spectrum export"
    assert view.strong_labels.isChecked(), "Strongest labels should be the default labeling mode"
    view.strong_labels.setChecked(False)
    path = export_dir / "visible-bends.svg"
    view.export_region(path, labels=True)
    svg = path.read_text(encoding="utf-8")
    assert "<svg" in svg and "% TED" in svg, "The visible region SVG is missing TED labels"
    assert "Mode 1" in svg and "Mode 2" in svg, "The export omitted a member of the bend pair"
    assert "Mode 3" not in svg and "Mode 4" not in svg, "The SVG included modes outside the crop"
    assert ax.get_xlim() == cropped_x and ax.get_ylim() == cropped_y, "Export altered the view limits"
    assert not ax.texts, "Labeled export turned on display labels"

    coincident_bends = point_at(bend, bend_intensity)
    QtTest.QTest.mouseClick(canvas, QtCore.Qt.RightButton, pos=coincident_bends.toPoint())
    QtCore.QCoreApplication.processEvents()
    nearby = [action.text().split(" · ")[0] for action in view.nearby_modes.actions()]
    assert set(nearby) == {"Mode 1", "Mode 2"}, "The context menu omitted a coincident bend mode"
    view.context_menu.close()

    view.fit_xy()
    QtCore.QCoreApplication.processEvents()
    highest = point_at(window.res.scaled[-1], window.res.modes.ir_km_mol[-1])
    start = highest.toPoint()
    end = start + QtCore.QPoint(35, 30)
    QtTest.QTest.mousePress(canvas, QtCore.Qt.LeftButton, pos=start)
    assert window.tabs.currentWidget() is window.spectrum_page, "A marker press interrupted the Spectrum view"
    move = QtGui.QMouseEvent(QtCore.QEvent.MouseMove, QtCore.QPointF(end),
                             QtCore.QPointF(canvas.mapToGlobal(end)), QtCore.Qt.NoButton,
                             QtCore.Qt.LeftButton, QtCore.Qt.NoModifier)
    QtCore.QCoreApplication.sendEvent(canvas, move)
    QtTest.QTest.mouseRelease(canvas, QtCore.Qt.LeftButton, pos=end)
    QtCore.QCoreApplication.processEvents()
    panned_x, panned_y = ax.get_xlim(), ax.get_ylim()
    assert panned_x[0] > full_x[0] and panned_y[0] > full_y[0], "Dragging a peak marker did not pan both axes"
    assert math.isclose(panned_x[0] - panned_x[1], full_x[0] - full_x[1]), "Pan changed the descending X span"
    assert math.isclose(panned_y[1] - panned_y[0], full_y[1] - full_y[0]), "Pan changed the Y span"
    assert window.tabs.currentWidget() is window.spectrum_page, "Dragging a peak marker changed tabs"

    view.fit_xy()
    assert all(math.isclose(a, b) for a, b in zip(ax.get_xlim(), full_x)), "Fit X/Y did not restore X"
    assert all(math.isclose(a, b) for a, b in zip(ax.get_ylim(), full_y)), "Fit X/Y did not restore Y"
    QtCore.QCoreApplication.processEvents()
    highest = point_at(window.res.scaled[-1], window.res.modes.ir_km_mol[-1])
    QtTest.QTest.mouseClick(canvas, QtCore.Qt.LeftButton, pos=highest.toPoint())
    QtCore.QCoreApplication.processEvents()
    inspector = window.spectrum_modes
    assert window.tabs.currentWidget() is window.spectrum_page, "Spectrum marker changed tabs"
    assert inspector.table.currentIndex().siblingAtColumn(0).data() == str(window.res.modes.n)

    # Click the flank of an isolated broadened band, well away from its stick.
    center = float(window.res.scaled[-1])
    ax.set_xlim(center + 24, center - 24)
    canvas.draw()
    flank = center + 2 * view.hwhm.value()
    curve_x, curve_y = view._curve.get_data()
    view.modePicked.emit(0)
    assert inspector.mode_index == 0
    QtTest.QTest.mouseClick(canvas, QtCore.Qt.LeftButton,
                           pos=point_at(flank, np.interp(flank, curve_x, curve_y)).toPoint())
    assert window.tabs.currentWidget() is window.spectrum_page, "Spectrum curve changed tabs"
    assert inspector.mode_index == window.res.modes.n - 1, "Spectrum curve selected the wrong mode"
    assert inspector.detail_model.rowCount() == window.res.basis.n_internal
    view.fit_xy()
    view.strong_labels.setChecked(True)


def check_spectrum_labels(window, export_dir):
    from dataclasses import replace
    import numpy as np
    from PySide6 import QtCore, QtTest

    window.tabs.setCurrentIndex(2)
    QtCore.QCoreApplication.processEvents()
    view, result = window.spec, window.res
    modes = replace(result.modes, freqs=np.array([500., 800., 1100., 1400.]), ir_km_mol=np.array([7., 14., 22., 30.]))
    ted = np.zeros_like(result.ted)
    ted[:, 0] = [4.9, 10, -16, 24]
    view.set_result(replace(result, modes=modes, ted=ted))
    view.canvas.draw()

    def labels():
        return {item.get_text().splitlines()[0] for item in view.ax.texts}

    def check_sticks(n):
        assert len(view.ax.collections[0].get_segments()) == n, "Label filtering removed spectrum sticks"

    def export(name):
        path = export_dir / name
        view.export_region(path, labels=True)
        return path.read_text(encoding="utf-8")

    assert not labels(), "Peak labels should start off"
    view.set_peak_labels(True)
    slider = view.label_cutoff
    assert slider.orientation() == QtCore.Qt.Horizontal and slider.isEnabled()
    assert (slider.minimum(), slider.maximum(), slider.singleStep(), slider.value()) == (0, 100, 1, 10)
    assert "10%" in view.label_cutoff_value.text(), "The slider should show the current cutoff"
    assert labels() == {"Mode 2", "Mode 3", "Mode 4"}, "Strong labels should apply the inclusive absolute TED cutoff"
    check_sticks(4)
    svg = export("strong-assignments.svg")
    assert "Mode 1" not in svg and "Mode 2" in svg and "-16% TED" in svg and "Mode 4" in svg

    original_sticks = np.array(view.ax.collections[0].get_segments())
    original_limits = view.ax.get_xlim(), view.ax.get_ylim()
    QtTest.QTest.keyClick(slider, QtCore.Qt.Key_Right)
    assert slider.value() == 11 and "11%" in view.label_cutoff_value.text()
    assert labels() == {"Mode 3", "Mode 4"}, "Raising the cutoff did not remove weaker labels"
    svg = export("raised-cutoff.svg")
    assert "Mode 2" not in svg and "-16% TED" in svg and "Mode 4" in svg
    np.testing.assert_array_equal(view.ax.collections[0].get_segments(), original_sticks)
    assert (view.ax.get_xlim(), view.ax.get_ylim()) == original_limits

    QtTest.QTest.keyClick(slider, QtCore.Qt.Key_Home)
    assert slider.value() == 0 and "0%" in view.label_cutoff_value.text()
    assert labels() == {"Mode 1", "Mode 2", "Mode 3", "Mode 4"}, "Lowering the cutoff did not restore weaker labels"
    np.testing.assert_array_equal(view.ax.collections[0].get_segments(), original_sticks)
    assert (view.ax.get_xlim(), view.ax.get_ylim()) == original_limits

    QtTest.QTest.keyClick(slider, QtCore.Qt.Key_End)
    assert slider.value() == 100 and not labels()
    view.strong_labels.setChecked(False)
    assert not slider.isEnabled(), "The cutoff should be disabled when displaying all labels"
    assert labels() == {"Mode 1", "Mode 2", "Mode 3", "Mode 4"}, "All labels should include weak assignments"
    check_sticks(4)
    assert "Mode 1" in export("all-assignments.svg"), "Labeled export did not follow the label setting"

    n_modes = 180
    crowded_modes = replace(modes, freqs=np.linspace(1180, 1220, n_modes), ir_km_mol=np.full(n_modes, 10.))
    dense = replace(result, modes=crowded_modes, ted=np.repeat(ted[3:4], n_modes, axis=0),
                    subsystem_ted=np.full(n_modes, 24.))
    view.strong_labels.setChecked(True)
    slider.setValue(10)
    view.set_result(dense)
    view.canvas.draw()
    assert 0 < len(labels()) < n_modes / 2, "Strong labels did not reduce annotation crowding in a dense spectrum"
    check_sticks(n_modes)

    view.set_peak_labels(False)
    view.set_result(result, window.out)


def check_vibration_navigation(window):
    import numpy as np
    from PySide6 import QtCore, QtTest

    tabs = window.tabs
    spectrum = window.spec
    vibrations = window.vibrations

    def shown_mode(table):
        return table.currentIndex().siblingAtColumn(0).data()

    tabs.setCurrentWidget(window.spectrum_page)
    spectrum.modePicked.emit(1)
    assert tabs.currentWidget() is window.spectrum_page
    assert shown_mode(window.spectrum_modes.table) == "2" and vibrations.mode_index == 1

    inspector = window.spectrum_modes
    target = inspector.sorted_modes.mapFromSource(inspector.model.index(2, 0))
    inspector.table.scrollTo(target)
    QtCore.QCoreApplication.processEvents()
    QtTest.QTest.mouseClick(inspector.table.viewport(), QtCore.Qt.LeftButton,
                           pos=inspector.table.visualRect(target).center())
    assert tabs.currentWidget() is window.spectrum_page and vibrations.mode_index == 2

    QtTest.QTest.keyClick(spectrum.canvas, QtCore.Qt.Key_Right)
    QtTest.QTest.keyClick(spectrum.canvas, QtCore.Qt.Key_Right)
    assert tabs.currentWidget() is window.spectrum_page and vibrations.mode_index == 0
    QtTest.QTest.keyClick(spectrum.canvas, QtCore.Qt.Key_Left)
    assert tabs.currentWidget() is window.spectrum_page and vibrations.mode_index == 1

    tabs.setCurrentWidget(window.modes_page)
    QtTest.QTest.mouseClick(window.animate_btn, QtCore.Qt.LeftButton)
    assert tabs.currentWidget() is window.vibrations_page and vibrations.mode_index == 1
    assert shown_mode(window.vibration_modes.table) == "2"
    QtTest.QTest.keyClick(vibrations.viewport, QtCore.Qt.Key_Right)
    assert vibrations.mode_index == 2 and shown_mode(window.vibration_modes.table) == "3"
    assert shown_mode(window.spectrum_modes.table) == "3"

    expected = window.res.ted[2, :window.res.basis.n_internal]
    strongest = int(np.argmax(np.abs(expected)))
    for panel in (window.spectrum_modes, window.vibration_modes):
        assert panel.detail_model.index(0, 0).data() == window.res.basis.labels[strongest]
        assert panel.detail_model.index(0, 1).data() == f"{expected[strongest]:.2f}"

    QtTest.QTest.mouseClick(vibrations.full_view, QtCore.Qt.LeftButton)
    assert window.sidebar.isHidden()
    tabs.setCurrentWidget(window.modes_page)
    assert window.sidebar.isVisible()
    assert shown_mode(window.table) == "3" and window.detail.fig.axes[0].get_title().startswith("Mode 3:")
    tabs.setCurrentWidget(window.vibrations_page)
    assert window.sidebar.isHidden()
    QtTest.QTest.mouseClick(vibrations.full_view, QtCore.Qt.LeftButton)
    assert window.sidebar.isVisible()

    assert vibrations._timer.isActive(), "Visible vibration did not start playback"
    # The inspector is already running in a timer callback. Deliver a frame directly here.
    QtTest.QTest.qSleep(vibrations._timer.interval())
    vibrations._timer.timeout.emit()
    assert abs(vibrations.viewport.phase) > 0.0, "Animation phase did not advance"
    QtTest.QTest.keyClick(vibrations.viewport, QtCore.Qt.Key_Space)
    assert not vibrations._timer.isActive(), "Space did not pause vibration playback"

    # Compare a turning point to the analyzed Cartesian column on every atom.
    data = vibrations.data
    vector = window.res.modes.Lx[:, vibrations.mode_index].reshape(-1, 3)
    amplitude = vibrations.amplitude.value()
    delta = vector * (amplitude / np.linalg.norm(vector, axis=1).max())
    vibrations.viewport.phase = 1.0
    np.testing.assert_allclose(vibrations.viewport._positions(), data.xyz_angstrom + delta, atol=1e-12)
    np.testing.assert_array_equal(vibrations.viewport._positions()[~data.mobile_mask],
                                  data.xyz_angstrom[~data.mobile_mask])

    QtTest.QTest.keyClick(vibrations.viewport, QtCore.Qt.Key_Space)
    assert vibrations._timer.isActive(), "Space did not resume vibration playback"
    tabs.setCurrentWidget(window.modes_page)
    assert not vibrations._timer.isActive(), "Playback did not stop after leaving Vibrations"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--case", default="auto", choices=["auto", "isolated", "F", "Fprime", "P"])
    ap.add_argument("--coords", type=Path)
    ap.add_argument("--subsystem")
    ap.add_argument("--expected-modes", type=int)
    ap.add_argument("--check-mode-sorting", action="store_true")
    ap.add_argument("--check-spectrum-view", action="store_true")
    ap.add_argument("--check-vibration-navigation", action="store_true")
    ap.add_argument("--screenshot", type=Path)
    ap.add_argument("--screenshot-tab", type=int, default=0, choices=range(5), help="tab captured after all tabs are checked")
    ap.add_argument("--timeout", type=int, default=120, help="seconds")
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=False)
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtCore, QtGui, QtWidgets
    import matplotlib
    from pedro import __version__
    from pedro.gui.app import Main

    failures = []
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(["pedro-gui-smoke"])
    app.setStyle("Fusion")
    # Offscreen Windows Qt may not enumerate system fonts in a sandbox. Use the GUI dependency's own font.
    font = Path(matplotlib.get_data_path()) / "fonts" / "ttf" / "DejaVuSans.ttf"
    QtGui.QFontDatabase.addApplicationFont(str(font))
    app.setFont(QtGui.QFont("DejaVu Sans", 9))

    class SmokeWindow(Main):
        def fail(self, message):
            # A failure dialog would block unattended CI; record the original worker error instead.
            failures.append(message)

    window = SmokeWindow()
    window.resize(1400, 860)
    window.case.setCurrentText(args.case)
    window.outdir.setText(str(args.outdir.resolve()))
    if args.coords:
        window.coords.setText(str(args.coords.resolve()))
    if args.subsystem:
        window.subsys.setText(args.subsystem)
    window.show()

    def unhandled(kind, value, traceback):
        failures.append(f"{kind.__name__}: {value}")
        sys.__excepthook__(kind, value, traceback)

    sys.excepthook = unhandled

    def inspect():
        if window.thread is not None:
            QtCore.QTimer.singleShot(50, inspect)
            return
        if failures or window.res is None:
            if not failures:
                failures.append("GUI returned no result")
            app.exit(1)
            return
        result = window.res
        try:
            if args.expected_modes is not None:
                assert result.modes.n == args.expected_modes, result.modes.n
            summary = window.summary.toPlainText()
            if result.basis.case == "F":
                assert "case F; approximate" in summary
            elif result.basis.case in ("Fprime", "P"):
                assert "exact identity" in summary
            for index in range(window.tabs.count()):
                window.tabs.setCurrentIndex(index)
                app.processEvents()
            if window.model.rowCount():
                window.tabs.setCurrentIndex(1)
                window.table.selectRow(0)
                app.processEvents()
            if args.check_mode_sorting:
                check_mode_sorting(window)
            if args.check_spectrum_view:
                check_spectrum_view(window, args.outdir)
                check_spectrum_labels(window, args.outdir)
            if args.check_vibration_navigation:
                check_vibration_navigation(window)
            for name in ("modes.csv", "ted_subsystem.csv", "manifest.json", "report.html"):
                assert (Path(window.out) / name).is_file(), name
            if args.screenshot:
                window.tabs.setCurrentIndex(args.screenshot_tab)
                app.processEvents()
                args.screenshot.parent.mkdir(parents=True, exist_ok=True)
                assert not args.screenshot.exists(), "screenshot already exists"
                assert window.grab().save(str(args.screenshot))
            print(json.dumps({"version": __version__, "case": result.basis.case,
                              "modes": result.modes.n, "output": window.out,
                              "tabs_checked": window.tabs.count(), "status": "passed"}), flush=True)
            app.exit(0)
        except Exception as error:
            failures.append(str(error))
            app.exit(1)

    def start():
        window.start(str(args.input.resolve()))
        QtCore.QTimer.singleShot(50, inspect)

    def timeout():
        failures.append("GUI smoke check timed out")
        app.exit(2)

    QtCore.QTimer.singleShot(0, start)
    QtCore.QTimer.singleShot(args.timeout * 1000, timeout)
    code = app.exec()
    if window.thread is not None:
        window.thread.quit()
        window.thread.wait(30000)
    window.close()
    if failures:
        print("\n".join(failures), file=sys.stderr)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
