"""Interactive harmonic stick spectrum with optional Lorentzian broadening."""

from io import BytesIO
from pathlib import Path

import matplotlib
from matplotlib.backend_bases import MouseButton
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt


LIGHT = {"figure": "#f5f7f8", "axes": "#ffffff", "text": "#243740", "grid": "#dce4e7", "stick": "#117a80",
         "curve": "#9a531e"}
DARK = {"figure": "#22282d", "axes": "#191e22", "text": "#e1eaed", "grid": "#39464c", "stick": "#58c7c3",
        "curve": "#efb270"}
EXPORT_TYPES = {"PNG image (*.png)": ".png", "PDF figure (*.pdf)": ".pdf", "SVG figure (*.svg)": ".svg"}
DEFAULT_HWHM_CM1 = 2.0
MODE_STEP_KEYS = {Qt.Key_Left: 1, Qt.Key_Right: -1, Qt.Key_Up: -1, Qt.Key_Down: 1}


class SpectrumView(QtWidgets.QWidget):
    """Retain the harmonic sticks and overlay an area-normalized IR density."""

    modePicked = QtCore.Signal(int)
    mode_step_requested = QtCore.Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.result = None
        self.output_dir = None
        self.ax = None
        self._peaks = None
        self._selected = None
        self._selection_marker = None
        self._selection_stick = None
        self._envelope = None
        self._curve = None
        self.mode_indices = ()
        self._pan_origin = None
        self._panning = False
        self._box_origin = None
        self._annotations = []
        self._theme = LIGHT

        self.figure = Figure(figsize=(8.5, 5), layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setFocusPolicy(Qt.StrongFocus)
        self.setFocusProxy(self.canvas)
        self.canvas.installEventFilter(self)
        self.canvas.setToolTip("Click a stick or the broadened curve to select a mode. "
                               "A curve click selects the strongest contributor at that wavenumber.\n"
                               "Left-drag to pan · Ctrl+right-drag to box zoom · Ctrl+wheel to zoom X\n"
                               "Arrow keys select a mode. Esc cancels the zoom box.")
        self.canvas.mpl_connect("scroll_event", self._scroll)
        self.canvas.mpl_connect("button_press_event", self._start_pan)
        self.canvas.mpl_connect("motion_notify_event", self._move_pan)
        self.canvas.mpl_connect("button_release_event", self._release_pan)
        self.canvas.mpl_connect("button_press_event", self._context_click)
        self.canvas.mpl_connect("motion_notify_event", self._move_box)
        self.canvas.mpl_connect("button_release_event", self._release_box)
        self.canvas.mpl_connect("resize_event", self._refresh_labels)

        self.broadened = QtWidgets.QCheckBox("Broadened IR")
        self.broadened.setChecked(True)
        self.broadened.setEnabled(False)
        self.broadened.setToolTip(
            "Area-normalized Lorentzians for positive frequencies and intensities. Read the curve on the right axis."
        )
        self.hwhm = QtWidgets.QDoubleSpinBox()
        self.hwhm.setRange(0.1, 100.0)
        self.hwhm.setSingleStep(0.5)
        self.hwhm.setValue(DEFAULT_HWHM_CM1)
        self.hwhm.setSuffix(" cm⁻¹")
        self.hwhm.setKeyboardTracking(False)
        self.hwhm.setAccessibleName("IR peak half-width at half maximum")
        self.hwhm.setToolTip("Lorentzian half-width at half maximum. The full width is twice this value.")
        self.hwhm.setEnabled(False)
        self.broadened.toggled.connect(self._update_broadening)
        self.hwhm.valueChanged.connect(self._update_broadening)
        self._mode_readout = QtWidgets.QLabel()

        self.context_menu = QtWidgets.QMenu(self)
        self.nearby_modes = self.context_menu.addMenu("Select nearby mode")
        self.context_menu.addSeparator()
        self.scale_action = self.context_menu.addAction("Scale Y to visible peaks", self.scale_y)
        self.scale_action.setIconText("Scale Y")
        self.fit_action = self.context_menu.addAction("Fit X/Y", self.fit_xy)
        self.context_menu.addSeparator()
        self.peak_labels = self.context_menu.addAction("Show peak labels")
        self.peak_labels.setCheckable(True)
        self.peak_labels.setIconText("Peak labels")
        self.peak_labels.setToolTip("Mode number and strongest signed internal TED contributions")
        self.peak_labels.toggled.connect(self._refresh_labels)
        self.strong_labels = self.context_menu.addAction("Strong peak labels only")
        self.strong_labels.setCheckable(True)
        self.strong_labels.setChecked(True)
        self.strong_labels.setIconText("Strong only")
        self.strong_labels.setToolTip("Use the adjacent TED cutoff and favor taller peaks when labels compete for space.")
        self.strong_labels.toggled.connect(self._refresh_labels)
        self.color_action = self.context_menu.addAction("Color by subsystem TED")
        self.color_action.setCheckable(True)
        self.color_action.toggled.connect(self._draw_spectrum)
        self.context_menu.addSeparator()
        self.export_action = self.context_menu.addAction("Export displayed region…", lambda: self._save_dialog(False))
        self.export_labeled = self.context_menu.addAction("Export displayed region with TED labels…",
                                                        lambda: self._save_dialog(True))

        toolbar = QtWidgets.QHBoxLayout()
        for action in (self.scale_action, self.fit_action, self.peak_labels, self.strong_labels):
            button = QtWidgets.QToolButton()
            button.setDefaultAction(action)
            button.setToolButtonStyle(Qt.ToolButtonTextOnly)
            toolbar.addWidget(button)
        self.label_cutoff = QtWidgets.QSlider(Qt.Horizontal)
        self.label_cutoff.setRange(0, 100)
        self.label_cutoff.setValue(10)
        self.label_cutoff.setFixedWidth(80)
        self.label_cutoff.setAccessibleName("Minimum absolute TED for peak labels")
        self.label_cutoff.setToolTip("Minimum absolute internal-coordinate TED percentage for a peak label.")
        self.label_cutoff.setEnabled(False)
        self.label_cutoff_value = QtWidgets.QLabel("10%", alignment=Qt.AlignRight | Qt.AlignVCenter)
        self.label_cutoff_value.setFixedWidth(self.label_cutoff_value.fontMetrics().horizontalAdvance("100%") + 4)
        toolbar.addWidget(self.label_cutoff)
        toolbar.addWidget(self.label_cutoff_value)
        self.label_cutoff.valueChanged.connect(self._update_label_cutoff)
        self.strong_labels.changed.connect(lambda: self.label_cutoff.setEnabled(
            self.strong_labels.isEnabled() and self.strong_labels.isChecked()))
        toolbar.addStretch()
        export = QtWidgets.QToolButton(text="Export…")
        export_menu = QtWidgets.QMenu(export)
        export_menu.addActions([self.export_action, self.export_labeled])
        export.setMenu(export_menu)
        export.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        toolbar.addWidget(export)
        export.setEnabled(False)
        self._export_button = export
        broadening_toolbar = QtWidgets.QHBoxLayout()
        broadening_toolbar.addWidget(self.broadened)
        width_label = QtWidgets.QLabel("&HWHM")
        width_label.setBuddy(self.hwhm)
        broadening_toolbar.addWidget(width_label)
        broadening_toolbar.addWidget(self.hwhm)
        broadening_toolbar.addStretch()
        broadening_toolbar.addWidget(self._mode_readout)
        layout = QtWidgets.QVBoxLayout(self)
        layout.addLayout(toolbar)
        layout.addLayout(broadening_toolbar)
        layout.addWidget(self.canvas, 1)
        self.figure.set_facecolor(self.palette().window().color().name())
        self.figure.text(.5, .5, "Run an analysis to view the spectrum.", ha="center", va="center",
                         color=self.palette().windowText().color().name())
        for action in (self.scale_action, self.fit_action, self.peak_labels, self.strong_labels, self.color_action):
            action.setEnabled(False)

    def set_result(self, result, output_dir=None):
        self._end_pan()
        if self.result is None:
            self.label_cutoff.setValue(round(result.options.ted_threshold))
        self.result = result
        self.output_dir = Path(output_dir) if output_dir else None
        self._freq = np.asarray(result.scaled, dtype=float)
        self._has_intensity = result.modes.ir_km_mol is not None
        self._ir = (np.asarray(result.modes.ir_km_mol, dtype=float) if self._has_intensity
                    else np.ones(result.modes.n))
        self._fitted = np.flatnonzero(np.isfinite(self._freq) & np.isfinite(self._ir))
        self.mode_indices = tuple(self._fitted[np.argsort(self._freq[self._fitted], kind="stable")].tolist())
        self._ir_bands = self._fitted[(result.modes.freqs[self._fitted] > 0) & (self._ir[self._fitted] > 0)]
        self.broadened.setEnabled(self._has_intensity and bool(self._ir_bands.size))
        self.hwhm.setEnabled(self._show_curve())
        self._ted = np.asarray(result.subsystem_ted, dtype=float)
        internal_ted = np.abs(result.ted[:, :result.basis.n_internal])
        internal_ted[~np.isfinite(internal_ted)] = 0.0
        self._dominant_ted = internal_ted.max(axis=1, initial=0.0)
        finite_ted = self._ted[self._fitted]
        finite_ted = finite_ted[np.isfinite(finite_ted)]
        self.color_action.setEnabled(bool(finite_ted.size and np.ptp(finite_ted) > 1e-6))
        self._label_text = {}
        self.ax = None
        self._selected = None
        self._envelope = None
        self._draw_spectrum()
        self.scale_action.setEnabled(bool(self._fitted.size))
        self.fit_action.setEnabled(bool(self._fitted.size))
        self.peak_labels.setEnabled(bool(self._fitted.size))
        self.strong_labels.setEnabled(bool(self._fitted.size))
        self._export_button.setEnabled(bool(self._fitted.size))

    def eventFilter(self, watched, event):
        if watched is self.canvas and self._box_origin is not None:
            if event.type() in (QtCore.QEvent.Hide, QtCore.QEvent.FocusOut, QtCore.QEvent.UngrabMouse):
                self._end_box()
            elif event.type() == QtCore.QEvent.KeyPress and event.key() == Qt.Key_Escape:
                self._end_box()
                return True

        if (watched is self.canvas and event.type() == QtCore.QEvent.KeyPress
                and event.modifiers() in (Qt.NoModifier, Qt.KeypadModifier) and self.mode_indices):
            step = MODE_STEP_KEYS.get(event.key())
            if step is not None:
                self.mode_step_requested.emit(step)
                return True
        return super().eventFilter(watched, event)

    def set_selected_mode(self, index, *, reveal=False):
        self._selected = index if index in self.mode_indices else None
        if reveal and self._selected is not None:
            left, right = self.ax.get_xlim()
            center = self._freq[self._selected]
            if not right <= center <= left:
                half_span = (left - right) / 2
                self.ax.set_xlim(center + half_span, center - half_span)
                self._refresh_labels()
                return
        self._refresh_selection()
        self.canvas.draw_idle()

    def _refresh_selection(self):
        if self._selected is None:
            self._mode_readout.clear()
            if self._selection_marker is not None:
                self._selection_marker.set_offsets(np.empty((0, 2)))
                self._selection_stick.set_segments([])
            return
        k = self._selected
        x, y = self._freq[k], self._ir[k]
        left, right = sorted(self.ax.get_xlim())
        low, high = sorted(self.ax.get_ylim())
        plotted = left <= x <= right and low <= y <= high
        intensity = f" · {y:.4g} km mol⁻¹" if self._has_intensity else ""
        self._selection_marker.set_offsets([[x, y]])
        self._selection_stick.set_segments([[(x, 0), (x, y)]])
        self._mode_readout.setText(f"Mode {k + 1} · {x:.2f} cm⁻¹{intensity}" + (" · outside view" if not plotted else ""))

    def _show_curve(self):
        return self.broadened.isEnabled() and self.broadened.isChecked()

    def _update_broadening(self, *_):
        self._envelope = None
        self.hwhm.setEnabled(self._show_curve())
        if self.result is not None:
            self._draw_spectrum()
            self.scale_y()

    def _envelope_data(self, xlim):
        low, high = sorted(xlim)
        if self._envelope is not None:
            grid, values = self._envelope
            if grid[0] <= low and high <= grid[-1]:
                return grid, values

        width = self.hwhm.value()
        centers = self._freq[self._ir_bands]
        pad = max((high - low) / 4, 2 * width)
        low -= pad
        high += pad
        # Resolve the lines on a uniform grid when practical. Also sample each peak and its
        # flanks so narrow lines stay visible when the overall span requires a coarser grid.
        steps = int(min(10_000, np.ceil((high - low) / (width / 8))))
        grid = np.linspace(low, high, steps + 1)
        flanks = (centers[:, None] + width * np.arange(-8, 9) / 4).ravel()
        grid = np.unique(np.concatenate((grid, flanks[(flanks >= low) & (flanks <= high)])))
        values = np.zeros_like(grid)
        # Use left-axis coordinates for plotting. Division by pi × HWHM gives the
        # area-normalized density on the secondary axis and retains each line's area.
        for center, intensity in zip(centers, self._ir[self._ir_bands]):
            values += self._lorentzian(grid, center, intensity, width)
        self._envelope = grid, values
        return self._envelope

    def _chart(self, figure, theme, indices, xlim, ylim):
        figure.clear()
        figure.set_facecolor(theme["figure"])
        ax = figure.add_subplot(111)
        ax.set_facecolor(theme["axes"])
        ax.spines[["top", "right"]].set_visible(False)
        for side in ("bottom", "left"):
            ax.spines[side].set_color(theme["grid"])
        ax.tick_params(color=theme["grid"], labelcolor=theme["text"], labelsize=9, length=4)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=theme["grid"], linewidth=.7)
        xlabel = "Wavenumber (cm⁻¹)" if self.result.options.scale == 1 else (
            f"Scaled wavenumber (cm⁻¹, ×{self.result.options.scale:g})")
        ylabel = "IR intensity (km mol⁻¹)" if self._has_intensity else "Mode markers (IR intensity unavailable)"
        ax.set_xlabel(xlabel, color=theme["text"], fontsize=10)
        ax.set_ylabel(ylabel, color=theme["text"], fontsize=10)
        if not self._has_intensity:
            ax.set_yticks([])
        envelope = None
        if self._show_curve():
            width = self.hwhm.value()
            factor = np.pi * width
            envelope, = ax.plot(*self._envelope_data(xlim), color=theme["curve"], linewidth=1.05,
                                pickradius=4, zorder=1.8)
            density = ax.secondary_yaxis("right", functions=(lambda y: y / factor, lambda y: y * factor))
            density.set_ylabel(f"IR density (km mol⁻¹ per cm⁻¹)\nLorentzian · {width:g} cm⁻¹ HWHM",
                               color=theme["curve"], fontsize=9)
            density.tick_params(color=theme["curve"], labelcolor=theme["curve"], labelsize=9, length=4)
            density.spines["right"].set_color(theme["grid"])
        color = theme["stick"]
        color_by_ted = self.color_action.isEnabled() and self.color_action.isChecked() and bool(indices.size)
        if color_by_ted:
            finite_ted = self._ted[self._fitted]
            finite_ted = finite_ted[np.isfinite(finite_ted)]
            norm = Normalize(min(0, finite_ted.min()), max(100, finite_ted.max()))
            palette = matplotlib.colormaps["cividis"]
            color = palette(norm(self._ted[indices]))
        ax.vlines(self._freq[indices], 0, self._ir[indices], colors=color, linewidth=1.35, alpha=.8)
        markers = ax.scatter(self._freq[indices], self._ir[indices], color=color, s=15,
                             linewidths=0, zorder=3, pickradius=6)
        if color_by_ted:
            colorbar = figure.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=palette), ax=ax,
                                      fraction=.035, pad=.022, shrink=.78)
            colorbar.set_label("Subsystem TED (%)", color=theme["text"], fontsize=9)
            colorbar.ax.tick_params(colors=theme["text"], labelsize=8)
            colorbar.outline.set_visible(False)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        return ax, markers, envelope

    def _draw_spectrum(self):
        self._end_pan()
        self._end_box()
        old_limits = (self.ax.get_xlim(), self.ax.get_ylim()) if self.ax is not None else self._full_limits()
        self._theme = DARK if self.palette().window().color().lightness() < 128 else LIGHT
        self._annotations.clear()
        self.ax, self._peaks, self._curve = self._chart(self.figure, self._theme, self._fitted, *old_limits)
        self._selection_marker = self.ax.scatter([], [], facecolors="none", edgecolors=self._theme["text"],
                                                 s=64, linewidths=1.25, zorder=4)
        self._selection_stick = self.ax.vlines([], [], [], color=self._theme["text"],
                                              linewidth=1.75, alpha=.85, zorder=2.3)
        self._refresh_labels()

    def _full_xlim(self):
        x = self._freq[self._fitted]
        if not x.size:
            return 1, -1
        margin = max(.025 * np.ptp(x), 1.)
        return x.max() + margin, x.min() - margin

    def _full_limits(self):
        xlim = self._full_xlim()
        ylim = self._intensity_limits(self._fitted, xlim) if self._fitted.size else (0, 1)
        return xlim, ylim

    def _intensity_limits(self, indices, xlim):
        values = self._ir[indices]
        low = values.min(initial=0)
        high = values.max(initial=0)
        if self._show_curve():
            grid, curve = self._envelope_data(xlim)
            start, stop = sorted(xlim)
            first, last = grid.searchsorted((start, stop))
            high = max(high, curve[first:last].max(initial=0), np.interp([start, stop], grid, curve).max())
        span = high - low or 1.
        return (low - .04 * span if low < 0 else 0., high + .12 * span)

    def _visible_indices(self, include_y=False):
        left, right = sorted(self.ax.get_xlim())
        x = self._freq[self._fitted]
        mask = (x >= left) & (x <= right)
        if include_y:
            low, high = sorted(self.ax.get_ylim())
            y = self._ir[self._fitted]
            mask &= (y >= low) & (y <= high)
        return self._fitted[mask]

    def fit_xy(self):
        if self.ax is not None:
            xlim, ylim = self._full_limits()
            self.ax.set_xlim(xlim)
            self.ax.set_ylim(ylim)
            self._refresh_labels()

    def scale_y(self):
        if self.ax is not None:
            indices = self._visible_indices()
            if indices.size or self._show_curve():
                self.ax.set_ylim(self._intensity_limits(indices, self.ax.get_xlim()))
                self._refresh_labels()

    def _scroll(self, event):
        if (self._box_origin is not None or event.inaxes is not self.ax
                or event.xdata is None or not self._fitted.size or not self._control_pressed(event)):
            return
        left, right = self.ax.get_xlim()
        factor = 1.25 ** -event.step
        full_xlim = self._full_xlim()
        full_span = full_xlim[0] - full_xlim[1]
        if (left - right) * factor >= full_span:
            self.ax.set_xlim(full_xlim)
        elif (left - right) * factor >= 1e-3:
            anchor = event.xdata
            self.ax.set_xlim(anchor + (left - anchor) * factor, anchor + (right - anchor) * factor)
        self._refresh_labels()

    def _start_pan(self, event):
        if (event.button != MouseButton.LEFT or self.ax is None or event.inaxes is not self.ax
                or not self._fitted.size or self._box_origin is not None):
            return
        self._pan_origin = event
        self.ax.start_pan(event.x, event.y, event.button)

    def _move_pan(self, event):
        if self._pan_origin is None:
            return
        if not self._panning:
            origin = self._pan_origin
            distance = abs(event.x - origin.x) + abs(event.y - origin.y)
            threshold = QtWidgets.QApplication.startDragDistance() * self.canvas.device_pixel_ratio
            if distance <= threshold:
                return
            self._panning = True
            self.canvas.setCursor(Qt.ClosedHandCursor)
            for annotation in self._annotations:
                annotation.set_visible(False)
        self.ax.drag_pan(MouseButton.LEFT, None, event.x, event.y)
        self.canvas.draw_idle()

    def _release_pan(self, event):
        if event.button != MouseButton.LEFT or self._pan_origin is None:
            return
        origin = self._pan_origin
        self._move_pan(event)
        moved = self._panning
        self._end_pan()
        if moved:
            self._refresh_labels()
        elif event.inaxes is self.ax:
            index = self._pick_mode(origin)
            if index is not None:
                self.modePicked.emit(index)

    def _pick_mode(self, event):
        hit, info = self._peaks.contains(event)
        if hit:
            indices = np.intersect1d(self._fitted[info["ind"]], self._visible_indices(include_y=True))
            if indices.size:
                return int(self._nearest(indices, event)[0])
        sticks = self._nearby_sticks(event)
        if sticks.size:
            return int(sticks[0])
        if self._on_curve(event):
            return int(self._ir_bands[np.argmax(self._curve_contributions(event.xdata))])
        return None

    def _nearby_sticks(self, event):
        indices = self._visible_indices()
        xy = self.ax.transData.transform(np.column_stack((self._freq[indices], self._ir[indices])))
        baseline = self.ax.transData.transform((0, 0))[1]
        bottom = np.maximum(np.minimum(xy[:, 1], baseline), self.ax.bbox.ymin)
        top = np.minimum(np.maximum(xy[:, 1], baseline), self.ax.bbox.ymax)
        # Distance to the nearest point on each vertical segment, including its ends.
        dx = event.x - xy[:, 0]
        dy = event.y - np.clip(event.y, bottom, top)
        d2 = dx ** 2 + dy ** 2
        d2[bottom > top] = np.inf
        order = np.argsort(d2, kind="stable")
        radius = 4 * self.figure.dpi / 72
        return indices[order[d2[order] <= radius ** 2]]

    @staticmethod
    def _lorentzian(x, center, intensity, width):
        return intensity / (1 + np.square((x - center) / width))

    def _curve_contributions(self, x):
        modes = self._ir_bands
        return self._lorentzian(x, self._freq[modes], self._ir[modes], self.hwhm.value())

    def _on_curve(self, event):
        if self._curve is None or event.xdata is None or not self._curve.contains(event)[0]:
            return False
        # Subpixel tails coincident with the baseline are not actionable plot features.
        grid, values = self._curve.get_data()
        height = np.interp(event.xdata, grid, values)
        zero, curve = self.ax.transData.transform([(event.xdata, 0), (event.xdata, height)])
        return abs(curve[1] - zero[1]) >= self.canvas.device_pixel_ratio

    def _end_pan(self):
        if self._pan_origin is not None:
            self.ax.end_pan()
            self._pan_origin = None
        if self._panning:
            self.canvas.unsetCursor()
            self._panning = False

    @staticmethod
    def _control_pressed(event):
        if event.guiEvent is not None:
            return bool(event.guiEvent.modifiers() & Qt.ControlModifier)
        return bool({"control", "ctrl"}.intersection((event.key or "").split("+")))

    def _box_bounds(self, event):
        x, y = np.clip((event.x, event.y), self.ax.bbox.min, self.ax.bbox.max)
        left, right = sorted((self._box_origin[0], x))
        bottom, top = sorted((self._box_origin[1], y))
        return left, bottom, right, top

    def _move_box(self, event):
        if self._box_origin is not None:
            left, bottom, right, top = self._box_bounds(event)
            self.canvas.drawRectangle((left, self.figure.bbox.height - top, right - left, top - bottom))

    def _release_box(self, event):
        if self._box_origin is None or event.button != MouseButton.RIGHT:
            return
        left, bottom, right, top = self._box_bounds(event)
        self._end_box()
        minimum = QtWidgets.QApplication.startDragDistance() * self.canvas.device_pixel_ratio
        if min(right - left, top - bottom) < minimum:
            return
        (x_left, y_bottom), (x_right, y_top) = self.ax.transData.inverted().transform(
            ((left, bottom), (right, top))
        )
        self.ax.set_xlim(x_left, x_right)
        self.ax.set_ylim(y_bottom, y_top)
        self._refresh_labels()

    def _end_box(self):
        if self._box_origin is not None:
            self._box_origin = None
            self.canvas.drawRectangle(None)
            self.canvas.unsetCursor()

    def _nearest(self, indices, event, radius=None):
        xy = self.ax.transData.transform(np.column_stack((self._freq[indices], self._ir[indices])))
        d2 = ((xy - (event.x, event.y)) ** 2).sum(axis=1)
        order = np.argsort(d2, kind="stable")
        if radius is not None:
            order = order[d2[order] <= (radius * self.figure.dpi / 72) ** 2]
        return indices[order]

    def _context_click(self, event):
        if event.button != MouseButton.RIGHT or self.ax is None:
            return
        if self._control_pressed(event):
            if event.inaxes is self.ax and self._fitted.size and self._pan_origin is None:
                self.canvas.setFocus()
                self._box_origin = np.clip((event.x, event.y), self.ax.bbox.min, self.ax.bbox.max)
                self.canvas.setCursor(Qt.CrossCursor)
            return
        self.nearby_modes.clear()
        indices = self._nearest(self._visible_indices(include_y=True), event, radius=8).tolist()
        if event.inaxes is self.ax:
            choices = [*indices, *self._nearby_sticks(event)]
            if self._on_curve(event):
                weights = self._curve_contributions(event.xdata)
                order = np.argsort(-weights, kind="stable")
                nearby = order[weights[order] >= .10 * weights[order[0]]][:8]
                choices.extend(self._ir_bands[nearby])
            indices = tuple(dict.fromkeys(choices))
        for index in indices:
            self.nearby_modes.addAction(f"Mode {index + 1} · {self._freq[index]:.2f} cm⁻¹",
                                        lambda checked=False, k=int(index): self.modePicked.emit(k))
        self.nearby_modes.setEnabled(bool(indices))
        self.context_menu.popup(QtGui.QCursor.pos())

    def set_peak_labels(self, enabled):
        self.peak_labels.setChecked(bool(enabled))

    def _update_label_cutoff(self, value):
        self.label_cutoff_value.setText(f"{value}%")
        if self.peak_labels.isChecked():
            self._refresh_labels()

    def _label(self, index):
        if index not in self._label_text:
            result = self.result
            values = result.ted[index, :result.basis.n_internal]
            top = np.argsort(-np.abs(values), kind="stable")[:2]
            terms = [f"{result.basis.labels[i]} {values[i]:+.0f}% TED" for pos, i in enumerate(top)
                     if np.isfinite(values[i]) and (pos == 0 or abs(values[i]) >= result.options.ted_threshold)]
            self._label_text[index] = "\n".join([f"Mode {index + 1}", *terms])
        return self._label_text[index]

    def _add_labels(self, ax, indices, theme):
        strong_only = self.strong_labels.isChecked()
        if strong_only:
            indices = indices[self._dominant_ted[indices] >= self.label_cutoff.value()]
        order = np.lexsort((-self._dominant_ted[indices], -self._ir[indices]))
        annotations = []
        occupied = []
        pixels_per_point = ax.figure.dpi / 72
        for index in indices[order]:
            x, y = self._freq[index], self._ir[index]
            px, py = ax.transData.transform((x, y))
            text = self._label(index)
            lines = text.splitlines()
            width = min(max(len(line) for line in lines) * 4.6 * pixels_per_point, ax.bbox.width)
            height = (9 * len(lines) + 3) * pixels_per_point
            center = np.clip(px, ax.bbox.xmin + width / 2, ax.bbox.xmax - width / 2)
            left, right = center - width / 2, center + width / 2
            bottom = py + 6 * pixels_per_point
            for lower, upper in sorted((lo, hi) for a, b, lo, hi in occupied if left < b and right > a):
                if bottom < upper and bottom + height > lower:
                    bottom = upper
            # Keep a crowded overview readable and the surviving labels close to their sticks.
            if strong_only and (bottom + height > ax.bbox.ymax or bottom - py > 42 * pixels_per_point):
                continue
            occupied.append((left, right, bottom, bottom + height))
            offset = ((center - px) / pixels_per_point, (bottom - py) / pixels_per_point)
            annotation = ax.annotate(text, (x, y), xytext=offset, textcoords="offset points", ha="center", va="bottom",
                                     fontsize=7, color=theme["text"], parse_math=False, annotation_clip=True,
                                     arrowprops={"arrowstyle": "-", "color": theme["stick"], "lw": .55, "alpha": .7})
            annotation.set_in_layout(False)
            annotations.append(annotation)
        return annotations

    def _refresh_labels(self, *_):
        for item in self._annotations:
            item.remove()
        self._annotations = []
        if self.ax is not None:
            if self._curve is not None:
                self._curve.set_data(*self._envelope_data(self.ax.get_xlim()))
            self._refresh_selection()
            if self.peak_labels.isChecked():
                self._annotations = self._add_labels(self.ax, self._visible_indices(include_y=True), self._theme)
        self.canvas.draw_idle()

    def export_region(self, path, labels=False):
        """Save the displayed X/Y limits, optionally with signed internal TED annotations."""
        if self.ax is None or not self._fitted.size:
            raise ValueError("Run an analysis before exporting a spectrum.")
        path = Path(path)
        suffix = path.suffix.lower()
        if suffix not in EXPORT_TYPES.values():
            raise ValueError("Choose a PNG, PDF or SVG filename.")
        if path.exists():
            raise FileExistsError(path)
        figure = Figure(figsize=(9, 5.3), dpi=180, layout="constrained")
        canvas = FigureCanvasAgg(figure)
        ax, _, _ = self._chart(figure, LIGHT, self._visible_indices(), self.ax.get_xlim(), self.ax.get_ylim())
        canvas.draw()
        annotations = self._add_labels(ax, self._visible_indices(include_y=True), LIGHT) if labels else []
        with BytesIO() as rendered:
            with matplotlib.rc_context({"svg.fonttype": "none"}):
                figure.savefig(rendered, format=suffix[1:], bbox_inches="tight", bbox_extra_artists=annotations)
            with path.open("xb") as output:
                output.write(rendered.getbuffer())

    def _save_dialog(self, labels):
        name = "spectrum_labeled.png" if labels else "spectrum.png"
        suggested = str(self.output_dir / name) if self.output_dir else name
        path, selected = QtWidgets.QFileDialog.getSaveFileName(
            self, "Export displayed spectrum", suggested, ";;".join(EXPORT_TYPES),
            options=QtWidgets.QFileDialog.DontConfirmOverwrite)
        if not path:
            return
        path = Path(path)
        if not path.suffix:
            path = path.with_suffix(EXPORT_TYPES.get(selected, ".png"))
        try:
            self.export_region(path, labels)
        except FileExistsError:
            QtWidgets.QMessageBox.warning(self, "Spectrum export", "This file already exists. Choose a new filename.")
        except (OSError, ValueError) as error:
            QtWidgets.QMessageBox.warning(self, "Spectrum export", str(error))
