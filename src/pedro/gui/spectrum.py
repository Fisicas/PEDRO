"""Interactive harmonic stick spectrum and explicit current-view export."""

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


LIGHT = {"figure": "#f5f7f8", "axes": "#ffffff", "text": "#243740", "grid": "#dce4e7", "stick": "#117a80"}
DARK = {"figure": "#22282d", "axes": "#191e22", "text": "#e1eaed", "grid": "#39464c", "stick": "#58c7c3"}
EXPORT_TYPES = {"PNG image (*.png)": ".png", "PDF figure (*.pdf)": ".pdf", "SVG figure (*.svg)": ".svg"}


class SpectrumView(QtWidgets.QWidget):
    """Display the computed intensities without smoothing, normalization or broadening."""

    modePicked = QtCore.Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.result = None
        self.output_dir = None
        self.ax = None
        self._peaks = None
        self._pan_origin = None
        self._panning = False
        self._annotations = []
        self._theme = LIGHT

        self.figure = Figure(figsize=(8.5, 5), layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.mpl_connect("scroll_event", self._scroll)
        self.canvas.mpl_connect("button_press_event", self._start_pan)
        self.canvas.mpl_connect("motion_notify_event", self._move_pan)
        self.canvas.mpl_connect("button_release_event", self._release_pan)
        self.canvas.mpl_connect("button_press_event", self._context_click)
        self.canvas.mpl_connect("resize_event", self._refresh_labels)

        self.context_menu = QtWidgets.QMenu(self)
        self.nearby_modes = self.context_menu.addMenu("Open nearby mode")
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
        self.label_cutoff.setFixedWidth(105)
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
        toolbar.addWidget(QtWidgets.QLabel("Drag to pan · Ctrl+wheel to zoom"))
        export = QtWidgets.QToolButton(text="Export…")
        export_menu = QtWidgets.QMenu(export)
        export_menu.addActions([self.export_action, self.export_labeled])
        export.setMenu(export_menu)
        export.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        toolbar.addWidget(export)
        export.setEnabled(False)
        self._export_button = export
        layout = QtWidgets.QVBoxLayout(self)
        layout.addLayout(toolbar)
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
        self._ted = np.asarray(result.subsystem_ted, dtype=float)
        internal_ted = np.abs(result.ted[:, :result.basis.n_internal])
        internal_ted[~np.isfinite(internal_ted)] = 0.0
        self._dominant_ted = internal_ted.max(axis=1, initial=0.0)
        finite_ted = self._ted[self._fitted]
        finite_ted = finite_ted[np.isfinite(finite_ted)]
        self.color_action.setEnabled(bool(finite_ted.size and np.ptp(finite_ted) > 1e-6))
        self._label_text = {}
        self.ax = None
        self._draw_spectrum()
        self.scale_action.setEnabled(bool(self._fitted.size))
        self.fit_action.setEnabled(bool(self._fitted.size))
        self.peak_labels.setEnabled(bool(self._fitted.size))
        self.strong_labels.setEnabled(bool(self._fitted.size))
        self._export_button.setEnabled(bool(self._fitted.size))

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
        return ax, markers

    def _draw_spectrum(self):
        self._end_pan()
        old_limits = (self.ax.get_xlim(), self.ax.get_ylim()) if self.ax is not None else self._full_limits()
        self._theme = DARK if self.palette().window().color().lightness() < 128 else LIGHT
        self._annotations.clear()
        self.ax, self._peaks = self._chart(self.figure, self._theme, self._fitted, *old_limits)
        self._refresh_labels()

    def _full_limits(self):
        x = self._freq[self._fitted]
        if not x.size:
            return (1, -1), (0, 1)
        margin = max(.025 * np.ptp(x), 1.)
        return (x.max() + margin, x.min() - margin), self._intensity_limits(self._fitted)

    def _intensity_limits(self, indices):
        values = self._ir[indices]
        low = min(0, values.min())
        high = max(0, values.max())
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
            if indices.size:
                self.ax.set_ylim(self._intensity_limits(indices))
                self._refresh_labels()

    def _scroll(self, event):
        if event.inaxes is not self.ax or event.xdata is None or not self._fitted.size:
            return
        control = (event.guiEvent is not None and bool(event.guiEvent.modifiers() & Qt.ControlModifier))
        if not control and not {"control", "ctrl"}.intersection((event.key or "").split("+")):
            return
        left, right = self.ax.get_xlim()
        factor = 1.25 ** -event.step
        full_xlim, _ = self._full_limits()
        full_span = full_xlim[0] - full_xlim[1]
        if (left - right) * factor >= full_span:
            self.ax.set_xlim(full_xlim)
        elif (left - right) * factor >= 1e-3:
            anchor = event.xdata
            self.ax.set_xlim(anchor + (left - anchor) * factor, anchor + (right - anchor) * factor)
        self._refresh_labels()

    def _start_pan(self, event):
        if event.button != MouseButton.LEFT or self.ax is None or event.inaxes is not self.ax or not self._fitted.size:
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
            hit, info = self._peaks.contains(origin)
            if hit:
                indices = np.intersect1d(self._fitted[info["ind"]], self._visible_indices(include_y=True))
                if indices.size:
                    self.modePicked.emit(int(self._nearest(indices, origin)[0]))

    def _end_pan(self):
        if self._pan_origin is not None:
            self.ax.end_pan()
            self._pan_origin = None
        if self._panning:
            self.canvas.unsetCursor()
            self._panning = False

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
        self.nearby_modes.clear()
        indices = self._nearest(self._visible_indices(include_y=True), event, radius=8)
        for index in indices:
            self.nearby_modes.addAction(f"Mode {index + 1} · {self._freq[index]:.2f} cm⁻¹",
                                        lambda checked=False, k=int(index): self.modePicked.emit(k))
        self.nearby_modes.setEnabled(bool(indices.size))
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
        if self.ax is not None and self.peak_labels.isChecked():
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
        ax, _ = self._chart(figure, LIGHT, self._visible_indices(), self.ax.get_xlim(), self.ax.get_ylim())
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
