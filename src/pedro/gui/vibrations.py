"""Interactive orthographic view of PEDRO's Cartesian harmonic displacements."""

from __future__ import annotations

import math

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt
from scipy.spatial.transform import Rotation

from .vibration_data import VibrationData


LAYER_STYLE = {
    "H": ("High (H)", "#64c7bd"),
    "M": ("Medium (M)", "#dda668"),
    "L": ("Low (L)", "#829aaa"),
    "?": ("Unassigned", "#ad9cce"),
    "": ("Layer unavailable", "#8ca0b0"),
}
ELEMENT_COLORS = {
    "H": "#dae5eb", "C": "#8d9ca9", "N": "#779ff5", "O": "#f26f7c",
    "P": "#e8a266", "S": "#e2cb70", "F": "#78be85", "Cl": "#78be85",
    "Br": "#c88570", "I": "#b38cd1", "Fe": "#d38972", "Mg": "#91c49a",
}
MODE_KEYS = {Qt.Key_Left: -1, Qt.Key_Up: -1, Qt.Key_Right: 1, Qt.Key_Down: 1}
BOND_GLOW_MS = 950
BOND_PULSE_MS = 1600


class _MoleculeViewport(QtWidgets.QWidget):
    mode_step_requested = QtCore.Signal(int)
    toggle_play_requested = QtCore.Signal()

    _ZOOM_LIMITS = (0.15, 12.0)

    def __init__(self, parent):
        super().__init__(parent)
        self.setMinimumHeight(200)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setAccessibleName("Molecule and environment")
        self.setAccessibleDescription("Drag to rotate, right-drag to pan, and wheel to zoom. "
                                      "Ctrl+right-drag zooms to a box. Escape cancels the box. "
                                      "Arrow keys select a mode. Space plays or pauses.")
        self._data = None
        self._screen = None
        self.displacement = None
        self.phase = 0.0
        self.amplitude = 0.4
        self._rotation = np.eye(3)
        self._pan = np.zeros(2)
        self._last_pointer = None
        self._drag_button = Qt.NoButton
        self._box_origin = None
        self._box_rect = QtCore.QRectF()
        self.highlighted_bonds = np.empty((0, 2), dtype=int)
        self.glow_strength = 0.0

    def set_data(self, data):
        self._data = data
        self._screen = None
        self.displacement = None
        self.phase = 0.0
        self.highlighted_bonds = np.empty((0, 2), dtype=int)
        self.glow_strength = 0.0
        self._groups = np.asarray(data.layers or ("",) * len(data.elements))
        self._layer_visible = dict.fromkeys(LAYER_STYLE, True)
        self._sphere = (self._groups == "H" if data.layers is not None else
                        np.full(len(data.elements), len(data.elements) <= 160))
        self._hydrogen = np.asarray(data.elements) == "H"
        self._atom_colors = [QtGui.QColor(ELEMENT_COLORS.get(element, "#bc9d8f"))
                             for element in data.elements]
        self._layer_colors = {key: QtGui.QColor(style[1]) for key, style in LAYER_STYLE.items()}
        # Fit the two largest equilibrium extents into the starting orthographic view.
        shift = data.xyz_angstrom - data.xyz_angstrom.mean(axis=0)
        _, axes = np.linalg.eigh(shift.T @ shift)
        self._rotation = axes[:, ::-1].copy()
        if np.linalg.det(self._rotation) < 0:
            self._rotation[:, 2] *= -1
        self._update_visibility()
        self.fit()

    def set_layer_visible(self, layer, visible):
        self._layer_visible[layer] = visible
        self._update_visibility()
        self.update()

    def _update_visibility(self):
        self._atom_visible = np.asarray([self._layer_visible[layer] for layer in self._groups], dtype=bool)
        self._visible_atoms = np.flatnonzero(self._atom_visible)
        bonds = self._data.bonds[self._atom_visible[self._data.bonds].all(axis=1)]
        ball_stick = self._sphere[bonds].all(axis=1)
        self._sticks = bonds[ball_stick]
        wire = bonds[~ball_stick]
        # Split at bond midpoints so a bond that joins layers carries both colors.
        wire = np.concatenate((wire, wire[:, ::-1]), axis=0)
        self._wire = {layer: wire[self._groups[wire[:, 0]] == layer] for layer in LAYER_STYLE}

    def fit(self):
        if self._box_origin is not None:
            self._clear_box()
        self._zoom = 1.0
        self._pan.fill(0.0)
        if self._data is not None and self._visible_atoms.size:
            view = self._data.xyz_angstrom[self._visible_atoms] @ self._rotation
            low, high = view.min(axis=0), view.max(axis=0)
            self._center = ((low + high) / 2.0) @ self._rotation.T
            self._span = np.maximum(high[:2] - low[:2] + 1.1, 1.6)
        self.update()

    def _positions(self):
        positions = self._data.xyz_angstrom
        if self.displacement is not None:
            positions = positions + self.phase * self.amplitude * self.displacement
        return positions

    def _view_extent(self):
        return np.maximum((self.width() - 24, self.height() - 24), 1)

    def paintEvent(self, event):
        painter = QtGui.QPainter(self)
        painter.fillRect(self.rect(), QtGui.QColor("#182127"))
        if self._data is None or not self._visible_atoms.size:
            text = ("Run an analysis to view harmonic vibrations." if self._data is None
                    else "Show a layer to see its atoms.")
            self._screen = None
            painter.setPen(QtGui.QColor("#d1dee4"))
            painter.drawText(self.rect(), Qt.AlignCenter, text)
            return

        painter.setRenderHint(QtGui.QPainter.Antialiasing)
        scale = self._zoom * float(np.min(self._view_extent() / self._span))
        camera = (self._positions() - self._center) @ self._rotation
        self._screen = camera[:, :2] * (scale, -scale)
        self._screen += np.asarray((self.width(), self.height())) / 2.0 + self._pan
        points = [QtCore.QPointF(x, y) for x, y in self._screen]
        self._draw_wire(painter, points)
        self._draw_ball_and_stick(painter, points, camera[:, 2], scale)
        self._draw_bond_glow(painter, points)
        if not self._box_rect.isEmpty():
            painter.setBrush(QtGui.QColor(113, 211, 245, 42))
            painter.setPen(QtGui.QPen(QtGui.QColor("#9ce7ff"), 1.5, Qt.DashLine))
            painter.drawRect(self._box_rect)

    def set_glow_strength(self, strength):
        self.glow_strength = strength
        self.update()

    def _draw_bond_glow(self, painter, points):
        if not self.glow_strength or not self.highlighted_bonds.size:
            return
        visible = self._atom_visible[self.highlighted_bonds].all(axis=1)
        lines = []
        for start, end in self.highlighted_bonds[visible]:
            bond = QtCore.QLineF(points[start], points[end])
            # Keep the bright center of the overlay away from the atom centers.
            lines.append(QtCore.QLineF(bond.pointAt(0.13), bond.pointAt(0.87)))
        if not lines:
            return
        for width, shade, opacity in ((15.0, "#ffa826", 0.18), (8.0, "#ffb735", 0.55),
                                      (3.5, "#ffecad", 1.0)):
            color = QtGui.QColor(shade)
            color.setAlphaF(opacity * self.glow_strength)
            pen = QtGui.QPen(color, width)
            pen.setCapStyle(Qt.RoundCap)
            painter.setPen(pen)
            painter.drawLines(lines)

    def _draw_wire(self, painter, points):
        for layer, bonds in self._wire.items():
            color = self._layer_colors[layer]
            pen = QtGui.QPen(color, 1.65 if layer == "H" else 1.05)
            painter.setPen(pen)
            if bonds.size:
                lines = [QtCore.QLineF(points[i], (points[i] + points[j]) * 0.5)
                         for i, j in bonds.tolist()]
                painter.drawLines(lines)
            indices = self._visible_atoms[(self._groups[self._visible_atoms] == layer)
                                          & ~self._sphere[self._visible_atoms]]
            # One point per wireframe atom keeps isolated ions and disconnected groups visible.
            pen.setWidthF(2.7)
            pen.setCapStyle(Qt.RoundCap)
            painter.setPen(pen)
            if indices.size:
                painter.drawPoints(QtGui.QPolygonF([points[i] for i in indices.tolist()]))

    def _draw_ball_and_stick(self, painter, points, depth, scale):
        atoms = self._visible_atoms[self._sphere[self._visible_atoms]]
        # Sort each bond half and each atom by viewing depth. A near atom masks the bond behind it.
        primitives = [(depth[i], i, -1) for i in atoms.tolist()]
        for i, j in self._sticks.tolist():
            primitives.extend(((0.75 * depth[i] + 0.25 * depth[j], i, j),
                               (0.75 * depth[j] + 0.25 * depth[i], j, i)))
        radii = np.clip(np.where(self._hydrogen, 0.13, 0.21) * scale, 2.7, 25.0)
        for _, i, j in sorted(primitives):
            point, color = points[i], self._atom_colors[i]
            if j >= 0:
                pen = QtGui.QPen(color.darker(135), float(np.clip(scale * 0.095, 2.0, 9.0)))
                pen.setCapStyle(Qt.RoundCap)
                painter.setPen(pen)
                painter.drawLine(point, (point + points[j]) * 0.5)
                continue
            r = radii[i]
            shine = QtGui.QRadialGradient(point, r * 1.25, point - QtCore.QPointF(r * 0.33, r * 0.43))
            shine.setColorAt(0.0, color.lighter(142))
            shine.setColorAt(0.9, color.darker(158))
            painter.setBrush(shine)
            painter.setPen(QtGui.QPen(self._layer_colors["H"].darker(125), 0.65)
                           if self._groups[i] == "H" else QtGui.QPen(Qt.NoPen))
            painter.drawEllipse(point, r, r)

    def mousePressEvent(self, event):
        if self._data is None or event.button() not in (Qt.LeftButton, Qt.RightButton):
            super().mousePressEvent(event)
            return
        if self._box_origin is not None or self._last_pointer is not None:
            return
        self.setFocus()
        if event.button() == Qt.RightButton and event.modifiers() & Qt.ControlModifier:
            if self._visible_atoms.size:
                self._box_origin = event.position()
                self.setCursor(Qt.CrossCursor)
        else:
            self._drag_button = event.button()
            self._last_pointer = event.position()
            self.setCursor(Qt.ClosedHandCursor)
        event.accept()

    def mouseMoveEvent(self, event):
        if self._box_origin is not None:
            self._box_rect = self._box_bounds(event.position())
            self.update()
            return
        if self._last_pointer is None:
            return
        delta = event.position() - self._last_pointer
        self._last_pointer = event.position()
        if self._drag_button == Qt.LeftButton:
            orbit = Rotation.from_euler("xy", (delta.y(), delta.x()), degrees=True).as_matrix()
            self._rotation = self._rotation @ orbit
        else:
            self._pan += (delta.x(), delta.y())
        self.update()

    def mouseReleaseEvent(self, event):
        if self._box_origin is not None and event.button() == Qt.RightButton:
            box = self._box_bounds(event.position())
            self._clear_box()
            self._zoom_to_box(box)
            event.accept()
            return
        if event.button() == self._drag_button:
            self._clear_drag()
        super().mouseReleaseEvent(event)

    def mouseDoubleClickEvent(self, event):
        if event.button() == Qt.RightButton and event.modifiers() & Qt.ControlModifier:
            self.mousePressEvent(event)
        else:
            self.fit()

    def _box_bounds(self, end):
        bounds = QtCore.QRectF(self.rect())
        return QtCore.QRectF(self._box_origin, end).normalized().intersected(bounds)

    def _clear_box(self):
        self._box_origin = None
        self._box_rect = QtCore.QRectF()
        self.unsetCursor()
        self.update()

    def _clear_drag(self):
        self._last_pointer = None
        self._drag_button = Qt.NoButton
        self.unsetCursor()

    def _zoom_to_box(self, box):
        minimum = QtWidgets.QApplication.startDragDistance()
        if min(box.width(), box.height()) < minimum:
            return
        factor = max(1.0, float(np.min(self._view_extent() / (box.width(), box.height()))))
        previous_zoom = self._zoom
        self._zoom = min(previous_zoom * factor, self._ZOOM_LIMITS[1])
        # Move the selected center to the viewport center and scale both axes together.
        offset = np.array((self.width() / 2 - box.center().x(), self.height() / 2 - box.center().y()))
        self._pan = (self._pan + offset) * self._zoom / previous_zoom
        self.update()

    def wheelEvent(self, event):
        if self._data is None:
            super().wheelEvent(event)
            return
        if self._box_origin is not None:
            event.accept()
            return
        delta = event.angleDelta().y() or event.pixelDelta().y()
        before = self._zoom
        self._zoom = float(np.clip(self._zoom * 1.18 ** (delta / 120), *self._ZOOM_LIMITS))
        offset = np.array((event.position().x() - self.width() / 2,
                           event.position().y() - self.height() / 2))
        self._pan = offset + (self._pan - offset) * self._zoom / before
        self.update()
        event.accept()

    def keyPressEvent(self, event):
        if self._box_origin is not None and event.key() == Qt.Key_Escape:
            self._clear_box()
        elif event.modifiers() == Qt.NoModifier and event.key() in MODE_KEYS:
            self.mode_step_requested.emit(MODE_KEYS[event.key()])
        elif event.modifiers() == Qt.NoModifier and event.key() == Qt.Key_Space:
            self.toggle_play_requested.emit()
        else:
            super().keyPressEvent(event)
            return
        event.accept()

    def event(self, event):
        if event.type() in (QtCore.QEvent.Hide, QtCore.QEvent.FocusOut, QtCore.QEvent.UngrabMouse):
            if self._box_origin is not None:
                self._clear_box()
            elif self._last_pointer is not None:
                self._clear_drag()
        if (event.type() == QtCore.QEvent.ToolTip and self._box_origin is None
                and self._screen is not None and self._visible_atoms.size):
            pos = (event.pos().x(), event.pos().y())
            distances = np.linalg.norm(self._screen[self._visible_atoms] - pos, axis=1)
            k = int(np.argmin(distances))
            if distances[k] <= 9:
                i = self._visible_atoms[k]
                parts = [f"Atom {i + 1} · {self._data.elements[i]}", LAYER_STYLE[self._groups[i]][0]]
                if not self._data.mobile_mask[i]:
                    parts.append("Fixed in partial Hessian")
                if self._data.input_frozen_mask[i]:
                    parts.append("Marked frozen in input")
                QtWidgets.QToolTip.showText(event.globalPos(), "\n".join(parts), self)
            else:
                QtWidgets.QToolTip.hideText()
            return True
        return super().event(event)


class VibrationView(QtWidgets.QWidget):
    """Browse the complete structure in calculation atom order and its harmonic modes."""

    modePicked = QtCore.Signal(int)
    full_view_changed = QtCore.Signal(bool)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.data = None
        self.mode_index = None
        self.viewport = _MoleculeViewport(self)
        self.viewport.mode_step_requested.connect(self._step)
        self.viewport.toggle_play_requested.connect(self._toggle_play)
        self.setFocusProxy(self.viewport)

        self.play_button = QtWidgets.QToolButton(text="Play", checkable=True, checked=True)
        self.play_button.setToolTip("Space plays or pauses the animation in the viewport.")
        self.play_button.toggled.connect(self._update_playback)
        self.previous_button = QtWidgets.QToolButton(arrowType=Qt.LeftArrow)
        self.previous_button.setAccessibleName("Previous mode")
        self.previous_button.setToolTip("Previous mode (Left or Up in the viewport)")
        self.previous_button.clicked.connect(lambda: self._step(-1))
        self.next_button = QtWidgets.QToolButton(arrowType=Qt.RightArrow)
        self.next_button.setAccessibleName("Next mode")
        self.next_button.setToolTip("Next mode (Right or Down in the viewport)")
        self.next_button.clicked.connect(lambda: self._step(1))
        self.mode_number = QtWidgets.QSpinBox(minimum=1, maximum=1, keyboardTracking=False)
        self.mode_number.setAccessibleName("PEDRO mode number")
        self.mode_number.valueChanged.connect(lambda value: self._pick(value - 1))
        self.mode_count = QtWidgets.QLabel()
        self.amplitude = QtWidgets.QDoubleSpinBox(minimum=0.05, maximum=1.0, singleStep=0.05,
                                                  decimals=2, value=0.4, suffix=" Å")
        self.amplitude.setAccessibleName("Maximum displayed atomic displacement in angstroms")
        self.amplitude.setToolTip("Largest displacement from equilibrium at the cycle's turning point. "
                                  "A single multiplier preserves relative motion across all atoms. "
                                  "The amplitude and playback speed are chosen for display.")
        self.amplitude.valueChanged.connect(self._set_amplitude)
        self.glow_style = QtWidgets.QComboBox()
        self.glow_style.addItem("Brief", "brief")
        self.glow_style.addItem("Pulsing", "pulsing")
        self.glow_style.addItem("Static", "static")
        self.glow_style.setAccessibleName("Bond glow")
        self.glow_style.setToolTip("Brief flash on mode changes, continuous pulsing, or a steady highlight.")
        self.glow_style.setEnabled(False)
        self.fit_button = QtWidgets.QToolButton(text="Fit molecule")
        self.fit_button.clicked.connect(self.viewport.fit)
        self.full_view = QtWidgets.QToolButton(text="Expand view", checkable=True)
        self.full_view.setToolTip("Hide the analysis sidebar to give the molecule more space.")
        self.full_view.toggled.connect(self._toggle_full_view)

        bar = QtWidgets.QHBoxLayout()
        for widget in (self.play_button, QtWidgets.QLabel("Mode"), self.previous_button, self.mode_number,
                       self.next_button, self.mode_count):
            bar.addWidget(widget)
        bar.addSpacing(10)
        bar.addWidget(QtWidgets.QLabel("Amplitude"))
        bar.addWidget(self.amplitude)
        bar.addStretch()
        bar.addWidget(self.fit_button)
        bar.addWidget(self.full_view)

        self.mode_status = QtWidgets.QLabel()
        self.mode_status.setWordWrap(True)
        self.mode_status.setAccessibleName("Selected vibration details")
        glow_label = QtWidgets.QLabel("&Bond glow")
        glow_label.setBuddy(self.glow_style)
        mode_info = QtWidgets.QHBoxLayout()
        mode_info.addWidget(self.mode_status, 1)
        mode_info.addWidget(glow_label)
        mode_info.addWidget(self.glow_style)
        self.model_status = QtWidgets.QLabel()
        self.model_status.setWordWrap(True)
        self.legend = QtWidgets.QHBoxLayout()
        self.mouse_help = QtWidgets.QLabel("↑/↓ change mode · Drag to rotate · Right-drag to pan · Wheel to zoom"
                                            " · Ctrl+right-drag to box zoom")
        self.mouse_help.setWordWrap(True)
        self.mouse_help.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        footer = QtWidgets.QHBoxLayout()
        footer.addWidget(self.model_status)
        footer.addWidget(self.mouse_help, 1)
        layout = QtWidgets.QVBoxLayout(self)
        layout.addLayout(bar)
        layout.addLayout(mode_info)
        layout.addWidget(self.viewport, 1)
        layout.addLayout(self.legend)
        layout.addLayout(footer)

        self._phase = 0.0
        self._clock = QtCore.QElapsedTimer()
        self._timer = QtCore.QTimer(self, interval=33, timerType=Qt.PreciseTimer)
        self._timer.timeout.connect(self._tick)
        self._bond_glow = QtCore.QVariantAnimation(self, startValue=0.0, endValue=1.0)
        self._bond_glow.valueChanged.connect(self._set_glow_phase)
        self._pending_glow = False
        self.glow_style.currentIndexChanged.connect(self._glow_style_changed)
        for widget in (self.previous_button, self.next_button, self.mode_number, self.fit_button):
            widget.setEnabled(False)
        self._update_playback()

    def set_result(self, result):
        self.data = VibrationData.from_result(result)
        self.mode_index = None
        self._pending_glow = False
        self._bond_glow.stop()
        self.viewport.set_data(self.data)
        self.fit_button.setEnabled(True)
        count = len(self.data.freqs)
        with QtCore.QSignalBlocker(self.mode_number):
            self.mode_number.setMaximum(max(1, count))
            self.mode_number.setValue(1)
        self.mode_number.setEnabled(count > 0)
        self.glow_style.setEnabled(count > 0)
        self.mode_count.setText(f"of {count}")
        fixed = int((~self.data.mobile_mask).sum())
        self.model_status.setText(f"{len(self.data.elements)} atoms" +
                                  (f" · {fixed} fixed in partial Hessian" if fixed else ""))
        self.model_status.setToolTip(f"{self.data.layer_source}\n{self.data.bond_source}")
        self._set_legend()
        if count:
            self.set_mode(0)
        else:
            self.previous_button.setEnabled(False)
            self.next_button.setEnabled(False)
            self.mode_status.setText("No harmonic modes available.")
            self._update_playback()

    def _set_legend(self):
        while self.legend.count():
            item = self.legend.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.hide()
                widget.deleteLater()
        if self.data.layers is None:
            self.legend.addWidget(QtWidgets.QLabel("ONIOM layer labels unavailable"))
        else:
            layers = self.data.layers
            self.legend.addWidget(QtWidgets.QLabel("ONIOM layers"))
            for layer, (name, color) in LAYER_STYLE.items():
                if layer not in layers:
                    continue
                swatch = QtWidgets.QFrame()
                swatch.setFixedSize(8, 8)
                swatch.setStyleSheet(f"background: {color}; border-radius: 2px")
                self.legend.addWidget(swatch)
                box = QtWidgets.QCheckBox(f"{name} · {layers.count(layer)}", checked=True)
                box.setToolTip(self.data.layer_source)
                box.toggled.connect(lambda visible, key=layer: self.viewport.set_layer_visible(key, visible))
                self.legend.addWidget(box)
                self.legend.addSpacing(6)
        self.legend.addStretch()

    def set_mode(self, index):
        if self.data is None or not 0 <= index < len(self.data.freqs) or index == self.mode_index:
            return
        self._pending_glow = self.mode_index is not None or self.glow_style.currentData() != "brief"
        self.mode_index = index
        with QtCore.QSignalBlocker(self.mode_number):
            self.mode_number.setValue(index + 1)
        self.previous_button.setEnabled(index > 0)
        self.next_button.setEnabled(index < len(self.data.freqs) - 1)
        vector = self.data.displacement(index)
        max_norm = float(np.linalg.norm(vector, axis=1).max(initial=0.0))
        can_animate = math.isfinite(max_norm) and max_norm > 0.0
        self.viewport.displacement = vector / max_norm if can_animate else None
        self.viewport.phase = self._phase = 0.0

        freq, scaled = self.data.freqs[index], self.data.scaled[index]
        details = [f"{freq:.2f} cm⁻¹".replace("-", "−")]
        if freq < 0:
            details.append("Imaginary")
        if scaled != freq:
            details.append(f"{scaled:.2f} cm⁻¹ scaled".replace("-", "−"))
        ir = self.data.ir_km_mol
        details.append(f"IR {ir[index]:.2f} km/mol" if ir is not None and math.isfinite(ir[index])
                       else "IR intensity unavailable")
        if not can_animate:
            details.append("No displacement vector")
        self.mode_status.setText(" · ".join(details))
        motion_tip = ("Animation illustrates the imaginary mode's displacement direction."
                      if freq < 0 else "Harmonic vibration from PEDRO's analyzed Hessian.")
        self.mode_status.setToolTip(f"{motion_tip}\nThe glow marks bonds involved in the strongest local deformation.")
        self._update_playback()
        if self._pending_glow and self.isVisible():
            self._show_bond_glow()
        self.viewport.update()

    def _show_bond_glow(self):
        self._pending_glow = False
        self._bond_glow.stop()
        bonds = self.data.bond_highlights(self.mode_index)
        self.viewport.highlighted_bonds = bonds
        style = self.glow_style.currentData()
        if bonds.size and style != "static":
            pulsing = style == "pulsing"
            self._bond_glow.setDuration(BOND_PULSE_MS if pulsing else BOND_GLOW_MS)
            self._bond_glow.setLoopCount(-1 if pulsing else 1)
            self._bond_glow.start()
        self.viewport.set_glow_strength(1.0 if bonds.size else 0.0)

    def _set_glow_phase(self, phase):
        if self.glow_style.currentData() == "pulsing":
            strength = 0.65 + 0.35 * math.cos(math.tau * phase)
        else:
            strength = min(1.0, (1.0 - phase) / 0.8)
        self.viewport.set_glow_strength(strength)

    def _glow_style_changed(self):
        if self.mode_index is not None:
            self._pending_glow = True
            if self.isVisible():
                self._show_bond_glow()

    def _step(self, direction):
        if self.mode_index is not None:
            self._pick(self.mode_index + direction)

    def _pick(self, index):
        before = self.mode_index
        self.set_mode(index)
        if self.mode_index != before:
            self.modePicked.emit(index)

    def _set_amplitude(self, value):
        self.viewport.amplitude = value
        self.viewport.update()

    def _toggle_play(self):
        if self.play_button.isEnabled():
            self.play_button.toggle()

    def _toggle_full_view(self, enabled):
        self.full_view.setText("Restore sidebar" if enabled else "Expand view")
        self.full_view_changed.emit(enabled)

    def _update_playback(self):
        can_animate = self.viewport.displacement is not None
        playing = can_animate and self.play_button.isChecked()
        self.play_button.setEnabled(can_animate)
        self.amplitude.setEnabled(can_animate)
        self.play_button.setText("Pause" if playing else "Play")
        if playing and self.isVisible():
            self._clock.start()
            self._timer.start()
        else:
            self._timer.stop()

    def _tick(self):
        self._phase = (self._phase + math.tau * self._clock.restart() / 1250.0) % math.tau
        self.viewport.phase = math.sin(self._phase)
        self.viewport.update()

    def showEvent(self, event):
        super().showEvent(event)
        self.viewport.setFocus()
        self._update_playback()
        if self.mode_index is not None and (self._pending_glow or self.glow_style.currentData() != "brief"):
            self._show_bond_glow()

    def hideEvent(self, event):
        self._timer.stop()
        self._bond_glow.stop()
        self.viewport.set_glow_strength(0.0)
        super().hideEvent(event)
