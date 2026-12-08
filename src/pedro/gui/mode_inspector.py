"""Mode browsing and signed coordinate contributions for the desktop views."""

from __future__ import annotations

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from ..report import _partition_columns


class ModeModel(QtCore.QAbstractTableModel):
    HEAD = ("#", "cm⁻¹", "scaled", "IR", "S-TED %", "S-amp %", "Description (TED %)")
    FORMATS = ("d", ".2f", ".2f", ".1f", ".0f", ".0f", "s")
    COLUMNS = (0, 1, 2, 3, 4, 5, 6)
    SORT_ROLE = Qt.UserRole + 1

    def __init__(self, parent=None):
        super().__init__(parent)
        self.rows, self.columns = [], ()
        self.freqs = ()

    def set(self, result, rows):
        self.beginResetModel()
        self.rows = list(rows)
        self.freqs = result.modes.freqs
        columns = (range(1, result.modes.n + 1), self.freqs, result.scaled, result.modes.ir_km_mol,
                   result.subsystem_ted, result.subsystem_amplitude, result.descriptions)
        self.columns = tuple(columns[i] for i in self.COLUMNS)
        self.endResetModel()

    def rowCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.HEAD)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if orientation == Qt.Horizontal and 0 <= section < len(self.HEAD):
            if role == Qt.DisplayRole:
                return self.HEAD[section]
            if role == Qt.InitialSortOrderRole:
                return Qt.DescendingOrder
            if role == Qt.ToolTipRole:
                if self.COLUMNS[section] == 2:
                    return "Displayed wavenumber, including the frequency scale"
                if self.COLUMNS[section] == 6:
                    return "Dominant internal-coordinate and partition TED values in percent"

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        k, col = self.rows[index.row()], index.column()
        column = self.columns[col]
        if role in (Qt.DisplayRole, self.SORT_ROLE) and column is not None:
            value = column[k]
            if role == Qt.DisplayRole:
                return format(value, self.FORMATS[col])
            return value.item() if isinstance(value, np.generic) else value
        if role == Qt.ToolTipRole and self.COLUMNS[col] == 6:
            return column[k]
        if role == Qt.ForegroundRole and self.freqs[k] < 0:
            return QtGui.QColor("#a33")
        if role == Qt.TextAlignmentRole and self.COLUMNS[col] != 6:
            return int(Qt.AlignRight | Qt.AlignVCenter)


class _CompactModeModel(ModeModel):
    HEAD = ("Mode", "cm⁻¹", "Description")
    FORMATS = ("d", ".2f", "s")
    COLUMNS = (0, 2, 6)


class _ContributionModel(QtCore.QAbstractTableModel):
    COLUMNS = (
        ("TED %", "ted", "Signed total energy distribution, including coordinate couplings"),
        ("Diag. PED %", "ped_diag", "Morino–Kuchitsu diagonal PED. Off-diagonal coupling terms are omitted."),
        ("VEDA PED %", "veda_ped", "Signed VEDA-compatible PED"),
    )

    def __init__(self, parent=None):
        super().__init__(parent)
        self.coordinates = ()
        self.columns = self.COLUMNS[:1]
        self.result = None
        self.values = ()
        self.rows = ()

    def set_result(self, result):
        self.beginResetModel()
        self.result = result
        self.coordinates = result.basis.labels[:result.basis.n_internal]
        self.columns = tuple(col for col in self.COLUMNS if getattr(result, col[1]) is not None)
        self.values = self.rows = ()
        self.endResetModel()

    def set_mode(self, mode):
        self.beginResetModel()
        self.values = tuple(getattr(self.result, attr)[mode, :len(self.coordinates)]
                            for _, attr, _ in self.columns)
        self.rows = np.argsort(-np.abs(self.values[0]), kind="stable")
        self.endResetModel()

    def rowCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else 1 + len(self.columns)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if orientation == Qt.Horizontal and 0 <= section < self.columnCount():
            if role == Qt.DisplayRole:
                return "Coordinate" if section == 0 else self.columns[section - 1][0]
            if role == Qt.ToolTipRole:
                return ("Internal coordinate. Rows are ordered by absolute TED."
                        if section == 0 else self.columns[section - 1][2])

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        row, col = self.rows[index.row()], index.column()
        if col == 0:
            if role in (Qt.DisplayRole, Qt.ToolTipRole):
                return self.coordinates[row]
        else:
            if role == Qt.TextAlignmentRole:
                return int(Qt.AlignRight | Qt.AlignVCenter)
            value = self.values[col - 1][row]
            if role == Qt.DisplayRole:
                return f"{value:.2f}" if np.isfinite(value) else "—"
            if role == Qt.ToolTipRole:
                description = self.columns[col - 1][2]
                return f"{description}\n{value:.6g}%" if np.isfinite(value) else f"{description}\nUnavailable for this mode"


class ModeInspector(QtWidgets.QWidget):
    """A compact browser and detail pane using zero-based selection signals."""

    modePicked = QtCore.Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.result = None
        self.mode_index = None
        self.partitions = {}
        self.setMinimumWidth(240)
        self.model = _CompactModeModel(self)
        self.sorted_modes = QtCore.QSortFilterProxyModel(self)
        self.sorted_modes.setSourceModel(self.model)
        self.sorted_modes.setSortRole(ModeModel.SORT_ROLE)
        self.sorted_modes.setSortCaseSensitivity(Qt.CaseInsensitive)
        self.table = self._table("Vibrational modes")
        self.table.setModel(self.sorted_modes)
        self.table.setSortingEnabled(True)
        self.table.sortByColumn(1, Qt.DescendingOrder)
        self.table.horizontalHeader().setSectionResizeMode(2, QtWidgets.QHeaderView.Stretch)
        self.table.setColumnWidth(0, 48)
        self.table.setColumnWidth(1, 75)
        self.table.selectionModel().currentRowChanged.connect(self._table_mode_changed)

        self.detail_model = _ContributionModel(self)
        self.contributions = self._table("Mode energy distributions by internal coordinate")
        self.contributions.setModel(self.detail_model)
        self.contributions.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.Stretch)
        self.selected = QtWidgets.QLabel("Select a mode to inspect its contributions.")
        self.selected.setWordWrap(True)
        self.summary = QtWidgets.QLabel()
        self.summary.setWordWrap(True)
        self.summary.hide()

        details = QtWidgets.QWidget()
        detail_layout = QtWidgets.QVBoxLayout(details)
        detail_layout.setContentsMargins(0, 0, 0, 0)
        detail_layout.addWidget(self.selected)
        detail_layout.addWidget(self.summary)
        detail_layout.addWidget(self.contributions, 1)
        split = QtWidgets.QSplitter(Qt.Vertical)
        split.addWidget(self.table)
        split.addWidget(details)
        split.setChildrenCollapsible(False)
        split.setSizes([300, 275])
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(split)

    @staticmethod
    def _table(name):
        table = QtWidgets.QTableView()
        table.setAccessibleName(name)
        table.setAlternatingRowColors(True)
        table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        table.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        table.setWordWrap(False)
        table.verticalHeader().setVisible(False)
        table.verticalHeader().setDefaultSectionSize(max(22, table.fontMetrics().height() + 6))
        return table

    def sizeHint(self):
        return QtCore.QSize(326, 560)

    def set_result(self, result):
        self.result = result
        self.mode_index = None
        self.partitions = _partition_columns(result)
        with QtCore.QSignalBlocker(self.table.selectionModel()):
            self.model.set(result, range(result.modes.n))
        self.detail_model.set_result(result)
        header = self.contributions.horizontalHeader()
        metrics = header.fontMetrics()
        for column in range(1, self.detail_model.columnCount()):
            title = self.detail_model.headerData(column, Qt.Horizontal)
            width = max(metrics.horizontalAdvance(value) for value in (title, "-0000.00"))
            header.setSectionResizeMode(column, QtWidgets.QHeaderView.Fixed)
            self.contributions.setColumnWidth(column, width + 15)
        self.selected.setText("Select a mode to inspect its contributions." if result.modes.n
                              else "No vibrational modes in this result.")
        self.selected.setToolTip("")
        self.summary.setToolTip("")
        self.summary.hide()

    def set_mode(self, index):
        result = self.result
        if result is None or index == self.mode_index or not 0 <= index < result.modes.n:
            return
        self.mode_index = index
        source = self.model.index(index, 0)
        current = self.sorted_modes.mapFromSource(source)
        with QtCore.QSignalBlocker(self.table.selectionModel()):
            self.table.selectRow(current.row())
        self.table.scrollTo(current)
        self.table.viewport().update()
        self.detail_model.set_mode(index)
        self.contributions.scrollToTop()
        frequency = self.model.columns[1][index]
        ir = result.modes.ir_km_mol
        fields = [f"Mode {index + 1}", f"{frequency:.2f} cm⁻¹"]
        if ir is not None and np.isfinite(ir[index]):
            fields.append(f"IR {ir[index]:.3g} km/mol")
        if result.modes.freqs[index] < 0:
            fields.append("Imaginary")
        self.selected.setText(" · ".join(fields))
        self.selected.setToolTip(f"Unscaled wavenumber {result.modes.freqs[index]:.4f} cm⁻¹")
        notes = []
        if self.partitions:
            label = "Projected environment" if result.basis.case == "F" else "Environment"
            parts = [f"Internal TED {result.subsystem_ted[index]:.2f}%"]
            if "subsystem_rigid_body_total" in self.partitions:
                parts.append(f"Subsystem rigid motion {self.partitions['subsystem_rigid_body_total'][index]:.2f}%")
            parts.append(f"{label} {self.partitions['environment_total'][index]:.2f}%")
            notes.extend((" · ".join(parts), "Coordinate rows cover the subsystem."))
            self.summary.setToolTip(
                "The projected environment basis includes relative rigid motion of the subsystem."
                if result.basis.case == "F" else "Environment TED excludes subsystem rigid motion."
            )
        if result.ped_diag is not None:
            diagonal = result.ped_diag[index, :result.basis.n_internal]
            if np.any(np.abs(diagonal) > 100):
                notes.append("Diagonal PED terms can exceed 100% in magnitude.")
        self.summary.setText("\n".join(notes))
        self.summary.setVisible(bool(notes))

    def _table_mode_changed(self, index):
        if index.isValid():
            mode = self.sorted_modes.mapToSource(index).row()
            if mode != self.mode_index:
                self.set_mode(mode)
                self.modePicked.emit(mode)

    def showEvent(self, event):
        super().showEvent(event)
        if self.mode_index is not None:
            self.table.scrollTo(self.table.currentIndex())
