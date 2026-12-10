import csv
import math
from pathlib import Path

from qgis.core import (
    Qgis,
    QgsApplication,
    QgsCoordinateReferenceSystem,
    QgsCoordinateTransform,
    QgsCsException,
    QgsProject,
    QgsSettings,
    QgsWkbTypes,
)
from qgis.gui import QgsCheckableComboBox, QgsCollapsibleGroupBox, QgsMapTool, QgsRubberBand
from qgis.PyQt.QtCore import QSize, Qt, QTimer
from qgis.PyQt.QtGui import QColor
from qgis.PyQt.QtWidgets import (
    QButtonGroup,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .core import (
    AEPS,
    DURATIONS,
    PROFILES,
    aep_text,
    cells_in_extent,
    csv_rows,
    design_storm,
    distance_km,
    event_name,
    step_label,
    valid_steps,
)
from .layers import cell_geometry, cell_layer, grid_layer, set_cells
from .netcdf import find_pxr_file, read_cell
from .plots import draw_hyetograph, draw_idf, draw_message, qt_backend

TITLE = "Design Rainfall (PXR-2)"
WGS84 = QgsCoordinateReferenceSystem("EPSG:4326")
DIR_KEY = "pxr_rainfall/pxr_dir"
LEGACY_DIR_KEY = "bmt_tools/pxr_dir"
EXPORT_KEY = "pxr_rainfall/export_dir"
DEFAULT_AEP_IDX = [label for label, _ in AEPS].index("1")
DEFAULT_DURATION = 4
GRID_CAP = 20000
GRID_DELAY_MS = 300
PICK_PROMPT = "Pick a cell on the map or enter coordinates."

try:
    POLYGON = Qgis.GeometryType.Polygon
except AttributeError:  # QGIS before 3.30
    POLYGON = QgsWkbTypes.PolygonGeometry


def _icon(name):
    return QgsApplication.getThemeIcon("/" + name)


def pxr_folder():
    settings = QgsSettings()
    if settings.contains(DIR_KEY):
        return settings.value(DIR_KEY, "")
    return settings.value(LEGACY_DIR_KEY, "")


def pxr_file():
    return find_pxr_file(pxr_folder())


def edit_settings(parent):
    dlg = QDialog(parent)
    dlg.setWindowTitle("Design Rainfall (PXR) – Settings")

    edit = QLineEdit(pxr_folder())
    edit.setMinimumWidth(480)
    browse = QPushButton(_icon("mActionFileOpen.svg"), " Browse…")
    clear = QPushButton(_icon("mActionUndo.svg"), " Clear")

    def pick():
        folder = QFileDialog.getExistingDirectory(dlg, dlg.windowTitle(), edit.text())
        if folder:
            edit.setText(str(Path(folder)))

    browse.clicked.connect(pick)
    clear.clicked.connect(lambda: edit.setText(""))

    buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
    buttons.accepted.connect(dlg.accept)
    buttons.rejected.connect(dlg.reject)

    row = QHBoxLayout()
    row.addWidget(edit)
    row.addWidget(browse)
    box = QVBoxLayout(dlg)
    box.addWidget(QLabel("Folder containing the PXR-2 v2.x NetCDF file (pxr2-2.*.nc):"))
    box.addLayout(row)
    box.addWidget(clear)
    box.addWidget(buttons)

    if dlg.exec() == QDialog.DialogCode.Accepted:
        QgsSettings().setValue(DIR_KEY, edit.text().strip())


class PickTool(QgsMapTool):
    def __init__(self, canvas, picked):
        super().__init__(canvas)
        self.picked = picked
        self.setCursor(Qt.CursorShape.CrossCursor)

    def canvasReleaseEvent(self, event):
        # Pick on release so restoring QGIS's Pan tool never hands it the mouse-up event.
        if event.button() == Qt.MouseButton.LeftButton:
            self.picked(event.mapPoint())


class StormDock(QDockWidget):
    def __init__(self, iface):
        super().__init__(TITLE, iface.mainWindow())
        self.setObjectName("pxrRainfallDock")
        self.setAllowedAreas(Qt.DockWidgetArea.LeftDockWidgetArea | Qt.DockWidgetArea.RightDockWidgetArea)
        self.setMinimumWidth(340)

        self.iface = iface
        self.canvas = iface.mapCanvas()
        self.file = pxr_file()
        self.cell = None
        self.pick = None
        self.distance = 0.0
        self.grid_id = None
        self.band = None
        self.previous_tool = None
        self.tool = PickTool(self.canvas, self._picked)

        self.grid_timer = QTimer(self)
        self.grid_timer.setSingleShot(True)
        self.grid_timer.setInterval(GRID_DELAY_MS)
        self.grid_timer.timeout.connect(self._fill_grid)
        self.canvas.mapToolSet.connect(self._tool_changed)

        body = QWidget()
        body_layout = QVBoxLayout(body)
        body_layout.setContentsMargins(6, 6, 6, 4)
        body_layout.setSpacing(6)
        body_layout.addWidget(self._build_location_box())
        body_layout.addWidget(self._build_storm_box())
        body_layout.addWidget(self._build_chart_pane(), 1)

        root = QWidget()
        root_layout = QVBoxLayout(root)
        root_layout.setContentsMargins(0, 0, 0, 0)
        root_layout.setSpacing(0)
        root_layout.addWidget(body, 1)
        root_layout.addWidget(self._build_footer())
        self.setWidget(root)

        self.aep_combo.checkedItemsChanged.connect(self._events_changed)
        self.dur_combo.checkedItemsChanged.connect(self._events_changed)
        self.profile.currentIndexChanged.connect(self._profile_changed)
        self.step.currentIndexChanged.connect(self._params_changed)
        self.peak.valueChanged.connect(self.refresh)
        self.multiplier.valueChanged.connect(self.refresh)
        self.preview_combo.currentIndexChanged.connect(self.refresh)

        self._sync_event_controls()
        self.refresh()

    # UI construction

    def _build_location_box(self):
        self.location_box = QgsCollapsibleGroupBox("Location")
        layout = QVBoxLayout(self.location_box)
        layout.setSpacing(6)

        self.pick_button = QPushButton(_icon("mActionCapturePoint.svg"), " Pick on map")
        self.pick_button.setCheckable(True)
        self.pick_button.toggled.connect(lambda on: self._start_pick() if on else self._end_pick())

        self.grid_button = QPushButton(_icon("algorithms/mAlgorithmCreateGrid.svg"), " Grid")
        self.grid_button.setCheckable(True)
        self.grid_button.setToolTip("Show the PXR-2 grid over the map view")
        self.grid_button.toggled.connect(self._toggle_grid)

        clear = QToolButton()
        clear.setIcon(_icon("mActionDeselectActiveLayer.svg"))
        clear.setToolTip("Clear selected cell")
        clear.clicked.connect(self._deselect)

        top = QHBoxLayout()
        top.addWidget(self.pick_button, 1)
        top.addWidget(self.grid_button)
        top.addWidget(clear)
        layout.addLayout(top)

        self.lat = QDoubleSpinBox()
        self.lat.setRange(-90, 90)
        self.lat.setDecimals(4)
        self.lat.setPrefix("Lat ")
        self.lon = QDoubleSpinBox()
        self.lon.setRange(-180, 180)
        self.lon.setDecimals(4)
        self.lon.setPrefix("Lon ")
        find = QPushButton("Go")
        find.setToolTip("Find cell for typed coordinates")
        find.clicked.connect(self._find)
        for box in (self.lat, self.lon):
            box.findChild(QLineEdit).returnPressed.connect(self._find)

        coords = QHBoxLayout()
        coords.addWidget(self.lat, 1)
        coords.addWidget(self.lon, 1)
        coords.addWidget(find)
        layout.addLayout(coords)

        self.cell_label = QLabel(PICK_PROMPT)
        self.cell_label.setWordWrap(True)
        self.cell_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self.cell_label)

        self.grid_note = QLabel(f"Over {GRID_CAP:,} cells in view: zoom in to show the grid.")
        self.grid_note.setEnabled(False)
        self.grid_note.setVisible(False)
        layout.addWidget(self.grid_note)
        return self.location_box

    def _build_storm_box(self):
        self.storm_box = QgsCollapsibleGroupBox("Design Storm")
        form = QFormLayout(self.storm_box)
        form.setSpacing(6)

        self.aep_combo = QgsCheckableComboBox()
        self.aep_combo.setDefaultText("Select AEP…")
        for idx, entry in enumerate(AEPS):
            state = Qt.CheckState.Checked if idx == DEFAULT_AEP_IDX else Qt.CheckState.Unchecked
            self.aep_combo.addItemWithCheckState(aep_text(entry), state, idx)

        self.dur_combo = QgsCheckableComboBox()
        self.dur_combo.setDefaultText("Select duration…")
        for dur in DURATIONS:
            state = Qt.CheckState.Checked if dur == DEFAULT_DURATION else Qt.CheckState.Unchecked
            self.dur_combo.addItemWithCheckState(f"{dur} h", state, dur)

        self.profile = QComboBox()
        for key, (name, _, _) in PROFILES.items():
            self.profile.addItem(name, key)
        self.profile.setToolTip("FEH profiles are UK-average shapes: an assumption outside the UK.")

        self.step = QComboBox()
        self.step.setToolTip("Must divide every selected duration.")

        self.peak = QDoubleSpinBox()
        self.peak.setRange(0.1, 0.9)
        self.peak.setSingleStep(0.05)
        self.peak.setValue(0.5)
        self.peak.setPrefix("Peak ")

        self.multiplier = QDoubleSpinBox()
        self.multiplier.setRange(0.1, 5.0)
        self.multiplier.setSingleStep(0.05)
        self.multiplier.setValue(1.0)
        self.multiplier.setPrefix("×")
        self.multiplier.setToolTip("Depth multiplier, e.g. 1.20 for +20% climate change uplift.")

        tuning = QHBoxLayout()
        tuning.addWidget(self.peak, 1)
        tuning.addWidget(self.multiplier, 1)

        form.addRow("AEP", self.aep_combo)
        form.addRow("Duration", self.dur_combo)
        form.addRow("Profile", self.profile)
        form.addRow("Time step", self.step)
        form.addRow("Adjust", tuning)

        note = QLabel("PXR-2 is a ~31 km cell average (no ARF applied); underestimates short point rain.")
        note.setWordWrap(True)
        note.setEnabled(False)
        form.addRow(note)
        return self.storm_box

    def _build_chart_pane(self):
        pane = QWidget()
        layout = QVBoxLayout(pane)
        layout.setContentsMargins(0, 2, 0, 0)
        layout.setSpacing(4)

        top = QHBoxLayout()
        self.preview_combo = QComboBox()
        self.preview_combo.setToolTip("Selected storm shown on the chart")
        top.addWidget(self.preview_combo, 1)

        self.view_group = QButtonGroup(self)
        self.view_group.setExclusive(True)
        self.storm_view_btn = QPushButton("Storm")
        self.idf_view_btn = QPushButton("IDF")
        for btn in (self.storm_view_btn, self.idf_view_btn):
            btn.setCheckable(True)
            btn.setMaximumWidth(56)
            self.view_group.addButton(btn)
            top.addWidget(btn)
        self.storm_view_btn.setChecked(True)
        self.view_group.buttonClicked.connect(self.refresh)
        layout.addLayout(top)

        self.headline = QLabel()
        self.headline.setWordWrap(True)
        font = self.headline.font()
        font.setBold(True)
        self.headline.setFont(font)
        self.headline.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self.headline)

        canvas_cls, toolbar_cls = qt_backend()
        self.toolbar = None
        if canvas_cls:
            from matplotlib.figure import Figure
            self.figure = Figure(figsize=(4.4, 3.0))
            self.ax = self.figure.subplots()
            self.chart = canvas_cls(self.figure)
            self.chart.setMinimumSize(300, 190)
            self.toolbar = toolbar_cls(self.chart, pane)
            self.toolbar.setIconSize(QSize(16, 16))
            layout.addWidget(self.toolbar)
        else:
            self.figure = None
            self.ax = None
            self.chart = QLabel("No charts: matplotlib Qt backend isn't available. Export still writes CSV and layer.")
            self.chart.setWordWrap(True)
        layout.addWidget(self.chart, 1)
        return pane

    def _build_footer(self):
        bar = QFrame()
        bar.setFrameShape(QFrame.Shape.StyledPanel)
        layout = QHBoxLayout(bar)
        layout.setContentsMargins(8, 6, 8, 6)

        self.peak_label = QLabel("")
        self.peak_label.setEnabled(False)
        layout.addWidget(self.peak_label, 1)

        settings = QToolButton()
        settings.setIcon(_icon("mActionOptions.svg"))
        settings.setToolTip("PXR-2 Settings…")
        settings.clicked.connect(self._settings)
        layout.addWidget(settings)

        self.export_button = QPushButton(_icon("mActionFileSave.svg"), " Export")
        self.export_button.clicked.connect(self._export)
        layout.addWidget(self.export_button)
        return bar

    # Event state & preview

    def _ticked_aep_indices(self):
        return [int(k) for k in self.aep_combo.checkedItemsData()]

    def _ticked_aeps(self):
        return [AEPS[i] for i in self._ticked_aep_indices()]

    def _ticked_durations(self):
        return [int(d) for d in self.dur_combo.checkedItemsData()]

    def _events(self):
        return [(aep, d) for aep in self._ticked_aeps() for d in self._ticked_durations()]

    def _events_changed(self, *_):
        self._sync_event_controls()
        self.refresh()

    def _sync_event_controls(self):
        aep_indices = self._ticked_aep_indices()
        durations = self._ticked_durations()

        # Sync valid time steps
        current_step = self.step.currentData() or 1
        steps = valid_steps(durations or [DEFAULT_DURATION])
        chosen_step = current_step if current_step in steps else (1 if 1 in steps else steps[-1])
        self.step.blockSignals(True)
        self.step.clear()
        for s in steps:
            self.step.addItem(step_label(s), s)
        self.step.setCurrentIndex(steps.index(chosen_step))
        self.step.blockSignals(False)

        # Sync preview selector
        current_preview = self.preview_combo.currentData()
        pairs = [(i, d) for i in aep_indices for d in durations]
        self.preview_combo.blockSignals(True)
        self.preview_combo.clear()
        for i, d in pairs:
            self.preview_combo.addItem(f"{aep_text(AEPS[i])}, {d} h", (i, d))
        if current_preview in pairs:
            self.preview_combo.setCurrentIndex(pairs.index(current_preview))
        self.preview_combo.setEnabled(bool(pairs))
        self.preview_combo.blockSignals(False)

        self._update_titles()

    def _update_titles(self):
        count = len(self._ticked_aep_indices()) * len(self._ticked_durations())
        step = self.step.currentData() or 1
        self.storm_box.setTitle(f"Design Storm ({self._profile_name()}, {step_label(step)})")
        self.export_button.setText(f" Export ({count})" if count else " Export")

    def _profile_changed(self, *_):
        self.peak.setEnabled(self._chicago())
        self._params_changed()

    def _params_changed(self, *_):
        self._update_titles()
        self.refresh()

    def _chicago(self):
        return self.profile.currentData() == "chicago"

    def _profile_name(self):
        return PROFILES[self.profile.currentData()][0]

    def _storm(self, aep, duration):
        return design_storm(
            self.cell.durations, self.cell.mu, self.cell.sigma, aep[1], duration,
            self.step.currentData(), self.peak.value(), self.multiplier.value(), self.profile.currentData(),
        )

    def _below(self):
        step = self.step.currentData()
        return step if step < 1 and self._chicago() else None

    def refresh(self, *_):
        if not self.file:
            self.headline.setText("Set PXR-2 folder in Settings.")
            self.peak_label.setText("")
            self._clear_chart("No PXR-2 NetCDF file set")
            return
        if self.cell is None:
            self.headline.setText("Pick a cell to preview storms.")
            self.peak_label.setText("")
            self._clear_chart("Pick a cell on the map")
            return
        preview = self.preview_combo.currentData()
        if preview is None:
            self.headline.setText("Select at least one AEP and duration.")
            self.peak_label.setText("")
            self._clear_chart("Select an AEP and duration")
            return

        aep = AEPS[preview[0]]
        duration = preview[1]
        storm = self._storm(aep, duration)
        step = self.step.currentData()
        mult = self.multiplier.value()
        mult_note = f" (×{mult:.2f})" if abs(mult - 1) > 1e-9 else ""
        self.headline.setText(f"Total depth {storm.total:.1f} mm{mult_note}")

        peak_mm = float(storm.blocks.max())
        self.peak_label.setText(f"Peak {peak_mm / step:.1f} mm/h ({peak_mm:.2f} mm/{step_label(step)})")
        self.peak_label.setEnabled(True)

        if self.figure is None:
            return
        self.ax.clear()
        if self.storm_view_btn.isChecked():
            draw_hyetograph(self.ax, storm.blocks, step, f"{self._profile_name()}, {step_label(step)} steps")
        else:
            draw_idf(self.ax, self.cell, self._ticked_aeps(), (aep, duration), mult, "IDF curves", self._below())
        self.figure.tight_layout()
        self.chart.draw_idle()
        if self.toolbar is not None:
            self.toolbar.update()

    def _clear_chart(self, message):
        if self.figure is None:
            return
        draw_message(self.ax, message)
        self.chart.draw_idle()
        if self.toolbar is not None:
            self.toolbar.update()

    def _settings(self):
        edit_settings(self)
        self._reload_file()

    def _reload_file(self):
        self.file = pxr_file()
        if not self.file:
            self._clear_selection()
            self.refresh()
        elif self.pick:
            self._set_point(*self.pick)
        else:
            self.refresh()

    # Map picking & grid

    def _to_wgs84(self):
        crs = self.canvas.mapSettings().destinationCrs()
        if not crs.isValid():
            raise QgsCsException("Map canvas has no valid CRS.")
        return QgsCoordinateTransform(crs, WGS84, QgsProject.instance())

    def _toggle_grid(self, on):
        project = QgsProject.instance()
        if on:
            layer = grid_layer()
            project.addMapLayer(layer, False)
            project.layerTreeRoot().insertLayer(0, layer)
            self.grid_id = layer.id()
            project.layersWillBeRemoved.connect(self._grid_removed)
            self.canvas.extentsChanged.connect(self.grid_timer.start)
            self._fill_grid()
            return
        self.canvas.extentsChanged.disconnect(self.grid_timer.start)
        project.layersWillBeRemoved.disconnect(self._grid_removed)
        self.grid_timer.stop()
        self.grid_note.hide()
        grid_id, self.grid_id = self.grid_id, None
        if grid_id and project.mapLayer(grid_id):
            project.removeMapLayer(grid_id)

    def _grid_removed(self, layer_ids):
        if self.grid_id in layer_ids:
            self.grid_id = None
            self.grid_button.setChecked(False)

    def _fill_grid(self):
        layer = QgsProject.instance().mapLayer(self.grid_id) if self.grid_id else None
        if layer is None:
            return
        try:
            rect = self._to_wgs84().transformBoundingBox(self.canvas.extent())
        except QgsCsException:
            return
        cells = cells_in_extent(rect.xMinimum(), rect.yMinimum(), rect.xMaximum(), rect.yMaximum(), GRID_CAP)
        self.grid_note.setVisible(cells is None)
        set_cells(layer, cells or [])

    def _tool_changed(self, new_tool, _old_tool=None):
        self.pick_button.setChecked(new_tool is self.tool)

    def _clear_selection(self):
        self.cell = None
        if self.band is not None:
            self.band.reset(POLYGON)
        self.cell_label.setText(PICK_PROMPT)
        self.location_box.setTitle("Location")

    def _deselect(self):
        self.pick = None
        self._clear_selection()
        self.refresh()

    def _start_pick(self):
        if self.canvas.mapTool() is not self.tool:
            self.previous_tool = self.canvas.mapTool()
        self.canvas.setMapTool(self.tool)

    def _end_pick(self):
        if self.canvas.mapTool() is self.tool:
            try:
                if self.previous_tool:
                    self.canvas.setMapTool(self.previous_tool)
                else:
                    self.canvas.unsetMapTool(self.tool)
            except RuntimeError:  # previous map tool was deleted (e.g. another plugin unloaded)
                self.previous_tool = None
                self.canvas.unsetMapTool(self.tool)

    def _find(self):
        self._set_point(self.lat.value(), self.lon.value())

    def _picked(self, point):
        try:
            pt = self._to_wgs84().transform(point)
        except QgsCsException as exc:
            self.cell_label.setText(f"Couldn't transform map point to WGS84: {exc}")
            return
        self._set_point(pt.y(), pt.x())

    def _set_point(self, lat, lon):
        lat = min(90.0, max(-90.0, float(lat)))
        lon = min(180.0, max(-180.0, float(lon)))
        self.lat.setValue(lat)
        self.lon.setValue(lon)
        self.pick = (lat, lon)
        path = self.file
        if not path:
            self._clear_selection()
            self.refresh()
            return
        try:
            self.cell = read_cell(path, lat, lon)
        except Exception as exc:
            self._clear_selection()
            self.cell_label.setText(f"Couldn't read PXR-2 file: {exc}")
            self.refresh()
            return
        self.distance = distance_km(lat, lon, self.cell.lat, self.cell.lon)
        width = 0.25 * 111.2 * math.cos(math.radians(self.cell.lat))
        self.location_box.setTitle(f"Location ({self.cell.lat:.2f}, {self.cell.lon:.2f})")
        self.cell_label.setText(f"{self.cell.lat:.2f}, {self.cell.lon:.2f} · ~{width:.0f} × 28 km · {self.distance:.1f} km · {Path(path).name}")
        self._highlight()
        self.refresh()

    def _highlight(self):
        if self.band is None:
            self.band = QgsRubberBand(self.canvas, POLYGON)
            self.band.setStrokeColor(QColor(255, 255, 0))
            self.band.setFillColor(QColor(0, 0, 0, 0))
            self.band.setWidth(3)
        self.band.setToGeometry(cell_geometry(self.cell.lat, self.cell.lon), WGS84)

    # Export

    def _export(self):
        if not self.file or self.cell is None:
            QMessageBox.information(self, TITLE, "Pick a point first.")
            return
        events = self._events()
        if not events:
            QMessageBox.information(self, TITLE, "Select at least one AEP and one duration.")
            return
        folder = QFileDialog.getExistingDirectory(self, "Export design storms to", QgsSettings().value(EXPORT_KEY, ""))
        if not folder:
            return
        QgsSettings().setValue(EXPORT_KEY, folder)
        folder = Path(folder)

        profile = "Chicago" if self._chicago() else f"FEH{self.profile.currentData()}"
        base = f"PXR2_{self.cell.lat:.2f}_{self.cell.lon:.2f}_{profile}"
        named = [(event_name(aep, d), aep, d) for aep, d in events]
        csv_path = folder / f"{base}.csv"

        if csv_path.exists() and QMessageBox.question(
            self, TITLE, f"Replace {csv_path.name}?"
        ) != QMessageBox.StandardButton.Yes:
            return

        step = self.step.currentData()
        storms = [(name, self._storm(aep, d)) for name, aep, d in named]
        try:
            with open(csv_path, "w", newline="") as fh:
                csv.writer(fh).writerows(csv_rows([(name, s.blocks) for name, s in storms], step))
        except OSError as exc:
            QMessageBox.warning(self, TITLE, f"Couldn't write {csv_path.name}. Is it open in Excel?\n\n{exc}")
            return

        depths = [(name, s.total) for name, s in storms]
        layer = cell_layer(base, self.cell, self.pick, self.distance, self.multiplier.value(), self._profile_name(), depths)
        QgsProject.instance().addMapLayer(layer)
        self.iface.messageBar().pushSuccess(TITLE, f"{len(storms)} storm(s) at {step_label(step)} steps written to {csv_path}")

    # Lifetime

    def showEvent(self, event):
        super().showEvent(event)
        current = pxr_file()
        if current != self.file:
            self._reload_file()
        elif self.cell is not None:
            self._highlight()
        else:
            self.refresh()

    def hideEvent(self, event):
        self._end_pick()
        self.grid_button.setChecked(False)
        if self.band is not None:
            self.canvas.scene().removeItem(self.band)
            self.band = None
        super().hideEvent(event)
