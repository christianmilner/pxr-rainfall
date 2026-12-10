from pathlib import Path

from qgis.core import QgsApplication
from qgis.PyQt.QtCore import Qt
from qgis.PyQt.QtGui import QIcon

try:
    from qgis.PyQt.QtGui import QAction
except ImportError:
    from qgis.PyQt.QtWidgets import QAction

MENU_NAME = "Design Rainfall (PXR)"
ICON = str(Path(__file__).with_name("icon.svg"))


class PXRPlugin:
    def __init__(self, iface):
        self.iface = iface
        self.dock = None
        self.open_action = None
        self.settings_action = None

    def initGui(self):
        self.open_action = QAction(QIcon(ICON), MENU_NAME, self.iface.mainWindow())
        self.open_action.setCheckable(True)
        self.open_action.setToolTip("Toggle Design Rainfall (PXR-2) panel")
        self.open_action.triggered.connect(self._toggle)

        self.settings_action = QAction(
            QgsApplication.getThemeIcon("/mActionOptions.svg"), "Settings…", self.iface.mainWindow()
        )
        self.settings_action.triggered.connect(self._settings)

        self.iface.addToolBarIcon(self.open_action)
        self.iface.addPluginToMenu(MENU_NAME, self.open_action)
        self.iface.addPluginToMenu(MENU_NAME, self.settings_action)

    def _toggle(self, checked):
        if self.dock is None:
            from .dock import StormDock

            self.dock = StormDock(self.iface)
            self.dock.visibilityChanged.connect(self.open_action.setChecked)
            self.iface.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, self.dock)
        self.dock.setVisible(checked)
        if checked:
            self.dock.raise_()

    def _settings(self):
        from .dock import edit_settings

        edit_settings(self.iface.mainWindow())
        if self.dock is not None and self.dock.isVisible():
            self.dock._reload_file()

    def unload(self):
        if self.dock is not None:
            self.dock.close()
            self.iface.removeDockWidget(self.dock)
            self.dock.deleteLater()
            self.dock = None
        self.iface.removeToolBarIcon(self.open_action)
        self.iface.removePluginMenu(MENU_NAME, self.open_action)
        self.iface.removePluginMenu(MENU_NAME, self.settings_action)
