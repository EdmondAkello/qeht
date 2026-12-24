# -*- coding: utf-8 -*-
# QEHT - Licensed under the GNU General Public License v2 or later.
"""Plugin shell: the Processing provider, a Plugins menu and one toolbar button
with the QEHT icon whose drop-down lists the main tools and the user guide.
All functionality lives in the algorithms; nothing heavy is imported until a
tool is opened."""

import os

from qgis.core import QgsApplication
from qgis.PyQt.QtGui import QIcon
from qgis.PyQt.QtWidgets import QMenu

try:  # Qt 6 moved QAction to QtGui
    from qgis.PyQt.QtGui import QAction
except ImportError:  # Qt 5
    from qgis.PyQt.QtWidgets import QAction

from .processing_provider.provider import QehtProvider

MENU = "&QEHT Engineering Hydrology"
HERE = os.path.dirname(__file__)
HELP_ICON = "/mActionHelpContents.svg"

# (algorithm id, menu text, tooltip, theme icon or None for the plugin icon); None rows are separators
TOOLS = (
    ("qeht:hydrologypipeline", "Run Hydrology Pipeline (one click)…",
     "DEM (+ road) -> crossings, catchments, flow paths, parameters, review register, report, KMZ and XLSX",
     None),
    ("qeht:preparedem", "Prepare DEM for Hydrology…",
     "Merge tiles, clip, reproject bilinearly to UTM and audit NoData, resampling and vertical precision",
     "/mActionAddRasterLayer.svg"),
    ("qeht:crossingcandidates", "Road Crossing Candidates…",
     "Where streams cross the road, with chainage, clusters and the recommended crossing per cluster",
     "/mActionCapturePoint.svg"),
    ("qeht:buildheasexchange", "Build Design Hydrology Package…",
     "Crossings, catchments and flow paths with every parameter in one self-describing GeoPackage",
     "/mActionFileSave.svg"),
    (None, None, None, None),
    ("qeht:reviewpackage", "Review Register and Crossing Sheets…",
     "Every finding of a run in one table, and one printable sign-off page per crossing",
     "/mActionShowSelectedLayers.svg"),
    ("qeht:crossingsensitivity", "Crossing Sensitivity Table…",
     "Area and flow path per crossing under the other flat method, snap radius and stream threshold",
     "/mActionCalculateField.svg"),
    ("qeht:changereport", "Change Report (Compare Two Runs)…",
     "Crossings added, removed, moved or changed between two packages, and the settings that differ",
     "/mActionToggleEditing.svg"),
    ("qeht:demuncertainty", "DEM Uncertainty at Crossings…",
     "Monte Carlo ranges of area, flow path and Tc under DEM error", "/mIconRaster.svg"),
    (None, None, None, None),
    ("qeht:runreport", "Run Report from a Package…",
     "HTML report from any design hydrology package", "/mActionFileOpen.svg"),
    ("qeht:exportpackage", "Export Package to KMZ / XLSX…",
     "Google Earth and Excel versions of a package", "/mActionSharingExport.svg"),
)


class QehtPlugin(object):

    def __init__(self, iface):
        self.iface = iface
        self.provider = None
        self.actions = []
        self.toolbar_action = None
        self.toolbar_menu = None

    def initProcessing(self):
        if self.provider is None:
            self.provider = QehtProvider()
            QgsApplication.processingRegistry().addProvider(self.provider)

    def initGui(self):
        self.initProcessing()
        if self.iface is None:
            return
        window = self.iface.mainWindow()
        icon = QIcon(os.path.join(HERE, "icon.svg"))
        entries = []
        for alg_id, text, tip, theme in TOOLS:
            if alg_id is None:
                entries.append(None)
                continue
            if QgsApplication.processingRegistry().algorithmById(alg_id) is None:
                continue
            a = QAction(QgsApplication.getThemeIcon(theme) if theme else icon, text, window)
            a.setToolTip(tip)
            a.setStatusTip(tip)
            a.triggered.connect(lambda _checked=False, i=alg_id: self.open_tool(i))
            entries.append(a)
        guide = QAction(QgsApplication.getThemeIcon(HELP_ICON), "User Guide", window)
        guide.setToolTip("Open the QEHT user guide (installed with the plugin; works offline)")
        guide.triggered.connect(self.open_guide)
        entries += [None, guide]

        self.toolbar_menu = QMenu("QEHT Engineering Hydrology", window)
        for a in entries:
            if a is None:
                self.toolbar_menu.addSeparator()
                continue
            self.iface.addPluginToMenu(MENU, a)
            self.actions.append(a)
            self.toolbar_menu.addAction(a)
        # one toolbar button with the QEHT icon: a click opens the drop-down of tools and the guide
        self.toolbar_action = QAction(icon, "QEHT Engineering Hydrology", window)
        self.toolbar_action.setToolTip("QEHT Engineering Hydrology: hydrology pipeline, road drainage, "
                                       "review tools and the User Guide")
        self.toolbar_action.setMenu(self.toolbar_menu)
        self.toolbar_action.triggered.connect(self._toolbar_clicked)
        self.iface.addToolBarIcon(self.toolbar_action)
        try:  # open the menu on a plain click too
            from qgis.PyQt.QtWidgets import QToolButton
            button = self.iface.pluginToolBar().widgetForAction(self.toolbar_action)
            if isinstance(button, QToolButton):
                button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        except (AttributeError, RuntimeError, TypeError):
            pass

    def _toolbar_clicked(self, *_args):
        """Fallback where the toolbar does not honour the instant popup: show the menu under the cursor."""
        if self.toolbar_menu is not None:
            from qgis.PyQt.QtGui import QCursor
            self.toolbar_menu.popup(QCursor.pos())

    def open_tool(self, alg_id):
        """The algorithm's Processing dialog (batch, history and the Modeler still work)."""
        try:
            from processing import execAlgorithmDialog
            execAlgorithmDialog(alg_id, {})
        except Exception as exc:  # noqa: BLE001 - shown to the user, never raised into QGIS
            from qgis.core import Qgis
            self.iface.messageBar().pushMessage("QEHT", f"Could not open {alg_id}: {exc}",
                                                level=Qgis.MessageLevel.Warning, duration=8)

    def open_guide(self, *_args):
        from .processing_provider.guide import open_guide
        open_guide()

    def unload(self):
        for a in self.actions:
            self.iface.removePluginMenu(MENU, a)
        if self.toolbar_action is not None:
            self.iface.removeToolBarIcon(self.toolbar_action)
        self.actions = []
        self.toolbar_action = self.toolbar_menu = None
        if self.provider is not None:
            QgsApplication.processingRegistry().removeProvider(self.provider)
            self.provider = None
