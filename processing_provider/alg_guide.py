# -*- coding: utf-8 -*-
# QEHT - Licensed under the GNU General Public License v2 or later.
"""User guide: opens the guide installed with the plugin, from the Processing Toolbox."""

from qgis.core import QgsProcessingOutputString

from .base import QehtAlgorithm
from .guide import open_guide


def _flags(base):
    try:  # QGIS >= 3.36
        from qgis.core import Qgis
        return base | Qgis.ProcessingAlgorithmFlag.NoThreading | Qgis.ProcessingAlgorithmFlag.HideFromModeler
    except AttributeError:
        from qgis.core import QgsProcessingAlgorithm as A
        return base | A.FlagNoThreading | A.FlagHideFromModeler


class UserGuideAlgorithm(QehtAlgorithm):

    def name(self): return "userguide"
    def displayName(self): return "User guide (open)"
    def group(self): return "Help"
    def groupId(self): return "help"

    def shortHelpString(self):
        return ("Opens the QEHT user guide and technical manual in your browser. It is installed with "
                "the plugin and works offline. Click <b>Run</b>.\n\n"
                "The guide covers the inputs, the one-click pipeline, every tool, the review register, "
                "the design hydrology package, the methods, validation and troubleshooting. Every QEHT "
                "tool's <b>Help</b> button opens the guide at that tool's section; the guide is also "
                "under <i>Plugins › QEHT Engineering Hydrology › User Guide</i> and in the drop-down of the QEHT toolbar button.")

    def flags(self):
        return _flags(super().flags())

    def initAlgorithm(self, config=None):
        self.addOutput(QgsProcessingOutputString("GUIDE", "User guide"))

    def processAlgorithm(self, parameters, context, feedback):
        url = open_guide()
        feedback.pushInfo(f"User guide: {url}")
        return {"GUIDE": url}
