# -*- coding: utf-8 -*-
# QEHT - QGIS Engineering Hydrology Toolkit
# Licensed under the GNU General Public License v2 or later.
"""Where the user guide is, and which section belongs to which tool.

The guide ships with the plugin (help/user-guide.html), so it opens
offline. Each tool's Help button opens the guide at its own section;
when the guide is missing (a development checkout without the build),
the online documentation is used instead.
"""

import os

PLUGIN_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GUIDE = os.path.join(PLUGIN_DIR, "help", "user-guide.html")
ONLINE = "https://github.com/EdmondAkello/qeht/blob/main/DOCUMENTATION.md"

# algorithm name -> anchor in help/user-guide.html (tests check that every anchor exists)
SECTIONS = {
    "hydrologypipeline": "pipeline",
    "runreport": "report",
    "exportpackage": "exports",
    "preparedem": "prepare",
    "filldepressions": "tool-fill",
    "flowdirection": "tool-d8",
    "flowaccumulation": "streams",
    "streamnetwork": "streams",
    "streamlines": "streams",
    "delineatecatchment": "catchments",
    "longestflowpath": "catchments",
    "catchmentcharacteristics": "catchments",
    "crossingcandidates": "candidates",
    "burncrossings": "burn",
    "alignmentprofile": "profile",
    "drainagecoverage": "coverage",
    "autoclip": "autoclip",
    "demuncertainty": "uncertainty",
    "soilparameters": "soils",
    "erosionindices": "erosion",
    "erosioncorridor": "corridor",
    "buildheasexchange": "package",
    "renumberrelink": "relink",
    "reviewpackage": "register",
    "crossingsensitivity": "sensitivity",
    "reviewdepressions": "depressions",
    "changereport": "changes",
    "userguide": "",
}


def guide_url(name=""):
    """file:// URL of the installed guide at the tool's section, or the online documentation."""
    if not os.path.exists(GUIDE):
        return ONLINE
    from qgis.PyQt.QtCore import QUrl
    url = QUrl.fromLocalFile(GUIDE)
    anchor = SECTIONS.get(name, "")
    if anchor:
        url.setFragment(anchor)
    return url.toString()


def open_guide(name=""):
    """Open the guide in the system browser. QEHT_NO_BROWSER=1 suppresses it (tests)."""
    url = guide_url(name)
    if os.environ.get("QEHT_NO_BROWSER") != "1":
        from qgis.PyQt.QtCore import QUrl
        from qgis.PyQt.QtGui import QDesktopServices
        QDesktopServices.openUrl(QUrl(url))
    return url
