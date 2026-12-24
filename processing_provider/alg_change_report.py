# -*- coding: utf-8 -*-
# QEHT - Licensed under the GNU General Public License v2 or later.
"""Change report: compare two design hydrology packages."""

import os

from qgis.core import (QgsProcessingParameterFile, QgsProcessingParameterFileDestination,
                       QgsProcessingParameterNumber, QgsProcessingParameterVectorDestination,
                       QgsProcessingOutputNumber, QgsProcessing, QgsProcessingException)

from .base import QehtAlgorithm


class ChangeReportAlgorithm(QehtAlgorithm):

    def name(self): return "changereport"
    def displayName(self): return "Change report (compare two runs)"
    def group(self): return "Review"
    def groupId(self): return "review"

    def shortHelpString(self):
        return (
            "Compares two design hydrology packages of the same road or site: another DEM, "
            "another setting, a revised alignment. Says which crossings were <b>added</b>, "
            "<b>removed</b>, <b>moved</b> or <b>changed</b>, and by how much.\n\n"
            "Crossings are matched <b>by location, not by ID</b>: along the road (by straight distance "
            "without one), one to one, closest first, within the matching distance. When another "
            "crossing was also within that distance the match is marked ambiguous and the others "
            "are named, so check those by eye.\n\n"
            "- <b>moved</b>: the outlet is more than one cell away (the larger cell of the two runs);\n"
            "- <b>changed</b>: not moved, but area, longest flow path, 10-85 slope, Tc (Kirpich) or "
            "curve number differs by more than the given percentage;\n"
            "- <b>size_change</b>: the area ratio is 1.6 or more either way. It is a screening sign "
            "that a structure size could change, not a design check.\n\n"
            "The report also lists every recorded setting that differs, whether both runs used "
            "the same DEM file, and how far apart the two roads are.\n\n"
            "Both packages must use the same CRS. Nothing is reprojected or recalculated. The "
            "distances and percentages are review settings, not design criteria.")

    def initAlgorithm(self, config=None):
        from ..core.review.changes import TOLERANCE_M, CHANGE_PCT
        for name, label in (("OLD", "Old package"), ("NEW", "New package")):
            self.addParameter(QgsProcessingParameterFile(name, label, fileFilter="GeoPackage (*.gpkg)"))
        self.addParameter(QgsProcessingParameterNumber(
            "TOLERANCE", "Matching distance (m)", type=QgsProcessingParameterNumber.Type.Double,
            defaultValue=TOLERANCE_M, minValue=0.1))
        self.addParameter(QgsProcessingParameterNumber(
            "CHANGE_PCT", "A value has changed when it differs by more than (%)",
            type=QgsProcessingParameterNumber.Type.Double, defaultValue=CHANGE_PCT, minValue=0.0))
        self.addParameter(QgsProcessingParameterFileDestination(
            "REPORT", "Change report", fileFilter="HTML (*.html)"))
        self.addParameter(QgsProcessingParameterFileDestination(
            "TABLE", "Change table", fileFilter="CSV (*.csv)", optional=True, createByDefault=True))
        self.addParameter(QgsProcessingParameterVectorDestination(
            "OUTPUT", "Crossing changes", type=QgsProcessing.SourceType.TypeVectorPoint, optional=True))
        for name, label in (("ADDED", "Added"), ("REMOVED", "Removed"), ("MOVED", "Moved"), ("CHANGED", "Changed"),
                            ("UNCHANGED", "Unchanged"), ("AMBIGUOUS", "Ambiguous matches")):
            self.addOutput(QgsProcessingOutputNumber(name, label))

    def processAlgorithm(self, parameters, context, feedback):
        from ..core.interop import gpkg
        from ..core.review.changes import (CHANGE_FIELDS, UNCHANGED, ChangeError, compare_packages, write_csv,
                                           write_report)
        old, new = (self.parameterAsFile(parameters, n, context) for n in ("OLD", "NEW"))
        for path in (old, new):
            if not os.path.isfile(path):
                raise QgsProcessingException(f"File not found: {path}")
        try:
            res = compare_packages(old, new, self.parameterAsDouble(parameters, "TOLERANCE", context),
                                   self.parameterAsDouble(parameters, "CHANGE_PCT", context))
        except ChangeError as e:
            raise QgsProcessingException(str(e)) from e
        result = {k.upper(): v for k, v in res["counts"].items()}
        result["AMBIGUOUS"] = res["ambiguous"]
        result["REPORT"] = write_report(res, self.parameterAsFileOutput(parameters, "REPORT", context))
        table = self.parameterAsFileOutput(parameters, "TABLE", context)
        if table:
            result["TABLE"] = write_csv(res, table)
        layer = self.parameterAsOutputLayer(parameters, "OUTPUT", context)
        if layer:
            self.write_vector(layer, "crossing_changes", gpkg.srs_of(new, "crossings")[1], "point",
                              CHANGE_FIELDS, [((r["x"], r["y"]), r) for r in res["rows"]])
            result["OUTPUT"] = layer
        feedback.pushInfo(", ".join(f"{v} {k}" for k, v in res["counts"].items())
                          + f"; area {res['size_change']} time(s) 1.6x or more apart; {len(res['settings'])} setting(s) differ")
        for note in res["notes"]:
            feedback.pushInfo(note)
        if res["ambiguous"]:
            feedback.pushWarning(f"{res['ambiguous']} match(es) are ambiguous: another crossing was also within the matching distance. "
                                 "They are marked in the table and the report.")
        for r in [r for r in res["rows"] if r["change"] != UNCHANGED][:20]:
            q = r["area_km2_ratio"]
            feedback.pushInfo(f"{r['change']}: {r['uid_old'] or '-'} -> {r['uid_new'] or '-'}" + (f", area x {q:.2f}" if q else ""))
        return result
