from qgis.core import (
    Qgis,
    QgsFeature,
    QgsFillSymbol,
    QgsGeometry,
    QgsPalLayerSettings,
    QgsRectangle,
    QgsTextBufferSettings,
    QgsTextFormat,
    QgsVectorLayer,
    QgsVectorLayerSimpleLabeling,
)
from qgis.PyQt.QtGui import QColor

from .core import cell_bounds

GRID_NAME = "PXR-2 grid"


def cell_geometry(clat, clon):
    return QgsGeometry.fromRect(QgsRectangle(*cell_bounds(clat, clon)))


def grid_layer():
    layer = QgsVectorLayer("Polygon?crs=EPSG:4326&field=cell_lat:double&field=cell_lon:double", GRID_NAME, "memory")
    layer.renderer().setSymbol(QgsFillSymbol.createSimple(
        {"style": "no", "outline_color": "130,130,130", "outline_width": "0.2"}
    ))
    return layer


def set_cells(layer, cells):
    provider = layer.dataProvider()
    provider.truncate()
    features = []
    for clat, clon in cells:
        feat = QgsFeature(layer.fields())
        feat.setGeometry(cell_geometry(clat, clon))
        feat.setAttributes([clat, clon])
        features.append(feat)
    provider.addFeatures(features)
    layer.updateExtents()
    layer.triggerRepaint()


def cell_layer(name, cell, pick, distance, multiplier, profile, depths):
    fields = "".join(
        f"&field={field}:double"
        for field in ("cell_lat", "cell_lon", "pick_lat", "pick_lon", "dist_km", "multiplier")
    )
    fields += "&field=profile:string(20)" + "".join(f"&field={event}:double" for event, _ in depths)
    layer = QgsVectorLayer(f"Polygon?crs=EPSG:4326{fields}", name, "memory")

    feat = QgsFeature(layer.fields())
    feat.setGeometry(cell_geometry(cell.lat, cell.lon))
    feat.setAttributes(
        [cell.lat, cell.lon, pick[0], pick[1], round(distance, 2), multiplier, profile]
        + [round(d, 2) for _, d in depths]
    )
    layer.dataProvider().addFeatures([feat])

    layer.renderer().setSymbol(QgsFillSymbol.createSimple(
        {"style": "no", "outline_color": "235,104,52", "outline_width": "0.6"}
    ))

    text = QgsTextFormat()
    text.setSize(10)
    text.setColor(QColor(30, 30, 30))
    buf = QgsTextBufferSettings()
    buf.setEnabled(True)
    buf.setSize(1)
    buf.setColor(QColor(255, 255, 255))
    text.setBuffer(buf)

    label = QgsPalLayerSettings()
    label.fieldName = "format_number(\"cell_lat\", 2) || ', ' || format_number(\"cell_lon\", 2)"
    label.isExpression = True
    label.placement = Qgis.LabelPlacement.OverPoint
    label.setFormat(text)
    layer.setLabeling(QgsVectorLayerSimpleLabeling(label))
    layer.setLabelsEnabled(True)
    return layer
