#!/usr/bin/env python3
"""
Behördenmodell als IFC 4.3 (Zusatz zu behoerdenmodell.py)

Bachelor-Thesis BTh 30/2026, Patrick Würsten, FHNW Institut Geomatik
Methode: Kap. 5.8, Ergebnisse: Kap. 6.6

Aufruf:
    python ifc_export.py ausgabe/allewinde/Allewinde_behoerdenmodell.xml --band 0.6
    python ifc_export.py eingabe.xml --ausgabe modell.ifc --band 0.6

Das Skript liest die LandXML-Datei von behoerdenmodell.py mit den drei
Flächen unten, mitte und oben und schreibt sie ohne Änderung der Punkte
und Dreiecke als IFC 4.3 (Schema IFC4X3_ADD2). Aufbau, Farben und
Property Set entsprechen der IFC-Ausgabe von auto_behoerdenmodell.py:

    IfcProject
      IfcSite  (Testgebiet)
        IfcGeographicElement TERRAIN  "<Gebiet> unten"
        IfcGeographicElement TERRAIN  "<Gebiet> mitte"
        IfcGeographicElement TERRAIN  "<Gebiet> oben"

Jede Fläche ist ein IfcTriangulatedIrregularNetwork. Die Koordinaten sind
lokal zu einem auf 100 m abgerundeten Ursprung gespeichert. IfcMapConversion
und IfcProjectedCRS geben Lage LV95 (EPSG:2056) und Höhe LN02 (EPSG:5728) an.

Abhängigkeit: ifcopenshell (pip install ifcopenshell)
"""

from __future__ import annotations

import argparse
import datetime as dt
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import ifcopenshell
import ifcopenshell.guid

VERSION = "1.0"

BESCHREIBUNG = {"unten": "mitte - U, U = {U:.2f} m",
                "mitte": "massgebendes Terrain nach Kap. 5.8",
                "oben": "mitte + U, U = {U:.2f} m"}
FARBEN = {"unten": (0.30, 0.45, 0.85), "mitte": (0.20, 0.60, 0.25), "oben": (0.85, 0.35, 0.30)}


def _lokal(tag: str) -> str:
    """Tag ohne Namensraum."""
    return tag.rsplit("}", 1)[-1]


def lese_landxml(datei: Path) -> dict:
    """Liest alle TIN-Flächen: {name: (punkte [(E, N, H)], dreiecke [(i, j, k)])}.

    LandXML speichert Punkte als 'Nord Ost Höhe'. Die Dreiecke verweisen auf
    die Punkt-IDs; sie werden auf fortlaufende Indizes ab 1 umgestellt.
    """
    flaechen = {}
    for el in ET.parse(datei).getroot().iter():
        if _lokal(el.tag) != "Surface":
            continue
        punkte, index, dreiecke = [], {}, []
        for sub in el.iter():
            s = _lokal(sub.tag)
            if s == "P":
                n, e, h = (float(w) for w in sub.text.split())
                index[sub.get("id")] = len(punkte) + 1
                punkte.append((e, n, h))
            elif s == "F":
                dreiecke.append(tuple(index[i] for i in sub.text.split()))
        flaechen[el.get("name")] = (punkte, dreiecke)
    if not flaechen:
        sys.exit(f"Keine Flächen in {datei}")
    return flaechen


def schreibe_ifc(xml: Path, ziel: Path, U: float):
    flaechen = lese_landxml(xml)
    gebiet = next(iter(flaechen)).replace("_", " ").rsplit(" ", 1)[0]
    alle = [p for punkte, _ in flaechen.values() for p in punkte]
    e0 = math.floor(min(p[0] for p in alle) / 100) * 100
    n0 = math.floor(min(p[1] for p in alle) / 100) * 100

    ifc = ifcopenshell.file(schema="IFC4X3_ADD2")
    neu = lambda typ, **kw: ifc.create_entity(typ, **kw)
    gid = ifcopenshell.guid.new
    ursprung = neu("IfcAxis2Placement3D", Location=neu("IfcCartesianPoint", Coordinates=(0.0, 0.0, 0.0)))
    meter = neu("IfcSIUnit", UnitType="LENGTHUNIT", Name="METRE")
    einheiten = neu("IfcUnitAssignment", Units=[meter, neu("IfcSIUnit", UnitType="AREAUNIT", Name="SQUARE_METRE"),
                                                 neu("IfcSIUnit", UnitType="VOLUMEUNIT", Name="CUBIC_METRE"),
                                                 neu("IfcSIUnit", UnitType="PLANEANGLEUNIT", Name="RADIAN")])
    kontext = neu("IfcGeometricRepresentationContext", ContextIdentifier="Model", ContextType="Model",
                  CoordinateSpaceDimension=3, Precision=1e-5, WorldCoordinateSystem=ursprung)
    koerper = neu("IfcGeometricRepresentationSubContext", ContextIdentifier="Body", ContextType="Model",
                  ParentContext=kontext, TargetView="MODEL_VIEW")
    projekt = neu("IfcProject", GlobalId=gid(), Name=f"Behördenmodell {gebiet}",
                  Description="Bachelor-Thesis BTh 30/2026 gewachsenes Terrain, FHNW",
                  RepresentationContexts=[kontext], UnitsInContext=einheiten)
    crs = neu("IfcProjectedCRS", Name="EPSG:2056", Description="CH1903+ / LV95, Höhen LN02 (EPSG:5728)",
              GeodeticDatum="CH1903+", VerticalDatum="LN02", MapProjection="Swiss Oblique Mercator", MapUnit=meter)
    neu("IfcMapConversion", SourceCRS=kontext, TargetCRS=crs, Eastings=float(e0), Northings=float(n0),
        OrthogonalHeight=0.0, XAxisAbscissa=1.0, XAxisOrdinate=0.0, Scale=1.0)
    lage_site = neu("IfcLocalPlacement", RelativePlacement=ursprung)
    site = neu("IfcSite", GlobalId=gid(), Name=gebiet, Description="Analyseperimeter", ObjectPlacement=lage_site,
               CompositionType="ELEMENT")
    neu("IfcRelAggregates", GlobalId=gid(), RelatingObject=projekt, RelatedObjects=[site])

    elemente = []
    for flaeche, (punkte, dreiecke) in flaechen.items():
        name = flaeche.replace("_", " ").rsplit(" ", 1)[-1]
        liste = neu("IfcCartesianPointList3D",
                    CoordList=[(round(e - e0, 3), round(n - n0, 3), round(h, 3)) for e, n, h in punkte])
        tin = neu("IfcTriangulatedIrregularNetwork", Coordinates=liste, Closed=False,
                  CoordIndex=[list(d) for d in dreiecke], Flags=[0] * len(dreiecke))
        farbe = FARBEN.get(name, (0.6, 0.6, 0.6))
        stil = neu("IfcSurfaceStyle", Name=name, Side="BOTH", Styles=[neu(
            "IfcSurfaceStyleShading", SurfaceColour=neu("IfcColourRgb", Red=farbe[0], Green=farbe[1], Blue=farbe[2]),
            Transparency=0.0 if name == "mitte" else 0.6)])
        neu("IfcStyledItem", Item=tin, Styles=[stil])
        form = neu("IfcProductDefinitionShape", Representations=[neu(
            "IfcShapeRepresentation", ContextOfItems=koerper, RepresentationIdentifier="Body",
            RepresentationType="Tessellation", Items=[tin])])
        el = neu("IfcGeographicElement", GlobalId=gid(), Name=f"{gebiet} {name}",
                 Description=BESCHREIBUNG.get(name, flaeche).format(U=U),
                 ObjectPlacement=neu("IfcLocalPlacement", PlacementRelTo=lage_site, RelativePlacement=ursprung),
                 Representation=form, PredefinedType="TERRAIN")
        pset = neu("IfcPropertySet", GlobalId=gid(), Name="BTh30_Behoerdenmodell", HasProperties=[
            neu("IfcPropertySingleValue", Name="Flaeche", NominalValue=ifc.create_entity("IfcLabel", name)),
            neu("IfcPropertySingleValue", Name="BandU", NominalValue=ifc.create_entity("IfcLengthMeasure", float(U))),
            neu("IfcPropertySingleValue", Name="Hoehenbezug", NominalValue=ifc.create_entity("IfcLabel", "LN02")),
            neu("IfcPropertySingleValue", Name="Lagebezug", NominalValue=ifc.create_entity("IfcLabel", "LV95 EPSG:2056")),
            neu("IfcPropertySingleValue", Name="Quelle", NominalValue=ifc.create_entity(
                "IfcText", f"{xml.name} aus behoerdenmodell.py; ifc_export.py {VERSION}")),
            neu("IfcPropertySingleValue", Name="Berechnet", NominalValue=ifc.create_entity("IfcDate", dt.date.today().isoformat())),
        ])
        neu("IfcRelDefinesByProperties", GlobalId=gid(), RelatedObjects=[el], RelatingPropertyDefinition=pset)
        elemente.append(el)
        print(f"  {flaeche}: {len(punkte)} Punkte, {len(dreiecke)} Dreiecke")
    neu("IfcRelContainedInSpatialStructure", GlobalId=gid(), RelatedElements=elemente, RelatingStructure=site)

    ifc.header.file_description.description = ("ViewDefinition [ReferenceView]",)
    ifc.header.file_name.name = ziel.name
    ifc.header.file_name.organization = ("FHNW HABG, Bachelor-Thesis BTh 30/2026",)
    ifc.write(str(ziel))
    print(f"IFC 4.3 geschrieben: {ziel} (Ursprung E {e0}, N {n0}, U = {U:.2f} m)")


def main():
    ap = argparse.ArgumentParser(description="Behördenmodell LandXML nach IFC 4.3")
    ap.add_argument("landxml", type=Path, help="LandXML von behoerdenmodell.py (Flächen unten, mitte, oben)")
    ap.add_argument("--band", type=float, required=True, help="Band U in m (Thesis: 0.6)")
    ap.add_argument("--ausgabe", type=Path, help="Zieldatei .ifc (Standard: Name der LandXML mit .ifc)")
    a = ap.parse_args()
    schreibe_ifc(a.landxml, a.ausgabe or a.landxml.with_suffix(".ifc"), a.band)


if __name__ == "__main__":
    main()
