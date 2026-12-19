#!/usr/bin/env python3
"""
Behördenmodell als DXF (Zusatz zu behoerdenmodell.py)

Bachelor-Thesis BTh 30/2026, Patrick Würsten, FHNW Institut Geomatik
Methode: Kap. 5.8, Ergebnisse: Kap. 6.6

Aufruf:
    python dxf_export.py ausgabe/allewinde/Allewinde_behoerdenmodell.xml
    python dxf_export.py eingabe.xml --ausgabe modell.dxf

Das Skript liest die LandXML-Datei von behoerdenmodell.py mit den drei
Flächen unten, mitte und oben und schreibt sie ohne Änderung der Punkte
und Dreiecke als DXF (Version R12, ASCII). Jedes Dreieck wird eine
3D-Fläche (3DFACE) auf dem Layer der Fläche:

    Layer unten   Farbe 5 (blau)
    Layer mitte   Farbe 3 (grün)
    Layer oben    Farbe 1 (rot)

Koordinaten: Lage LV95 (X = Ost, Y = Nord), Höhe LN02, in Metern.
Die LandXML-Punkte stehen in der Reihenfolge Nord Ost Höhe.

Abhängigkeit: keine (nur Python-Standardbibliothek)
"""
import argparse
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

VERSION = "1.0"
NS = "{http://www.landxml.org/schema/LandXML-1.2}"
FARBE = {"unten": 5, "mitte": 3, "oben": 1}


def lese_flaechen(datei: Path) -> list:
    """Liste (Layername, Punkte, Dreiecke) pro Surface der LandXML-Datei."""
    root = ET.parse(datei).getroot()
    flaechen = []
    for surf in root.iter(NS + "Surface"):
        name = surf.get("name", "flaeche")
        layer = name.rsplit("_", 1)[-1] if "_" in name else name
        punkte = {}
        for p in surf.iter(NS + "P"):
            n, e, z = (float(v) for v in p.text.split())
            punkte[p.get("id")] = (e, n, z)
        dreiecke = [f.text.split() for f in surf.iter(NS + "F")]
        flaechen.append((layer, punkte, dreiecke))
    return flaechen


def gruppe(code, wert) -> str:
    return f"{code}\n{wert}\n"


def schreibe_dxf(datei: Path, flaechen: list) -> int:
    """DXF R12 mit Layertabelle und einer 3DFACE pro Dreieck."""
    teile = [gruppe(0, "SECTION"), gruppe(2, "HEADER"),
             gruppe(9, "$ACADVER"), gruppe(1, "AC1009"),
             gruppe(0, "ENDSEC"),
             gruppe(0, "SECTION"), gruppe(2, "TABLES"),
             gruppe(0, "TABLE"), gruppe(2, "LAYER"), gruppe(70, len(flaechen))]
    for layer, _, _ in flaechen:
        teile += [gruppe(0, "LAYER"), gruppe(2, layer), gruppe(70, 0),
                  gruppe(62, FARBE.get(layer, 7)), gruppe(6, "CONTINUOUS")]
    teile += [gruppe(0, "ENDTAB"), gruppe(0, "ENDSEC"),
              gruppe(0, "SECTION"), gruppe(2, "ENTITIES")]
    anzahl = 0
    for layer, punkte, dreiecke in flaechen:
        for f in dreiecke:
            a, b, c = (punkte[i] for i in f[:3])
            ecken = (a, b, c, c)          # 3DFACE: vierte Ecke = dritte Ecke
            teile.append(gruppe(0, "3DFACE") + gruppe(8, layer))
            for k, (x, y, z) in enumerate(ecken):
                teile.append(gruppe(10 + k, f"{x:.3f}") + gruppe(20 + k, f"{y:.3f}") + gruppe(30 + k, f"{z:.3f}"))
            anzahl += 1
    teile += [gruppe(0, "ENDSEC"), gruppe(0, "EOF")]
    datei.write_text("".join(teile), encoding="ascii")
    return anzahl


def main():
    ap = argparse.ArgumentParser(description="Behördenmodell (LandXML) als DXF R12 mit 3D-Flächen")
    ap.add_argument("eingabe", type=Path, help="LandXML-Datei von behoerdenmodell.py")
    ap.add_argument("--ausgabe", type=Path, help="DXF-Datei (Standard: gleicher Name mit .dxf)")
    arg = ap.parse_args()
    ziel = arg.ausgabe or arg.eingabe.with_suffix(".dxf")
    flaechen = lese_flaechen(arg.eingabe)
    if not flaechen:
        sys.exit("Keine Surface in der LandXML-Datei gefunden.")
    n = schreibe_dxf(ziel, flaechen)
    for layer, punkte, dreiecke in flaechen:
        print(f"{layer}: {len(punkte)} Punkte, {len(dreiecke)} Dreiecke")
    print(f"{n} 3D-Flächen geschrieben: {ziel}")


if __name__ == "__main__":
    main()
