# 3D-Höhenkurven vom alten Horizont (Repère Pierre du Niton 376.86 m) auf LN02 (373.60 m) umrechnen
from pathlib import Path

import ezdxf

# Höhendifferenz alter Horizont -> LN02 in m
KORREKTUR_LN02 = -3.26

# Ordner mit den 3D-HK abfragen (Anführungszeichen von "Als Pfad kopieren" entfernen)
quelle = Path(input("Ordner mit den 3D-HK: ").strip().strip('"'))

# Pläne auflisten und die Pläne im alten Horizont per Nummer auswählen
plaene = sorted(quelle.glob("*_3d.dxf"))
for i, p in enumerate(plaene, 1):
    print(f"{i:3}  {p.stem[:-3]}")
nummern = input("Pläne im alten Horizont (Nummern mit Leerzeichen): ").replace(",", " ").split()

# Zielordner abfragen, ohne Eingabe 3D-HK-LN02 neben dem Quellordner
aus = Path(input("Zielordner (Enter = 3D-HK-LN02 daneben): ").strip().strip('"') or quelle.parent / "3D-HK-LN02")
aus.mkdir(parents=True, exist_ok=True)

# Höhen der gewählten Pläne verschieben und speichern
for dxf in (plaene[int(n) - 1] for n in nummern):
    doc = ezdxf.readfile(dxf)
    # nur Linien mit Höhe, Layer OHNE_HOEHE bleibt unverändert
    linien = doc.modelspace().query('POLYLINE LWPOLYLINE[layer!="OHNE_HOEHE"]')
    for e in linien:
        e.translate(0, 0, KORREKTUR_LN02)
    doc.saveas(aus / dxf.name)
    print(f"{dxf.stem[:-3]}: {len(linien)} Linien {KORREKTUR_LN02:+.2f} m -> {aus}")
