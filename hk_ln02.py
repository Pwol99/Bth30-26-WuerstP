from pathlib import Path

import ezdxf

KORREKTUR_LN02 = -3.26

quelle = Path(input("Ordner mit den 3D-HK: ").strip().strip('"'))
plaene = sorted(quelle.glob("*_3d.dxf"))
for i, p in enumerate(plaene, 1):
    print(f"{i:3}  {p.stem[:-3]}")
nummern = input("Pläne im alten Horizont (Nummern mit Leerzeichen): ").replace(",", " ").split()
aus = Path(input("Zielordner (Enter = 3D-HK-LN02 daneben): ").strip().strip('"') or quelle.parent / "3D-HK-LN02")
aus.mkdir(parents=True, exist_ok=True)
for dxf in (plaene[int(n) - 1] for n in nummern):
    doc = ezdxf.readfile(dxf)
    linien = doc.modelspace().query('POLYLINE LWPOLYLINE[layer!="OHNE_HOEHE"]')
    for e in linien:
        e.translate(0, 0, KORREKTUR_LN02)
    doc.saveas(aus / dxf.name)
    print(f"{dxf.stem[:-3]}: {len(linien)} Linien {KORREKTUR_LN02:+.2f} m -> {aus}")
