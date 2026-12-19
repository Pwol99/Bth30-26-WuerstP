"""Vergleich: Behördenmodell automatisch gegen manuell (Kap. 6.6).

Aufruf:
    python vergleich_auto_manuell.py vergleich.yaml

Vergleicht pro Gebiet
  - die Fläche mitte: Anteil des Analyseperimeters, auf dem die automatische Fläche mitte im manuellen
    Band liegt (|auto - manuell| <= U), und Anteil, auf dem sich die beiden Bänder überlappen (<= 2U),
  - die Herkunft der Zellen,
  - NMAD pro Plan in der Kontrollfläche,
  - die Höhe jeder automatisch bewerteten Höhenkurve mit der manuell bewerteten Linie an derselben Lage.
Ausgabe: vergleich_<gebiet>.csv und eine Zusammenfassung vergleich_auto_manuell.csv.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.spatial import cKDTree

HIER = Path(__file__).absolute().parent
sys.path.insert(0, str(HIER))
import behoerdenmodell as bm   # noqa: E402
import hk_hoehen as hh         # noqa: E402

HIST = {3, 4, 5}               # Klassen mit historischer Grundlage (behoerdenmodell.py)


def lese_asc(datei: Path):
    return bm.lese_raster(datei)[0]


def lese_csv(datei: Path) -> list:
    text = datei.read_text(encoding="utf-8-sig")
    return list(csv.DictReader(text.splitlines(), delimiter=";"))


def zahl(t):
    try:
        return float(str(t).replace(",", "."))
    except ValueError:
        return float("nan")


def linien_3d(datei: Path, layer=None) -> list:
    import ezdxf
    aus = []
    for ent in ezdxf.readfile(datei).modelspace():
        if layer and ent.dxf.layer != layer:
            continue
        if ent.dxftype() == "POLYLINE":
            p = np.array([tuple(v.dxf.location)[:3] for v in ent.vertices], float)
        elif ent.dxftype() == "LWPOLYLINE":
            p = np.array(ent.get_points("xy"), float)
            p = np.column_stack([p, np.full(len(p), float(ent.dxf.elevation.z))])
        else:
            continue
        if len(p) >= 2:
            aus.append(p)
    return aus


def linienvergleich(auto: list, manuell: list, perimeter_box, e: float):
    """Länge der automatisch bewerteten Linien mit manuellem Partner (Abstand <= 1,5 m) nach Höhendifferenz."""
    if not auto or not manuell:
        return None
    mp, mz = [], []
    for m in manuell:
        xy = hh.abtasten([m[:, :2]], 0.5)[0]
        mp.append(xy); mz.append(np.full(len(xy), np.median(m[:, 2])))
    baum = cKDTree(np.vstack(mp)); mz = np.concatenate(mz)
    e_l, n_u, e_r, n_o = perimeter_box
    summe = {"gleich": 0.0, "eine Äquidistanz": 0.0, "halbe Äquidistanz": 0.0, "mehr": 0.0, "ohne Partner": 0.0}
    for p in auto:
        xy = hh.abtasten([p[:, :2]], 1.0)[0]
        xy = xy[(xy[:, 0] >= e_l) & (xy[:, 0] <= e_r) & (xy[:, 1] >= n_u) & (xy[:, 1] <= n_o)]
        if len(xy) == 0:
            continue
        dist, j = baum.query(xy)
        ok = dist <= 1.5
        if ok.mean() < 0.5:
            summe["ohne Partner"] += len(xy)
            continue
        dz = abs(p[0, 2] - np.median(mz[j[ok]]))
        k = ("gleich" if dz < 0.01 else "halbe Äquidistanz" if abs(dz - e / 2) < 0.01
             else "eine Äquidistanz" if abs(dz - e) < 0.01 else "mehr")
        summe[k] += len(xy)
    return summe


def vergleiche(g: dict, basis: Path):
    name = g["gebiet"]
    a_dir, m_dir = bm.pfad(basis, g["auto"]) / "details", bm.pfad(basis, g["manuell"])
    U = float(g.get("band", 0.6))
    out = {"Gebiet": name}

    # Raster
    ma, aa = {}, {}
    for k in ("mitte", "herkunft"):
        ma[k] = lese_asc(m_dir / f"{name}_{k}.asc"); aa[k] = lese_asc(a_dir / f"{name}_{k}.asc")
    beide = np.isfinite(ma["mitte"]) & np.isfinite(aa["mitte"])
    d = (aa["mitte"] - ma["mitte"])[beide]
    hist_m = np.isin(ma["herkunft"], list(HIST)); hist_a = np.isin(aa["herkunft"], list(HIST))
    zelle = 0.25
    out["Perimeter [m2]"] = float(beide.sum() * zelle)
    out["historisch manuell [%]"] = 100 * float((hist_m & beide).sum() / beide.sum())
    out["historisch auto [%]"] = 100 * float((hist_a & beide).sum() / beide.sum())
    out["Median mitte auto - manuell [m]"] = float(np.median(d))
    out["NMAD mitte [m]"] = float(1.4826 * np.median(np.abs(d - np.median(d))))
    out["mitte auto im manuellen Band, |d| <= U [%]"] = 100 * float((np.abs(d) <= U).mean())
    out["Bänder überlappen, |d| <= 2U [%]"] = 100 * float((np.abs(d) <= 2 * U).mean())
    m = (hist_m | hist_a)[beide]
    out["historische Zellen: |d| <= U [%]"] = 100 * float((np.abs(d[m]) <= U).mean()) if m.any() else float("nan")
    out["historische Zellen: NMAD [m]"] = float(1.4826 * np.median(np.abs(d[m] - np.median(d[m])))) if m.any() else float("nan")
    out["historische Zellen: P95 |d| [m]"] = float(np.percentile(np.abs(d[m]), 95)) if m.any() else float("nan")

    # Pläne
    pm = {z["Plan"]: z for z in lese_csv(m_dir / f"{name}_plaene.csv")}
    pa = {z["Plan"]: z for z in lese_csv(a_dir / f"{name}_plaene.csv")}
    ap = {z["Plan"]: z for z in lese_csv(a_dir / f"{name}_auto_plaene.csv")}
    zeilen = []
    for nr in pm:
        zm, za, zp = pm[nr], pa.get(nr, {}), ap.get(nr, {})
        zeilen.append([nr, zm["Modell"], zahl(zm["NMAD [m]"]), zm["Herkunft NMAD"], zahl(za.get("NMAD [m]", "nan")),
                       za.get("Herkunft NMAD", ""), zm["Rolle"], za.get("Rolle", ""), zahl(zp.get("Äquidistanz [m]", "nan")),
                       zp.get("Horizont", ""), zahl(zp.get("mit Höhe [%]", "nan"))])
    kontroll = [(z[2], z[4]) for z in zeilen if z[3] == "Kontrollfläche" and z[5] == "Kontrollfläche"]
    out["Median NMAD Kontrollfläche manuell [m]"] = float(np.median([k[0] for k in kontroll])) if kontroll else float("nan")
    out["Median NMAD Kontrollfläche auto [m]"] = float(np.median([k[1] for k in kontroll])) if kontroll else float("nan")

    # Linien
    if g.get("manuell_hk"):
        per = np.vstack(bm.lese_polygone(g["perimeter"], basis))
        box = (per[:, 0].min(), per[:, 1].min(), per[:, 0].max(), per[:, 1].max())
        summe = {}
        for z in g["linien"]:
            nr, auto_datei, man_datei = str(z[0]), z[1], z[2]
            e = zahl(ap.get(nr, {}).get("Äquidistanz [m]", "nan"))
            if not np.isfinite(e):
                continue
            s = linienvergleich(linien_3d(a_dir / "hk_3d" / f"{auto_datei}_3d.dxf", "HOEHENKURVEN_AUTO"),
                                linien_3d(bm.pfad(basis, g["manuell_hk"]) / f"{man_datei}_3d.dxf"), box, e)
            if s:
                for k, v in s.items():
                    summe[k] = summe.get(k, 0) + v
                mit = sum(v for k, v in s.items() if k != "ohne Partner")
                for zz in zeilen:
                    if zz[0] == nr:
                        zz.append(100 * s["gleich"] / mit if mit else float("nan"))
        mit = sum(v for k, v in summe.items() if k != "ohne Partner")
        for k, v in summe.items():
            if k != "ohne Partner":
                out[f"Linien {k} [% Länge]"] = 100 * v / mit if mit else float("nan")
        out["Linien verglichen [m]"] = mit
    bm.schreibe_csv(a_dir / f"vergleich_{name}.csv",
                    ["Plan", "Modell", "NMAD manuell [m]", "Herkunft", "NMAD auto [m]", "Herkunft auto", "Rolle manuell",
                     "Rolle auto", "Äquidistanz auto [m]", "Horizont auto", "Linien mit Höhe [%]",
                     "Linien gleich wie manuell [%]"], zeilen)
    return out


def main():
    datei = Path(sys.argv[1]).absolute()
    kfg = yaml.safe_load(datei.read_text(encoding="utf-8"))
    alle = [vergleiche(g, datei.parent) for g in kfg["gebiete"]]
    schluessel = list(dict.fromkeys(k for o in alle for k in o))
    ziel = bm.pfad(datei.parent, kfg.get("ausgabe", "vergleich_auto_manuell.csv"))
    bm.schreibe_csv(ziel, ["Kennzahl"] + [o["Gebiet"] for o in alle],
                    [[k] + [o.get(k, "") for o in alle] for k in schluessel if k != "Gebiet"])
    for k in schluessel:
        print(f"{k:<45}" + "".join(f"{o.get(k, ''):>18.3f}" if isinstance(o.get(k), float) else f"{str(o.get(k, '')):>18}" for o in alle))


if __name__ == "__main__":
    main()
