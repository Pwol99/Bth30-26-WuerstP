"""Behördenmodell vollautomatisch: AV, DTM 2024 und Planscans -> massgebendes Terrain als Band.

Bachelor-Thesis BTh 30/2026 «gewachsenes Terrain», Kap. 5.8 und 6.6.

Aufruf:
    python auto_behoerdenmodell.py auto_hinderrain.yaml [auto_allewinde.yaml ...]

Ergebnis pro Gebiet (Ordner ausgabe):
    <Gebiet>_Behoerdenmodell.xml   LandXML 1.2, drei TIN: unten, mitte, oben (LV95, LN02)
    <Gebiet>_Behoerdenmodell.ifc   IFC 4.3, dieselben drei TIN als IfcGeographicElement TERRAIN
    Unterordner details: Zwischenergebnisse und Kontrollen

Ablauf pro Gebiet, ohne Handarbeit:
    1 Höhenkurven aus jedem Planscan (hoehenkurven.py). Liegt das 2D-DXF schon vor, wird es verwendet.
      Koten aus jedem Planscan per Texterkennung (koten.py, Zwischenspeicher details/texterkennung).
      Pläne ohne eigene Koten erhalten die Koten der übrigen Pläne vor Baubeginn.
    2 Kopien: Pläne, deren Höhenkurven in der Lage übereinstimmen (Median < 0,5 m).
    3 Höhe pro Linie (hk_hoehen.py), alle Pläne gemeinsam: Anker im DTM 2024 (Kontrollflächen bevorzugt),
      in verändertem Gelände aus den Koten, Abzählen über die Nachbarlinien, gleiche Linien in Kopien,
      Äquidistanz und Horizont aus den Daten.
    4 Geländemodell (TIN) pro Plan aus den Linien mit Höhe, LandXML mit allen Plänen und dem DTM 2024.
    5 behoerdenmodell.py mit derselben Prioritätsregel wie in Kap. 5.8.
    6 Band unten, mitte, oben als LandXML (TIN) und IFC 4.3.

Eingaben (Konfiguration YAML, Pfade relativ zur YAML-Datei):
    perimeter        Analyseperimeter (DXF-Layer oder GeoJSON)
    av               gebaeude, strassen, kontrollflaechen (wie behoerdenmodell.py)
    dtm              {landxml: datei, flaeche: name} oder {raster: datei.tif/.asc}
    plaene.scans     Ordner mit den Planscans (TIF + World-File .tfwx/.tfw, LV95)
    plaene.hk_2d     Ordner für die 2D-Höhenkurven (wird erzeugt)
    plaene.texterkennung  Ordner für die Texterkennung (optional, sonst details/texterkennung)
    plaene.tabelle   CSV: modell; datei; plan_nr; plantyp; zeitstand; nach_baubeginn
                     optional: aequidistanz; horizont (alt/neu). Leer = aus den Daten.
    profile, parameter   wie behoerdenmodell.py. Baugesuche werden nicht verwendet.

Abhängigkeiten: numpy, scipy, matplotlib, pyyaml, ezdxf, tifffile, ifcopenshell, rapidocr-onnxruntime;
für Schritt 1 zusätzlich die Pakete von hoehenkurven.py (opencv, rasterio, fiona, shapely, scikit-image).
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import math
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage
from scipy.spatial import Delaunay

HIER = Path(__file__).absolute().parent
sys.path.insert(0, str(HIER))
import behoerdenmodell as bm          # noqa: E402  (Schritt 5, unverändert)
import hk_hoehen as hh                # noqa: E402  (Schritt 3)
import koten as ko                    # noqa: E402  (Schritt 1, Koten)

VERSION = "3.0"

STANDARD = {
    "rand": 30.0,              # m, Bearbeitungsgebiet = Perimeter + Rand
    "raster_dtm": 0.5,         # m, Gitter des DTM für die Höhenzuweisung
    "gebaeude_puffer": 3.0,    # m, Anker nur ausserhalb Gebäude + Puffer
    "tin_abtastung": 2.0,      # m, Punktabstand der Linien im TIN
    "tin_max_kante": 20.0,     # m, längere Dreieckskanten überbrücken Lücken ohne Linien (Modellgrenze)
    "hk_prozesse": 2,          # Schritt 1: so viele Pläne gleichzeitig
    "kopie_lage": 0.5,         # m, Kopien: Linien im Median näher als dieser Wert ...
    "kopie_anteil": 0.5,       # ... und mindestens dieser Anteil der Punkte näher
    "kopie_min_punkte": 200,   # gemeinsame Punkte (1 m Abstand) für den Vergleich
    "export_raster": 1.0,      # m, Maschenweite der TIN im Ergebnis
    "koten": True,             # Koten aus den Planscans verwenden
    "koten_jahre": 100.0,      # Pläne ohne eigene Koten: Koten der Pläne mit Zeitstand innerhalb dieser Spanne
    "koten_min_eigen": 10,     # so viele Koten gelten als eigene Koten des Plans
}


def melde(*t):
    print(*t, flush=True)


# --------------------------------------------------------------------------- Eingaben
def lese_tabelle(datei: Path) -> list:
    text = datei.read_text(encoding="utf-8-sig")
    trenner = ";" if text.count(";") >= text.count(",") else ","
    aus = []
    for z in csv.DictReader(text.splitlines(), delimiter=trenner):
        z = {k.strip().lower(): (v or "").strip() for k, v in z.items() if k}
        if z.get("modell") and z.get("datei"):
            aus.append(z)
    return aus


def horizont_aus_zeitstand(zeitstand: str):
    """Vor 1910 alter Horizont, ab 1910 neuer (LN02). Ohne Jahr: None (aus den Ankern)."""
    t = zeitstand.lower()
    jahre = [int(x) for x in "".join(c if c.isdigit() else " " for c in t).split() if len(x) == 4]
    if not jahre:
        return None
    if "vor" in t:
        return "alt" if min(jahre) <= hh.HORIZONT_WECHSEL else None
    return "alt" if max(jahre) < hh.HORIZONT_WECHSEL else "neu"


def lese_linien_2d(datei: Path) -> list:
    import ezdxf
    doc = ezdxf.readfile(datei)
    linien = []
    for ent in doc.modelspace():
        if ent.dxftype() == "LWPOLYLINE":
            p = np.array(ent.get_points("xy"), float)
        elif ent.dxftype() == "POLYLINE":
            p = np.array([tuple(v.dxf.location)[:2] for v in ent.vertices], float)
        else:
            continue
        if len(p) >= 2:
            linien.append(p)
    return linien


def zuschneiden(linien: list, box) -> list:
    """Linienstücke innerhalb des Bearbeitungsgebiets."""
    e_l, n_u, e_r, n_o = box
    aus = []
    for p in linien:
        m = (p[:, 0] >= e_l) & (p[:, 0] <= e_r) & (p[:, 1] >= n_u) & (p[:, 1] <= n_o)
        idx = np.where(m)[0]
        for teil in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1):
            if len(teil) >= 2:
                aus.append(p[teil])
    return aus


# --------------------------------------------------------------------------- Schritt 1
def _pfad_setzen(ordner: str):
    """Für die Teilprozesse: Ordner von hoehenkurven.py importierbar machen."""
    if ordner not in sys.path:
        sys.path.insert(0, ordner)


def _erfasse(scan: str, ziel: str) -> str:
    import hoehenkurven
    return hoehenkurven.verarbeite(Path(scan), Path(ziel))


def schritt1(kfg, basis, plaene, par):
    scans = bm.pfad(basis, kfg["plaene"]["scans"])
    hk2d = bm.pfad(basis, kfg["plaene"]["hk_2d"])
    hk2d.mkdir(parents=True, exist_ok=True)
    fehlend = [p for p in plaene if not (hk2d / f"{p['datei']}.dxf").exists()]
    melde(f"  1 Höhenkurven: {len(plaene) - len(fehlend)} vorhanden, {len(fehlend)} zu erfassen")
    if fehlend:
        modul = bm.pfad(basis, kfg.get("hoehenkurven_py", str(HIER / "hoehenkurven.py")))
        _pfad_setzen(str(modul.parent))
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=max(1, int(par["hk_prozesse"])), initializer=_pfad_setzen,
                                 initargs=(str(modul.parent),)) as ex:
            for text in ex.map(_erfasse, [str(scans / f"{p['datei']}.tif") for p in fehlend],
                               [str(hk2d)] * len(fehlend)):
                melde("    " + text.replace("\n", "\n    "))
    return hk2d


# --------------------------------------------------------------------------- DTM und Masken
def dtm_gitter(kfg, basis, box, zs, tins_dtm):
    e_l, n_u, e_r, n_o = box
    sp, ze = int(round((e_r - e_l) / zs)), int(round((n_o - n_u) / zs))
    E, N = np.meshgrid(e_l + (np.arange(sp) + 0.5) * zs, n_o - (np.arange(ze) + 0.5) * zs)
    git = {"E": E, "N": N, "e_links": e_l, "n_oben": n_o, "raster": zs}
    d = kfg["dtm"]
    if "landxml" in d:
        z = bm.tin_auf_gitter(tins_dtm[d["flaeche"]], git)
    else:
        z = bm.raster_auf_gitter(bm.lese_raster(bm.pfad(basis, d["raster"])), git)
    return z, git


# --------------------------------------------------------------------------- Schritt 3
def tin_aus_linien(linien_3d: list, par):
    """Delaunay über die Linienpunkte. Die Modellgrenze folgt den äussersten Linien: Randdreiecke mit einer
    Aussenkante länger als tin_max_kante werden von aussen her entfernt."""
    pkt = []
    for p in linien_3d:
        xy, _, _ = hh.abtasten([p[:, :2]], par["tin_abtastung"])
        if len(xy):
            pkt.append(np.column_stack([xy, np.full(len(xy), p[0, 2])]))
    if not pkt:
        return None
    P = np.vstack(pkt)
    _, eindeutig = np.unique(np.round(P[:, :2], 2), axis=0, return_index=True)
    P = P[np.sort(eindeutig)]
    if len(P) < 3:
        return None
    dl = Delaunay(P[:, :2])
    tri, nachbar = dl.simplices, dl.neighbors.copy()

    def kante(t, i):                               # Kante i liegt gegenüber Ecke i
        a, b = P[tri[t, (i + 1) % 3], :2], P[tri[t, (i + 2) % 3], :2]
        return float(np.hypot(*(a - b)))
    weg = np.zeros(len(tri), bool)
    stapel = [t for t in range(len(tri)) if (nachbar[t] == -1).any()]
    while stapel:
        t = stapel.pop()
        if not weg[t] and any(nachbar[t, i] == -1 and kante(t, i) > par["tin_max_kante"] for i in range(3)):
            weg[t] = True
            for i in range(3):
                n = nachbar[t, i]
                if n >= 0:
                    nachbar[n, list(nachbar[n]).index(t)] = -1
                    stapel.append(n)
    return P[:, 0], P[:, 1], P[:, 2], tri[~weg]


def schreibe_landxml(datei: Path, flaechen: dict):
    """LandXML 1.2, Punkte als Nord Ost Höhe."""
    with open(datei, "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0" encoding="UTF-8"?>\n')
        f.write('<LandXML xmlns="http://www.landxml.org/schema/LandXML-1.2" version="1.2" '
                f'date="{dt.date.today()}" time="{dt.datetime.now():%H:%M:%S}">\n')
        f.write('  <Units><Metric linearUnit="meter" areaUnit="squareMeter" volumeUnit="cubicMeter"/></Units>\n')
        f.write('  <Application name="auto_behoerdenmodell.py" version="' + VERSION + '"/>\n  <Surfaces>\n')
        for name, (e, n, z, tri) in flaechen.items():
            f.write(f'    <Surface name="{name}">\n      <Definition surfType="TIN">\n        <Pnts>\n')
            for i in range(len(e)):
                f.write(f'          <P id="{i + 1}">{n[i]:.3f} {e[i]:.3f} {z[i]:.3f}</P>\n')
            f.write('        </Pnts>\n        <Faces>\n')
            for t in tri:
                f.write(f'          <F>{t[0] + 1} {t[1] + 1} {t[2] + 1}</F>\n')
            f.write('        </Faces>\n      </Definition>\n    </Surface>\n')
        f.write('  </Surfaces>\n</LandXML>\n')


def schreibe_dxf_3d(datei: Path, linien: list, erg: dict):
    import ezdxf
    doc = ezdxf.new("R2010")
    msp = doc.modelspace()
    doc.layers.add("HOEHENKURVEN_AUTO", color=3)
    doc.layers.add("OHNE_HOEHE", color=1)
    for p, h, hk in zip(linien, erg["hoehe"], erg["herkunft"]):
        if np.isfinite(h):
            msp.add_polyline3d([(x, y, h) for x, y in p[:, :2]], dxfattribs={"layer": "HOEHENKURVEN_AUTO"})
        else:
            msp.add_lwpolyline(p[:, :2], dxfattribs={"layer": "OHNE_HOEHE"})
    doc.saveas(datei)


def schreibe_csv(datei: Path, kopf: list, zeilen: list):
    bm.schreibe_csv(datei, kopf, zeilen)


# --------------------------------------------------------------------------- Kopien
RANG_PLANTYP = {"messtischplan": 0, "übersichtsplan": 1, "transparentfolie": 2}   # sonst 3 (abgeleitete Pläne)


def kopien_erkennen(punkte: dict, plaene: list, par) -> dict:
    """Zwei Pläne gelten als Kopie, wenn ihre Höhenkurven im Median weniger als kopie_lage auseinanderliegen
    und mindestens kopie_anteil der Punkte näher als kopie_lage liegen. Unabhängige Aufnahmen desselben
    Geländes weichen in der Lage um Meter ab (Höhenfehler / Gefälle). Kopie ist der abgeleitete Plan
    (Plantyp), bei gleichem Typ der jüngere, bei gleichem Zeitstand der mit weniger Linien."""
    from scipy.spatial import cKDTree
    info = {p["plan_nr"]: p for p in plaene if p["plan_nr"] in punkte}
    kopie_von, zeilen = {nr: [] for nr in info}, []
    nrs = list(info)
    for i, a in enumerate(nrs):
        for b in nrs[i + 1:]:
            pa, pb = punkte[a], punkte[b]
            da, _ = cKDTree(pb).query(pa); db, _ = cKDTree(pa).query(pb)
            q = np.r_[da[da < 10], db[db < 10]]
            if len(q) < par["kopie_min_punkte"]:
                continue
            med, anteil = float(np.median(q)), float((q < par["kopie_lage"]).mean())
            ist = med < par["kopie_lage"] and anteil >= par["kopie_anteil"]
            zeilen.append([a, b, len(q), med, 100 * anteil, "Kopie" if ist else ""])
            if ist:
                def ordnung(nr):
                    p = info[nr]
                    return (RANG_PLANTYP.get(p.get("plantyp", "").lower(), 3), bm.jahr(p.get("zeitstand", "")), -len(punkte[nr]))
                kopie, original = (a, b) if ordnung(a) > ordnung(b) else (b, a)
                kopie_von[kopie].append(original)
    return kopie_von, zeilen


# --------------------------------------------------------------------------- Schritt 1: Koten
def koten_zuordnen(kfg, basis, plaene, eingabe, gitter, box, det, gebiet, par):
    """Koten pro Plan aus den Scans (Texterkennung, zwischengespeichert), Pläne ohne eigene Koten erhalten die
    Koten der übrigen Pläne vor Baubeginn. Ergänzt eingabe um die Koten (LN02)."""
    scans = bm.pfad(basis, kfg["plaene"]["scans"])
    cache = bm.pfad(basis, kfg["plaene"]["texterkennung"]) if kfg["plaene"].get("texterkennung") else det / "texterkennung"
    ko_par = kfg.get("koten_parameter") or {}
    eigen, zeilen = {}, []
    for p, (l, e0, hor) in zip(plaene, eingabe):
        hv = hh.HORIZONT_ALT if hor == "alt" else 0.0
        try:
            tx = ko.texte(scans / f"{p['datei']}.tif", box, cache / f"{p['datei']}.json", ko_par)
        except Exception as fehler:                 # ohne Texterkennung: DTM-Anker wie bisher
            melde(f"    Koten Plan {p['plan_nr']}: Texterkennung nicht möglich ({fehler})")
            tx = None
        if not tx:
            continue
        kp = ko.punkte(tx, gitter.wert, ko_par, horizont_versatz=hv)
        if kp:
            eigen[p["plan_nr"]] = np.array([[k["x"], k["y"], k["h"] + hv] for k in kp])
            zeilen += [[p["plan_nr"], round(k["x"], 2), round(k["y"], 2), round(k["h"] + hv, 2), k["text"], k["format"],
                        round(k["res"], 2)] for k in kp]
    schreibe_csv(det / f"{gebiet}_koten.csv", ["Plan", "E", "N", "Höhe LN02 [m]", "Text", "Format", "Kote - DTM [m]"], zeilen)
    zuw = ko.zuordnen(plaene, eigen, bm.jahr, par["koten_jahre"], par["koten_min_eigen"])
    neu = []
    for p, (l, e0, hor) in zip(plaene, eingabe):
        K, quelle = zuw.get(p["plan_nr"], (None, ""))
        n_eigen = len(eigen.get(p["plan_nr"], []))
        if K is not None:
            melde(f"  1 Koten Plan {p['plan_nr']:>3}: {len(K):4d} ({quelle}{'' if quelle == 'eigene' else f', eigene {n_eigen}'})")
        neu.append((l, e0, hor, K))
    return neu


# --------------------------------------------------------------------------- Ablauf pro Gebiet
def berechne(konfig: Path):
    basis = konfig.absolute().parent
    kfg = yaml.safe_load(konfig.read_text(encoding="utf-8"))
    par = {**STANDARD, **(kfg.get("parameter") or {})}
    par_hh = {k: v for k, v in par.items() if k in hh.PARAMETER}
    gebiet = kfg.get("gebiet", konfig.stem)
    aus = bm.pfad(basis, kfg.get("ausgabe", f"ausgabe_auto/{gebiet}"))
    aus.mkdir(parents=True, exist_ok=True)
    melde(f"Behördenmodell automatisch {gebiet}, Skript {VERSION}")

    plaene = lese_tabelle(bm.pfad(basis, kfg["plaene"]["tabelle"]))
    hk2d = schritt1(kfg, basis, plaene, par)

    # Bearbeitungsgebiet, DTM, Gebäude
    perimeter = bm.lese_polygone(kfg["perimeter"], basis)
    alle = np.vstack(perimeter)
    zs, rand = float(par["raster_dtm"]), float(par["rand"])
    box = (math.floor((alle[:, 0].min() - rand) / zs) * zs, math.floor((alle[:, 1].min() - rand) / zs) * zs,
           math.ceil((alle[:, 0].max() + rand) / zs) * zs, math.ceil((alle[:, 1].max() + rand) / zs) * zs)
    tins_dtm = bm.lese_landxml(bm.pfad(basis, kfg["dtm"]["landxml"])) if "landxml" in kfg["dtm"] else {}
    z_dtm, git = dtm_gitter(kfg, basis, box, zs, tins_dtm)
    av = kfg.get("av", {})
    gebaeude = bm.rasterisiere(bm.lese_polygone(av.get("gebaeude"), basis), git)
    r = int(math.ceil(float(par["gebaeude_puffer"]) / zs))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    stabil = ~ndimage.binary_dilation(gebaeude, structure=(xx ** 2 + yy ** 2) <= r * r)
    kontrolle = bm.rasterisiere(bm.lese_polygone(av.get("kontrollflaechen"), basis), git) if av.get("kontrollflaechen") else None
    gitter = hh.Gitter(z_dtm, box[0], box[3], zs, stabil, kontrolle)
    melde(f"  Bearbeitungsgebiet {box[2] - box[0]:.0f} x {box[3] - box[1]:.0f} m, DTM {np.isfinite(z_dtm).mean() * 100:.0f} % belegt")

    # Schritt 2: Kopien, Schritt 3: Höhen aller Pläne gemeinsam
    det = aus / "details"
    (det / "hk_3d").mkdir(parents=True, exist_ok=True)
    flaechen, zeilen_plan, zeilen_linie, punkte, eingabe = {}, [], [], {}, []
    for p in plaene:
        linien = zuschneiden(lese_linien_2d(hk2d / f"{p['datei']}.dxf"), box)
        if linien:
            punkte[p["plan_nr"]] = hh.abtasten(linien, 1.0)[0]
        e_vor = float(p["aequidistanz"].replace(",", ".")) if p.get("aequidistanz") else None
        hor_vor = p.get("horizont") or horizont_aus_zeitstand(p.get("zeitstand", ""))
        eingabe.append((linien, e_vor, hor_vor))
    if par["koten"]:
        eingabe = koten_zuordnen(kfg, basis, plaene, eingabe, gitter, box, det, gebiet, par)
    kopie_von, zeilen_kopie = kopien_erkennen(punkte, plaene, par)
    schreibe_csv(det / f"{gebiet}_auto_kopien.csv",
                 ["Plan A", "Plan B", "Punkte", "Median Lageabstand [m]", f"Anteil < {par['kopie_lage']} m [%]", "Ergebnis"],
                 zeilen_kopie)
    for nr, orig in kopie_von.items():
        if orig:
            melde(f"  2 Kopie: Plan {nr} von {'/'.join(orig)}")
    ergebnisse, kreuz = hh.hoehen_zuweisen_gemeinsam(eingabe, gitter, par_hh)
    melde(f"  3 Höhen: {len(kreuz)} gleiche Linien in verschiedenen Plänen")
    for p, (linien, *_), erg in zip(plaene, eingabe, ergebnisse):
        if erg is None:
            melde(f"  {p['plan_nr']:>3} {p['modell']}: keine Linien im Gebiet")
            zeilen_plan.append([p["plan_nr"], p["modell"], 0, 0, 0] + [""] * 11)
            continue
        laenge = np.array([np.hypot(*np.diff(q, axis=0).T).sum() for q in linien])
        mit = np.isfinite(erg["hoehe"])
        h = Counter()
        for hk, L in zip(erg["herkunft"], laenge):
            h[hk] += L
        linien_3d = [np.column_stack([q, np.full(len(q), z)]) for q, z in zip(linien, erg["hoehe"]) if np.isfinite(z)]
        schreibe_dxf_3d(det / "hk_3d" / f"{p['datei']}_3d.dxf", linien, erg)
        tin = tin_aus_linien(linien_3d, par)
        if tin is not None and len(tin[3]):
            flaechen[p["modell"]] = tin
        L = laenge.sum()
        zeilen_plan.append([p["plan_nr"], p["modell"], len(linien), round(L), 100 * laenge[mit].sum() / L,
                            erg["aequidistanz"], erg["aequidistanz_roh"], erg["horizont"], erg["horizont_quelle"],
                            erg["versatz_beob"], 100 * h["Anker"] / L, 100 * h["Koten"] / L, 100 * h["Nachbarn"] / L,
                            100 * h["gleiche Linie"] / L, 100 * h["Zwischenkurve"] / L, 100 * (L - laenge[mit].sum()) / L])
        for i, q in enumerate(linien):
            zeilen_linie.append([p["plan_nr"], i + 1, round(laenge[i], 1), erg["hoehe"][i], erg["herkunft"][i],
                                 erg["anker"][i], int(erg["n_stabil"][i]), erg["quer"][i], erg["widerspruch"][i]])
        melde(f"  {p['plan_nr']:>3} {p['modell'][:32]:<32} {len(linien):4d} Linien, {100 * laenge[mit].sum() / L:5.1f} % mit Höhe, "
              f"Äquidistanz {erg['aequidistanz']:g} m (roh {erg['aequidistanz_roh']:.2f}), "
              f"Horizont {erg['horizont']} ({erg['horizont_quelle']})")
    schreibe_csv(det / f"{gebiet}_auto_plaene.csv",
                 ["Plan", "Modell", "Linien", "Länge [m]", "mit Höhe [%]", "Äquidistanz [m]", "Äquidistanz roh [m]",
                  "Horizont", "Horizont aus", "Versatz Anker [m]", "Anker DTM [%]", "Anker Koten [%]", "Nachbarn [%]", "gleiche Linie [%]",
                  "Zwischenkurven [%]", "ohne Höhe [%]"], zeilen_plan)
    schreibe_csv(det / f"{gebiet}_auto_linien.csv",
                 ["Plan", "Linie", "Länge [m]", "Höhe [m]", "Herkunft", "Anker DTM [m]", "Punkte Anker",
                  "quer zum Gefälle", "Widerspruch"], zeilen_linie)

    # Schritt 4: LandXML mit Plänen und DTM
    if "landxml" in kfg["dtm"]:
        flaechen["DTM 2024"] = tins_dtm[kfg["dtm"]["flaeche"]]
        referenz = {"landxml_flaeche": "DTM 2024"}
    else:
        referenz = {"raster": kfg["dtm"]["raster"]}
    xml = det / f"{gebiet}_auto_modelle.xml"
    schreibe_landxml(xml, flaechen)
    melde(f"  4 LandXML: {len(flaechen)} Flächen -> details/{xml.name}")

    # Schritt 5: behoerdenmodell.py
    tab = det / f"{gebiet}_auto_plantabelle.csv"
    with open(tab, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(["modell", "plan_nr", "plantyp", "zeitstand", "kopie_von", "nach_baubeginn", "nmad"])
        for p in plaene:
            if p["modell"] in flaechen:
                w.writerow([p["modell"], p["plan_nr"], p.get("plantyp", ""), p.get("zeitstand", ""),
                            "/".join(kopie_von.get(p["plan_nr"], [])), p.get("nach_baubeginn", ""), ""])
    bm_par = {k: v for k, v in par.items() if k in bm.STANDARD_PARAMETER}
    bm_par["kopien_automatisch"] = False          # Kopien kommen aus dem Lagevergleich

    def rel(eintrag):                              # Pfade relativ zum Ordner details
        return os.path.relpath(bm.pfad(basis, eintrag), det)
    if "raster" in referenz:
        referenz = {"raster": rel(kfg["dtm"]["raster"])}
    bm_kfg = {"gebiet": gebiet, "ausgabe": ".", "perimeter": {**kfg["perimeter"], "datei": rel(kfg["perimeter"]["datei"])},
              "landxml": [xml.name], "referenz": referenz, "plaene": tab.name,
              "av": {k: {**v, "datei": rel(v["datei"])} for k, v in kfg.get("av", {}).items()}, "parameter": bm_par}
    if kfg.get("profile"):
        bm_kfg["profile"] = kfg["profile"]
    bm_yaml = det / f"{gebiet}_auto_behoerdenmodell.yaml"
    bm_yaml.write_text(yaml.safe_dump(bm_kfg, allow_unicode=True, sort_keys=False), encoding="utf-8")
    melde("  5 Behördenmodell")
    bm.berechne(bm_yaml)

    # Schritt 6: Ergebnis als LandXML (TIN) und IFC 4.3
    U = ergebnis_schreiben(det, aus, gebiet, perimeter, par)
    melde(f"  6 Ergebnis: {gebiet}_Behoerdenmodell.xml und {gebiet}_Behoerdenmodell.ifc (U = {U:.2f} m)")

    with open(aus / f"{gebiet}_protokoll.txt", "w", encoding="utf-8") as f:
        f.write(f"Behördenmodell automatisch {gebiet}\nSkript auto_behoerdenmodell.py {VERSION}, "
                f"hk_hoehen.py, behoerdenmodell.py {bm.VERSION}\nBerechnet am {dt.datetime.now():%d.%m.%Y %H:%M}\n"
                f"Konfiguration: {konfig.name}\nBand U = {U:.2f} m\n\nParameter\n")
        for k, v in {**hh.PARAMETER, **par}.items():
            f.write(f"  {k}: {v}\n")
    return aus


# --------------------------------------------------------------------------- Schritt 6
def _band(det: Path, gebiet: str) -> float:
    for z in (det / f"{gebiet}_protokoll.txt").read_text(encoding="utf-8").splitlines():
        if z.startswith("Band:") and "U =" in z:
            return float(z.split("U =")[1].split("m")[0].strip().replace(",", "."))
    raise ValueError("Band U nicht im Protokoll von behoerdenmodell.py")


def gitter_tin(werte: np.ndarray, e_links: float, n_oben: float, zs: float):
    """Regelmässiges TIN aus einem Raster: Punkte in den Maschenmitten, zwei Dreiecke pro Masche,
    im Gegenuhrzeigersinn von oben gesehen. Rückgabe: E, N, Z, Dreiecke (0-basiert)."""
    n_z, n_s = werte.shape
    nr = -np.ones(werte.shape, int)
    ok = np.isfinite(werte)
    nr[ok] = np.arange(ok.sum())
    ii, jj = np.nonzero(ok)
    E = e_links + (jj + 0.5) * zs; N = n_oben - (ii + 0.5) * zs; Z = werte[ok]
    a, b, c, d = nr[:-1, :-1], nr[:-1, 1:], nr[1:, :-1], nr[1:, 1:]   # a b / c d, Zeilen nach Süden
    alle = (a >= 0) & (b >= 0) & (c >= 0) & (d >= 0)
    t1 = np.column_stack([a[alle], c[alle], b[alle]])                  # oben links, unten links, oben rechts
    t2 = np.column_stack([b[alle], c[alle], d[alle]])
    return E, N, Z, np.vstack([t1, t2])


def ergebnis_schreiben(det: Path, aus: Path, gebiet: str, perimeter, par) -> float:
    """Band unten, mitte, oben als LandXML 1.2 (TIN) und IFC 4.3 (IfcTriangulatedIrregularNetwork)."""
    U = _band(det, gebiet)
    werte = {}
    for name in ("unten", "mitte", "oben"):
        z, e_l, n_o, zs = bm.lese_raster(det / f"{gebiet}_{name}.asc")
        f = max(1, int(round(float(par["export_raster"]) / zs)))
        werte[name] = gitter_tin(bm.blockmittel(z, f), e_l, n_o, zs * f)
    beschreibung = {"unten": f"mitte - U, U = {U:.2f} m", "mitte": "massgebendes Terrain nach Kap. 5.8",
                    "oben": f"mitte + U, U = {U:.2f} m"}

    # LandXML
    with open(aus / f"{gebiet}_Behoerdenmodell.xml", "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0" encoding="UTF-8"?>\n')
        f.write('<LandXML xmlns="http://www.landxml.org/schema/LandXML-1.2" version="1.2" '
                f'date="{dt.date.today()}" time="{dt.datetime.now():%H:%M:%S}">\n')
        f.write('  <Units><Metric linearUnit="meter" areaUnit="squareMeter" volumeUnit="cubicMeter" '
                'angularUnit="decimal degrees"/></Units>\n')
        f.write('  <CoordinateSystem name="CH1903+ / LV95" epsgCode="2056" horizontalDatum="CH1903+" '
                'verticalDatum="LN02" desc="Lage LV95 (EPSG:2056), Höhen LN02 (EPSG:5728)"/>\n')
        f.write(f'  <Project name="Behördenmodell {gebiet}" desc="massgebendes Terrain als Band, Band U = {U:.2f} m"/>\n')
        f.write(f'  <Application name="auto_behoerdenmodell.py" version="{VERSION}" '
                'desc="Bachelor-Thesis BTh 30/2026 gewachsenes Terrain, FHNW"/>\n')
        f.write(f'  <Surfaces name="Behördenmodell {gebiet}">\n')
        for name, (E, N, Z, T) in werte.items():
            f.write(f'    <Surface name="{gebiet} {name}" desc="{beschreibung[name]}">\n'
                    '      <Definition surfType="TIN">\n        <Pnts>\n')
            f.writelines(f'          <P id="{i + 1}">{n:.3f} {e:.3f} {z:.3f}</P>\n' for i, (e, n, z) in enumerate(zip(E, N, Z)))
            f.write('        </Pnts>\n        <Faces>\n')
            f.writelines(f'          <F>{a + 1} {b + 1} {c + 1}</F>\n' for a, b, c in T)
            f.write('        </Faces>\n      </Definition>\n    </Surface>\n')
        f.write('  </Surfaces>\n</LandXML>\n')

    # IFC 4.3
    import ifcopenshell
    import ifcopenshell.guid
    ifc = ifcopenshell.file(schema="IFC4X3_ADD2")
    neu = lambda typ, **kw: ifc.create_entity(typ, **kw)
    gid = ifcopenshell.guid.new
    alle_e = np.concatenate([w[0] for w in werte.values()]); alle_n = np.concatenate([w[1] for w in werte.values()])
    e0, n0 = math.floor(alle_e.min() / 100) * 100, math.floor(alle_n.min() / 100) * 100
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
    farben = {"unten": (0.30, 0.45, 0.85), "mitte": (0.20, 0.60, 0.25), "oben": (0.85, 0.35, 0.30)}
    elemente = []
    for name, (E, N, Z, T) in werte.items():
        punkte = neu("IfcCartesianPointList3D",
                     CoordList=[(float(e - e0), float(n - n0), float(z)) for e, n, z in zip(E, N, Z)])
        tin = neu("IfcTriangulatedIrregularNetwork", Coordinates=punkte, Closed=False,
                  CoordIndex=[(int(a) + 1, int(b) + 1, int(c) + 1) for a, b, c in T], Flags=[0] * len(T))
        stil = neu("IfcSurfaceStyle", Name=name, Side="BOTH", Styles=[neu(
            "IfcSurfaceStyleShading", SurfaceColour=neu("IfcColourRgb", Red=farben[name][0], Green=farben[name][1],
                                                        Blue=farben[name][2]),
            Transparency=0.0 if name == "mitte" else 0.6)])
        neu("IfcStyledItem", Item=tin, Styles=[stil])
        form = neu("IfcProductDefinitionShape", Representations=[neu(
            "IfcShapeRepresentation", ContextOfItems=koerper, RepresentationIdentifier="Body",
            RepresentationType="Tessellation", Items=[tin])])
        el = neu("IfcGeographicElement", GlobalId=gid(), Name=f"{gebiet} {name}", Description=beschreibung[name],
                 ObjectPlacement=neu("IfcLocalPlacement", PlacementRelTo=lage_site, RelativePlacement=ursprung),
                 Representation=form, PredefinedType="TERRAIN")
        pset = neu("IfcPropertySet", GlobalId=gid(), Name="BTh30_Behoerdenmodell", HasProperties=[
            neu("IfcPropertySingleValue", Name="Flaeche", NominalValue=ifc.create_entity("IfcLabel", name)),
            neu("IfcPropertySingleValue", Name="BandU", NominalValue=ifc.create_entity("IfcLengthMeasure", float(U))),
            neu("IfcPropertySingleValue", Name="Hoehenbezug", NominalValue=ifc.create_entity("IfcLabel", "LN02")),
            neu("IfcPropertySingleValue", Name="Lagebezug", NominalValue=ifc.create_entity("IfcLabel", "LV95 EPSG:2056")),
            neu("IfcPropertySingleValue", Name="Quelle", NominalValue=ifc.create_entity(
                "IfcText", "historische Pläne, AV, DTM 2024; auto_behoerdenmodell.py " + VERSION)),
            neu("IfcPropertySingleValue", Name="Berechnet", NominalValue=ifc.create_entity("IfcDate", dt.date.today().isoformat())),
        ])
        neu("IfcRelDefinesByProperties", GlobalId=gid(), RelatedObjects=[el], RelatingPropertyDefinition=pset)
        elemente.append(el)
    neu("IfcRelContainedInSpatialStructure", GlobalId=gid(), RelatedElements=elemente, RelatingStructure=site)
    ifc.header.file_description.description = ("ViewDefinition [ReferenceView]",)
    ifc.header.file_name.name = f"{gebiet}_Behoerdenmodell.ifc"
    ifc.header.file_name.organization = ("FHNW HABG, Bachelor-Thesis BTh 30/2026",)
    ifc.write(str(aus / f"{gebiet}_Behoerdenmodell.ifc"))
    return U


def main():
    ap = argparse.ArgumentParser(description="Behördenmodell vollautomatisch aus AV, DTM 2024 und Planscans")
    ap.add_argument("konfiguration", nargs="+", type=Path, help="YAML-Datei pro Gebiet")
    for k in ap.parse_args().konfiguration:
        berechne(k)


if __name__ == "__main__":
    main()
