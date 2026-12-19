#!/usr/bin/env python3
"""
Behördenmodell massgebendes Terrain als Band (unten, mitte, oben)

Bachelor-Thesis BTh 30/2026, Patrick Würsten, FHNW Institut Geomatik
Methode: Kap. 5.8, Ergebnisse: Kap. 6.6

Aufruf:
    python behoerdenmodell.py konfiguration.yaml

Das Skript kombiniert historische Geländemodelle (LandXML aus rmGeomatik)
mit dem aktuellen DTM nach einer festen Prioritätsregel und gibt das
massgebende Terrain als Band aus drei Flächen aus:
    unten = mitte - U
    mitte = beste Schätzung pro Rasterzelle
    oben  = mitte + U
U ist im ganzen Gebiet gleich (band: fest). Mit band_wert: auto gilt
U = k * Median der NMAD der unabhängigen Pläne mit Kontrollfläche,
aufgerundet auf band_runden. Zellen mit k * sigma > U werden gekennzeichnet.

Ab Version 1.2 springt die mittlere Fläche an den Grenzen der Regeln nicht
mehr, sondern geht über eine Übergangszone (Parameter uebergang, in m) stetig
über: Die Gewichte der Pläne laufen an ihrem Rand aus, unveränderte Flächen
gehen zum Rand hin in das historische Mittel über, und neben Strassen folgt
die Fläche zuerst der heutigen Strassenhöhe. Die Zuordnung der Zellen zu den
Regeln und die Genauigkeit sigma bleiben unverändert.

Alle Parameter stehen in der Konfigurationsdatei. Für ein neues Gebiet
genügen eine neue Konfiguration und eine neue Plantabelle.

Abhängigkeiten: numpy, scipy, matplotlib, pyyaml, ezdxf (für DXF),
tifffile (nur für DTM als GeoTIFF).
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import yaml
from matplotlib.path import Path as MPath
from scipy import ndimage

VERSION = "1.2"

# Klassen der Prioritätsregel (Kap. 5.8, Tabelle "Regeln")
K_STRASSE, K_UNVERAENDERT, K_MEHRERE, K_EIN_PLAN, K_ERSATZ, K_OHNE_HIST, K_KEINE = 1, 2, 3, 4, 5, 6, 0
KLASSEN = {
    K_STRASSE: "Strasse, DTM",
    K_UNVERAENDERT: "DTM, Terrain unverändert",
    K_MEHRERE: "historisch, Mittel aus mehreren Plänen",
    K_EIN_PLAN: "historisch, ein Plan",
    K_ERSATZ: "historisch, Ersatzgrundlage",
    K_OHNE_HIST: "DTM ohne historische Grundlage",
    K_KEINE: "keine Grundlage",
}

STANDARD_PARAMETER = {
    "raster": 0.5,                  # Maschenweite der Berechnung [m]
    "export_raster": 1.0,           # Maschenweite LandXML-Export [m]
    "gebaeude_puffer": 3.0,         # Abstand zu heutigen Gebäuden für Regel 2 [m]
    "schwelle_unveraendert": 0.5,   # Regel 2: |DTM - historisch| <= Schwelle [m], oder "auto"
    "nmad_ersatz": 0.5,             # Regel 4: Pläne mit NMAD > Wert nur als Ersatz [m]
    "k": 2.0,                       # Erweiterungsfaktor (2 = rund 95 %)
    "band": "fest",                 # fest: ein U für das ganze Gebiet; zelle: U = k * sigma pro Zelle
    "band_wert": "auto",            # U in m oder auto (k * Median NMAD, aufgerundet)
    "band_runden": 0.1,             # Rundung von U nach oben [m]
    "sigma_referenz": 0.10,         # Genauigkeit des DTM (1 sigma) [m]
    "min_kontrollflaeche": 100.0,   # Mindestfläche für eine eigene NMAD [m2]
    "kopie_nmad": 0.05,             # Kreuzvergleich: NMAD <= Wert gilt als Kopie [m]
    "kopien_automatisch": False,    # True: erkannte Kopien ohne Eintrag in der Plantabelle übernehmen
    "uebergang": 5.0,               # Breite der Übergangszonen an den Grenzen der Regeln [m], 0 = harte Grenzen
}


# --------------------------------------------------------------------------- Hilfen
def melde(*text):
    print(*text, flush=True)


def nmad(werte: np.ndarray) -> float:
    """Normalisierte mittlere absolute Abweichung (Höhle & Höhle, 2009)."""
    w = werte[np.isfinite(werte)]
    if w.size == 0:
        return float("nan")
    return float(1.4826 * np.median(np.abs(w - np.median(w))))


def pfad(basis: Path, eintrag) -> Path:
    p = Path(eintrag)
    return p if p.is_absolute() else (basis / p)


# --------------------------------------------------------------------------- LandXML lesen
def _lokal(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def lese_landxml(datei: Path) -> dict:
    """Liest alle TIN-Flächen einer LandXML-Datei.

    Rückgabe: {Name: (E, N, Z, Dreiecke)}; Dreiecke als Indizes in E/N/Z.
    Die Achsreihenfolge (LandXML-Standard: Nord Ost Höhe) wird über die
    Wertebereiche von LV95 erkannt (E um 2,6 Mio., N um 1,2 Mio.).
    """
    baum = ET.parse(datei)
    flaechen = {}
    for surf in baum.iter():
        if _lokal(surf.tag) != "Surface":
            continue
        name = surf.get("name") or f"Flaeche_{len(flaechen) + 1}"
        ids, a, b, z = [], [], [], []
        dreiecke = []
        for el in surf.iter():
            t = _lokal(el.tag)
            if t == "P" and el.text:
                w = el.text.split()
                ids.append(el.get("id"))
                a.append(float(w[0])); b.append(float(w[1])); z.append(float(w[2]))
            elif t == "F" and el.text:
                if el.get("i") == "1":          # unsichtbares Dreieck (Modellgrenze)
                    continue
                dreiecke.append(el.text.split()[:3])
        if not ids or not dreiecke:
            continue
        a, b, z = np.array(a), np.array(b), np.array(z)
        if np.nanmedian(a) < 1.6e6 and np.nanmedian(b) > 2.0e6:   # Nord Ost
            e, n = b, a
        else:                                                     # Ost Nord
            e, n = a, b
        index = {pid: i for i, pid in enumerate(ids)}
        tri = np.array([[index[i] for i in d] for d in dreiecke if all(i in index for i in d)], dtype=int)
        flaechen[name] = (e, n, z, tri)
    return flaechen


def tin_auf_gitter(tin, gitter) -> np.ndarray:
    """Lineare Interpolation einer TIN-Fläche in ihren Dreiecken (ausserhalb NaN).

    Jede Zelle erhält die Höhe der Dreiecksebene an ihrem Mittelpunkt
    (baryzentrische Koordinaten). Zellen ausserhalb aller Dreiecke bleiben
    leer; damit wirkt die Modellgrenze aus rmGeomatik direkt.
    """
    e, n, z, tri = tin
    zs = gitter["raster"]
    n_z, n_s = gitter["E"].shape
    x = (e - gitter["e_links"]) / zs - 0.5          # Spaltenkoordinate
    y = (gitter["n_oben"] - n) / zs - 0.5           # Zeilenkoordinate
    aus = np.full((n_z, n_s), np.nan)
    X, Y, Z = x[tri], y[tri], z[tri]                # (Dreiecke, 3)
    j0 = np.clip(np.ceil(X.min(1)), 0, n_s).astype(int)
    j1 = np.clip(np.floor(X.max(1)), -1, n_s - 1).astype(int)
    i0 = np.clip(np.ceil(Y.min(1)), 0, n_z).astype(int)
    i1 = np.clip(np.floor(Y.max(1)), -1, n_z - 1).astype(int)
    det = (Y[:, 1] - Y[:, 2]) * (X[:, 0] - X[:, 2]) + (X[:, 2] - X[:, 1]) * (Y[:, 0] - Y[:, 2])
    breite, hoehe = j1 - j0 + 1, i1 - i0 + 1
    gueltig = (breite > 0) & (hoehe > 0) & (np.abs(det) > 1e-12)
    # Dreiecke nach Grösse des Rechtecks gruppieren und gruppenweise rechnen
    for (b, h) in set(zip(breite[gueltig], hoehe[gueltig])):
        sel = np.where(gueltig & (breite == b) & (hoehe == h))[0]
        dj, di = np.meshgrid(np.arange(b), np.arange(h))
        jj = j0[sel, None] + dj.ravel()[None, :]
        ii = i0[sel, None] + di.ravel()[None, :]
        xs, ys, zt, d = X[sel], Y[sel], Z[sel], det[sel, None]
        l1 = ((ys[:, 1:2] - ys[:, 2:3]) * (jj - xs[:, 2:3]) + (xs[:, 2:3] - xs[:, 1:2]) * (ii - ys[:, 2:3])) / d
        l2 = ((ys[:, 2:3] - ys[:, 0:1]) * (jj - xs[:, 2:3]) + (xs[:, 0:1] - xs[:, 2:3]) * (ii - ys[:, 2:3])) / d
        l3 = 1.0 - l1 - l2
        m = (l1 >= -1e-9) & (l2 >= -1e-9) & (l3 >= -1e-9)
        wert = l1 * zt[:, 0:1] + l2 * zt[:, 1:2] + l3 * zt[:, 2:3]
        aus[ii[m], jj[m]] = wert[m]
    return aus


# --------------------------------------------------------------------------- Polygone lesen
def lese_polygone(spec, basis: Path) -> list:
    """Polygone aus DXF (geschlossene Polylinien eines Layers) oder GeoJSON.

    spec: {"datei": ..., "layer": ...} oder Dateiname. Rückgabe: Liste von Ringen.
    """
    if spec is None:
        return []
    if isinstance(spec, str):
        spec = {"datei": spec}
    datei = pfad(basis, spec["datei"])
    endung = datei.suffix.lower()
    ringe = []
    if endung == ".dxf":
        import ezdxf
        doc = ezdxf.readfile(datei)
        layer = spec.get("layer")
        layer = [layer] if isinstance(layer, str) else layer
        for ent in doc.modelspace():
            if layer and ent.dxf.layer not in layer:
                continue
            typ = ent.dxftype()
            if typ == "LWPOLYLINE":
                pts = np.array([(p[0], p[1]) for p in ent.get_points("xy")])
            elif typ == "POLYLINE":
                pts = np.array([(v.dxf.location.x, v.dxf.location.y) for v in ent.vertices])
            elif typ == "HATCH":
                for pfad_h in ent.paths:
                    if hasattr(pfad_h, "vertices"):
                        ringe.append(np.array([(v[0], v[1]) for v in pfad_h.vertices]))
                continue
            else:
                continue
            if len(pts) >= 3:
                ringe.append(pts)
    elif endung in (".geojson", ".json"):
        daten = json.loads(datei.read_text(encoding="utf-8"))
        merkmale = daten["features"] if daten.get("type") == "FeatureCollection" else [daten]
        attr = spec.get("filter")  # z. B. {"Art": "Strasse_Weg"}
        for f in merkmale:
            if attr and any(str(f.get("properties", {}).get(k)) != str(v) for k, v in attr.items()):
                continue
            g = f["geometry"] if "geometry" in f else f
            polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
            for poly in polys:
                for ring in poly:
                    ringe.append(np.array(ring)[:, :2])
    else:
        raise ValueError(f"Format nicht unterstützt: {datei}")
    return ringe


def rasterisiere(ringe: list, gitter) -> np.ndarray:
    """Zellmittelpunkte in Polygonen (gerade-ungerade-Regel, Löcher möglich)."""
    maske = np.zeros(gitter["E"].shape, dtype=bool)
    pkt = np.column_stack([gitter["E"].ravel(), gitter["N"].ravel()])
    for ring in ringe:
        innen = MPath(ring).contains_points(pkt).reshape(maske.shape)
        maske ^= innen
    return maske


# --------------------------------------------------------------------------- Raster lesen
def lese_raster(datei: Path):
    """ESRI-ASCII (.asc) oder GeoTIFF (.tif). Rückgabe: Werte, e_links, n_oben, Zellgrösse."""
    endung = datei.suffix.lower()
    if endung == ".asc":
        kopf = {}
        with open(datei, encoding="ascii") as f:
            for _ in range(6):
                k, v = f.readline().split()
                kopf[k.lower()] = float(v)
            werte = np.loadtxt(f)
        zs = kopf["cellsize"]
        nrows = int(kopf["nrows"])
        if "xllcenter" in kopf:
            e_l, n_u = kopf["xllcenter"] - zs / 2, kopf["yllcenter"] - zs / 2
        else:
            e_l, n_u = kopf["xllcorner"], kopf["yllcorner"]
        nd = kopf.get("nodata_value", -9999)
        werte[werte == nd] = np.nan
        return werte, e_l, n_u + nrows * zs, zs
    if endung in (".tif", ".tiff"):
        import tifffile
        with tifffile.TiffFile(datei) as t:
            seite = t.pages[0]
            werte = seite.asarray().astype(float)
            skala = seite.tags["ModelPixelScaleTag"].value
            tie = seite.tags["ModelTiepointTag"].value
            nd = seite.tags.get("GDAL_NODATA")
            if nd is not None:
                werte[werte == float(nd.value)] = np.nan
        return werte, tie[3] - tie[0] * skala[0], tie[4] + tie[1] * skala[1], skala[0]
    raise ValueError(f"Rasterformat nicht unterstützt: {datei}")


def raster_auf_gitter(raster, gitter) -> np.ndarray:
    werte, e_l, n_o, zs = raster
    spalte = (gitter["E"] - e_l) / zs - 0.5
    zeile = (n_o - gitter["N"]) / zs - 0.5
    gefuellt = np.where(np.isfinite(werte), werte, 0.0)
    gueltig = ndimage.map_coordinates(np.isfinite(werte).astype(float), [zeile, spalte], order=1, cval=0.0)
    z = ndimage.map_coordinates(gefuellt, [zeile, spalte], order=1, cval=np.nan)
    z[gueltig < 0.999] = np.nan
    return z


# --------------------------------------------------------------------------- Plantabelle
def lese_plaene(datei: Path) -> list:
    """CSV (Trennzeichen ; oder ,) mit Spalten:
    modell; plan_nr; plantyp; zeitstand; kopie_von; nach_baubeginn; nmad
    Nur modell ist Pflicht. kopie_von: plan_nr des Originals, mehrere mit / getrennt
    (z. B. 9/10). nach_baubeginn: ja/nein. nmad: leer = aus Kontrollfläche.
    """
    text = datei.read_text(encoding="utf-8-sig")
    trenner = ";" if text.count(";") >= text.count(",") else ","
    plaene = []
    for z in csv.DictReader(text.splitlines(), delimiter=trenner):
        z = {k.strip().lower(): (v or "").strip() for k, v in z.items() if k}
        if not z.get("modell"):
            continue
        plaene.append({
            "modell": z["modell"],
            "plan_nr": z.get("plan_nr") or z["modell"],
            "plantyp": z.get("plantyp") or "unbekannt",
            "zeitstand": z.get("zeitstand") or "",
            "kopie_von": z.get("kopie_von") or "",
            "nach_baubeginn": (z.get("nach_baubeginn") or "").lower() in ("ja", "j", "1", "true", "x"),
            "nmad_vorgabe": float(z["nmad"].replace(",", ".")) if z.get("nmad") else None,
        })
    return plaene


def originale(kopie_von: str) -> list:
    """kopie_von kann mehrere Pläne nennen, getrennt mit / , | oder Leerschlag."""
    return [t for t in re.split(r"[/,|\s]+", kopie_von or "") if t]


def jahr(zeitstand: str) -> float:
    ziffern = "".join(c if c.isdigit() else " " for c in zeitstand).split()
    jahre = [int(x) for x in ziffern if len(x) == 4]
    return float(min(jahre)) if jahre else float("inf")


# --------------------------------------------------------------------------- Ausgabe
def schreibe_asc(datei: Path, werte: np.ndarray, gitter):
    zs = gitter["raster"]
    n_zeilen, n_spalten = werte.shape
    with open(datei, "w", encoding="ascii") as f:
        f.write(f"ncols {n_spalten}\nnrows {n_zeilen}\n")
        f.write(f"xllcorner {gitter['e_links']:.3f}\nyllcorner {gitter['n_oben'] - n_zeilen * zs:.3f}\n")
        f.write(f"cellsize {zs}\nNODATA_value -9999\n")
        np.savetxt(f, np.where(np.isfinite(werte), werte, -9999), fmt="%.3f")


def blockmittel(werte: np.ndarray, faktor: int) -> np.ndarray:
    if faktor <= 1:
        return werte
    r, c = (werte.shape[0] // faktor) * faktor, (werte.shape[1] // faktor) * faktor
    b = werte[:r, :c].reshape(r // faktor, faktor, c // faktor, faktor)
    with np.errstate(invalid="ignore"):
        gueltig = np.isfinite(b).all(axis=(1, 3))
        m = np.nanmean(b, axis=(1, 3))
    m[~gueltig] = np.nan
    return m


def schreibe_landxml(datei: Path, flaechen: dict, gitter, faktor: int, gebiet: str):
    """Regelmässiges TIN pro Fläche (zwei Dreiecke pro Masche), Punkte als N E Z."""
    zs = gitter["raster"] * faktor
    ns = "http://www.landxml.org/schema/LandXML-1.2"
    root = ET.Element("LandXML", {"xmlns": ns, "version": "1.2",
                                  "date": dt.date.today().isoformat(), "time": dt.datetime.now().strftime("%H:%M:%S")})
    units = ET.SubElement(root, "Units")
    ET.SubElement(units, "Metric", {"linearUnit": "meter", "areaUnit": "squareMeter",
                                    "volumeUnit": "cubicMeter", "angularUnit": "decimal degrees"})
    ET.SubElement(root, "Application", {"name": "behoerdenmodell.py", "version": VERSION,
                                        "desc": f"Behördenmodell {gebiet}"})
    surfaces = ET.SubElement(root, "Surfaces")
    for name, werte in flaechen.items():
        w = blockmittel(werte, faktor)
        n_z, n_s = w.shape
        surf = ET.SubElement(surfaces, "Surface", {"name": name})
        defi = ET.SubElement(surf, "Definition", {"surfType": "TIN"})
        pnts = ET.SubElement(defi, "Pnts")
        faces = ET.SubElement(defi, "Faces")
        pid = np.zeros_like(w, dtype=int)
        nr = 0
        for i in range(n_z):
            n = gitter["n_oben"] - (i + 0.5) * zs
            for j in range(n_s):
                if np.isfinite(w[i, j]):
                    nr += 1
                    pid[i, j] = nr
                    e = gitter["e_links"] + (j + 0.5) * zs
                    ET.SubElement(pnts, "P", {"id": str(nr)}).text = f"{n:.3f} {e:.3f} {w[i, j]:.3f}"
        for i in range(n_z - 1):
            for j in range(n_s - 1):
                a, b, c, d = pid[i, j], pid[i, j + 1], pid[i + 1, j], pid[i + 1, j + 1]
                if a and b and c and d:
                    ET.SubElement(faces, "F").text = f"{a} {c} {b}"
                    ET.SubElement(faces, "F").text = f"{b} {c} {d}"
    ET.indent(root)
    ET.ElementTree(root).write(datei, encoding="utf-8", xml_declaration=True)


def schreibe_csv(datei: Path, kopf: list, zeilen: list):
    with open(datei, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(kopf)
        for z in zeilen:
            w.writerow([f"{v:.3f}".replace(".", ",") if isinstance(v, float) else v for v in z])


# --------------------------------------------------------------------------- Hauptablauf
def berechne(konfig_datei: Path):
    basis = konfig_datei.parent
    kfg = yaml.safe_load(konfig_datei.read_text(encoding="utf-8"))
    par = {**STANDARD_PARAMETER, **(kfg.get("parameter") or {})}
    gebiet = kfg.get("gebiet", konfig_datei.stem)
    aus = pfad(basis, kfg.get("ausgabe", f"ausgabe_{gebiet}"))
    aus.mkdir(parents=True, exist_ok=True)
    melde(f"Behördenmodell {gebiet}, Skript {VERSION}")

    # ---- 1 Gitter über dem Analyseperimeter
    perimeter = lese_polygone(kfg["perimeter"], basis)
    alle = np.vstack(perimeter)
    zs = float(par["raster"])
    e_l = math.floor(alle[:, 0].min() / zs) * zs
    e_r = math.ceil(alle[:, 0].max() / zs) * zs
    n_u = math.floor(alle[:, 1].min() / zs) * zs
    n_o = math.ceil(alle[:, 1].max() / zs) * zs
    sp = int(round((e_r - e_l) / zs)); ze = int(round((n_o - n_u) / zs))
    E, N = np.meshgrid(e_l + (np.arange(sp) + 0.5) * zs, n_o - (np.arange(ze) + 0.5) * zs)
    gitter = {"E": E, "N": N, "e0": e_l, "n0": n_u, "e_links": e_l, "n_oben": n_o, "raster": zs}
    im_perimeter = rasterisiere(perimeter, gitter)
    zellflaeche = zs * zs
    melde(f"  Gitter {sp} x {ze} Zellen à {zs} m, Perimeter {im_perimeter.sum() * zellflaeche:.0f} m²")

    av = kfg.get("av", {})
    gebaeude = rasterisiere(lese_polygone(av.get("gebaeude"), basis), gitter) & im_perimeter
    strasse = rasterisiere(lese_polygone(av.get("strassen"), basis), gitter) & im_perimeter
    kontrolle = rasterisiere(lese_polygone(av.get("kontrollflaechen"), basis), gitter) & im_perimeter & ~gebaeude
    radius = int(math.ceil(float(par["gebaeude_puffer"]) / zs))
    yy, xx = np.mgrid[-radius:radius + 1, -radius:radius + 1]
    puffer = ndimage.binary_dilation(gebaeude, structure=(xx ** 2 + yy ** 2) <= radius ** 2) if radius else gebaeude

    # ---- 2 Modelle auf das Gitter
    tins = {}
    for d in kfg["landxml"] if isinstance(kfg["landxml"], list) else [kfg["landxml"]]:
        tins.update(lese_landxml(pfad(basis, d)))
    melde(f"  LandXML: {len(tins)} Flächen gelesen")

    ref = kfg["referenz"]
    if "landxml_flaeche" in ref:
        z_ref = tin_auf_gitter(tins[ref["landxml_flaeche"]], gitter)
        ref_name = ref["landxml_flaeche"]
    else:
        z_ref = raster_auf_gitter(lese_raster(pfad(basis, ref["raster"])), gitter)
        ref_name = Path(ref["raster"]).name
    z_ref[~im_perimeter] = np.nan

    plaene = lese_plaene(pfad(basis, kfg["plaene"]))
    fehlend = [p["modell"] for p in plaene if p["modell"] not in tins]
    if fehlend:
        sys.exit(f"Fehler: Modelle nicht in LandXML: {', '.join(fehlend)}")
    H = np.full((len(plaene),) + E.shape, np.nan)
    for i, p in enumerate(plaene):
        H[i] = tin_auf_gitter(tins[p["modell"]], gitter)
        H[i][~im_perimeter] = np.nan

    # ---- 3 Genauigkeit pro Plan (NMAD in der Kontrollfläche)
    min_zellen = float(par["min_kontrollflaeche"]) / zellflaeche
    for i, p in enumerate(plaene):
        dz = (z_ref - H[i])[kontrolle]
        n_dz = int(np.isfinite(dz).sum())
        p["kontroll_m2"] = n_dz * zellflaeche
        p["median_dz"] = float(np.nanmedian(dz)) if n_dz else float("nan")
        p["nmad_kontroll"] = nmad(dz) if n_dz >= min_zellen else float("nan")
        p["flaeche_m2"] = float(np.isfinite(H[i]).sum() * zellflaeche)
    for p in plaene:
        if p["nmad_vorgabe"] is not None:
            p["nmad"], p["nmad_herkunft"] = p["nmad_vorgabe"], "Vorgabe Plantabelle"
        elif np.isfinite(p["nmad_kontroll"]):
            p["nmad"], p["nmad_herkunft"] = p["nmad_kontroll"], "Kontrollfläche"
        else:
            p["nmad"], p["nmad_herkunft"] = float("nan"), ""
    # Pläne ohne Kontrollfläche: Median der NMAD aller Pläne desselben Plantyps
    typ_median = {}
    for typ in {p["plantyp"] for p in plaene}:
        w = [p["nmad"] for p in plaene if p["plantyp"] == typ and np.isfinite(p["nmad"]) and not p["nach_baubeginn"]]
        typ_median[typ] = float(np.median(w)) if w else float("nan")
    for p in plaene:
        if not np.isfinite(p["nmad"]):
            if np.isfinite(typ_median.get(p["plantyp"], np.nan)):
                p["nmad"], p["nmad_herkunft"] = typ_median[p["plantyp"]], f"Median Plantyp {p['plantyp']}"
            else:
                p["nmad_herkunft"] = "keine"

    # ---- 4 Unabhängigkeit: Kreuzvergleich und Kopien
    kreuz = []
    nr_index = {p["plan_nr"]: i for i, p in enumerate(plaene)}
    for a in range(len(plaene)):
        for b in range(a + 1, len(plaene)):
            gemeinsam = np.isfinite(H[a]) & np.isfinite(H[b]) & ~puffer
            if gemeinsam.sum() < min_zellen:
                continue
            wert = nmad((H[a] - H[b])[gemeinsam])
            kreuz.append((plaene[a]["plan_nr"], plaene[b]["plan_nr"], float(gemeinsam.sum() * zellflaeche), wert))
            if wert <= float(par["kopie_nmad"]) and par["kopien_automatisch"]:
                pa, pb = plaene[a], plaene[b]
                if not pa["kopie_von"] and not pb["kopie_von"]:
                    jung, alt = (pa, pb) if (jahr(pa["zeitstand"]), pa["nmad"]) > (jahr(pb["zeitstand"]), pb["nmad"]) else (pb, pa)
                    jung["kopie_von"] = alt["plan_nr"]
                    jung["kopie_auto"] = True

    for p in plaene:
        if p["nach_baubeginn"]:
            p["rolle"] = "ausgeschlossen (nach Baubeginn)"
        elif not np.isfinite(p["nmad"]):
            p["rolle"] = "ausgeschlossen (keine Genauigkeit)"
        elif p["nmad"] > float(par["nmad_ersatz"]):
            p["rolle"] = "Ersatz"
        else:
            p["rolle"] = "regulär"
        if p["kopie_von"] and not p["rolle"].startswith("ausgeschlossen"):
            p["rolle"] += f", Kopie von {p['kopie_von']}"

    gueltig = np.isfinite(H)
    for i, p in enumerate(plaene):
        if p["rolle"].startswith("ausgeschlossen"):
            gueltig[i] = False
    for _ in range(3):                      # Ketten von Kopien
        for i, p in enumerate(plaene):
            for q_nr in originale(p["kopie_von"]):
                q = nr_index.get(q_nr)
                if q is not None and q != i:
                    gueltig[i] &= ~gueltig[q]

    regulaer = np.array([p["rolle"].startswith("regulär") for p in plaene])[:, None, None]
    ersatz = np.array([p["rolle"].startswith("Ersatz") for p in plaene])[:, None, None]
    n_reg = (gueltig & regulaer).sum(0)
    nutzen = np.where(n_reg[None] > 0, gueltig & regulaer, gueltig & ersatz)
    n = nutzen.sum(0)

    # ---- 5 Gewichtetes Mittel und Genauigkeit der historischen Pläne
    gewicht = np.array([1.0 / p["nmad"] ** 2 if np.isfinite(p["nmad"]) and p["nmad"] > 0 else 0.0
                        for p in plaene])[:, None, None]
    W = np.where(nutzen, gewicht, 0.0).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        h_hist = np.where(nutzen, gewicht * np.nan_to_num(H), 0.0).sum(0) / W
        s_int = 1.0 / np.sqrt(W)
        streu = np.where(nutzen, gewicht * (np.nan_to_num(H) - h_hist) ** 2, 0.0).sum(0)
        s_ext = np.sqrt(streu / ((n - 1) * W))
    h_hist[n == 0] = np.nan
    s_int[n == 0] = np.nan
    s_ext[n < 2] = np.nan
    s_hist = np.where(n >= 2, np.fmax(s_int, s_ext), s_int)

    # Übergang zwischen Plänen: Gewicht läuft am Rand jedes Plans über die Breite T aus,
    # damit das Mittel dort nicht springt, wo ein Plan endet (Genauigkeit unverändert)
    T = float(par["uebergang"])
    if T > 0:
        rand = np.ones(H.shape)
        for i in range(len(plaene)):
            innen = nutzen[i] | ~im_perimeter            # Rand des Perimeters ist kein Planrand
            if (~innen).any():
                rand[i] = np.clip(ndimage.distance_transform_edt(innen, sampling=zs) / T, 1e-3, 1.0)
        g_rand = np.where(nutzen, gewicht * rand, 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            h_glatt = (g_rand * np.nan_to_num(H)).sum(0) / g_rand.sum(0)
        h_glatt[n == 0] = np.nan
    else:
        h_glatt = h_hist

    # ---- 6 Prioritätsregel pro Zelle
    s_ref = float(par["sigma_referenz"])
    k = float(par["k"])
    ref_da = np.isfinite(z_ref)
    if str(par["schwelle_unveraendert"]).lower() == "auto":
        schwelle = k * np.sqrt(s_hist ** 2 + s_ref ** 2)
    else:
        schwelle = float(par["schwelle_unveraendert"])
    with np.errstate(invalid="ignore"):
        unveraendert = ref_da & (n > 0) & ~puffer & (np.abs(z_ref - h_hist) <= schwelle)

    klasse = np.full(E.shape, K_KEINE, dtype=np.int8)
    klasse[(n > 0) & (n_reg == 0)] = K_ERSATZ
    klasse[n_reg == 1] = K_EIN_PLAN
    klasse[n_reg >= 2] = K_MEHRERE
    klasse[(n == 0) & ref_da] = K_OHNE_HIST
    klasse[unveraendert & ~strasse] = K_UNVERAENDERT
    klasse[strasse & ref_da] = K_STRASSE
    klasse[~im_perimeter] = K_KEINE

    dtm_klasse = np.isin(klasse, [K_STRASSE, K_UNVERAENDERT, K_OHNE_HIST])
    hist_klasse = np.isin(klasse, [K_MEHRERE, K_EIN_PLAN, K_ERSATZ])

    # Übergänge statt Stufen: Gewicht w des DTM pro Zelle, mitte = w * DTM + (1 - w) * historisch
    #   Strasse und DTM ohne historische Grundlage: w = 1, daneben fällt w über T auf 0
    #   unverändert (Regel 2): w steigt vom Rand zum historischen Teil über T von 0 auf 1
    #   historisch: w = 0, ausser neben Strassen
    fest = np.isin(klasse, [K_STRASSE, K_OHNE_HIST]) & im_perimeter
    unv = (klasse == K_UNVERAENDERT) & im_perimeter
    w = np.where(dtm_klasse, 1.0, 0.0)
    if T > 0:
        def abstand(maske):                                 # Abstand zur nächsten Zelle der Maske [m]
            return ndimage.distance_transform_edt(~maske, sampling=zs) if maske.any() else np.full(maske.shape, np.inf)
        w_fest = np.clip(1.0 - abstand(fest) / T, 0.0, 1.0)
        w_unv = np.where(unv, np.clip(abstand(hist_klasse & im_perimeter) / T, 0.0, 1.0), 0.0)
        w = np.where(fest, 1.0, w_fest + (1.0 - w_fest) * w_unv)
    w[~np.isfinite(h_glatt)] = 1.0
    w[~np.isfinite(z_ref)] = 0.0
    mitte = w * np.nan_to_num(z_ref) + (1.0 - w) * np.nan_to_num(h_glatt)
    mitte[~(dtm_klasse | hist_klasse) | ~im_perimeter] = np.nan
    uebergang = np.isfinite(mitte) & (w > 1e-6) & (w < 1 - 1e-6)
    sigma = np.where(dtm_klasse, s_ref, np.where(hist_klasse, s_hist, np.nan))
    if str(par["band"]).lower() == "fest":
        basis_nmad = [p["nmad"] for p in plaene if p["rolle"] == "regulär"
                      and p["nmad_herkunft"] in ("Kontrollfläche", "Vorgabe Plantabelle")]
        sigma_typ = float(np.median(basis_nmad)) if basis_nmad else float("nan")
        if str(par["band_wert"]).lower() == "auto":
            rund = float(par["band_runden"])
            U_fest = math.ceil(k * sigma_typ / rund - 1e-9) * rund
        else:
            U_fest = float(par["band_wert"])
        U = np.where(np.isfinite(mitte), U_fest, np.nan)
    else:
        sigma_typ, U_fest = float("nan"), float("nan")
        U = k * sigma
    ks = k * sigma
    with np.errstate(invalid="ignore"):
        pruefen = np.isfinite(ks) & (ks > U + 1e-9)
    unten, oben = mitte - U, mitte + U

    # ---- 7 Auswertung
    perim_m2 = im_perimeter.sum() * zellflaeche
    zeilen_herkunft = []
    def kennzahlen(m):
        fl = m.sum() * zellflaeche
        if not m.any():
            return [round(float(fl)), 100.0 * fl / perim_m2, float("nan"), float("nan"), float("nan")]
        return [round(float(fl)), 100.0 * fl / perim_m2, float(np.nanmedian(sigma[m])), float(np.nanmedian(ks[m])),
                100.0 * (pruefen & m).sum() / m.sum()]
    for kl in (K_UNVERAENDERT, K_STRASSE, K_MEHRERE, K_EIN_PLAN, K_ERSATZ, K_OHNE_HIST, K_KEINE):
        m = (klasse == kl) & im_perimeter
        if kl == K_KEINE and not m.any():
            continue
        zeilen_herkunft.append([KLASSEN[kl]] + kennzahlen(m))
    hist_m = np.isin(klasse, [K_MEHRERE, K_EIN_PLAN, K_ERSATZ]) & im_perimeter
    zeilen_herkunft.append(["historisch total"] + kennzahlen(hist_m))
    zeilen_herkunft.append(["Total Analyseperimeter"] + kennzahlen(im_perimeter & np.isfinite(mitte)))
    schreibe_csv(aus / f"{gebiet}_herkunft.csv",
                 ["Herkunft", "Fläche [m2]", "Anteil [%]", "sigma Median [m]", f"{k:g} sigma Median [m]",
                  f"Anteil {k:g} sigma > U [%]"], zeilen_herkunft)
    anteil_pruef = 100.0 * (pruefen & im_perimeter).sum() / max((im_perimeter & np.isfinite(mitte)).sum(), 1)
    anteil_pruef_hist = 100.0 * (pruefen & hist_m).sum() / max(hist_m.sum(), 1)
    stufen = np.concatenate([np.abs(np.diff(mitte, axis=a)).ravel() for a in (0, 1)])
    stufen = stufen[np.isfinite(stufen)]
    with np.errstate(invalid="ignore"):
        abw_hist = np.abs(mitte - h_glatt)[hist_m & np.isfinite(h_glatt)]

    schreibe_csv(aus / f"{gebiet}_plaene.csv",
                 ["Plan", "Modell", "Plantyp", "Zeitstand", "Fläche im Perimeter [m2]", "Kontrollfläche [m2]",
                  "Median dz [m]", "NMAD [m]", "Herkunft NMAD", "Gewicht 1/NMAD2", "Rolle"],
                 [[p["plan_nr"], p["modell"], p["plantyp"], p["zeitstand"], round(p["flaeche_m2"]),
                   round(p["kontroll_m2"]), p["median_dz"], p["nmad"], p["nmad_herkunft"],
                   (1 / p["nmad"] ** 2) if np.isfinite(p["nmad"]) and p["nmad"] > 0 else float("nan"),
                   p["rolle"] + (" (automatisch erkannt)" if p.get("kopie_auto") else "")] for p in plaene])
    schreibe_csv(aus / f"{gebiet}_kreuzvergleich.csv",
                 ["Plan A", "Plan B", "Überlappung ohne Gebäude [m2]", "NMAD A-B [m]", "Hinweis"],
                 [[a, b, round(f), w, "mögliche Kopie" if w <= float(par["kopie_nmad"]) else ""] for a, b, f, w in kreuz])

    # Kontrolle mit Baugesuchsprofilen
    kontroll_zeilen = []
    if kfg.get("baugesuche"):
        text = pfad(basis, kfg["baugesuche"]).read_text(encoding="utf-8-sig")
        trenner = ";" if text.count(";") >= text.count(",") else ","
        for z in csv.DictReader(text.splitlines(), delimiter=trenner):
            z = {k.strip().lower(): (v or "").strip() for k, v in z.items() if k}
            e, nn, h = (float(z[c].replace(",", ".")) for c in ("e", "n", "h"))
            j = int((e - e_l) // zs); i = int((n_o - nn) // zs)
            if not (0 <= i < ze and 0 <= j < sp) or not np.isfinite(mitte[i, j]):
                kontroll_zeilen.append([z.get("profil", ""), z.get("punkt", ""), e, nn, h, float("nan"),
                                        float("nan"), float("nan"), float("nan"), "ausserhalb", ""])
                continue
            im_band = "ja" if unten[i, j] - 1e-9 <= h <= oben[i, j] + 1e-9 else ("darüber" if h > oben[i, j] else "darunter")
            kontroll_zeilen.append([z.get("profil", ""), z.get("punkt", ""), e, nn, h, mitte[i, j], unten[i, j],
                                    oben[i, j], h - mitte[i, j], im_band, KLASSEN[int(klasse[i, j])]])
        schreibe_csv(aus / f"{gebiet}_kontrolle_baugesuche.csv",
                     ["Profil", "Punkt", "E", "N", "H Baugesuch", "mitte", "unten", "oben", "H - mitte [m]",
                      "im Band", "Herkunft Zelle"], kontroll_zeilen)

    # Raster und LandXML
    for name, werte in (("mitte", mitte), ("unten", unten), ("oben", oben), ("sigma", sigma),
                        ("pruefen", np.where(np.isfinite(mitte), pruefen.astype(float), np.nan)),
                        ("herkunft", np.where(im_perimeter, klasse.astype(float), np.nan)),
                        ("gewicht_dtm", np.where(np.isfinite(mitte), w, np.nan))):
        schreibe_asc(aus / f"{gebiet}_{name}.asc", werte, gitter)
    faktor = max(1, int(round(float(par["export_raster"]) / zs)))
    schreibe_landxml(aus / f"{gebiet}_behoerdenmodell.xml",
                     {f"{gebiet}_unten": unten, f"{gebiet}_mitte": mitte, f"{gebiet}_oben": oben},
                     gitter, faktor, gebiet)

    karte(aus / f"{gebiet}_karte.png", gebiet, klasse, ks, U_fest, k, im_perimeter, gitter,
          lese_polygone(av.get("gebaeude"), basis), perimeter)
    for prof in kfg.get("profile") or []:
        profil_bild(aus, gebiet, prof, gitter, mitte, unten, oben, z_ref, ks, k, kontroll_zeilen)

    # Protokoll für die Wiederholbarkeit
    with open(aus / f"{gebiet}_protokoll.txt", "w", encoding="utf-8") as f:
        f.write(f"Behördenmodell {gebiet}\nSkript behoerdenmodell.py Version {VERSION}\n")
        f.write(f"Berechnet am {dt.datetime.now():%d.%m.%Y %H:%M}\nKonfiguration: {konfig_datei.name}\n\n")
        f.write("Parameter\n")
        for kk, vv in par.items():
            f.write(f"  {kk}: {vv}\n")
        f.write(f"\nReferenz (DTM): {ref_name}\nAnalyseperimeter: {perim_m2:.0f} m2\n")
        f.write(f"Kontrollfläche ohne Gebäude: {kontrolle.sum() * zellflaeche:.0f} m2\n")
        f.write(f"Band: {par['band']}, U = {U_fest:.2f} m, Median NMAD unabhängige Pläne = {sigma_typ:.3f} m\n")
        f.write(f"Anteil Zellen mit {k:g} sigma > U (ganzer Perimeter): {anteil_pruef:.1f} %\n")
        f.write(f"Anteil Zellen mit {k:g} sigma > U (historische Zellen): {anteil_pruef_hist:.1f} %\n")
        if kontroll_zeilen:
            im = sum(1 for z in kontroll_zeilen if z[9] == "ja")
            gesamt_k = sum(1 for z in kontroll_zeilen if z[9] != "ausserhalb")
            f.write(f"Baugesuchspunkte im Band: {im} von {gesamt_k}\n")
        f.write(f"Übergangszonen (0 < Gewicht DTM < 1): {uebergang.sum() * zellflaeche:.0f} m2 "
                f"({100.0 * uebergang.sum() / max(im_perimeter.sum(), 1):.1f} %)\n")
        f.write(f"Höhenunterschied benachbarter Zellen mitte: Median {np.median(stufen):.2f} m, "
                f"99 % {np.percentile(stufen, 99):.2f} m, max {stufen.max():.2f} m\n")
        if abw_hist.size:
            f.write(f"Historische Zellen mit |mitte - historisch| > U (Übergang an Strassen): "
                    f"{100.0 * (abw_hist > U_fest).sum() / abw_hist.size:.1f} %, max {abw_hist.max():.2f} m\n")
    melde(f"  fertig: {aus}")
    for z in zeilen_herkunft:
        melde(f"    {z[0]:<42} {z[1]:>7} m2 {z[2]:5.1f} %  sigma {z[3]:.2f}  {k:g}sigma {z[4]:.2f}  > U {z[5]:5.1f} %")
    melde(f"    Band U = {U_fest:.2f} m (Median NMAD {sigma_typ:.3f} m), {k:g} sigma > U: {anteil_pruef:.1f} % "
          f"(historisch {anteil_pruef_hist:.1f} %)")
    return aus


# --------------------------------------------------------------------------- Karte
FARBEN = {K_UNVERAENDERT: "#86c987", K_STRASSE: "#cdcbc5", K_MEHRERE: "#4a7fb8", K_EIN_PLAN: "#a9cfe3",
          K_ERSATZ: "#f5ad6b", K_OHNE_HIST: "#e8d36b"}


def karte(datei, gebiet, klasse, ks, U_fest, k, im_perimeter, gitter, gebaeude_ringe, perimeter):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch, Polygon as MPoly

    zs = gitter["raster"]
    ausdehnung = [gitter["e_links"], gitter["e_links"] + klasse.shape[1] * zs,
                  gitter["n_oben"] - klasse.shape[0] * zs, gitter["n_oben"]]
    breite = ausdehnung[1] - ausdehnung[0]; hoehe = ausdehnung[3] - ausdehnung[2]
    plt.rcParams.update({"font.size": 8})
    b_karte = 4.6                                   # Breite des Kartenfelds [Zoll]
    fig, achsen = plt.subplots(2, 1, figsize=(b_karte + 2.6, 2 * b_karte * hoehe / breite + 0.9), dpi=200,
                               gridspec_kw={"left": 0.01, "right": b_karte / (b_karte + 2.6), "hspace": 0.18})
    rgb = np.zeros(klasse.shape + (4,))
    for kl, farbe in FARBEN.items():
        rgb[klasse == kl] = matplotlib.colors.to_rgba(farbe)
    ax = achsen[0]
    ax.imshow(rgb, extent=ausdehnung, interpolation="nearest")
    ax.set_title(f"{gebiet}: Herkunft des Terrains", loc="left", fontsize=9)
    ax2 = achsen[1]
    werte = np.where(im_perimeter, ks, np.nan)
    if np.isfinite(U_fest):
        cmap = ListedColormap(["#dbe9f6", "#d85a30"])
        norm = BoundaryNorm([0, U_fest + 1e-9, 100], cmap.N)
        beschr = [f"{k:g}σ bis {U_fest:.2f} m, Band gedeckt".replace(".", ","),
                  f"{k:g}σ über {U_fest:.2f} m, Einzelfall prüfen".replace(".", ",")]
        titel = f"{gebiet}: Band ±{U_fest:.2f} m, gedeckt durch die Grundlagen?".replace(".", ",")
    else:
        stufen = [0, 0.125, 0.25, 0.375, 0.5, 0.75, 10]
        cmap = ListedColormap(["#f1eef6", "#d0d1e6", "#a6bddb", "#74a9cf", "#2b8cbe", "#045a8d"])
        norm = BoundaryNorm(stufen, cmap.N)
        beschr = ["bis 0,13 m", "0,13 bis 0,25 m", "0,25 bis 0,38 m", "0,38 bis 0,50 m", "0,50 bis 0,75 m", "über 0,75 m"]
        titel = f"{gebiet}: Unsicherheit {k:g}σ"
    ax2.imshow(np.ma.masked_invalid(werte), extent=ausdehnung, cmap=cmap, norm=norm, interpolation="nearest")
    ax2.set_title(titel, loc="left", fontsize=9)
    for a in achsen:
        for ring in gebaeude_ringe:
            a.add_patch(MPoly(ring, closed=True, fill=False, edgecolor="#3d3d3a", lw=0.6, zorder=3))
        for ring in perimeter:
            a.add_patch(MPoly(ring, closed=True, fill=False, edgecolor="#c0139b", lw=1.0, ls="--", zorder=4))
        a.set_xlim(ausdehnung[0], ausdehnung[1]); a.set_ylim(ausdehnung[2], ausdehnung[3])
        a.set_xticks([]); a.set_yticks([]); a.set_aspect("equal")
        for sp in a.spines.values():
            sp.set_color("#b4b2a9")
        x0, y0 = ausdehnung[0] + 0.02 * breite, ausdehnung[2] + 0.05 * hoehe
        a.plot([x0, x0 + 25], [y0, y0], color="#222", lw=2.5, zorder=5)
        a.text(x0 + 27, y0, "25 m", va="center", fontsize=7, zorder=5)
    leg1 = [Patch(facecolor=FARBEN[kk], label=KLASSEN[kk]) for kk in
            (K_UNVERAENDERT, K_STRASSE, K_MEHRERE, K_EIN_PLAN, K_ERSATZ, K_OHNE_HIST)]
    leg1.append(Patch(facecolor="none", edgecolor="#3d3d3a", label="Gebäude heute (AV)"))
    achsen[0].legend(handles=leg1, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=7)
    leg2 = [Patch(facecolor=cmap(i), label=t) for i, t in enumerate(beschr)]
    achsen[1].legend(handles=leg2, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=7)
    fig.savefig(datei, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def profil_bild(aus, gebiet, prof, gitter, mitte, unten, oben, z_ref, ks, k, kontroll_zeilen):
    """Profil mit Band (unten bis oben), mitte, k sigma der Grundlagen, DTM und Baugesuchspunkten bis 2 m neben der Achse."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    pkt = np.asarray(prof["punkte"], dtype=float)
    zs = gitter["raster"]
    stat, ee, nn = [], [], []
    s0 = 0.0
    for a, b in zip(pkt[:-1], pkt[1:]):
        lae = float(np.hypot(*(b - a)))
        t = np.arange(0, lae, zs / 2)
        ee.append(a[0] + (b[0] - a[0]) * t / lae); nn.append(a[1] + (b[1] - a[1]) * t / lae); stat.append(s0 + t)
        s0 += lae
    ee, nn, stat = np.concatenate(ee), np.concatenate(nn), np.concatenate(stat)
    j = ((ee - gitter["e_links"]) // zs).astype(int)
    i = ((gitter["n_oben"] - nn) // zs).astype(int)
    ok = (i >= 0) & (i < mitte.shape[0]) & (j >= 0) & (j < mitte.shape[1])
    def wert(a):
        w = np.full(stat.shape, np.nan); w[ok] = a[i[ok], j[ok]]; return w
    m, u, o, r, kss = wert(mitte), wert(unten), wert(oben), wert(z_ref), wert(ks)
    zeilen = []
    for z in kontroll_zeilen:
        e, n_, h = z[2], z[3], z[4]
        d = []
        for a, b, s_a in zip(pkt[:-1], pkt[1:], np.concatenate([[0], np.cumsum(np.hypot(*np.diff(pkt, axis=0).T))[:-1]])):
            v = b - a; lae = float(np.hypot(*v)); t = float(np.dot([e - a[0], n_ - a[1]], v) / lae)
            if 0 <= t <= lae:
                quer = abs(float((v[0] * (n_ - a[1]) - v[1] * (e - a[0])) / lae))
                d.append((quer, s_a + t))
        if d and min(d)[0] <= 2.0:
            zeilen.append((min(d)[1], h, z[0], z[9]))
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.0, 4.6), dpi=200, sharex=True,
                                  gridspec_kw={"height_ratios": [1.6, 1], "hspace": 0.12})
    plt.rcParams.update({"font.size": 8})
    # oben: Profil in Höhe
    ax.fill_between(stat, u, o, color="#a6bddb", lw=0, label="Band (unten bis oben)")
    ax.plot(stat, m, color="#045a8d", lw=1.1, label="mitte")
    ax.plot(stat, r, color="#5f5e5a", lw=0.9, ls="--", label="DTM 2024")
    # unten: alles relativ zu mitte, damit die Bandbreite lesbar ist
    ax2.fill_between(stat, u - m, o - m, color="#a6bddb", lw=0)
    ax2.axhline(0, color="#045a8d", lw=1.1)
    ax2.plot(stat, r - m, color="#5f5e5a", lw=0.9, ls="--")
    for a_, basis_ in ((ax, m), (ax2, 0 * m)):
        a_.plot(stat, basis_ + kss, color="#045a8d", lw=0.7, ls=":")
        a_.plot(stat, basis_ - kss, color="#045a8d", lw=0.7, ls=":")
    ax.plot([], [], color="#045a8d", lw=0.7, ls=":", label=f"±{k:g}σ der Grundlagen")
    if zeilen:
        farbe = {"ja": "#1d9e75", "darüber": "#d85a30", "darunter": "#d85a30"}
        m_an = np.interp([z[0] for z in zeilen], stat, np.nan_to_num(m))
        for (st, h, name, im), mm in zip(zeilen, m_an):
            for a_, y in ((ax, h), (ax2, h - mm)):
                a_.plot(st, y, "o", ms=4, color=farbe.get(im, "#888"), mec="white", mew=0.6, zorder=5)
        ax.plot([], [], "o", color="#1d9e75", ms=4, label="Baugesuch im Band")
        ax.plot([], [], "o", color="#d85a30", ms=4, label="Baugesuch ausserhalb")
    von, bis = prof.get("ausschnitt", [0, s0])
    ax2.set_xlim(von, bis)
    sel = (stat >= von) & (stat <= bis)
    if np.isfinite(u[sel]).any():
        ax.set_ylim(np.nanmin(u[sel]) - 0.5, np.nanmax(o[sel]) + 0.5)
    ax2.set_xlabel("Station [m]")
    ax.set_ylabel("Höhe [m ü. M.]")
    ax2.set_ylabel("Abweichung\nvon mitte [m]")
    for a_ in (ax, ax2):
        a_.grid(color="#e6e4dd", lw=0.5)
        for sp in ("top", "right"):
            a_.spines[sp].set_visible(False)
    ax.set_title(f"{gebiet}, {prof.get('name', 'Profil')}", loc="left", fontsize=9)
    ax.legend(loc="upper left", bbox_to_anchor=(0, -1.05), ncol=5, frameon=False, fontsize=7,
              handlelength=1.5, columnspacing=1.0)
    name = "".join(c if c.isalnum() else "_" for c in prof.get("name", "Profil"))
    fig.savefig(aus / f"{gebiet}_{name}.png", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    schreibe_csv(aus / f"{gebiet}_{name}.csv", ["Station [m]", "E", "N", "unten", "mitte", "oben", "DTM"],
                 [[float(a), float(b), float(c), float(d), float(e_), float(f), float(g)]
                  for a, b, c, d, e_, f, g in zip(stat, ee, nn, u, m, o, r)][::2])


def main():
    ap = argparse.ArgumentParser(description="Behördenmodell massgebendes Terrain als Band")
    ap.add_argument("konfiguration", nargs="+", type=Path, help="YAML-Datei pro Gebiet")
    args = ap.parse_args()
    for k in args.konfiguration:
        berechne(k.resolve())


if __name__ == "__main__":
    main()
