"""Koten (Höhenpunkte) aus den Planscans: Texterkennung und Auswertung.

Die historischen Pläne enthalten neben den Höhenkurven viele Koten, verkürzt geschrieben (55.65 = 455,65 m,
.748 = 474,8 m, 47360 = 473,60 m). Diese Höhen beschreiben das Gelände zum Zeitstand des Plans und bleiben
auch dort gültig, wo das Gelände heute aufgeschüttet oder abgetragen ist.

Ablauf pro Plan:
1 Ausschnitt des Scans im Bearbeitungsgebiet lesen (World-File), Texterkennung in Kacheln (RapidOCR).
2 Zahlen lesen, fehlende vordere Stellen mit dem DTM 2024 ergänzen (Möglichkeiten liegen 100 m bzw.
  10 m auseinander, Geländeänderungen betragen wenige Meter). Format pro Plan nach Anteil plausibler Werte.
3 Lesefehler entfernen: Abweichung zum DTM höchstens «toleranz», und (Kote - DTM) muss zu den
  Nachbarkoten passen (Aufschüttungen sind flächig, Lesefehler Einzelwerte).
Die Texterkennung wird pro Plan zwischengespeichert (JSON mit Weltkoordinaten).

Benötigt: rapidocr-onnxruntime, tifffile, imagecodecs (pip install rapidocr-onnxruntime tifffile imagecodecs).
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

PARAMETER = {
    "min_konf": 0.6,          # Mindestkonfidenz der Texterkennung
    "toleranz": 6.0,          # m, grösste Abweichung Kote - DTM (Aufschüttung, Abtrag)
    "format_anteil": 0.6,     # Anteil plausibler Werte (|Kote - DTM| <= 2,5 m), damit ein Format für den Plan gilt
    "format_min": 5,          # Mindestanzahl Werte eines Formats
    "nachbar_radius": 30.0,   # m, räumliche Plausibilität
    "nachbar_toleranz": 1.5,  # m, (Kote - DTM) gegenüber dem Median der Nachbarkoten
    "doppelt": 1.5,           # m, gleiche Kote aus überlappenden Kacheln
    "kachel": 1280,           # Bildpunkte pro Kachel der Texterkennung
    "kachel_rand": 200,       # Überlappung der Kacheln
    "grob": 0.07,             # m pro Bildpunkt: gröbere Scans werden für die Erkennung verdoppelt
}


# --------------------------------------------------------------------------- 1 Texterkennung
def lese_weltdatei(pfad: Path):
    """World-File (.tfw/.tfwx): x = A*Spalte + B*Zeile + C, y = D*Spalte + E*Zeile + F."""
    A, D, B, E, C, F = [float(v) for v in Path(pfad).read_text().split()[:6]]
    return A, D, B, E, C, F


def _weltdatei_zu(tif: Path):
    for end in (".tfwx", ".tfw", ".tifw", ".wld"):
        f = tif.with_suffix(end)
        if f.exists():
            return f
    raise FileNotFoundError(f"kein World-File zu {tif.name}")


def ausschnitt(tif: Path, box):
    """Bildausschnitt des Scans, der die Box (e_l, n_u, e_r, n_o) abdeckt, und seine Weltparameter."""
    import tifffile
    A, D, B, E, C, F = lese_weltdatei(_weltdatei_zu(tif))
    Mi = np.linalg.inv(np.array([[A, B], [D, E]]))
    ecken = np.array([Mi @ (np.array([x, y]) - np.array([C, F])) for x in (box[0], box[2]) for y in (box[1], box[3])])
    with tifffile.TiffFile(tif) as tf:
        H, W = tf.pages[0].shape[:2]
        c0, r0 = np.floor(ecken.min(0)).astype(int)
        c1, r1 = np.ceil(ecken.max(0)).astype(int)
        c0, r0, c1, r1 = max(c0, 0), max(r0, 0), min(c1, W), min(r1, H)
        if c1 <= c0 or r1 <= r0:
            return None, None
        try:                                       # unkomprimiert: nur der Ausschnitt wird gelesen
            bild = tf.asarray(out="memmap")[r0:r1, c0:c1]
        except Exception:
            try:
                bild = tf.pages[0].asarray()[r0:r1, c0:c1]
            except Exception:                      # z. B. LZW ohne imagecodecs
                from PIL import Image
                Image.MAX_IMAGE_PIXELS = None
                with Image.open(tif) as im:
                    bild = np.asarray(im.convert("RGB").crop((c0, r0, c1, r1)))
    bild = np.ascontiguousarray(bild)
    if bild.ndim == 2:
        bild = np.repeat(bild[:, :, None], 3, axis=2)
    bild = bild[:, :, :3]
    if bild.dtype != np.uint8:
        bild = (bild / max(float(bild.max()), 1.0) * 255).astype(np.uint8)
    return bild, (A, D, B, E, C + A * c0 + B * r0, F + D * c0 + E * r0)


def texte_erkennen(bild, welt, par=None):
    """Texterkennung in Kacheln. Rückgabe: [{text, konf, box: 4 Eckpunkte in Weltkoordinaten}]."""
    from rapidocr_onnxruntime import RapidOCR
    from PIL import Image
    par = {**PARAMETER, **(par or {})}
    A, D, B, E, C, F = welt
    skala = 2.0 if math.hypot(A, D) > par["grob"] else 1.0
    if skala != 1.0:
        im = Image.fromarray(bild)
        bild = np.asarray(im.resize((int(im.width * skala), int(im.height * skala)), Image.LANCZOS))
    ocr = RapidOCR()
    k, rand = int(par["kachel"]), int(par["kachel_rand"])
    H, W = bild.shape[:2]
    aus = []
    for r0 in range(0, H, k - rand):
        for c0 in range(0, W, k - rand):
            t = bild[r0:r0 + k, c0:c0 + k]
            if t.shape[0] < 50 or t.shape[1] < 50 or t.min() > 200:
                continue
            res, _ = ocr(t, use_cls=True)
            for box, txt, konf in (res or []):
                b = (np.array(box, float) + [c0, r0]) / skala
                xw = A * b[:, 0] + B * b[:, 1] + C
                yw = D * b[:, 0] + E * b[:, 1] + F
                aus.append({"text": txt, "konf": round(float(konf), 3),
                            "box": np.c_[xw, yw].round(3).tolist()})
    return aus


def texte(tif: Path, box, cache: Path, par=None):
    """Texte eines Plans aus dem Zwischenspeicher, sonst Texterkennung auf dem Scan."""
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    if not tif.exists():
        return None
    bild, welt = ausschnitt(tif, box)
    erg = [] if bild is None else texte_erkennen(bild, welt, par)
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(erg, ensure_ascii=False), encoding="utf-8")
    return erg


# --------------------------------------------------------------------------- 2 Zahlen lesen
_ERSATZ = str.maketrans({"S": "5", "s": "5", "O": "0", "o": "0", ":": ".", ",": ".", "I": "1", "l": "1",
                         "|": "1", "·": ".", "•": ".", "B": "8", "Z": "2", "z": "2", " ": ""})


def bereinigen(text: str):
    """Text -> (Ziffern mit Punkt, Punktmarker vorhanden) oder (None, False)."""
    t = text.translate(_ERSATZ).strip(".-_'\"")
    if not re.fullmatch(r"[0-9.]+", t or "x"):
        return None, False
    marker = False
    m = re.fullmatch(r"0(\d{2}\.\d{1,2})", t)        # Kreis oder Punkt vor 55.65, als 0 gelesen
    if m:
        t, marker = m.group(1), True
    if t.count(".") > 1:
        return None, False
    return t, marker


def formate(t: str):
    """Mögliche Lesarten: (Format, Grundwert, Abstand der Möglichkeiten für fehlende Stellen oder None)."""
    if re.fullmatch(r"\d{2}\.\d{1,2}", t):
        return [("dd.d", float(t), 100.0)]
    if re.fullmatch(r"\d{3}\.\d{1,2}", t):
        return [("ddd.d", float(t), None)]
    if re.fullmatch(r"\.?\d{3}", t):
        d = t.lstrip(".")
        return [("ddd_zehntel", int(d) / 10.0, 100.0), ("ddd_ganz", float(int(d)), None)]
    if re.fullmatch(r"\d{4}", t):
        return [("dddd_hundertstel", int(t) / 100.0, 100.0)]
    if re.fullmatch(r"\d{5}", t):
        return [("ddddd", int(t) / 100.0, None)]
    return []


def punkte(texte_: list, dtm_wert, par=None, horizont_versatz=0.0):
    """Texte -> Koten [{x, y, h (Planwert), format, text, res (LN02 - DTM)}].
    dtm_wert(xy Nx2) -> DTM-Höhen. horizont_versatz: LN02 = Planwert + Versatz (alter Horizont -3,26 m)."""
    par = {**PARAMETER, **(par or {})}
    kand = []
    for r in texte_:
        if r["konf"] < par["min_konf"]:
            continue
        t, marker = bereinigen(r["text"])
        if t is None:
            continue
        b = np.asarray(r["box"], float)
        links = (b[0] + b[3]) / 2                     # Punktmarker steht links vom Text
        p = links if (marker or t.startswith(".") or re.fullmatch(r"\d{2}\.\d{1,2}", t)) else b.mean(0)
        for f, g, s in formate(t):
            kand.append({"x": float(p[0]), "y": float(p[1]), "text": r["text"], "format": f, "grund": g,
                         "schritt": s, "konf": r["konf"]})
    if not kand:
        return []
    d = dtm_wert(np.array([[k["x"], k["y"]] for k in kand]))
    for k, dz in zip(kand, d):
        k["dtm"] = float(dz)
        if not np.isfinite(dz):
            k["h"] = k["res"] = float("nan")
            continue
        h = k["grund"] if k["schritt"] is None else k["grund"] + np.round((dz - horizont_versatz - k["grund"]) / k["schritt"]) * k["schritt"]
        k["h"] = float(h)
        k["res"] = float(h + horizont_versatz - dz)
    gilt = set()
    for f in {k["format"] for k in kand}:
        r = np.array([k["res"] for k in kand if k["format"] == f])
        r = r[np.isfinite(r)]
        if len(r) >= par["format_min"] and np.mean(np.abs(r) <= 2.5) >= par["format_anteil"]:
            gilt.add(f)
    if {"ddd_zehntel", "ddd_ganz"} <= gilt:
        q = {f: np.nanmedian([abs(k["res"]) for k in kand if k["format"] == f]) for f in ("ddd_zehntel", "ddd_ganz")}
        gilt.discard(max(q, key=q.get))
    sel = [k for k in kand if k["format"] in gilt and np.isfinite(k["res"]) and abs(k["res"]) <= par["toleranz"]]
    sel.sort(key=lambda k: -k["konf"])
    frei = []
    for k in sel:
        if not any(abs(k["x"] - q["x"]) < par["doppelt"] and abs(k["y"] - q["y"]) < par["doppelt"]
                   and abs(k["h"] - q["h"]) < 0.01 for q in frei):
            frei.append(k)
    sel = frei
    if len(sel) >= 3:
        P = np.array([[k["x"], k["y"]] for k in sel])
        R = np.array([k["res"] for k in sel])
        baum = cKDTree(P)
        gut = []
        for i, k in enumerate(sel):
            nb = [j for j in baum.query_ball_point(P[i], par["nachbar_radius"]) if j != i]
            if len(nb) >= 2 and abs(R[i] - np.median(R[nb])) > par["nachbar_toleranz"]:
                continue
            gut.append(k)
        sel = gut
    return sel


# --------------------------------------------------------------------------- 3 Zuordnung zu den Plänen
def zuordnen(plaene: list, eigen: dict, jahr, max_jahre=100.0, min_eigen=10):
    """Koten pro Plan: eigene Koten; Pläne ohne (genügend) eigene Koten erhalten die Koten der Pläne vor Baubeginn
    mit Zeitstand innerhalb max_jahre (unbekannter Zeitstand: alle). eigen: plan_nr -> (N, 3) LN02.
    Rückgabe: plan_nr -> ((N, 3), Quelle)."""
    out = {}
    vor_bau = lambda p: str(p.get("nach_baubeginn", "nein")).strip().lower() != "ja"
    quellen = [p for p in plaene if p["plan_nr"] in eigen and len(eigen[p["plan_nr"]]) >= min_eigen and vor_bau(p)]
    for p in plaene:
        nr = p["plan_nr"]
        if nr in eigen and len(eigen[nr]) >= min_eigen:
            out[nr] = (eigen[nr], "eigene")
            continue
        if not vor_bau(p):
            continue
        j = jahr(p.get("zeitstand", ""))
        sel = []
        for q in quellen:
            jq = jahr(q.get("zeitstand", ""))
            if q["plan_nr"] != nr and (not math.isfinite(j) or not math.isfinite(jq) or abs(jq - j) <= max_jahre):
                sel.append(q)
        if sel:
            out[nr] = (np.vstack([eigen[q["plan_nr"]] for q in sel]), "Pläne " + "/".join(q["plan_nr"] for q in sel))
    return out
