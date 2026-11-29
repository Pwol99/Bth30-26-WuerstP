"""Höhenkurven aus gescannten historischen Plänen der Stadt Luzern als DXF in LV95 (klassische Bildverarbeitung).

Ablauf je Plan: 1 Tinte finden, 2 Punkt-/Strichlinien schliessen, 3 Skelett und Linienstücke, 4 Kurvenfarbe,
5 Stücke zu Kurven verbinden, 6 Regeln (Höhenkurven verlaufen parallel, kreuzen sich nie, sind nie mit Lineal oder
Zirkel gezogen). Alle Masse in Papier-mm, damit Pläne mit 300 und 400 dpi gleich behandelt werden.

Aufruf:  python hoehenkurven.py                 alle Pläne in "Höhenkurven ZIP" -> out/<Plan>.dxf
         python hoehenkurven.py E2a60 -j 1      einzelne Pläne
"""
import argparse
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# PROJ-/GDAL-Pfade anderer Programme (z.B. PostGIS) entfernen, sonst lädt rasterio falsche Projektionsdaten
for v in ("PROJ_LIB", "PROJ_DATA", "GDAL_DATA"):
    os.environ.pop(v, None)

import cv2
import fiona
import numpy as np
import rasterio
from scipy import ndimage, sparse
from scipy.spatial import cKDTree
from shapely.affinity import affine_transform
from shapely.geometry import LineString, mapping
from skimage import feature, morphology

# Ordner: Planscans (TIF mit TFWX) und Ausgabe
HIER = Path(__file__).parent
PLAENE, ZIEL = HIER / "Höhenkurven ZIP", HIER / "out"

# Parameter je Schritt, Masse in Papier-mm
# 1 Tinte
STRICH_MAX = 0.7                    # mm: breitere dunkle Flächen (Gebäude, kräftige Grenzen) sind keine Kurven
TINTE_TIEF, TINTE_HOCH = 18, 40     # Kontrast zum Papier (0-255), Hysterese
# 2 Punkt- und Strichlinien
GLIED_PUNKT = 1.2                   # mm: Punkte (auch Dreiecke, Tupfer) bis zu dieser Grösse
STRICH_LANG, STRICH_SCHLANK = (0.5, 4.0), 2.0   # mm Länge, Länge/Breite eines Strichs
STRICH_KNICK, GLIED_KNICK = 25, 35  # Grad: Strich und Verbindung gleich gerichtet; so stark darf eine Punktkette abbiegen
GLIED_MIN = 4                       # Glieder einer Kette mit weniger als zwei Strichen
PUNKT_FARBE, PUNKT_KETTE = 0.15, 5.0   # feine farbige Punktreihen: Farbdichte der Punkte (OD), Ketten ab mm
PUNKT_LUECKE, PUNKT_TREU = 0.25, 0.2   # höchstens so viel der Lücken halb so farbig; Linien so nah (mm) an der Kette bleiben
LUECKE_KLEIN = 1.5                  # mm: Lücke zwischen Gliedern und kleine Unterbrüche im Skelett
# 3 Skelett
GERADE_STUFEN = ((40, 1, 0.95, 0), (60, 1, 0.95, 1), (100, 2, 0.90, 2))   # Hough: mm, Toleranz px, Anteil, Lücke mm
STUMMEL, MIN_STUECK = 0.6, 3.0      # mm: kürzere Äste an Knoten / kleinere Teile (Schrift, Signaturen) weg
MAX_KNICK = 35                      # Grad: so gerade muss eine Verbindung durch einen Knoten oder über eine Lücke laufen
KREIS_MAX, KREIS_RUND = 5.0, 0.4    # mm, Rundheit: kleine runde Schlaufen sind Signaturen (Messpunkt, Baum)
# 4 Farbe
OD = -np.log10((np.arange(256) + 1) / 256)      # optische Dichte je Grauwert (Papier = 0)
OD_MIN = 0.05                       # blassere Linien haben keine messbare Farbe
FARBE_FACH, FARBE_GLAETTEN, FARBE_GIPFEL = 0.01, 2, 0.06    # Farbhistogramm: Fach, Glättung (Fächer), Gipfelabstand
FARBE_BUNT, FARBE_BUNT_ANTEIL = 0.15, 0.3      # ab dieser Chromatizität farbig; farbige Tinte gewinnt ab diesem Anteil
FARBE_TON = 40                      # Grad: farbige Tinten mit ähnlichem Farbton gehören zur Kurventinte
FARBE_ANTEIL = 0.5                  # Linien mit so viel Kurventinte (nach Dichte gewichtet) bleiben
FARBE_ABSCHNITT = 1.0               # mm: verworfene Linien abschnittweise so prüfen (farbige Kurve an schwarzer Linie)
ABSCHNITT_GERADE = 0.25             # mm: so gerade verworfene Linien (Koordinatengitter, Grenzen) nicht abschnittweise
FREMD_FARBE = 0.4                   # schwarze Kurven: so weit abweichende Tinte (je mm gemittelt) ist Farbstift, Schrift
BAND_OD, BAND_TON, BAND_BREIT, BAND_LAENGS = 0.025, 0.25, 25.0, 15   # schwarze Kurven, Strassen in Farbstift: ab OD,
                                    # Farbort so weit vom vergilbten Papier, bis mm breit; Grad: Linie läuft längs
BAND_LANG = 6, 40.0                 # Strassen sind so oft länger als breit und so lang (mm; Häuser, Zonen kompakt)
BAND_RAND = 30.0                    # mm: vergilbter Papierrand (so nah am hellen Scan-Hintergrund) ist keine Strasse
FARBE_TRENNT = 0.1                  # farbige Kurventinte trennt die Situation ab, wenn so viel Länge anders gefärbt ist
MUSTER_MIN = 10.0                   # mm: Musterlinien für die Kurvenfarbe sind länger und nicht linealgerade
BLEISTIFT_MAX, TUSCHE_FAKTOR, BLEISTIFT_ANTEIL = 1.0, 2.0, 0.1   # Bleistift hell, Tusche doppelt so dunkel
ECKE_WINKEL = 60                    # Grad: schärfere Knicke sind Ecken (Höhenkurven haben keine)
BREITE_FAKTOR = 1.6                 # x typische Strichbreite: kräftigere Linien sind keine Höhenkurven
# 5 Verbinden
LUECKE_GROSS = 8.0                  # mm: Lücken zwischen Kurvenstücken (Beschriftung, Signaturen)
ENDE_KUERZEN, RICHTUNG_MM = 0.4, 1.5    # mm: Haken am Ende weglassen; Laufrichtung aus so viel Kurvenende
STUECK_KURZ, KNICK_KURZ = 4.0, 20   # mm, Grad: an kürzere Stücke nur fast geradeaus anschliessen
ENDE_LANG, ENDE_LUECKE, KNICK_ENDE = 10.0, 4.0, 100   # mm, mm, Grad: Endstück bis an Strasse/Grenze: Länge, Lücke, Knick
BRUECKE_QUER = 30                   # Grad: so stark darf eine Brücke von der Richtung der Nachbarkurven abweichen
MIN_KURVE, KUPPE_MIN = 20.0, 10.0   # mm: kürzere offene Kurven / geschlossene Kurven (Kuppen) nicht exportieren
KURZ_MIN, KURZ_FELD, KURZ_ANTEIL = 10.0, 20, 0.8   # mm, Grad: kürzere Stücke bleiben (farbige Kurventinte), wenn
                                    # sie zu diesem Anteil so genau dem Feld der exportierten Kurven folgen
RAND_MM, RAND_ANTEIL = 12.0, 0.8     # mm: Linien zu diesem Anteil so nah am Bildrand sind Blattrand oder Planrahmen
# 6 Regeln (Feld = mittlere Richtung der Nachbarkurven)
FELD_SCHRITT = 1.0                  # mm: Abtastpunkte entlang der Linien
SIGMA = (1.0, 8.0)                  # mm: Reichweite des Felds = 0.8 x Abstand zur Nachbarlinie, so begrenzt
FELD_LANG = (5.0, 20.0)             # mm: Linien ab dieser Länge bilden das Feld (beim Verbinden, bei den Regeln)
KOHAERENZ = 0.6                     # so einheitlich müssen die Nachbarlinien gerichtet sein
QUER, QUER_ANTEIL = 35, 0.5         # Grad: quer zum Feld; Linie ganz weg, wenn so viel ihrer Länge quer läuft
KONFLIKT_ABSTAND, KONFLIKT_WEIT, KONFLIKT_WINKEL = 1.2, 3.0, 40     # mm, mm, Grad: steile Annäherung
KONFLIKT_VIELE, KONFLIKT_PARTNER = 3, 15.0     # von so vielen Linien ab dieser Länge (mm) gekreuzt: keine Kurve
INSTRUMENT_MM, INSTRUMENT_REST = 30.0, 0.05    # mm: Lineal-/Zirkellinie, wenn auf so viel Länge so genau
GERADE_REST = 0.15                  # mm: so gerade ganze Linien bleiben nur parallel zu gekrümmten Nachbarkurven
VEREINFACHUNG = 0.08                # mm: Douglas-Peucker für das DXF
K3 = np.ones((3, 3), np.uint8)


class Plan:
    # ein Planscan: Bild (RGB), Auflösung in dpi und Georeferenz
    def __init__(self, pfad: Path):
        self.name = pfad.stem
        with rasterio.open(pfad) as src:
            res = abs(src.transform.a)
            self.dpi = round(1 / res) if res < 0.05 else 300        # Scan trägt 1/300 oder 1/400 Zoll
            a = src.read()
        self.bild = np.ascontiguousarray(np.moveaxis(a[:3] if len(a) >= 3 else np.repeat(a[:1], 3, 0), 0, -1))
        self.transform = georeferenz(pfad)

    def px(self, mm):
        # Papier-mm -> Pixel
        return mm * self.dpi / 25.4


def georeferenz(pfad: Path):
    # Pixelecke -> LV95 aus dem World-File (ArcGIS .tfwx oder .tfw; die Werte beziehen sich auf die Pixelmitte)
    for wf in (pfad.with_suffix(".tfwx"), pfad.with_suffix(".tfw")):
        if wf.exists():
            a, d, b, e, c, f = (float(v) for v in wf.read_text().split()[:6])
            return rasterio.Affine(a, b, c - a / 2 - b / 2, d, e, f - d / 2 - e / 2)
    return None


# ===== 1 Tinte, 2 Punkt- und Strichlinien =====================================================================
def tinte(plan: Plan):
    # Papier auf Weiss normieren (Hintergrund = Median der verkleinerten Karte), dunkelster Kanal, Black-Top-Hat,
    # Hysterese: schwache Striche, die irgendwo stark sind
    klein = cv2.resize(plan.bild, None, fx=1 / 8, fy=1 / 8, interpolation=cv2.INTER_AREA)
    plan.norm = cv2.divide(plan.bild, cv2.resize(cv2.medianBlur(klein, 31), plan.bild.shape[1::-1]), scale=255)
    r = max(int(round(plan.px(STRICH_MAX) / 2)), 1)
    bh = cv2.morphologyEx(plan.norm.min(axis=2), cv2.MORPH_BLACKHAT, morphology.disk(r).astype(np.uint8))
    bh = cv2.GaussianBlur(bh, (5, 5), 0)
    n, lab = cv2.connectedComponents((bh >= TINTE_TIEF).astype(np.uint8))
    stark = np.bincount(lab[bh >= TINTE_HOCH], minlength=n) > 0
    stark[0] = False
    plan.roh = stark[lab]
    return plan.roh.copy()


def glieder_verbinden(maske, plan: Plan, punkte=False):
    # Punkt-, Strich- und Strichpunktlinien: kleine Flecken, die als glatte Kette hintereinander liegen, Ende an Ende
    # verbinden (Richtung und Länge eines Strichs aus den zweiten Momenten wie bei regionprops). Kleinste Lücke
    # zuerst; jedes Strichende einmal und in Strichrichtung, jeder Punkt zweimal und fast geradeaus; nie über Tinte.
    # punkte: alle Flecken als Punkte behandeln (feine Punktreihen, deren Punkte länglich verschmiert sind)
    n, lab, st, cen = cv2.connectedComponentsWithStats(maske.astype(np.uint8), connectivity=8)
    links = np.zeros(maske.shape, np.uint8)
    gross = st[:, 2:4].max(1)
    klein = gross <= plan.px(STRICH_LANG[1])
    klein[0] = False
    ys, xs = np.nonzero(klein[lab])
    l = lab[ys, xs]
    dx, dy, anz = xs - cen[l, 0], ys - cen[l, 1], np.maximum(np.bincount(l, minlength=n), 1)
    sxx, syy, sxy = (np.bincount(l, w, n) / anz for w in (dx * dx, dy * dy, dx * dy))
    spur, diff = sxx + syy, np.sqrt((sxx - syy) ** 2 + 4 * sxy ** 2)
    lam1, lam2 = (spur + diff) / 2, np.maximum((spur - diff) / 2, 1e-6)
    halb = np.sqrt(3 * lam1)                                # halbe Länge eines gleichmässigen Strichs
    strich = klein & (not punkte) & (2 * halb >= plan.px(STRICH_LANG[0])) & (np.sqrt(lam1 / lam2) >= STRICH_SCHLANK)
    ids = np.flatnonzero(strich | (klein & (gross <= plan.px(GLIED_PUNKT))))
    if len(ids) < 2:
        return links > 0
    ist_strich, w = strich[ids], 0.5 * np.arctan2(2 * sxy[ids], sxx[ids] - syy[ids])
    u, c = np.c_[np.cos(w), np.sin(w)], cen[ids]
    ausd = np.where(ist_strich, halb[ids], gross[ids] / 2)   # Mitte bis Rand in Kettenrichtung
    a, b = cKDTree(c).query_pairs(2 * ausd.max() + plan.px(LUECKE_KLEIN), output_type="ndarray").T
    v = c[b] - c[a]
    dist = np.maximum(np.hypot(v[:, 0], v[:, 1]), 1e-9)
    v /= dist[:, None]
    lk, ua, ub, cs = dist - ausd[a] - ausd[b], (u[a] * v).sum(1), (u[b] * v).sum(1), np.cos(np.radians(STRICH_KNICK))
    gut = ((lk >= -plan.px(0.25)) & (lk <= plan.px(LUECKE_KLEIN)) & (~ist_strich[a] | (abs(ua) >= cs))
           & (~ist_strich[b] | (abs(ub) >= cs)) & (~(ist_strich[a] & ist_strich[b]) | (abs((u[a] * u[b]).sum(1)) >= cs)))
    a, b, v, lk, ua, ub = a[gut], b[gut], v[gut], lk[gut], ua[gut], ub[gut]
    sa, sb = np.where(ua > 0, 1, -1), np.where(ub < 0, 1, -1)            # Seite des Strichs zum Partner
    pa = c[a] + (np.where(ist_strich[a], sa * ausd[a], 0)[:, None] * u[a])
    pb = c[b] + (np.where(ist_strich[b], sb * ausd[b], 0)[:, None] * u[b])
    q = np.round(pa[:, None] + np.linspace(0.2, 0.8, 7)[None, :, None] * (pb - pa)[:, None]).astype(int)
    ql = lab[np.clip(q[..., 1], 0, lab.shape[0] - 1), np.clip(q[..., 0], 0, lab.shape[1] - 1)]
    frei = ((ql == 0) | (ql == ids[a][:, None]) | (ql == ids[b][:, None])).all(1)
    cos_p = -np.cos(np.radians(GLIED_KNICK))
    kette, belegt, grad, aussen, gewaehlt = np.arange(len(ids)), set(), np.zeros(len(ids), int), {}, []

    def wurzel(x):
        while kette[x] != x:
            x = kette[x] = kette[kette[x]]
        return x

    for k in np.flatnonzero(frei)[np.argsort(lk[frei], kind="stable")]:
        enden = ((a[k], sa[k], v[k]), (b[k], sb[k], -v[k]))
        if wurzel(a[k]) == wurzel(b[k]) or not all(
                (x, s) not in belegt if ist_strich[x] else grad[x] == 0 or (grad[x] == 1 and aussen[x] @ r <= cos_p)
                for x, s, r in enden):
            continue
        for x, s, r in enden:
            belegt.add((x, s))
            aussen.setdefault(x, r)
            grad[x] += 1
        kette[wurzel(a[k])] = wurzel(b[k])
        gewaehlt.append(k)
    wz = np.array([wurzel(x) for x in range(len(ids))])
    gut = (np.bincount(wz, ist_strich, len(ids)) >= 2) | (np.bincount(wz, minlength=len(ids)) >= GLIED_MIN)
    for k in gewaehlt:
        if gut[wz[a[k]]]:
            cv2.line(links, tuple(int(x) for x in np.round(pa[k])), tuple(int(x) for x in np.round(pb[k])), 1, 2)
    return links > 0


# ===== 3 Skelett und Linienstücke =============================================================================
# Kreuzungszahl: Wechsel 0->1 im Kreis der 8 Nachbarn (1 = Ende, 2 = Linie, >=3 = Knoten), per Tabelle
KREUZUNG = np.array([sum((c >> i) & 1 == 0 and (c >> (i + 1) % 8) & 1 == 1 for i in range(8)) for c in range(256)], np.uint8)
K_CODE = np.array([[1, 2, 4], [128, 0, 8], [64, 32, 16]], np.float32)


def kreuzungszahl(sk):
    # Kreuzungszahl für jedes Skelettpixel (0 ausserhalb des Skeletts)
    s = sk.astype(np.uint8)
    return cv2.LUT(cv2.filter2D(s, cv2.CV_8U, K_CODE, borderType=cv2.BORDER_CONSTANT), KREUZUNG) * s


def geraden_entfernen(sk, plan: Plan):
    # Lange Linealgeraden (Rahmen, Koordinatengitter, Grenzen): Hough im verkleinerten Skelett, nachgemessen im vollen
    # Skelett je Abschnitt der Mindestlänge. So gerade ist eine Höhenkurve über 40 mm praktisch nie.
    f = 4
    klein = cv2.dilate(sk.astype(np.uint8), np.ones((f, f), np.uint8), anchor=(0, 0))[::f, ::f]
    weg = np.zeros(sk.shape, np.uint8)
    for mm, band, anteil, luecke_mm in GERADE_STUFEN:
        lang = plan.px(mm)
        linien = cv2.HoughLinesP(klein, 1, np.pi / 360, int(lang / f / 2), minLineLength=lang / f,
                                 maxLineGap=plan.px(max(luecke_mm, 1)) / f + 1)
        for x1, y1, x2, y2 in (linien.reshape(-1, 4) * f + f / 2 if linien is not None else []):
            p1, d = np.array([x1, y1]), np.array([x2 - x1, y2 - y1])
            n_ab = int(np.hypot(*d) // lang)
            for i in range(n_ab):
                a, e = gerade_pruefen(sk, p1 + d * i / n_ab, p1 + d * (i + 1) / n_ab, f + 1, band, anteil,
                                      plan.px(luecke_mm))
                if a is not None:
                    cv2.line(weg, a, e, 1, 2 * band + 1)
    plan.geraden = weg > 0
    return sk & ~plan.geraden, plan.geraden


def gerade_pruefen(sk, p1, p2, such, band, anteil, luecke):
    # Skelett quer zur Strecke p1-p2 (± such px), Ausgleichsgerade, Anteil der Stellen mit Skelett nahe der Geraden
    # (Lücken bis luecke px zählen mit) -> Endpunkte der Geraden oder (None, None)
    lsehne = np.hypot(*(p2 - p1))
    u, t, o = (p2 - p1) / lsehne, np.arange(lsehne), np.arange(-such, such + 1)
    x = np.round(p1[0] + t[:, None] * u[0] - o * u[1]).astype(int)
    y = np.round(p1[1] + t[:, None] * u[1] + o * u[0]).astype(int)
    ok = (x >= 0) & (x < sk.shape[1]) & (y >= 0) & (y < sk.shape[0])
    hit = np.zeros(x.shape, bool)
    hit[ok] = sk[y[ok], x[ok]]
    stelle = hit.any(1)
    if stelle.sum() < 0.7 * len(t):
        return None, None
    gerade = np.polyfit(t[stelle], [o[h][np.argmin(abs(o[h]))] for h in hit[stelle]], 1)
    nah = (hit & (abs(o - np.polyval(gerade, t)[:, None]) <= band + 0.5)).any(1)
    nah = ndimage.binary_closing(nah, np.ones(int(luecke) + 1)) | nah if luecke >= 1 else nah
    if nah.mean() < anteil:
        return None, None
    a, e = (p1 + s * u + np.polyval(gerade, s) * np.array([-u[1], u[0]]) for s in (0, lsehne))
    return tuple(np.round(a).astype(int)), tuple(np.round(e).astype(int))


def astrichtung(lab, s, yy, xx, r):
    # Richtung aus dem Stück s hinaus an seinem Pixel (yy, xx): weg vom Schwerpunkt des Stücks im Fenster ±r
    pad, d = np.pad(lab, r), np.zeros((len(yy), 2))
    for dy in range(-r, r + 1):
        for dx in range(-r, r + 1):
            d -= (pad[yy + r + dy, xx + r + dx] == s)[:, None] * np.array([dx, dy])
    return d / np.maximum(np.hypot(d[:, 0], d[:, 1]), 1e-9)[:, None]


def luecken_schliessen(sk, plan: Plan):
    # Kleine Unterbrüche (Strichlinien, Kreuzungen, blasse Stellen): Enden verschiedener Stücke, die aufeinander zu
    # zeigen, gerade verbinden, wenn die Brücke keine andere Linie berührt; kürzeste zuerst
    _, lab = cv2.connectedComponents(sk.astype(np.uint8), connectivity=8)
    ys, xs = np.nonzero(kreuzungszahl(sk) == 1)
    p = np.c_[xs, ys].astype(float)
    i, j = cKDTree(p).query_pairs(plan.px(LUECKE_KLEIN), output_type="ndarray").T
    fremd = lab[ys[i], xs[i]] != lab[ys[j], xs[j]]
    i, j, r, e = i[fremd], j[fremd], np.zeros((len(p), 2)), np.unique(np.r_[i[fremd], j[fremd]])
    r[e] = astrichtung(lab, lab[ys[e], xs[e]], ys[e], xs[e], int(plan.px(1.0)))
    v = p[j] - p[i]
    d = np.hypot(v[:, 0], v[:, 1])
    gut = ((r[i] * v).sum(1) >= np.cos(np.radians(45)) * d) & ((r[j] * -v).sum(1) >= np.cos(np.radians(45)) * d) & (d > 0)
    aus, benutzt = sk.astype(np.uint8), set()
    for k in np.flatnonzero(gut)[np.argsort(d[gut], kind="stable")]:
        if i[k] in benutzt or j[k] in benutzt:
            continue
        (x1, y1), (x2, y2) = p[i[k]].astype(int), p[j[k]].astype(int)
        x0, y0 = max(min(x1, x2) - 3, 0), max(min(y1, y2) - 3, 0)
        probe = np.zeros((abs(y2 - y1) + 7, abs(x2 - x1) + 7), np.uint8)   # Brücke 3 px breit, ohne die Enden
        cv2.line(probe, (x1 - x0, y1 - y0), (x2 - x0, y2 - y0), 1, 3)
        cv2.circle(probe, (x1 - x0, y1 - y0), 2, 0, -1)
        cv2.circle(probe, (x2 - x0, y2 - y0), 2, 0, -1)
        teil = aus[y0:y0 + probe.shape[0], x0:x0 + probe.shape[1]]
        if not (probe[:teil.shape[0], :teil.shape[1]] & teil).any():
            cv2.line(aus, (int(x1), int(y1)), (int(x2), int(y2)), 1, 1)
            benutzt |= {i[k], j[k]}
    return aus > 0


def knoten_aufloesen(sk, plan: Plan):
    # Höhenkurven kreuzen und berühren sich nie: an jedem Knoten die Äste trennen, Stummel (Härchen, Schraffur)
    # abschneiden und nur die geradesten Astpaare wieder verbinden
    knoten = cv2.dilate((kreuzungszahl(sk) >= 3).astype(np.uint8), morphology.disk(3).astype(np.uint8))
    nz, zlab = cv2.connectedComponents(knoten)
    zl = cv2.dilate(zlab.astype(np.float32), K3).astype(np.int32)           # Zone + Rand
    n, lab, st, _ = cv2.connectedComponentsWithStats((sk & (knoten == 0)).astype(np.uint8), connectivity=8)
    rand = (lab > 0) & (zl > 0)
    paar = np.unique(lab[rand].astype(np.int64) * nz + zl[rand])
    stummel = (np.bincount(paar // nz, minlength=n) == 1) & (st[:, 4] < plan.px(STUMMEL))
    stummel[0] = True
    lab[stummel[lab]] = 0
    yy, xx = np.nonzero((lab > 0) & (zl > 0))
    z, s = zl[yy, xx], lab[yy, xx]
    _, erst = np.unique(z.astype(np.int64) * n + s, return_index=True)    # je Knoten und Ast ein Randpixel
    yy, xx, z, s = yy[erst], xx[erst], z[erst], s[erst]
    d, aus, cos_max = astrichtung(lab, s, yy, xx, int(plan.px(0.5))), (lab > 0).astype(np.uint8), -np.cos(np.radians(MAX_KNICK))
    o = np.argsort(z, kind="stable")
    for g in np.split(o, np.flatnonzero(np.diff(z[o])) + 1):
        c = d[g] @ d[g].T
        i, j = np.triu_indices(len(g), 1)
        frei = np.ones(len(g), bool)
        for k in np.argsort(c[i, j]):                       # geradestes Paar zuerst
            if c[i[k], j[k]] >= cos_max:
                break
            if frei[i[k]] and frei[j[k]]:
                p, q = g[i[k]], g[j[k]]
                cv2.line(aus, (int(xx[p]), int(yy[p])), (int(xx[q]), int(yy[q])), 1, 1)
                frei[i[k]] = frei[j[k]] = False
    return aus > 0


def kleine_entfernen(sk, plan: Plan, min_mm=MIN_STUECK):
    # Schrift, Staub, Signaturen: kleine Ausdehnung; kleine runde Schlaufen (Messpunkt-, Kotenkreise), die frei
    # stehen oder an höchstens zwei Stellen an einer Linie hängen (die Masche einer Schraffur hat mehr Knoten)
    n, lab, st, _ = cv2.connectedComponentsWithStats(sk.astype(np.uint8), connectivity=8)
    gross = st[:, 2:4].max(1) >= plan.px(min_mm)
    gross[0] = False
    aus = gross[lab].astype(np.uint8)
    konturen, hier = cv2.findContours(aus, cv2.RETR_CCOMP, cv2.CHAIN_APPROX_NONE)
    knoten = cv2.dilate((kreuzungszahl(aus) >= 3).astype(np.uint8), K3)
    for c, (_, _, _, eltern) in zip(konturen, hier[0] if hier is not None else []):
        x, y, w, h = cv2.boundingRect(c)
        umfang = cv2.arcLength(c, True)
        if eltern < 0 or max(w, h) >= plan.px(KREIS_MAX) or 4 * np.pi * cv2.contourArea(c) < KREIS_RUND * umfang ** 2:
            continue
        x0, y0 = max(x - 3, 0), max(y - 3, 0)
        ring = np.zeros((h + 6, w + 6), np.uint8)
        cv2.drawContours(ring, [c - (x0, y0)], -1, 1, 3)
        ring = ring[:knoten.shape[0] - y0, :knoten.shape[1] - x0]
        if cv2.connectedComponents(ring & knoten[y0:y0 + ring.shape[0], x0:x0 + ring.shape[1]])[0] - 1 <= 2:
            cv2.drawContours(aus, [c], -1, 0, 2)
    return aus > 0


def ketten(sk) -> list:
    # 1-px-Skelett in geordnete Pixelketten zerlegen: zuerst von den Enden aus, übrig bleiben geschlossene Linien
    h, w = sk.shape
    flach, nb, erg = sk.ravel().copy(), kreuzungszahl(sk).ravel(), []
    for start in np.r_[np.flatnonzero(nb == 1), np.flatnonzero(flach)]:
        if not flach[start]:
            continue
        k, p = [start], start
        flach[p] = False
        while True:
            for s in (-w, w, -1, 1, -w - 1, -w + 1, w - 1, w + 1):
                q = p + s
                if 0 <= q < flach.size and flach[q] and abs(q % w - p % w) <= 1:
                    break
            else:
                break
            flach[q] = False
            k.append(q)
            p = q
        if nb[start] != 1 and len(k) > 2:
            k.append(start)                                 # geschlossen (Kuppe, Mulde)
        if len(k) >= 3:
            erg.append(list(zip(*divmod(np.array(k), w))))
    return erg


def pixelmaske(ks: list, form):
    # Linien als Maske (1 = Pixel einer Linie)
    m = np.zeros(form, np.uint8)
    for k in ks:
        m[tuple(np.array(k).T)] = 1
    return m


def laenge(k) -> float:
    # Länge einer Pixelkette in Pixel
    return float(np.hypot(*np.diff(np.asarray(k, float), axis=0).T).sum()) if len(k) > 1 else 0.0


def geschlossen(k) -> bool:
    # geschlossene Linie: erster und letzter Punkt gleich
    return len(k) > 3 and tuple(k[0]) == tuple(k[-1])


# ===== 4 Farbe und Form der Stücke ============================================================================
def gipfel(punkte, gewicht, fach, glaetten):
    # Gipfel im geglätteten, gewichteten Histogramm (Tintengruppen) -> Lage der Gipfel
    lo = punkte.min(0) - 3 * fach * glaetten
    idx = ((punkte - lo) / fach).astype(int)
    h = np.zeros(idx.max(0) + int(6 * glaetten) + 1)
    np.add.at(h, tuple(idx.T), gewicht)
    h = ndimage.gaussian_filter(h, glaetten)
    g = feature.peak_local_max(h, min_distance=max(int(FARBE_GIPFEL / fach), 1), threshold_rel=0.01, exclude_border=False)
    return g * fach + lo


def farbort(od):
    # OD-Chromatizität (x = Blau-Rot, y = Grün-Mitte), unabhängig davon, wie kräftig die Tinte ist
    cn = od / np.maximum(od.sum(1), 1e-9)[:, None]
    return np.c_[cn[:, 2] - cn[:, 0], cn[:, 1] - (cn[:, 0] + cn[:, 2]) / 2]


def tintenpixel(ks: list, plan: Plan, r=0):
    # Tintenpixel der Linien (nach Linie sortiert) -> Linie, Index in der Linie, OD je Kanal (R, G, B), über
    # (2r+1)² Pixel gemittelt
    a, n = np.concatenate([np.asarray(k) for k in ks]), np.array([len(k) for k in ks])
    lid, pos = np.repeat(np.arange(len(ks)), n), np.arange(len(a)) - np.repeat(np.cumsum(n) - n, n)
    m, (h, w) = plan.roh[a[:, 0], a[:, 1]], plan.roh.shape
    od = sum(OD[plan.norm[np.clip(a[m, 0] + dy, 0, h - 1), np.clip(a[m, 1] + dx, 0, w - 1)]]
             for dy in range(-r, r + 1) for dx in range(-r, r + 1))
    return lid[m], pos[m], od / (2 * r + 1) ** 2


def kurventinte(xy, plan: Plan):
    # je Tintenpixel (Farbort): gehört die nächste Tinte des Plans zur Kurventinte?
    zentren, kurve = plan.tinten
    return kurve[np.argmin(((xy[:, None] - zentren[None]) ** 2).sum(2), 1)]


def kurvenanteil(ks: list, plan: Plan):
    # je Linie der Anteil Kurventinte nach Dichte
    lid, _, od = tintenpixel(ks, plan)
    s = od.sum(1)
    return np.bincount(lid, s * kurventinte(farbort(od), plan), len(ks)) / np.maximum(np.bincount(lid, s, len(ks)), 1e-9)


def farbe_pruefen(ks: list, plan: Plan, melde=print) -> list:
    # Kurvenfarbe je Plan: Farbe jeder Linie = Median des Farborts ihrer Tintenpixel. Gipfel im Farbhistogramm =
    # Tinten; Kurventinte = Tinte mit den meisten Musterlinien; farbig gewinnt gegen Schwarz schon ab
    # FARBE_BUNT_ANTEIL, ähnliche Farbtöne gehören dazu. Es bleiben Linien in Kurventinte oder mit mehrheitlich
    # Kurventinte nach Dichte (punktierte Kurve über grauem Bleistift). Ist die Kurventinte farbig, bleiben von den
    # übrigen Linien die Abschnitte in Kurventinte (Kurve hängt an Baumkrone, Weg). Ist sie neutral: Farbstift und
    # Schrift weg, Bleistift (hellgrau) von Tusche (schwarz) trennen.
    lid, pos, od = tintenpixel(ks, plan)
    s, xy = od.sum(1), farbort(od)
    gemessen = np.bincount(lid, minlength=len(ks)) >= 5
    farbe, dichte = np.full((len(ks), 2), np.nan), np.full(len(ks), np.nan)
    for i in np.flatnonzero(gemessen):                      # Median je Linie (Pixel sind nach Linie sortiert)
        sel = slice(np.searchsorted(lid, i), np.searchsorted(lid, i, "right"))
        dichte[i] = np.median(s[sel])
        farbe[i] = np.median(xy[sel], axis=0) if dichte[i] >= OD_MIN else np.nan
    gemessen &= ~np.isnan(farbe[:, 0])
    l = np.array([laenge(k) for k in ks])
    muster = gemessen & (l >= plan.px(MUSTER_MIN)) & ~np.array([linealgerade(k, plan, 1.5) for k in ks])
    if muster.sum() < 5:
        return ks
    zentren = gipfel(farbe[gemessen], l[gemessen], FARBE_FACH, FARBE_GLAETTEN)
    gruppe = np.argmin(((farbe[:, None] - zentren[None]) ** 2).sum(2), 1)
    musterlaenge, chroma = np.bincount(gruppe[muster], l[muster], len(zentren)), np.hypot(*zentren.T)
    haupt = int(np.argmax(musterlaenge))
    bunt = (chroma >= FARBE_BUNT) & (musterlaenge >= FARBE_BUNT_ANTEIL * musterlaenge[haupt])
    if chroma[haupt] < FARBE_BUNT and bunt.any():
        haupt = int(np.argmax(np.where(bunt, musterlaenge, 0)))
    plan.kurventinte_farbig = chroma[haupt] >= FARBE_BUNT
    ton = np.arctan2(zentren[:, 1], zentren[:, 0])
    kurve = (np.arange(len(zentren)) == haupt) | (plan.kurventinte_farbig & (chroma >= FARBE_BUNT)
                                                  & (winkelabstand(ton, ton[haupt]) <= np.radians(FARBE_TON)))
    g = np.argmin(((xy[:, None] - zentren[None]) ** 2).sum(2), 1)
    if plan.kurventinte_farbig:
        # Gegenfarbe (blauer Bach zu roten Kurven) ist nie Kurventinte, ausser sie verschwindet über 3x3 Pixel
        # gemittelt: dann ist sie nur der Farbsaum einer Linie (Scanner-Versatz der Farbkanäle)
        xy3 = farbort(tintenpixel(ks, plan, 1)[2])
        z3 = np.array([np.median(xy3[g == i], 0) if (g == i).any() else z for i, z in enumerate(zentren)])
        kurve &= ~((np.hypot(*z3.T) >= FARBE_BUNT) & (z3 @ zentren[haupt] < 0))
    plan.tinten, pk = (zentren, kurve), kurve[g]
    anteil = np.bincount(lid, s * pk, len(ks)) / np.maximum(np.bincount(lid, s, len(ks)), 1e-9)
    behalten = ~gemessen | kurve[gruppe] | (anteil >= FARBE_ANTEIL)
    if not plan.kurventinte_farbig:
        # mehrheitlich farbige Linien (Farbstift der Strassen, Schrift) weg: Tinte je mm gemittelt (sonst Rauschen)
        _, erst, g = np.unique(lid * 10 ** 6 + pos // int(plan.px(1)), return_index=True, return_inverse=True)
        og = np.stack([np.bincount(g, od[:, c]) for c in range(3)], 1)
        plan.band = farbbaender(plan)                       # in Strassen färbt der Farbstift auch die Kurven
        yx = np.concatenate([np.asarray(k) for k in ks])[np.r_[0, np.cumsum([len(k) for k in ks])][lid] + pos]
        fremd = og.sum(1) * (np.hypot(*(farbort(og) - zentren[haupt]).T) >= FREMD_FARBE) * (
            np.bincount(g, np.isfinite(im_band(plan, yx))) == 0)
        behalten &= np.bincount(lid[erst], fremd, len(ks)) <= FARBE_ANTEIL * np.bincount(lid[erst], og.sum(1), len(ks))
        sel = behalten & gemessen                           # Bleistift neben Tusche (Nachführungspläne)?
        merkmal = np.c_[farbe[sel], np.log10(np.clip(dichte[sel], OD_MIN, 4)) / 2]
        z = gipfel(merkmal, l[sel], FARBE_FACH, FARBE_GLAETTEN)
        g = np.argmin(((merkmal[:, None] - z[None]) ** 2).sum(2), 1)
        d, ml = 10 ** (2 * z[:, 2]), np.bincount(g[muster[sel]], l[sel][muster[sel]], len(z))
        for hell in np.argsort(d):                         # hellste passende Gruppe
            tusche = d >= TUSCHE_FAKTOR * d[hell]
            if (d[hell] <= BLEISTIFT_MAX and np.hypot(*z[hell, :2]) < 0.1 and l[sel][tusche[g]].sum() > l[sel][g == hell].sum()
                    and ml[hell] >= BLEISTIFT_ANTEIL * ml[tusche].sum() > 0):
                behalten[np.flatnonzero(sel)[g != hell]] = False
                melde(f"  Kurven in Bleistift (Dichte {d[hell]:.2f}) neben Tusche")
                break
    plan.farbe_trennt = plan.kurventinte_farbig and l[~behalten].sum() >= FARBE_TRENNT * l.sum()
    melde(f"  Kurventinte {zentren[haupt][0]:+.2f}/{zentren[haupt][1]:+.2f} von {len(zentren)} Tinten, "
          f"{l[~behalten].sum() / l.sum():.0%} der Länge verworfen")
    erg = [k for k, b in zip(ks, behalten) if b]
    if plan.kurventinte_farbig:                             # Dichte + Kurventinte, - andere Tinte, über 1 mm geglättet
        g0 = np.r_[0, np.cumsum([len(k) for k in ks])]
        v = np.zeros(g0[-1])
        v[g0[lid] + pos] = np.where(pk, s, -s)
        for i in np.flatnonzero(~behalten):
            if linealgerade(ks[i], plan, plan.px(ABSCHNITT_GERADE)):
                continue
            d = np.diff(np.r_[0, ndimage.uniform_filter1d(v[g0[i]:g0[i + 1]], int(plan.px(FARBE_ABSCHNITT))) > 0, 0])
            erg += [ks[i][x:e] for x, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1))
                    if laenge(ks[i][x:e]) >= plan.px(MIN_STUECK)]
    return erg


def punktreihen(ks: list, plan: Plan) -> list:
    # Feine Punktreihen in farbiger Kurventinte (nur wenn die Farbe die Situation abtrennt): über der Bleistift-
    # Vorzeichnung verschmelzen die Punkte mit dem Bleistift, die Linie folgt dann dem Bleistift oder fällt weg.
    # Punkte = kleine Flecken mit Farbdichte (ohne Bleistift, Schrift) in Kurventinte, zu Ketten verbunden; Lücken
    # ohne Farbe (sonst blasser Strich). Linien, die neben einer Kette laufen, dort durch die Kette ersetzen; Linien
    # genau auf der Kette bleiben, die Kette ergänzt nur, wo keine Linie liegt.
    lut = np.uint8(np.minimum(OD * 100, 255))               # Farbdichte = OD des dunkelsten - des hellsten Kanals
    f = cv2.subtract(cv2.LUT(plan.norm.min(2), lut), cv2.LUT(plan.norm.max(2), lut))
    farbig = f >= 100 * PUNKT_FARBE
    n, lab, st, _ = cv2.connectedComponentsWithStats(farbig.astype(np.uint8))
    od = np.stack([np.bincount(lab[farbig], OD[plan.norm[farbig]][:, c], n) for c in range(3)], 1)
    pkt = ((st[:, 2:4].max(1) <= plan.px(GLIED_PUNKT)) & kurventinte(farbort(od), plan))[lab] & (lab > 0)
    gl = glieder_verbinden(pkt, plan, True)
    luecke = gl & (cv2.dilate(pkt.astype(np.uint8), np.ones((5, 5), np.uint8)) == 0)
    n, lab, st, _ = cv2.connectedComponentsWithStats((gl | pkt).astype(np.uint8))
    voll = np.bincount(lab[luecke & (cv2.dilate(f, K3) >= 50 * PUNKT_FARBE)], minlength=n)
    gl &= ((st[:, 2:4].max(1) >= plan.px(PUNKT_KETTE)) & (voll <= PUNKT_LUECKE * np.bincount(lab[luecke], minlength=n)))[lab]
    sk = morphology.skeletonize(gl).astype(np.uint8)
    nah, eng = (cv2.dilate(sk, morphology.disk(plan.px(r))) > 0 for r in (GLIED_PUNKT / 2, PUNKT_TREU))
    def schneiden(ersetzt):                                  # Linien ohne die Stücke neben der Kette (wo ersetzt)
        erg = []
        for k in ks:
            i = tuple(np.array(k).T)
            d, weg = np.diff(np.r_[0, nah[i], 0].astype(np.int8)), np.zeros(len(k), bool)
            for a, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
                weg[a:e] = (eng[i][a:e].mean() < 0.8) & (ersetzt[i][a:e].mean() >= 0.5)
            d = np.diff(np.r_[0, ~weg, 0].astype(np.int8))
            erg += [k[a:e] for a, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)) if e - a >= 3]
        return erg
    frei = (sk > 0) & (cv2.dilate(pixelmaske(schneiden(nah), gl.shape), morphology.disk(plan.px(GLIED_PUNKT))) == 0)
    neu = [k for k in ketten(frei) if laenge(k) >= plan.px(MIN_STUECK)]
    # herausgeschnittene Stücke bleiben, wo die Kette nicht eingesetzt wird (dichte Kurvenschar, Bach daneben)
    return schneiden(cv2.dilate(pixelmaske(neu, gl.shape), morphology.disk(plan.px(GLIED_PUNKT / 2))) > 0) + neu


def farbbaender(plan: Plan):
    # Strassen in Farbstift (1/4 Grösse): Striche per Maximumfilter weg, Papier = Median über 50 mm; farbig, anders als
    # vergilbtes Papier, lückenlos (2 mm), ohne breitere Flächen (Zonen) -> Bandrichtung (Strukturtensor 3 mm) oder NaN
    k = cv2.resize(plan.bild, None, fx=1 / 4, fy=1 / 4, interpolation=cv2.INTER_AREA)
    g = k.mean(2)                                           # Scan-Hintergrund heller als Papier, grossflächig
    aussen = cv2.morphologyEx((g > np.median(g) + 15).astype(np.uint8), cv2.MORPH_OPEN, np.ones((int(plan.px(10) / 4),) * 2, np.uint8))
    aussen[[0, -1]], aussen[:, [0, -1]] = 1, 1
    rand = cv2.distanceTransform(1 - aussen, cv2.DIST_L2, 5) < plan.px(BAND_RAND) / 4
    k = cv2.dilate(k, np.ones((int(plan.px(0.6) / 4) + 1,) * 2, np.uint8))
    papier = cv2.resize(cv2.medianBlur(k[::4, ::4].copy(), int(plan.px(50) / 32) * 2 + 1), k.shape[1::-1])
    od = OD[cv2.divide(k, papier, scale=255)].reshape(-1, 3)
    xy, ton = farbort(od), farbort(OD[np.median(papier, (0, 1)).astype(int)][None])
    fl = ((xy[:, 0] >= FARBE_BUNT) & (np.hypot(*(xy - ton).T) >= BAND_TON) & (od.sum(1) >= BAND_OD)).reshape(k.shape[:2])
    fl, r = (cv2.blur(fl.astype(np.float32), (int(plan.px(2) / 4),) * 2) >= 0.25).astype(np.uint8), plan.px(BAND_BREIT / 2) / 4
    flaeche = cv2.distanceTransform(1 - (cv2.distanceTransform(fl, cv2.DIST_L2, 5) > r).astype(np.uint8), cv2.DIST_L2, 5) <= r
    gx, gy = (cv2.Sobel(cv2.GaussianBlur(fl.astype(np.float32), (0, 0), plan.px(1) / 4), cv2.CV_32F, *d) for d in ((1, 0), (0, 1)))
    jxx, jyy, jxy = (cv2.GaussianBlur(a, (0, 0), plan.px(3) / 4) for a in (gx * gx, gy * gy, gx * gy))
    fl &= ~flaeche & ~rand
    n, lab, st, _ = cv2.connectedComponentsWithStats(fl)    # Länge/Breite = Fläche / (2 x grösster Randabstand)²
    zu = cv2.morphologyEx(fl, cv2.MORPH_CLOSE, np.ones((int(plan.px(4) / 4),) * 2, np.uint8))  # fleckig gefüllt
    halb = ndimage.maximum(cv2.distanceTransform(zu, cv2.DIST_L2, 5), lab, np.arange(n))
    fl &= ((st[:, 4] >= BAND_LANG[0] * (2 * halb) ** 2) & (np.hypot(st[:, 2], st[:, 3]) >= plan.px(BAND_LANG[1]) / 4)).astype(np.uint8)[lab]
    return np.where(fl > 0, 0.5 * np.arctan2(2 * jxy, jxx - jyy) + np.pi / 2, np.nan)


def im_band(plan: Plan, yx):
    # Bandrichtung an den Pixeln yx (NaN: keine Strasse)
    b = getattr(plan, "band", np.full((1, 1), np.nan))
    return b[tuple(np.minimum(np.asarray(yx).astype(int) // 4, np.array(b.shape) - 1).T)]


def breite_pruefen(ks: list, maske, plan: Plan) -> list:
    # Höhenkurven sind dünn: Strich (2 x Abstand Mitte-Rand) deutlich breiter als bei den meisten Linien -> weg
    # (Strassenränder, Grenzen, Gebäude); Stücke unter 3 mm werden nicht beurteilt
    dt = cv2.distanceTransform(maske.astype(np.uint8), cv2.DIST_L2, 3)
    b = np.array([2 * np.median(dt[tuple(np.array(k).T)]) for k in ks])
    l = np.array([laenge(k) for k in ks])
    o = np.argsort(b)
    typisch = b[o][np.searchsorted(np.cumsum(l[o]), l.sum() / 2)]          # längengewichteter Median
    return [k for k, bk, lk in zip(ks, b, l) if bk <= BREITE_FAKTOR * typisch or lk < plan.px(3)]


def ecken_trennen(ks: list, plan: Plan) -> list:
    # Höhenkurven haben keine scharfen Ecken: dort auftrennen; gerade Stücke mit Ecken an beiden Enden sind
    # Polygonkanten (Gebäude, Parzellen) und fallen weg - nur bei schwarzen Kurven: farbige trennt schon die Farbe
    # von der Situation, und sie laufen über Wege und durch Baumkronen oft gerade zwischen zwei Knicken
    s, erg, kanten = max(int(plan.px(1.0)), 2), [], not getattr(plan, "kurventinte_farbig", False)
    for k in ks:
        a = np.asarray(k, float)
        if len(a) < 2 * s + 1:
            erg.append(k)
            continue
        v1, v2 = a[s:-s] - a[:-2 * s], a[2 * s:] - a[s:-s]
        ecke = np.zeros(len(a), bool)
        for i in np.flatnonzero((v1 * v2).sum(1) < np.cos(np.radians(ECKE_WINKEL)) * np.hypot(*v1.T) * np.hypot(*v2.T)) + s:
            ecke[max(i - s // 2, 0):i + s // 2 + 1] = True
        teile = np.split(np.arange(len(a)), np.flatnonzero(np.diff(ecke.astype(np.int8))) + 1)
        for n, t in enumerate(teile):
            sehne = a[t[-1]] - a[t[0]]
            quer = np.abs((a[t] - a[t[0]]) @ np.array([sehne[1], -sehne[0]])) / max(np.hypot(*sehne), 1e-9)
            kante = kanten and 0 < n < len(teile) - 1 and quer.max() <= max(1.5, 0.03 * np.hypot(*sehne))
            if not ecke[t[0]] and len(t) >= 3 and not kante:
                erg.append([k[i] for i in t])
    return erg


# ===== 5 Verbinden (geführt vom Richtungsfeld) ==================================================================
def winkelabstand(a, b):
    # Winkel zwischen zwei Richtungen ohne Orientierung (0 .. 90 Grad) in Bogenmass
    return np.abs((np.asarray(a) - np.asarray(b) + np.pi / 2) % np.pi - np.pi / 2)


class Feld:
    # Richtungsfeld: an jedem Ort die mittlere Laufrichtung der Nachbarlinien (Gauss-gewichtet; Winkel verdoppelt,
    # damit Gegenrichtungen sich nicht aufheben). Nur Linien ab min_mm bilden das Feld (sonst bestimmen Schraffur-
    # striche die Richtung). Reichweite = 0.8 x Abstand zur Nachbarlinie (Steilhang 1 mm, flach 10 mm), geglättet.
    def __init__(self, ks: list, plan: Plan, min_mm: float):
        self.plan, p, th, ki = plan, [], [], []
        for k in ks:                                        # Abtastpunkte mit Laufrichtung (aus ±1.5 mm)
            a = np.asarray(k, float)
            s = np.r_[0, np.cumsum(np.hypot(*np.diff(a, axis=0).T))]
            t = np.arange(0, s[-1] + 1e-9, plan.px(FELD_SCHRITT))
            i = np.minimum(np.searchsorted(s, t), len(a) - 1)
            d = a[np.minimum(np.searchsorted(s, t + plan.px(1.5)), len(a) - 1)] - a[np.searchsorted(s, t - plan.px(1.5))]
            p.append(a[i]), th.append(np.arctan2(d[:, 0], d[:, 1])), ki.append(i)
        self.lid = np.repeat(np.arange(len(ks)), [len(i) for i in ki])
        self.p = np.concatenate(p) if p else np.zeros((0, 2))
        self.th, self.ki = (np.concatenate(x) if x else np.zeros(0, int) for x in (th, ki))
        self.q = np.flatnonzero(np.array([laenge(k) >= plan.px(min_mm) for k in ks], bool)[self.lid])
        self.vq = np.c_[np.cos(2 * self.th[self.q]), np.sin(2 * self.th[self.q]), np.ones(len(self.q))]
        self.baum = cKDTree(self.p[self.q]) if len(self.q) else None
        self.alle = cKDTree(self.p) if len(self.p) else None
        self.sigma = np.full(len(self.p), plan.px(SIGMA[1]))
        if self.baum is not None:                           # Abstand zur nächsten fremden Linie
            d, j = self.baum.query(self.p, k=min(32, len(self.q)), distance_upper_bound=plan.px(15))
            d, j = d.reshape(len(self.p), -1), j.reshape(len(self.p), -1)
            fremd = np.isfinite(d) & (self.lid[self.q][np.minimum(j, len(self.q) - 1)] != self.lid[:, None])
            d1 = np.where(fremd.any(1), d[np.arange(len(d)), fremd.argmax(1)], np.inf)
            d1 = np.concatenate([ndimage.median_filter(t, min(11, len(t)), mode="nearest")
                                 for t in np.split(d1, np.flatnonzero(np.diff(self.lid)) + 1)])
            self.sigma = np.clip(0.8 * d1, plan.px(SIGMA[0]), plan.px(SIGMA[1]))

    def gewichte(self, punkte, sigma, ohne, ohne2=None):
        # Gauss-Gewichte (Punkte x feldbildende Punkte) ohne die Linien ohne/ohne2, in Reichweiteklassen gesucht
        stufen = np.geomspace(self.plan.px(SIGMA[0]), max(self.plan.px(SIGMA[1]), sigma.max()), 8)
        klasse, z, sp, w = np.minimum(np.searchsorted(stufen, sigma - 1e-6), 7), [], [], []
        for c in np.unique(klasse):
            sel = np.flatnonzero(klasse == c)
            m = cKDTree(punkte[sel]).sparse_distance_matrix(self.baum, 3 * stufen[c], output_type="coo_matrix")
            r, ql = sel[m.row], self.lid[self.q][m.col]
            fremd = (ql != ohne[r]) & ((ql != ohne2[r]) if ohne2 is not None else True)
            z.append(r), sp.append(m.col), w.append(np.exp(-m.data ** 2 / (2 * sigma[r] ** 2)) * fremd)
        return sparse.csr_matrix((np.concatenate(w), (np.concatenate(z), np.concatenate(sp))), (len(punkte), len(self.q)))

    def auswerten(self, f, sigma):
        # -> Feldwinkel, bestimmt (genug Linien in der Nähe, einheitlich gerichtet)
        koh = np.hypot(f[:, 0], f[:, 1]) / np.maximum(f[:, 2], 1e-9)
        return 0.5 * np.arctan2(f[:, 1], f[:, 0]), (f[:, 2] * self.plan.px(FELD_SCHRITT) >= sigma) & (koh >= KOHAERENZ)

    def richtung(self, punkte, ohne=None, ohne2=None, sigma_min=0.0):
        # Feldwinkel an beliebigen Punkten, ohne die Linien ohne/ohne2 (die eigene Linie zählt nicht mit)
        punkte = np.atleast_2d(np.asarray(punkte, float))
        if self.baum is None or len(punkte) == 0:
            return np.zeros(len(punkte)), np.zeros(len(punkte), bool)
        sigma = np.maximum(self.sigma[self.alle.query(punkte)[1]], self.plan.px(sigma_min))
        ohne = np.full(len(punkte), -1) if ohne is None else np.asarray(ohne)
        return self.auswerten(self.gewichte(punkte, sigma, ohne, ohne2) @ self.vq, sigma)

    def ausschneiden(self, ks: list, raus, min_lauf=1, weg=(), schonen=lambda teil: False):
        # markierte Abtastpunkte (Läufe ab min_lauf) samt Kette herausschneiden, ausser das Kettenstück wird
        # geschont; Linien in weg ganz weglassen
        erg = []
        for li, k in enumerate(ks):
            if li in weg:
                continue
            idx = np.flatnonzero(self.lid == li)
            d = np.diff(np.r_[0, raus[idx].astype(np.int8), 0])
            schnitt = np.zeros(len(k), bool)
            for a, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
                i0, i1 = self.ki[idx[max(a - 1, 0)]], self.ki[idx[min(e, len(idx) - 1)]] + 1
                if e - a >= min_lauf and not schonen(k[i0:i1]):
                    schnitt[i0:i1] = True
            grenzen = np.flatnonzero(np.diff(schnitt.astype(np.int8))) + 1
            erg += [[k[t] for t in teil] for teil, s in zip(np.split(np.arange(len(k)), grenzen), schnitt[np.r_[0, grenzen]])
                    if not s and len(teil) >= 3]
        return erg


def bogen(pa, da, pb, db) -> list:
    # Brücke als kubische Bézier-Kurve: verlässt pa in Richtung da, kommt in pb entgegen db an -> Pixel
    pa, pb = np.array(pa, float), np.array(pb, float)
    d = np.hypot(*(pb - pa))
    s = np.linspace(0, 1, int(2 * d) + 2)[:, None]
    kurve = (1 - s) ** 3 * pa + 3 * (1 - s) ** 2 * s * (pa + da * d / 3) + 3 * (1 - s) * s ** 2 * (pb + db * d / 3) + s ** 3 * pb
    pixel = [tuple(p) for p in np.round(kurve).astype(int)]
    return [p for i, p in enumerate(pixel) if i == 0 or p != pixel[i - 1]]


def drehung(k, plan: Plan) -> float:
    # gesamte Richtungsänderung entlang der Linie (Grad): eine fast geschlossene Schlaufe ~ ±360
    a = np.asarray(k, float)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(a, axis=0).T))]
    w = np.arctan2(*np.diff(a[np.minimum(np.searchsorted(s, np.arange(0, s[-1], plan.px(0.5))), len(a) - 1)], axis=0).T)
    return float(np.degrees(((np.diff(w) + np.pi) % (2 * np.pi) - np.pi).sum())) if len(w) > 1 else 0.0


def zusammenfuehren(ks: list, plan: Plan, form, feld=None) -> list:
    # Stücke zu durchgehenden Kurven verbinden: Enden nah (LUECKE_GROSS), Laufrichtungen passen, Brücke parallel zu
    # den Nachbarkurven (Feld) und ohne andere Linie zu berühren; kürzeste Lücke zuerst, Haken am Ende fallen weg.
    # Eine fast ganz herumlaufende Linie mit kleiner Lücke wird geschlossen (Kuppe, Mulde). Trennt die farbige
    # Kurventinte die Situation ab, darf ein kurzes Endstück, das bis an eine Linealgerade (Strasse, Grenze) läuft,
    # mit einem Knick (KNICK_ENDE) anschliessen.
    ks, offen, belegt = [list(k) for k in ks], [not geschlossen(k) for k in ks], pixelmaske(ks, form) > 0
    n_dir, weg, lmax = int(plan.px(RICHTUNG_MM)), int(plan.px(ENDE_KUERZEN)), plan.px(LUECKE_GROSS)
    rand = cv2.dilate(plan.geraden.astype(np.uint8), K3, iterations=int(plan.px(0.5))) * getattr(plan, "farbe_trennt", 0)

    def endstueck(i, am_ende):                              # kurz, nur das andere Ende an einer Linealgeraden
        k = ks[i]
        return (plan.px(STUECK_KURZ) <= lk[i] < plan.px(ENDE_LANG) and rand[k[0 if am_ende else -1]]
                and not rand[k[-1 if am_ende else 0]])

    def kuerzung(k):
        return weg if len(k) > 3 * weg + n_dir else 0

    def richtung(k, am_ende):
        w = kuerzung(k)
        teil = k[len(k) - n_dir - w:len(k) - w] if am_ende else k[w:w + n_dir][::-1]
        d = np.subtract(teil[-1], teil[0], dtype=float)
        return d / max(np.hypot(*d), 1e-9)

    while True:
        enden = [(i, e) for i, k in enumerate(ks) if k and offen[i] for e in (0, 1)]
        if len(enden) < 2:
            break
        pos = np.array([ks[i][-1] if e else ks[i][0] for i, e in enden], float)
        ansatz = np.array([ks[i][-1 - kuerzung(ks[i])] if e else ks[i][kuerzung(ks[i])] for i, e in enden], float)
        rtg, lk, kand = np.array([richtung(ks[i], e) for i, e in enden]), {i: laenge(ks[i]) for i, _ in enden}, []
        for a, b in cKDTree(pos).query_pairs(lmax):
            (i, ei), (j, ej) = enden[a], enden[b]
            v = ansatz[b] - ansatz[a]
            d = np.hypot(*v)
            if d == 0 or (i == j and ei == ej):
                continue
            if i == j:                                      # Kuppe schliessen
                if lk[i] >= max(4 * d, plan.px(KUPPE_MIN)) and abs(drehung(ks[i], plan)) >= 270:
                    kand.append((d, a, b, True))
                continue
            ende = d <= plan.px(ENDE_LUECKE) and -rtg[a] @ rtg[b] >= np.cos(np.radians(KNICK_ENDE)) and any(
                endstueck(x, ex) and lk[y] >= plan.px(ENDE_LANG) for (x, ex), y in (((i, ei), j), ((j, ej), i)))
            c = np.cos(np.radians(KNICK_ENDE if ende else KNICK_KURZ if min(lk[i], lk[j]) < plan.px(STUECK_KURZ)
                                  else MAX_KNICK))
            if rtg[a] @ v >= c * d and rtg[b] @ -v >= c * d:
                kand.append((d, a, b, ende))                # Endstück und Kuppe ohne Feldprüfung
        if feld is not None and kand:                       # Brücke nicht quer zu den Nachbarkurven
            v = np.array([ansatz[b] - ansatz[a] for _, a, b, _ in kand])
            phi, bestimmt = feld.richtung(np.array([(ansatz[a] + ansatz[b]) / 2 for _, a, b, _ in kand]))
            quer = bestimmt & (winkelabstand(np.arctan2(v[:, 0], v[:, 1]), phi) > np.radians(BRUECKE_QUER))
            kand = [kd for kd, q in zip(kand, quer) if not q or kd[3]]
        verbunden = False
        for d, a, b, kuppe in sorted(kand, key=lambda kd: kd[:3]):
            (i, ei), (j, ej) = enden[a], enden[b]
            if not (ks[i] and ks[j] and offen[i] and offen[j]) or (ks[i][-1] if ei else ks[i][0]) != tuple(pos[a].astype(int)) \
                    or (ks[j][-1] if ej else ks[j][0]) != tuple(pos[b].astype(int)):
                continue                                    # Ende hat sich in dieser Runde schon verändert
            ki, kj = (ks[i] if ei else ks[i][::-1]), (ks[j] if not ej else ks[j][::-1])
            wi, wj = kuerzung(ki), kuerzung(kj)
            haken = ki[len(ki) - wi:] + kj[:wj]
            ki, kj = ki[:len(ki) - wi], kj[wj:]
            if i == j:                                      # Kuppe: gerade über die Lücke
                ki = ki[wj:]
                br = bogen(ki[-1], np.zeros(2), ki[0], np.zeros(2))
            else:
                br = bogen(ki[-1], rtg[a], kj[0], rtg[b])
            br = [(y, x) for y, x in br if 0 <= y < form[0] and 0 <= x < form[1]]
            for p in haken:
                belegt[p] = False
            if len(br) < 2 or any(belegt[max(y - 1, 0):y + 2, max(x - 1, 0):x + 2].any() for y, x in br[3:-3]):
                for p in haken:
                    belegt[p] = True
                continue
            for p in br:
                belegt[p] = True
            if i == j:
                ks[i], offen[i] = ki + br[1:-1] + [ki[0]], False
            else:
                ks[i], ks[j] = ki + br[1:-1] + kj, []
            verbunden = True
        if not verbunden:
            break
    return [k for k in ks if k]


# ===== 6 Regeln: parallel, nie kreuzen, keine Lineal-/Zirkellinien =============================================
def quer_entfernen(ks: list, plan: Plan, melde=print) -> list:
    # Linien, die grösstenteils quer zum Feld laufen (Parzellengrenzen, Gebäudekanten, Wege quer zum Hang): schritt-
    # weise die am stärksten querlaufende weg und das Feld ohne sie neu (nur wo es sich ändert). Kuppen laufen in
    # alle Richtungen und werden nicht beurteilt. Danach kurze Querstücke (ab 2 mm) herausschneiden.
    # Hat die farbige Kurventinte die Situation schon abgetrennt, bleiben Linien und Querstücke (ab MIN_STUECK) in
    # Kurventinte (Kurve biegt an einer Böschung ab, quert eine Strasse); weg fallen fremde Tinte und Brücken.
    feld = Feld(ks, plan, FELD_LANG[1])
    if feld.baum is None:
        return ks
    G = feld.gewichte(feld.p, feld.sigma, feld.lid).tocsc()
    f, aktiv, n_ges = G @ feld.vq, np.ones(len(feld.p), bool), np.bincount(feld.lid, minlength=len(ks))
    zu, trennt = np.array([geschlossen(k) for k in ks], bool), getattr(plan, "farbe_trennt", False)
    bleibt = zu | (kurvenanteil(ks, plan) >= FARBE_ANTEIL if trennt else False)

    def bewerten(z):
        phi, bestimmt = feld.auswerten(f[z], feld.sigma[z])
        bestimmt &= aktiv[z]
        return bestimmt, bestimmt & (winkelabstand(feld.th[z], phi) >= np.radians(QUER))

    bestimmt, querp = bewerten(np.arange(len(feld.p)))
    nb, nq, weg = np.bincount(feld.lid, bestimmt, len(ks)), np.bincount(feld.lid, querp, len(ks)), set()
    while True:
        anteil = np.where((nb * FELD_SCHRITT >= 3) & (nb >= 0.3 * n_ges) & ~bleibt, nq / np.maximum(nb, 1), 0.0)
        anteil[list(weg)] = 0
        k = int(np.argmax(anteil + 1e-6 * nb))
        if anteil[k] < QUER_ANTEIL:
            break
        weg.add(k)
        aktiv[feld.lid == k] = False
        spalten = np.flatnonzero(feld.lid[feld.q] == k)
        Gk = G[:, spalten].tocsr()
        z = np.flatnonzero(np.diff(Gk.indptr))
        f[z] -= Gk[z] @ feld.vq[spalten]
        b_neu, q_neu = bewerten(z)
        nb += np.bincount(feld.lid[z], b_neu.astype(float) - bestimmt[z], len(ks))
        nq += np.bincount(feld.lid[z], q_neu.astype(float) - querp[z], len(ks))
        bestimmt[z], querp[z] = b_neu, q_neu
    melde(f"  {len(weg)} querlaufende Linien entfernt")
    return feld.ausschneiden(ks, querp & aktiv & ~zu[feld.lid], int(2 / FELD_SCHRITT), weg, lambda t: trennt and (
        laenge(t) >= plan.px(MIN_STUECK) and kurvenanteil([t], plan)[0] >= FARBE_ANTEIL))   # Haken weg


def konflikte_aufloesen(ks: list, plan: Plan, melde=print) -> list:
    # Höhenkurven kreuzen sich nie und kommen sich nie steil nahe. Je Linienpaar, das sich steil (KONFLIKT_WINKEL)
    # näher als KONFLIKT_ABSTAND kommt (bei klarer Umgebungsrichtung bis KONFLIKT_WEIT), verliert die Linie, die
    # schlechter zum Feld ohne die beiden passt (sonst die kürzere; nie eine Kuppe gegen eine offene Linie). Wer eine
    # Kreuzung verliert oder linealgerade ist, fällt ganz weg; sonst nur das Stück an der Konfliktstelle.
    if len(ks) < 2:
        return ks
    feld = Feld(ks, plan, FELD_LANG[1])
    p, th, lid = feld.p, feld.th, feld.lid
    strasse = winkelabstand(th, im_band(plan, p)) < np.radians(BAND_LAENGS)  # Fahrbahnränder, -linien laufen längs
    i, j = feld.alle.query_pairs(plan.px(KONFLIKT_WEIT), output_type="ndarray").T
    steil = (lid[i] != lid[j]) & (winkelabstand(th[i], th[j]) >= np.radians(KONFLIKT_WINKEL))
    i, j = i[steil], j[steil]
    if len(i) == 0:
        return feld.ausschneiden(ks, strasse)
    abstand = np.hypot(*(p[i] - p[j]).T)
    # Linien, die von mehreren längeren Linien steil gekreuzt oder berührt werden, laufen quer zur Kurvenschar
    # (Strassenrand, Grenze): die mit den meisten Partnern zuerst ganz weg, dann neu zählen. Nur Berührungen abseits
    # der eigenen Enden zählen (am Bach laufen viele Kurven in einem Punkt zusammen)
    l, partner, rang = np.array([laenge(k) for k in ks]), {}, np.arange(len(lid)) - np.searchsorted(lid, lid)
    innen = np.minimum(rang, np.bincount(lid)[lid] - 1 - rang) * FELD_SCHRITT >= KONFLIKT_WEIT
    for x, y in ((i, j), (j, i)):
        m = (abstand <= plan.px(KONFLIKT_ABSTAND)) & innen[x] & (l[lid[y]] >= plan.px(KONFLIKT_PARTNER))
        for a, b in set(zip(lid[x][m], lid[y][m])):
            partner.setdefault(a, set()).add(b)
    quer = set()
    while partner:
        li = max(partner, key=lambda x: len(partner[x]))
        if len(partner[li]) < KONFLIKT_VIELE:
            break
        quer.add(li)
        del partner[li]
        for b in partner:
            partner[b].discard(li)
    rest = ~np.isin(lid[i], list(quer)) & ~np.isin(lid[j], list(quer))
    i, j, abstand = i[rest], j[rest], abstand[rest]
    if len(i) == 0:
        return feld.ausschneiden(ks, strasse, 1, quer)
    phi, bestimmt = feld.richtung((p[i] + p[j]) / 2, lid[i], lid[j], KONFLIKT_WEIT)
    entschieden = bestimmt | (abstand <= plan.px(KONFLIKT_ABSTAND))
    l, zu = np.array([laenge(k) for k in ks]), np.array([geschlossen(k) for k in ks], bool)
    _, g = np.unique(lid[i] * len(ks) + lid[j], return_inverse=True)   # je Linienpaar mittlere Abweichung vom Feld
    nb = np.maximum(np.bincount(g, bestimmt), 1e-9)
    da, db = np.bincount(g, bestimmt * winkelabstand(th[i], phi)) / nb, np.bincount(g, bestimmt * winkelabstand(th[j], phi)) / nb
    erstes = np.zeros(g.max() + 1, int)
    erstes[g[::-1]] = np.arange(len(g))[::-1]
    i_weicht = np.where(np.bincount(g, bestimmt) > 0, da > db, l[lid[i[erstes]]] < l[lid[j[erstes]]])[g]
    i_weicht = np.where(zu[lid[i]] != zu[lid[j]], zu[lid[j]], i_weicht)
    verlierer, r = np.where(i_weicht, i, j)[entschieden], int(plan.px(1.5))

    def stueck(q):                                          # Linie um den Abtastpunkt q
        return LineString(np.asarray(ks[lid[q]][max(feld.ki[q] - r, 0):feld.ki[q] + r + 1], float))

    kreuzt = np.array([d <= plan.px(1.0) and stueck(a).intersects(stueck(b)) for a, b, d in
                       zip(i[entschieden], j[entschieden], abstand[entschieden])], bool)
    gerade = np.array([linealgerade(k, plan, 1.0) for k in ks], bool)
    ganz = set(lid[verlierer[kreuzt]].tolist()) | {li for li in set(lid[verlierer].tolist()) if gerade[li]}
    raus = strasse.copy()
    raus[verlierer] = True
    melde(f"  Konflikte: {len(quer)} Linien von mehreren gekreuzt, {len(ganz)} weitere ganz entfernt, "
          f"{len(set(lid[verlierer].tolist()) - ganz)} geschnitten")
    ganz |= quer
    return feld.ausschneiden(ks, raus, 1, ganz)


def folgt_feld(kand: list, feld: Feld, plan: Plan, ohne=None):
    # je Linie: folgt sie fast überall (KURZ_ANTEIL der Abtastpunkte bestimmt und auf KURZ_FELD genau) dem Feld?
    eigen = Feld(kand, plan, np.inf)
    phi, bestimmt = feld.richtung(eigen.p, None if ohne is None else np.asarray(ohne)[eigen.lid])
    folgt = np.bincount(eigen.lid, bestimmt & (winkelabstand(eigen.th, phi) < np.radians(KURZ_FELD)), len(kand))
    return folgt >= KURZ_ANTEIL * np.bincount(eigen.lid, minlength=len(kand))


def kurz_pruefen(kurz: list, lang: list, plan: Plan) -> list:
    # Stücke unter MIN_KURVE (Kurve an Beschriftung, Knick oder Konflikt zerteilt) bleiben ab KURZ_MIN, wenn die
    # farbige Kurventinte die Situation abtrennt und das Stück fast überall dem Feld der exportierten Kurven folgt
    kurz = [k for k in kurz if laenge(k) >= plan.px(KURZ_MIN) and not geschlossen(k)]
    if not getattr(plan, "farbe_trennt", False) or not kurz or not lang:
        return []
    return [k for k, f in zip(kurz, folgt_feld(kurz, Feld(lang, plan, MIN_KURVE), plan)) if f]


def rand_entfernen(ks: list, plan: Plan, melde=print) -> list:
    # Linien längs des Bildrands (Blattrand, Planrahmen) weg, ausser sie folgen dem Feld der übrigen Kurven
    # (der Scan schneidet bei manchen Plänen die Zeichnung ab, dort laufen echte Kurven dem Rand entlang)
    rand = np.subtract(plan.bild.shape[:2], 1)
    nah = [i for i, k in enumerate(ks) if np.mean(np.minimum(k, rand - k).min(1) < plan.px(RAND_MM)) >= RAND_ANTEIL]
    if not nah:
        return ks
    weg = {i for i, f in zip(nah, folgt_feld([ks[i] for i in nah], Feld(ks, plan, MIN_KURVE), plan, nah)) if not f}
    melde(f"  Rand: {len(weg)} Linien weg")
    return [k for i, k in enumerate(ks) if i not in weg]


def linealgerade(k, plan: Plan, toleranz) -> bool:
    # ohne je 10 % an den Enden über mindestens 15 mm auf toleranz px gerade (Ausgleichsgerade, SVD)
    a = np.asarray(k, float)
    if len(a) < 10:
        return False
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(a, axis=0).T))]
    m = a[(s >= 0.1 * s[-1]) & (s <= 0.9 * s[-1])]
    if 0.8 * s[-1] < plan.px(15) or len(m) < 10:
        return False
    m = m - m.mean(0)
    return np.abs(m @ np.linalg.svd(m, full_matrices=False)[2][1]).max() <= toleranz


def instrument_entfernen(ks: list, plan: Plan, melde=print, gerade_weg=False) -> list:
    # Mit Lineal oder Zirkel gezogene Abschnitte (Parzellengrenzen, Strassenränder): die Strichmitte liegt über
    # INSTRUMENT_MM auf INSTRUMENT_REST mm genau auf einer Geraden oder einem Kreis; Freihandkurven weichen weiter ab.
    # Am Schluss (gerade_weg): ganz gerade Linien (Hauskanten, Grenzen) bleiben nur, wo sie dem Feld der übrigen
    # Linien folgen (auch bei farbigen Kurven: Koordinatengitter, Ränder). Lineal und Zirkel nur, wo die Kurven
    # schwarz sind (sonst trennt die Farbe).
    farbig = getattr(plan, "kurventinte_farbig", True)
    if farbig and not gerade_weg:
        return ks
    erg, n, fenster = [], 0, np.inf if farbig else plan.px(INSTRUMENT_MM)
    gerade = [gerade_weg and linealgerade(k, plan, plan.px(GERADE_REST)) for k in ks]
    feld = Feld([k for k, g in zip(ks, gerade) if not g], plan, FELD_LANG[1]) if any(gerade) else None
    for k, g in zip(ks, gerade):
        a = np.asarray(k, float)
        if g:
            phi, bestimmt = feld.richtung(a[::int(plan.px(FELD_SCHRITT))])
            if np.mean(bestimmt & (winkelabstand(np.arctan2(*(a[-1] - a[0])), phi) < np.radians(QUER))) < 0.5:
                n += 1
                continue
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(a, axis=0).T))]
        gezogen = np.zeros(len(a), bool)
        if s[-1] >= fenster:
            m = strichmitte(a, plan)
            for start in np.arange(0, s[-1] - fenster + 1e-9, plan.px(1.0)):
                i0, i1 = np.searchsorted(s, start), np.searchsorted(s, start + fenster, "right")
                if i1 - i0 >= 10 and np.percentile(kreisabweichung(m[i0:i1]), 95) <= plan.px(INSTRUMENT_REST):
                    gezogen[i0:i1] = True
        if (np.diff(s) * gezogen[1:]).sum() < 0.5 * s[-1]:
            erg.append(k)
            continue
        n += 1
        grenzen = np.flatnonzero(np.diff(gezogen.astype(np.int8))) + 1
        erg += [[k[t] for t in teil] for teil, g in zip(np.split(np.arange(len(k)), grenzen), gezogen[np.r_[0, grenzen]])
                if not g and laenge([k[t] for t in teil]) >= plan.px(8)]
    melde(f"  {n} Linien mit Lineal oder Zirkel gezogen")
    return erg


def strichmitte(a, plan: Plan):
    # Strichmitte auf Subpixel: Schwerpunkt der Tinte quer zur Laufrichtung (± 0.3 mm, nur zusammenhängende Tinte)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(a, axis=0).T))]
    t = a[np.minimum(np.searchsorted(s, s + plan.px(0.5)), len(a) - 1)] - a[np.searchsorted(s, s - plan.px(0.5))]
    t /= np.maximum(np.hypot(t[:, 0], t[:, 1]), 1e-9)[:, None]
    nrm, o = np.c_[t[:, 1], -t[:, 0]], np.arange(-plan.px(0.3), plan.px(0.3) + 1e-9, 0.5)
    py = np.clip(a[:, 0, None] + o * nrm[:, 0, None], 0, plan.norm.shape[0] - 1.001)
    px = np.clip(a[:, 1, None] + o * nrm[:, 1, None], 0, plan.norm.shape[1] - 1.001)
    hell = np.min([ndimage.map_coordinates(plan.norm[..., c], [py, px], np.float32, order=1) for c in range(3)], axis=0)
    v, c = np.maximum(255 - TINTE_TIEF - hell, 0), len(o) // 2
    links = np.where(v[:, :c + 1] == 0, np.arange(c + 1), -1).max(1)       # nur der Tintenbereich um die Mitte
    rechts = np.where(v[:, c:] == 0, np.arange(c, len(o)), len(o)).min(1)
    v = np.where((np.arange(len(o)) > links[:, None]) & (np.arange(len(o)) < rechts[:, None]), v, 0)
    return a + ((v * o).sum(1) / np.maximum(v.sum(1), 1e-9))[:, None] * nrm


def kreisabweichung(p):
    # Abstand der Punkte vom ausgleichenden Kreis (algebraisch nach Taubin; Geraden = Kreis mit unendlichem Radius)
    q = p - p.mean(0)
    z = (q ** 2).sum(1)
    zm = z.mean()
    if zm <= 0:
        return np.zeros(len(p))
    v = np.linalg.svd(np.c_[(z - zm) / (2 * np.sqrt(zm)), q], full_matrices=False)[2][2]
    a0 = v[0] / (2 * np.sqrt(zm))
    return np.abs(a0 * z + q @ v[1:] - a0 * zm) / np.sqrt(max(v[1] ** 2 + v[2] ** 2 + 4 * a0 ** 2 * zm, 1e-18))


# ===== Ablauf und Ausgabe =====================================================================================
def kurven(plan: Plan, melde=print):
    # ganzer Ablauf für einen Plan -> Höhenkurven als Pixelketten und entfernte Geraden (für das Kontrollbild)
    t0 = time.time()
    # 1 und 2: Tinte finden, Punkt- und Strichlinien schliessen
    maske = tinte(plan)
    maske |= glieder_verbinden(maske, plan)
    # 3: Skelett, Linealgeraden weg, Knoten auflösen, kleine Lücken schliessen, in Linienstücke zerlegen
    sk, geraden = geraden_entfernen(morphology.skeletonize(maske), plan)
    sk = knoten_aufloesen(kleine_entfernen(sk, plan, 0.5), plan)           # erst nur Staub (Striche bleiben)
    sk = knoten_aufloesen(kleine_entfernen(morphology.skeletonize(luecken_schliessen(sk, plan)), plan), plan)
    sk &= ~(cv2.dilate((kreuzungszahl(sk) >= 3).astype(np.uint8), K3) > 0)     # verbleibende Knoten trennen
    ks = ketten(sk)
    melde(f"  {len(ks)} Linienstücke {time.time() - t0:.0f}s")
    # 4: Kurvenfarbe, feine Punktreihen, Strichbreite, Ecken
    ks = farbe_pruefen(ks, plan, melde)
    ks = ecken_trennen(breite_pruefen(punktreihen(ks, plan) if getattr(plan, "farbe_trennt", False) else ks, maske, plan), plan)
    # 5: Stücke zu Kurven verbinden
    ks = zusammenfuehren(ks, plan, sk.shape, Feld(ks, plan, FELD_LANG[0]))
    # 6: Regeln (Lineal/Zirkel, quer zum Feld, Kreuzungen), danach nochmals verbinden
    ks = konflikte_aufloesen(quer_entfernen(instrument_entfernen(ks, plan, melde), plan, melde), plan, melde)
    ks = instrument_entfernen(zusammenfuehren(ks, plan, sk.shape, Feld(ks, plan, FELD_LANG[1])), plan, melde, True)
    # kurze Stücke nur behalten, wenn sie dem Feld folgen; Blattrand und Planrahmen weg
    lang = [laenge(k) >= plan.px(MIN_KURVE) or (geschlossen(k) and laenge(k) >= plan.px(KUPPE_MIN)
                                                and np.ptp(np.array(k), 0).max() >= plan.px(KREIS_MAX)) for k in ks]
    ks = [k for k, g in zip(ks, lang) if g] + kurz_pruefen([k for k, g in zip(ks, lang) if not g],
                                                           [k for k, g in zip(ks, lang) if g], plan)
    ks = rand_entfernen(ks, plan, melde)
    melde(f"  {len(ks)} Kurven {time.time() - t0:.0f}s")
    return ks, geraden


def schreibe_dxf(plan: Plan, ks: list, pfad: Path):
    # Polylinien vereinfacht (Douglas-Peucker), Pixelmitte -> LV95 (ohne Georeferenz: Papier-mm), Layer HOEHENKURVEN
    t = plan.transform or rasterio.Affine(25.4 / plan.dpi, 0, 0, 0, -25.4 / plan.dpi, 0)
    schema = {"geometry": "LineString", "properties": {"Layer": "str"}}
    with fiona.open(pfad, "w", driver="DXF", schema=schema, crs="EPSG:2056" if plan.transform else None) as dxf:
        for k in ks:
            linie = LineString(np.asarray(k)[:, ::-1] + 0.5).simplify(plan.px(VEREINFACHUNG))
            dxf.write({"geometry": mapping(affine_transform(linie, [t.a, t.b, t.d, t.e, t.c, t.f])),
                       "properties": {"Layer": "HOEHENKURVEN"}})


def kontrollbild(plan: Plan, ks: list, geraden, pfad: Path, breite=6000):
    # Original verkleinert, entfernte lange Geraden blau, Höhenkurven magenta
    f = min(1.0, breite / max(plan.bild.shape[:2]))
    bild = cv2.resize(plan.bild[..., ::-1], None, fx=f, fy=f, interpolation=cv2.INTER_AREA)
    g = cv2.dilate(geraden.astype(np.uint8), np.ones((int(1 / f) + 2,) * 2, np.uint8))
    bild[cv2.resize(g, bild.shape[1::-1], interpolation=cv2.INTER_NEAREST) > 0] = (255, 160, 0)
    for k in ks:
        cv2.polylines(bild, [np.round(np.asarray(k)[:, ::-1] * f).astype(np.int32)], geschlossen(k), (255, 0, 255), 2, cv2.LINE_AA)
    cv2.imencode(".jpg", bild, [cv2.IMWRITE_JPEG_QUALITY, 88])[1].tofile(pfad)    # auch Umlaute im Pfad


def verarbeite(pfad: Path, ziel: Path):
    # einen Plan verarbeiten (eigener Prozess); ein Fehler bricht nur diesen Plan ab
    cv2.setNumThreads(2)
    zeilen, t0 = [], time.time()
    try:
        plan = Plan(pfad)
        zeilen.append(f"{plan.name}: {plan.bild.shape[1]}x{plan.bild.shape[0]} px, {plan.dpi} dpi")
        ks, geraden = kurven(plan, zeilen.append)
        schreibe_dxf(plan, ks, ziel / f"{plan.name}.dxf")
        kontrollbild(plan, ks, geraden, ziel / f"{plan.name}_kontrolle.jpg")
        l_m = sum(laenge(k) for k in ks) * 25.4 / plan.dpi / 1000
        zeilen.append(f"  -> {len(ks)} Höhenkurven, Summe {l_m:.1f} m Papier, {time.time() - t0:.0f}s"
                      + ("" if plan.transform else "  (ohne Georeferenz: Papier-mm)"))
    except Exception:
        zeilen.append(f"{pfad.stem}: FEHLER\n{traceback.format_exc()}")
    return "\n".join(zeilen)


def main():
    # Pläne wählen (Standard: alle, grösste zuerst) und mehrere gleichzeitig in eigenen Prozessen verarbeiten
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("plaene", nargs="*", help="Plannamen ohne .tif (Standard: alle)")
    ap.add_argument("-j", type=int, default=5, help="so viele Pläne gleichzeitig")
    ap.add_argument("--ziel", type=Path, default=ZIEL, help="Ausgabeordner")
    args = ap.parse_args()
    pfade = [PLAENE / f"{p}.tif" for p in args.plaene] or sorted(PLAENE.glob("*.tif"), key=lambda p: -p.stat().st_size)
    args.ziel.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=max(1, min(args.j, len(pfade)))) as ex:
        for text in ex.map(verarbeite, pfade, [args.ziel] * len(pfade)):
            print(text, flush=True)
    print(f"\nFertig: {len(pfade)} Pläne in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
