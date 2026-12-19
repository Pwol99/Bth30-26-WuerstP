"""Höhen für Höhenkurven aus historischen Plänen, ohne Handarbeit.

Teil von auto_behoerdenmodell.py (Bachelor-Thesis BTh 30/2026, Kap. 5.8).

Eingabe pro Plan: 2D-Höhenkurven in LV95 (DXF aus hoehenkurven.py), das DTM 2024
als Gitter, die heutigen Gebäude (mit Puffer) und die Kontrollflächen.
Ausgabe: eine Höhe pro Linie oder keine.

Vorgehen
1. Linien alle 1 m abtasten. Linien quer zum Gefälle sind keine Höhenkurven.
2. Nachbarn: von jedem Punkt in Richtung des DTM-Gefälles die nächste fremde
   Linie suchen. Die bergseitige Nachbarlinie liegt eine Äquidistanz höher,
   die talseitige eine tiefer (Abzählen wie mit Profilen von Hand). Zwei
   Stufen nur, wenn der Abstand im Plan und das heutige Gefälle beide auf
   eine fehlende Linie hinweisen.
3. Anker: Median des DTM 2024 entlang der Linie. Bevorzugt in den
   Kontrollflächen (Terrain unverändert), sonst ausserhalb Gebäude + Puffer.
   Wo die Koten des Plans (koten.py) ein verändertes Gelände zeigen
   (Kote - DTM entlang der Linie mindestens 0,5 m), gilt stattdessen
   DTM + Fläche der Abweichungen (Kote - DTM): heutige Geländeform, Höhe
   aus den Koten.
4. Äquidistanz aus Gefälle × Abstand der Nachbarn. Liegen die Anker beim
   Doppelten deutlich besser im Raster, gilt das Doppelte.
5. Horizont aus dem Zeitstand (vor 1910 alter Horizont, −3,26 m), ohne
   Zeitstand aus der Lage der Anker im Äquidistanzraster.
6. Gleiche Linien in verschiedenen Plänen (Kopien) erhalten dieselbe Höhe.
7. Stufe pro Linie: Ausgleich über alle Pläne (Nachbarn, gleiche Linien,
   Anker), robust, runden; dann wählt jede Linie die Stufe mit den wenigsten
   Widersprüchen.
8. Zwischenkurven: eine Linie eng zwischen zwei Nachbarn, die sich um eine
   Äquidistanz unterscheiden, erhält die halbe Stufe.
9. Keine Höhe erhalten Linien quer zum Gefälle, Linien ohne Anker und ohne
   Nachbarn, Teilnetze ohne Anker und Linien im Widerspruch zu den Nachbarn.
"""
from __future__ import annotations

import math
from collections import defaultdict

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import lsqr
from scipy.spatial import cKDTree

AEQUIDISTANZEN = (0.5, 1.0, 2.0, 5.0, 10.0)   # übliche Äquidistanzen [m]
HORIZONT_ALT = -3.26                           # alter Horizont (Pierre du Niton 376,86 m) -> LN02
HORIZONT_WECHSEL = 1910                        # Pläne mit Zeitstand davor: alter Horizont (Kap. 3.1)

PARAMETER = {
    "abtastung": 1.0,          # m, Punktabstand entlang der Linien
    "nachbar_radius": 40.0,    # m, so weit wird die Nachbarlinie gesucht
    "richtung_cos": 0.85,      # Nachbar muss so genau in Gefällsrichtung liegen (cos des Winkels)
    "min_gefaelle": 0.03,      # flacher: Richtung des Gefälles unsicher, keine Nachbarsuche
    "max_quer": 0.5,           # Median |cos(Linie, Gefälle)| grösser: Linie ist keine Höhenkurve
    "min_anker_punkte": 5,     # so viele Punkte für einen Anker
    "anker_max": 50,           # höchstens so viele Punkte zählen für das Ankergewicht
    "kontrolle_faktor": 10.0,  # Gewicht der Anker in Kontrollflächen gegenüber den übrigen
    "anker_gewicht": 1.0,      # Gewicht der Anker gegenüber den Nachbarn
    "min_stimmen": 3,          # so viele Punkte müssen eine Nachbarbeziehung stützen
    "min_verhaeltnis": 0.6,    # Abstand < 0,6 Äquidistanzen: doppelt erfasst oder Zwischenkurve
    "luecke_plan": 1.75,       # zwei Stufen: Abstand mindestens 1,75 × Abstand der Nachbarlinien im Plan ...
    "luecke_heute": 1.5,       # ... und Gefälle heute × Abstand mindestens 1,5 Äquidistanzen
    "koten_schwelle": 0.5,     # m, Koten-Anker, wo |Kote - DTM| entlang der Linie mindestens so gross ist
    "koten_kante": 60.0,       # m, längste Dreieckskante der Fläche (Kote - DTM)
    "koten_faktor": 10.0,      # Gewicht der Koten-Anker gegenüber den DTM-Ankern
    "kanten_max": 10,          # Gewicht einer Nachbarbeziehung höchstens
    "doppel_schwelle": 0.1,    # Prüfung der Äquidistanz (Länge des Mittelvektors)
    "zwischenkurven": True,
    "zk_min": 0.3,             # Zwischenkurve: Abstand zu den Nachbarn mindestens 0,3 Äquidistanzen
    "kreuz_toleranz": 0.5,     # m, gleiche Linie in einem anderen Plan: näher als dieser Wert ...
    "kreuz_anteil": 0.6,       # ... auf mindestens diesem Anteil der Länge
    "kreuz_min_punkte": 10,    # ... und auf mindestens so vielen Metern
    "kreuz_gewicht": 1.0,      # Gewicht dieser Beziehung (0 = Pläne getrennt rechnen)
}


def abtasten(linien: list, schritt: float = 1.0):
    """Linien in Punkte im Abstand schritt zerlegen. Rückgabe: xy, Linien-Nr., Einheitstangente."""
    xy, lid, tang = [], [], []
    for i, p in enumerate(linien):
        p = np.asarray(p, float)[:, :2]
        if len(p) < 2:
            continue
        d = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
        if d[-1] < schritt:
            continue
        s = np.arange(0, d[-1] + 1e-9, schritt)
        x = np.interp(s, d, p[:, 0]); y = np.interp(s, d, p[:, 1])
        tx, ty = np.gradient(x), np.gradient(y)
        nrm = np.hypot(tx, ty); nrm[nrm == 0] = 1
        xy.append(np.column_stack([x, y])); lid.append(np.full(len(s), i))
        tang.append(np.column_stack([tx / nrm, ty / nrm]))
    if not xy:
        return np.zeros((0, 2)), np.zeros(0, int), np.zeros((0, 2))
    return np.vstack(xy), np.concatenate(lid), np.vstack(tang)


class Gitter:
    """DTM als Gitter: Höhe und Gefälle an beliebigen Koordinaten (bilinear), Masken."""

    def __init__(self, z, e_links, n_oben, zs, stabil=None, kontrolle=None):
        self.z, self.e_l, self.n_o, self.zs = z, e_links, n_oben, zs
        zf = np.where(np.isfinite(z), z, np.nanmean(z))
        glatt = ndimage.gaussian_filter(zf, 2.0 / zs)          # Gefälle über rund 4 m
        gy, gx = np.gradient(glatt, zs)
        self.gx, self.gy = gx, -gy                              # Zeilen laufen nach Süden
        self.stabil, self.kontrolle = stabil, kontrolle

    def wert(self, xy, feld=None):
        feld = self.z if feld is None else feld
        i = (self.n_o - xy[:, 1]) / self.zs - 0.5
        j = (xy[:, 0] - self.e_l) / self.zs - 0.5
        i0, j0 = np.floor(i).astype(int), np.floor(j).astype(int)
        h, b = feld.shape
        ok = (i0 >= 0) & (j0 >= 0) & (i0 < h - 1) & (j0 < b - 1)
        aus = np.full(len(xy), np.nan)
        i0, j0, fi, fj = i0[ok], j0[ok], (i - np.floor(i))[ok], (j - np.floor(j))[ok]
        f = feld.astype(float)
        aus[ok] = (f[i0, j0] * (1 - fi) * (1 - fj) + f[i0, j0 + 1] * (1 - fi) * fj
                   + f[i0 + 1, j0] * fi * (1 - fj) + f[i0 + 1, j0 + 1] * fi * fj)
        return aus

    def maske(self, xy, feld):
        return np.nan_to_num(self.wert(xy, feld.astype(float))) > 0.999


def aequidistanz_schaetzen(gefaelle_mal_abstand: np.ndarray):
    """Median von Gefälle × Abstand, auf die nächste übliche Äquidistanz (logarithmisch)."""
    w = gefaelle_mal_abstand[np.isfinite(gefaelle_mal_abstand) & (gefaelle_mal_abstand > 0)]
    if len(w) < 20:
        return None, float("nan")
    roh = float(np.median(w))
    k = np.array(AEQUIDISTANZEN)
    return float(k[np.argmin(np.abs(np.log(k / roh)))]), roh


def versatz_schaetzen(anker: np.ndarray, gewicht: np.ndarray, e: float):
    """Lage der Anker im Äquidistanzraster (zirkuläres Mittel). Rückgabe: Versatz [m], Länge des Mittelvektors (0 bis 1)."""
    ok = np.isfinite(anker) & (gewicht > 0)
    if ok.sum() < 5:
        return float("nan"), 0.0
    v = np.sum(gewicht[ok] * np.exp(2j * np.pi * anker[ok] / e)) / np.sum(gewicht[ok])
    return float((np.angle(v) / (2 * np.pi) * e) % e), float(abs(v))


def _zirkulaer(a, b, e):
    d = (a - b) % e
    return min(d, e - d)


def flaeche_aus_punkten(punkte, xy, max_kante):
    """Lineare Fläche (Delaunay) durch punkte (N, 3) an den Stellen xy; nan ausserhalb oder über Kanten > max_kante."""
    from scipy.spatial import Delaunay
    z = np.full(len(xy), np.nan)
    P = np.asarray(punkte, float)
    if len(P) < 3:
        return z
    try:
        dl = Delaunay(P[:, :2])
    except Exception:
        return z
    T = P[dl.simplices, :2]
    kante = np.max(np.hypot(*(T - np.roll(T, 1, axis=1)).transpose(2, 0, 1)), axis=1)
    s_ = dl.find_simplex(xy)
    ok = s_ >= 0
    ok[ok] = kante[s_[ok]] <= max_kante
    if ok.any():
        tr = dl.transform[s_[ok]]
        b = np.einsum("ijk,ik->ij", tr[:, :2], xy[ok] - tr[:, 2])
        z[ok] = np.sum(P[dl.simplices[s_[ok]], 2] * np.c_[b, 1 - b.sum(1)], axis=1)
    return z


def vorbereiten(linien: list, gitter: Gitter, par: dict, aequidistanz=None, horizont=None, koten=None):
    """Schritte 1 bis 5 für einen Plan. koten: (N, 3) Koten in LN02 oder None."""
    xy, lid, tang = abtasten(linien, par["abtastung"])
    n_lin = len(linien)
    if len(xy) == 0:
        return None
    d = gitter.wert(xy)
    # Abweichung Kote - DTM als Fläche: zeigt, wo das Gelände seit dem Plan verändert wurde
    rz = np.full(len(xy), np.nan)
    if koten is not None and len(koten) >= 3:
        K = np.asarray(koten, float)
        rest = K[:, 2] - gitter.wert(K[:, :2])
        ok = np.isfinite(rest)
        rz = flaeche_aus_punkten(np.c_[K[ok, :2], rest[ok]], xy, par["koten_kante"])
    gx, gy = gitter.wert(xy, gitter.gx), gitter.wert(xy, gitter.gy)
    g = np.hypot(gx, gy)
    im_dtm = np.isfinite(d)
    stabil = im_dtm if gitter.stabil is None else (gitter.maske(xy, gitter.stabil) & im_dtm)
    kontr = np.zeros(len(xy), bool) if gitter.kontrolle is None else (gitter.maske(xy, gitter.kontrolle) & stabil)
    steil = im_dtm & (g > par["min_gefaelle"])

    # 1 Linien quer zum Gefälle sind keine Höhenkurven (Strassenränder, Grenzen, Schrift)
    with np.errstate(invalid="ignore", divide="ignore"):
        quer = np.abs(tang[:, 0] * gx + tang[:, 1] * gy) / g
    quer_lin = np.full(n_lin, np.nan)
    for i in np.unique(lid):
        m = (lid == i) & steil
        if m.sum() >= 5:
            quer_lin[i] = float(np.median(quer[m]))
    ist_kurve = ~(quer_lin > par["max_quer"])

    # 2 Nachbarn in Gefällsrichtung
    with np.errstate(invalid="ignore", divide="ignore"):
        ux, uy = np.nan_to_num(gx / g), np.nan_to_num(gy / g)
    paare = cKDTree(xy).query_ball_point(xy, par["nachbar_radius"])
    nachbar = {}                                   # Punkt -> {1: (Punkt, Abstand), -1: (...)}
    for p in np.where(steil)[0]:
        kand = np.array(paare[p])
        kand = kand[lid[kand] != lid[p]]
        if len(kand) == 0:
            continue
        v = xy[kand] - xy[p]
        dist = np.hypot(v[:, 0], v[:, 1])
        cosw = (v[:, 0] * ux[p] + v[:, 1] * uy[p]) / np.maximum(dist, 1e-9)
        r = {}
        for richtung in (1, -1):                   # 1 bergwärts, -1 talwärts
            m = richtung * cosw > par["richtung_cos"]
            if m.any():
                k = np.argmin(np.where(m, dist, np.inf))
                r[richtung] = (kand[k], dist[k] * abs(cosw[k]))
        nachbar[p] = r
    stimmen = defaultdict(lambda: [0, 0, [], []])  # (a, b), a < b: [b höher, b tiefer, Gefälle × Abstand, Abstand relativ]
    ga, abst = [], []
    for p, r in nachbar.items():
        for richtung, (q, D) in r.items():
            a, b = lid[p], lid[q]
            if richtung > 0:
                ga.append(g[p] * D); abst.append(D)
            ref = [r[-richtung][1]] if -richtung in r else []
            if q in nachbar and richtung in nachbar[q]:
                ref.append(nachbar[q][richtung][1])
            eintrag = stimmen[(min(a, b), max(a, b))]
            eintrag[0 if (richtung > 0) == (b > a) else 1] += 1
            eintrag[2].append(g[p] * D)
            if ref:
                eintrag[3].append(D / max(float(np.median(ref)), 1e-6))

    # 3 Anker pro Linie: Kontrollflächen bevorzugt, sonst ausserhalb Gebäude + Puffer
    anker = np.full(n_lin, np.nan); n_anker = np.zeros(n_lin); streu = np.full(n_lin, np.nan)
    faktor = np.ones(n_lin)
    for i in np.unique(lid):
        mk = (lid == i) & kontr
        if mk.sum() >= par["min_anker_punkte"]:
            m = mk; faktor[i] = par["kontrolle_faktor"]
        else:
            m = (lid == i) & stabil
        n_anker[i] = m.sum()
        if m.sum() >= par["min_anker_punkte"]:
            anker[i] = float(np.median(d[m]))
            streu[i] = float(1.4826 * np.median(np.abs(d[m] - anker[i])))
    # verändertes Gelände: Anker aus den Koten (DTM + Abweichung Kote - DTM)
    dtm_anker = (anker.copy(), n_anker.copy(), streu.copy(), faktor.copy())
    mit_koten = np.zeros(n_lin, bool)
    for i in np.unique(lid):
        mr = (lid == i) & np.isfinite(rz) & np.isfinite(d)
        if mr.sum() >= par["min_anker_punkte"] and abs(float(np.median(rz[mr]))) >= par["koten_schwelle"]:
            h_ = d[mr] + rz[mr]
            mit_koten[i] = True; faktor[i] = par["koten_faktor"]; n_anker[i] = mr.sum()
            anker[i] = float(np.median(h_))
            streu[i] = float(1.4826 * np.median(np.abs(h_ - anker[i])))

    def ankergewicht(e, a=None):
        a_, n_, s_, f_ = a or (anker, n_anker, streu, faktor)
        return np.where(np.isfinite(a_) & ist_kurve,
                        f_ * np.minimum(n_, par["anker_max"]) / (1 + (np.nan_to_num(s_) / e) ** 2), 0)

    # 4 Äquidistanz
    e_roh = float("nan")
    if aequidistanz is None:
        e, e_roh = aequidistanz_schaetzen(np.array(ga))
        e = e or 1.0
        r1 = versatz_schaetzen(dtm_anker[0], ankergewicht(e, dtm_anker), e)[1]
        r2 = versatz_schaetzen(dtm_anker[0], ankergewicht(2 * e, dtm_anker), 2 * e)[1]
        if r2 > r1 + par["doppel_schwelle"] and 2 * e in AEQUIDISTANZEN:
            e = 2 * e
    else:
        e = float(aequidistanz)
    gw = ankergewicht(e)

    # 5 Horizont
    c_beob, guete = versatz_schaetzen(dtm_anker[0], ankergewicht(e, dtm_anker), e)
    versatz = {"neu": 0.0, "alt": HORIZONT_ALT % e}
    horizont_quelle = "Zeitstand"
    if horizont is None:
        horizont_quelle = "Anker"
        horizont = (min(versatz, key=lambda h: _zirkulaer(c_beob, versatz[h], e)) if np.isfinite(c_beob) else "neu")
    c = versatz[horizont]

    # Nachbarbeziehungen mit klarer Mehrheit
    kanten, weich = [], []
    for (a, b), (hoch, tief, gd, rel) in stimmen.items():
        n = hoch + tief
        if not (ist_kurve[a] and ist_kurve[b]) or n < par["min_stimmen"] or max(hoch, tief) < 0.8 * n:
            continue
        verh = float(np.median(gd)) / e            # heutiges Gefälle × Abstand in Äquidistanzen
        vz = 1 if hoch > tief else -1              # +1: b liegt höher als a
        if verh < par["min_verhaeltnis"]:
            weich.append((a, b, vz, verh))         # Zwischenkurve oder doppelt erfasste Linie
            continue
        rel_m = float(np.median(rel)) if rel else 1.0
        stufen = 2 if (rel_m >= par["luecke_plan"] and verh >= par["luecke_heute"]) else 1
        kanten.append((a, b, vz * stufen, min(n, par["kanten_max"])))

    return {"n_lin": n_lin, "xy": xy, "lid": lid, "quer": quer_lin, "ist_kurve": ist_kurve, "anker": anker,
            "n_anker": n_anker, "gw": gw, "a_k": (anker - c) / e, "e": e, "e_roh": e_roh, "c": c,
            "horizont": horizont, "horizont_quelle": horizont_quelle, "versatz_beob": c_beob, "versatz_guete": guete,
            "kanten": kanten, "weich": weich, "abstand": float(np.median(abst)) if abst else float("nan"),
            "mit_koten": mit_koten}


def kreuzkanten(plaene: list, par: dict) -> list:
    """Gleiche Höhenkurve in zwei Plänen: Linien liegen auf mindestens kreuz_anteil ihrer Länge näher als
    kreuz_toleranz. Rückgabe: (Plan i, Linie a, Plan j, Linie b, Gewicht)."""
    tol, anteil = par["kreuz_toleranz"], par["kreuz_anteil"]
    aus = []
    for i, P in enumerate(plaene):
        for j, Q in enumerate(plaene):
            if j <= i or P is None or Q is None:
                continue
            mp = P["ist_kurve"][P["lid"]]; mq = Q["ist_kurve"][Q["lid"]]
            if not mp.any() or not mq.any():
                continue
            dist, nn = cKDTree(Q["xy"][mq]).query(P["xy"][mp], distance_upper_bound=tol)
            ok = np.isfinite(dist)
            zahl = defaultdict(int)
            for a, b in zip(P["lid"][mp][ok], Q["lid"][mq][nn[ok]]):
                zahl[(a, b)] += 1
            na = np.bincount(P["lid"], minlength=P["n_lin"]); nb = np.bincount(Q["lid"], minlength=Q["n_lin"])
            for (a, b), n in zahl.items():
                if n >= par["kreuz_min_punkte"] and (n >= anteil * na[a] or n >= anteil * nb[b]):
                    aus.append((i, a, j, b, min(n, 50) / 5.0))
    return aus


def loesen(plaene: list, kreuz: list, par: dict):
    """Stufe k pro Linie, gemeinsam über alle Pläne. Ausgleich in Metern, robust, gerundet, lokal bereinigt."""
    knoten = {}
    for i, P in enumerate(plaene):
        if P is None:
            continue
        ls = {a for a, _, _, _ in P["kanten"]} | {b for _, b, _, _ in P["kanten"]} | set(np.where(P["gw"] > 0)[0].tolist())
        for l in sorted(ls):
            knoten[(i, l)] = len(knoten)
    for i, a, j, b, _ in kreuz:
        for kn in ((i, a), (j, b)):
            knoten.setdefault(kn, len(knoten))
    for P in plaene:
        if P is not None:
            P["k"] = {}; P["widerspruch"] = np.zeros(P["n_lin"]); P["nachbarn_da"] = np.zeros(P["n_lin"], bool)
            P["ohne_anker"] = np.zeros(P["n_lin"], bool); P["kreuz"] = np.zeros(P["n_lin"], bool)
    if not knoten:
        return
    kn_plan = {kn: i for (i, l), kn in knoten.items()}
    kn_lin = {kn: l for (i, l), kn in knoten.items()}
    lam, kw = par["anker_gewicht"], par["kreuz_gewicht"]

    # Gleichungen in Metern: (Terme, rechte Seite, Gewicht)
    zeilen = []
    for i, P in enumerate(plaene):
        if P is None:
            continue
        e = P["e"]
        for a, b, st, w in P["kanten"]:
            zeilen.append(([(knoten[(i, b)], e), (knoten[(i, a)], -e)], e * st, w))
        for l in np.where(P["gw"] > 0)[0]:
            zeilen.append(([(knoten[(i, l)], e)], e * P["a_k"][l], lam * P["gw"][l]))
    for i, a, j, b, w in kreuz:
        zeilen.append(([(knoten[(i, a)], plaene[i]["e"]), (knoten[(j, b)], -plaene[j]["e"])],
                       plaene[j]["c"] - plaene[i]["c"], kw * w))

    def ausgleich(f):
        z, s_, w_, rhs = [], [], [], []
        for r, ((terme, rechts, w), ff) in enumerate(zip(zeilen, f)):
            sw = math.sqrt(w * ff)
            for kn, fa in terme:
                z.append(r); s_.append(kn); w_.append(sw * fa)
            rhs.append(sw * rechts)
        A = sparse.csr_matrix((w_, (z, s_)), shape=(len(zeilen), len(knoten)))
        return lsqr(A, np.array(rhs), atol=1e-10, btol=1e-10, iter_lim=50000)[0]

    x = ausgleich(np.ones(len(zeilen)))
    grenze = np.array([max(abs(fa) for _, fa in t) for t, _, _ in zeilen])     # eine Stufe in Metern
    for _ in range(3):                             # robust: grosse Widersprüche abschwächen (Huber)
        res = np.array([abs(sum(x[kn] * fa for kn, fa in t) - r) for t, r, _ in zeilen])
        x = ausgleich(np.where(res <= grenze, 1.0, grenze / np.maximum(res, 1e-9)))
    k = np.round(x).astype(int)

    # lokale Bereinigung: jede Linie wählt die Stufe mit den wenigsten Widersprüchen
    nb = defaultdict(list)                         # Knoten -> (anderer Knoten, Art, Stufen, Gewicht)
    for i, P in enumerate(plaene):
        if P is None:
            continue
        for a, b, st, w in P["kanten"]:
            nb[knoten[(i, a)]].append((knoten[(i, b)], "n", -st, w))
            nb[knoten[(i, b)]].append((knoten[(i, a)], "n", st, w))
    for i, a, j, b, w in kreuz:
        nb[knoten[(i, a)]].append((knoten[(j, b)], "k", 0, kw * w))
        nb[knoten[(j, b)]].append((knoten[(i, a)], "k", 0, kw * w))

    def hoehe(kn, kk):
        P = plaene[kn_plan[kn]]
        return P["c"] + P["e"] * kk

    def falsch(kn, kk, q, art, st):
        return (kk - k[q] != st) if art == "n" else (abs(hoehe(kn, kk) - hoehe(q, k[q])) > 0.01)

    def kosten(kn, kk):
        P = plaene[kn_plan[kn]]; l = kn_lin[kn]
        s = sum(w * falsch(kn, kk, q, art, st) for q, art, st, w in nb[kn])
        if P["gw"][l] > 0:
            s += lam * P["gw"][l] * (kk - P["a_k"][l]) ** 2
        return s

    for _ in range(10):
        geaendert = 0
        for kn in range(len(knoten)):
            best_k, best = k[kn], kosten(kn, k[kn])
            for kk in range(k[kn] - 2, k[kn] + 3):
                c_ = kosten(kn, kk)
                if c_ < best - 1e-9:
                    best, best_k = c_, kk
            if best_k != k[kn]:
                k[kn] = best_k; geaendert += 1
        if not geaendert:
            break

    # Teilnetze ohne Anker haben keine absolute Höhe
    r_ = [kn for kn, lst in nb.items() for _ in lst]
    c_ = [q for kn, lst in nb.items() for q, _, _, _ in lst]
    _, komp = connected_components(sparse.coo_matrix((np.ones(len(r_)), (r_, c_)), shape=(len(knoten),) * 2),
                                   directed=False)
    mit_anker = {komp[kn] for (i, l), kn in knoten.items() if plaene[i]["gw"][l] > 0}

    for (i, l), kn in knoten.items():
        P = plaene[i]
        P["k"][l] = int(k[kn])
        if nb[kn]:
            P["widerspruch"][l] = (sum(w * falsch(kn, k[kn], q, art, st) for q, art, st, w in nb[kn])
                                   / sum(w for *_, w in nb[kn]))
            P["nachbarn_da"][l] = True
            P["kreuz"][l] = any(art == "k" for _, art, _, _ in nb[kn])
        P["ohne_anker"][l] = komp[kn] not in mit_anker


def abschliessen(P: dict, par: dict) -> dict:
    """Höhe und Herkunft pro Linie, Zwischenkurven."""
    n_lin, e, c, gw, a_k, anker = P["n_lin"], P["e"], P["c"], P["gw"], P["a_k"], P["anker"]
    hoehe = np.full(n_lin, np.nan)
    herkunft = np.array(["ohne Anker und Nachbarn"] * n_lin, dtype=object)
    for l, kk in P["k"].items():
        if not P["ist_kurve"][l]:
            continue
        if P["ohne_anker"][l]:
            herkunft[l] = "Teilnetz ohne Anker"
        elif P["nachbarn_da"][l] and P["widerspruch"][l] > 0.5:
            herkunft[l] = "Widerspruch zu Nachbarn"
        else:
            hoehe[l] = c + e * kk
            herkunft[l] = (("Koten" if P["mit_koten"][l] else "Anker") if gw[l] > 0 and abs(kk - a_k[l]) <= 0.5 else
                           "gleiche Linie" if P["kreuz"][l] else "Nachbarn" if P["nachbarn_da"][l] else "Anker unsicher")

    if par["zwischenkurven"]:
        oben, unten = defaultdict(list), defaultdict(list)
        for a, b, vz, verh in P["weich"]:
            if verh >= par["zk_min"]:
                (oben if vz > 0 else unten)[a].append(b)
                (unten if vz > 0 else oben)[b].append(a)
        neu = {}
        for l in np.where(np.isfinite(hoehe))[0]:
            for x in (hoehe[q] for q in oben[l] if np.isfinite(hoehe[q])):
                for y in (hoehe[q] for q in unten[l] if np.isfinite(hoehe[q])):
                    if abs(x - y - e) < 1e-6 and min(abs(hoehe[l] - x), abs(hoehe[l] - y)) < 1e-6:
                        mitte = (x + y) / 2
                        if not np.isfinite(anker[l]) or abs(anker[l] - mitte) <= abs(anker[l] - hoehe[l]):
                            neu[l] = mitte
        for l, h in neu.items():
            hoehe[l], herkunft[l] = h, "Zwischenkurve"
    herkunft[P["quer"] > par["max_quer"]] = "quer zum Gefälle"
    return {
        "hoehe": hoehe, "herkunft": herkunft, "aequidistanz": e, "aequidistanz_roh": P["e_roh"],
        "horizont": P["horizont"], "horizont_quelle": P["horizont_quelle"], "versatz": c,
        "versatz_beob": P["versatz_beob"], "versatz_guete": P["versatz_guete"], "n_kanten": len(P["kanten"]),
        "abstand": P["abstand"], "kanten": P["kanten"], "weich": P["weich"], "anker": anker,
        "n_stabil": P["n_anker"], "quer": P["quer"], "widerspruch": P["widerspruch"],
    }


def hoehen_zuweisen(linien: list, gitter: Gitter, par: dict | None = None, aequidistanz=None, horizont=None, koten=None):
    """Ein Plan allein. Höhe pro Linie (nan = keine)."""
    par = {**PARAMETER, **(par or {})}
    P = vorbereiten(linien, gitter, par, aequidistanz, horizont, koten)
    if P is None:
        return None
    loesen([P], [], par)
    return abschliessen(P, par)


def hoehen_zuweisen_gemeinsam(liste: list, gitter: Gitter, par: dict | None = None):
    """Alle Pläne eines Gebiets gemeinsam. liste: (linien, aequidistanz, horizont[, koten]) pro Plan."""
    par = {**PARAMETER, **(par or {})}
    liste = [tuple(x) + (None,) * (4 - len(x)) for x in liste]
    plaene = [vorbereiten(l, gitter, par, e, h, k) if l else None for l, e, h, k in liste]
    kreuz = kreuzkanten(plaene, par) if par["kreuz_gewicht"] > 0 else []
    loesen(plaene, kreuz, par)
    return [abschliessen(P, par) if P is not None else None for P in plaene], kreuz
