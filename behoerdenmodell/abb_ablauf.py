"""Abbildung 12 (Kap. 5.8): Ablauf von behoerdenmodell.py mit Zeilennummern.

Die Zeilennummern werden aus behoerdenmodell.py im selben Ordner gelesen,
damit die Abbildung immer zur Version des Skripts passt.
Aufruf: python abb_ablauf.py  ->  abbildungen/Abb_Ablauf_Behoerdenmodell.png
"""
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

HIER = Path(__file__).parent
ZEILEN = (HIER / "behoerdenmodell.py").read_text(encoding="utf-8").splitlines()


def nr(text, ab=1):
    """Erste Zeile ab Zeile ab, die text enthält (1-basiert)."""
    for i in range(ab - 1, len(ZEILEN)):
        if text in ZEILEN[i]:
            return i + 1
    raise ValueError(text)


def vor(text, ab=1):
    """Letzte nicht leere Zeile vor der Zeile mit text."""
    i = nr(text, ab) - 1
    while not ZEILEN[i - 1].strip():
        i -= 1
    return i


def bereich(a, b):
    return f"Z. {a}\u2013{b}"


z_plan = (nr("def lese_plaene"), vor("Ausgabe", nr("def jahr")))
z1 = (nr("# ---- 1 "), vor("# ---- 3 "))
z2 = (nr("# ---- 3 "), vor("# ---- 4 "))
z3 = (nr("# ---- 4 "), vor("# ---- 5 "))
z4 = (nr("# ---- 5 "), vor("# ---- 6 "))
z5 = (nr("# ---- 6 "), nr("sigma = np.where(dtm_klasse"))
z6 = (z5[1] + 1, nr("unten, oben = mitte - U"))
zk = (nr("# Kontrolle mit Baugesuchsprofilen"), nr('"im Band", "Herkunft Zelle"], kontroll_zeilen)'))
za = (nr("# Raster und LandXML"), nr('melde(f"  fertig'))

FONT = "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf"
FONT_B = "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"
f_kopf = ImageFont.truetype(FONT, 26)
f_titel = ImageFont.truetype(FONT_B, 38)
f_text = ImageFont.truetype(FONT, 27)
f_sub = ImageFont.truetype(FONT, 19)
f_leg = ImageFont.truetype(FONT, 32)

B, H = 2437, 1350
im = Image.new("RGB", (B, H), "white")
d = ImageDraw.Draw(im)
GRAU, SCHWARZ, KOPF = (217, 217, 217), (0, 0, 0), (90, 90, 90)
XL, XR, BW, BH = 168, 1312, 976, 185
YS = [125, 350, 575, 800, 1025]


def text_mitte(x, y, s, font, fill=SCHWARZ):
    w = d.textlength(s, font=font)
    d.text((x - w / 2, y), s, font=font, fill=fill)


def text_mit_index(x, y, teile, font, fill=SCHWARZ):
    """teile: Liste (text, index); index wird tiefgestellt und kursiv-ähnlich klein gesetzt."""
    breite = sum(d.textlength(t, font=f_sub if ix else font) for t, ix in teile)
    xx = x - breite / 2
    for t, ix in teile:
        f = f_sub if ix else font
        d.text((xx, y + (12 if ix else 0)), t, font=f, fill=fill)
        xx += d.textlength(t, font=f)


def box(x, y, kopf, titel, text, grau=False):
    d.rounded_rectangle((x, y, x + BW, y + BH), radius=22, fill=GRAU if grau else "white", outline=SCHWARZ, width=5)
    cx = x + BW / 2
    text_mitte(cx, y + 22, kopf, f_kopf, KOPF)
    text_mitte(cx, y + 66, titel, f_titel)
    if isinstance(text, list):
        text_mit_index(cx, y + 132, text, f_text)
    else:
        text_mitte(cx, y + 132, text, f_text)


def pfeil(x, y0, y1):
    d.line((x, y0, x, y1 - 12), fill=SCHWARZ, width=4)
    d.polygon([(x - 9, y1 - 14), (x + 9, y1 - 14), (x, y1)], fill=SCHWARZ)


# Legende
d.rounded_rectangle((562, 25, 694, 75), radius=8, fill="white", outline=SCHWARZ, width=5)
d.text((732, 30), "Python", font=f_leg, fill=SCHWARZ)
d.rounded_rectangle((1312, 25, 1444, 75), radius=8, fill=GRAU, outline=SCHWARZ, width=5)
d.text((1482, 30), "Eingabe", font=f_leg, fill=SCHWARZ)

links = [
    ("Eingabe \u00b7 rmGeomatik, AV", "Geländemodelle und AV", "LandXML pro Plan, DTM 2024, Gebäude, Strassen, Freiflächen", True),
    (f"Eingabe \u00b7 {bereich(*z_plan)}", "Plantabelle", "Plantyp, Zeitstand, Kopie von, nach Baubeginn", True),
    (f"Schritt 1 \u00b7 {bereich(*z1)}", "Raster 0,5 m", "alle Modelle im Analyseperimeter interpolieren", False),
    (f"Schritt 2 \u00b7 {bereich(*z2)}", "Genauigkeit pro Plan", "NMAD in der Kontrollfläche, sonst Median Plantyp", False),
    (f"Schritt 3 \u00b7 {bereich(*z3)}", "Unabhängigkeit prüfen", "Kopien einfach, Pläne nach Baubeginn ohne Gewicht", False),
]
rechts = [
    (f"Schritt 4 \u00b7 {bereich(*z4)}", "Gewichtetes Mittel",
     [("Gewicht 1/NMAD², σ = max(σ", 0), ("int", 1), (", σ", 0), ("ext", 1), ("), Planränder auslaufend", 0)], False),
    (f"Schritt 5 \u00b7 {bereich(*z5)}", "Regel pro Zelle",
     "1 Strasse \u00b7 2 unverändert \u00b7 3 Mittel \u00b7 4 Ersatz \u00b7 Übergang 5 m", False),
    (f"Schritt 6 \u00b7 {bereich(*z6)}", "Band \u00b1U", "U = 0,60 m fest; Zellen mit 2σ > U kennzeichnen", False),
    (f"Kontrolle \u00b7 {bereich(*zk)}", "Baubewilligungsprofile", "Knickpunkte im Band oder ausserhalb", False),
    (f"Ausgabe \u00b7 {bereich(*za)}", "Behördenmodell", "LandXML unten, mitte, oben; Karte, Protokoll", False),
]
for y, (k, t, s, g) in zip(YS, links):
    box(XL, y, k, t, s, g)
for y, (k, t, s, g) in zip(YS, rechts):
    box(XR, y, k, t, s, g)
for col in (XL, XR):
    for y in YS[:-1]:
        pfeil(col + BW / 2, y + BH, y + 225)

# Verbindung links unten -> rechts oben
xm, xr = XL + BW / 2, XR + BW / 2
d.line((xm, YS[-1] + BH, xm, 1250), fill=SCHWARZ, width=4)
d.line((xm, 1250, 1228, 1250), fill=SCHWARZ, width=4)
d.line((1228, 1250, 1228, 83), fill=SCHWARZ, width=4)
d.line((1228, 83, xr, 83), fill=SCHWARZ, width=4)
pfeil(xr, 83, YS[0])

# Klammern mit Skriptname
def klammer(x, y0, y1, seite, text):
    dx = 30 if seite == "links" else -30
    d.line((x + dx, y0, x, y0, x, y1, x + dx, y1), fill=SCHWARZ, width=4)
    t = Image.new("RGBA", (int(d.textlength(text, font=f_leg)) + 10, 50), (255, 255, 255, 0))
    ImageDraw.Draw(t).text((0, 0), text, font=f_leg, fill=SCHWARZ)
    t = t.rotate(90, expand=True)
    xt = x - 60 if seite == "links" else x + 22
    im.paste(t, (xt, int((y0 + y1) / 2 - t.size[1] / 2)), t)


klammer(116, YS[2], YS[-1] + BH, "links", "behoerdenmodell.py")
klammer(2340, YS[0], YS[-1] + BH, "rechts", "behoerdenmodell.py (Forts.)")

ziel = HIER / "abbildungen" / "Abb_Ablauf_Behoerdenmodell.png"
ziel.parent.mkdir(exist_ok=True)
im.save(ziel, dpi=(300, 300))
print(ziel, z_plan, z1, z2, z3, z4, z5, z6, zk, za)
