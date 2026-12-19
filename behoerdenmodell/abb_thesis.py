"""Abbildungen 21 und 22 (Kap. 6.6) aus den Rastern von behoerdenmodell.py."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, to_rgba
from matplotlib.patches import Patch, Polygon as MPoly
from pathlib import Path
import behoerdenmodell as b

plt.rcParams['font.family'] = 'Liberation Sans'
plt.rcParams['font.size'] = 8

def lese(d):
    with open(d) as f:
        k = {}
        for _ in range(6):
            a, v = f.readline().split(); k[a.lower()] = float(v)
        w = np.loadtxt(f); w[w == -9999] = np.nan
    return w, k

U = 0.6
GEB = [('Allewinde', 'allewinde', '261511_AV_allewinde.DXF'), ('Hinderrain', 'hinderrain', '261511_AV_hinterrain.DXF')]
FARBEN = b.FARBEN; KL = b.KLASSEN

def zeichne(art, datei):
    daten = []
    for name, g, av in GEB:
        w, k = lese(f'ausgabe/{g}/{name}_{"herkunft" if art == "herkunft" else "sigma"}.asc')
        if art != 'herkunft':
            w = 2 * w
        ext = [k['xllcorner'], k['xllcorner'] + w.shape[1] * k['cellsize'], k['yllcorner'], k['yllcorner'] + w.shape[0] * k['cellsize']]
        geb = b.lese_polygone({'datei': f'daten/{av}', 'layer': '01211'}, Path('.'))
        per = b.lese_polygone({'datei': f'daten/perimeter_{g}.geojson'}, Path('.'))
        daten.append((name, w, ext, geb, per))
    hoehen = [d[2][3] - d[2][2] for d in daten]; breiten = [d[2][1] - d[2][0] for d in daten]
    bk = 4.4  # Zoll Kartenbreite bei 225 m
    skala = bk / max(breiten)
    fig = plt.figure(figsize=(6.3, sum(hoehen) * skala + 0.9), dpi=300)
    y = 1.0; ax_list = []
    H = sum(hoehen) * skala + 0.9
    for (name, w, ext, geb, per), h, br in zip(daten, hoehen, breiten):
        hh = h * skala / H; y -= hh + 0.35 / H
        ax = fig.add_axes([0.01, y, br * skala / 6.3, hh]); ax_list.append(ax)
        if art == 'herkunft':
            rgb = np.zeros(w.shape + (4,))
            for kl, f in FARBEN.items():
                rgb[w == kl] = to_rgba(f)
            ax.imshow(rgb, extent=ext, interpolation='nearest')
        else:
            stufen = [0, U + 1e-9, 100]
            cmap = ListedColormap(['#dbe9f6', '#d85a30'])
            ax.imshow(np.ma.masked_invalid(w), extent=ext, cmap=cmap, norm=BoundaryNorm(stufen, cmap.N), interpolation='nearest')
        for r in geb:
            ax.add_patch(MPoly(r, closed=True, fill=False, ec='#3d3d3a', lw=0.5, zorder=3))
        for r in per:
            ax.add_patch(MPoly(r, closed=True, fill=False, ec='#c0139b', lw=0.9, ls='--', zorder=4))
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_visible(False)
        ax.text(ext[0], ext[3] + 1.5, name, fontsize=8.5, weight='bold', va='bottom')
        x0, y0 = ext[0] + 4, ext[2] + 5
        ax.plot([x0, x0 + 25], [y0, y0], color='#1a1a19', lw=2.2, zorder=5, solid_capstyle='butt')
        ax.text(x0 + 27, y0, '25 m', va='center', fontsize=7, zorder=5)
    lx = 0.01 + max(breiten) * skala / 6.3 + 0.02
    if art == 'herkunft':
        h = [Patch(fc=FARBEN[k], label=KL[k]) for k in (b.K_UNVERAENDERT, b.K_STRASSE, b.K_MEHRERE, b.K_EIN_PLAN, b.K_ERSATZ, b.K_OHNE_HIST)]
        titel = 'Herkunft'
    else:
        h = [Patch(fc='#dbe9f6', label='2σ bis 0,60 m: Band deckt die Grundlagen'),
             Patch(fc='#d85a30', label='2σ über 0,60 m: Einzelfall prüfen')]
        titel = 'Band ±0,60 m'
    h += [Patch(fc='none', ec='#3d3d3a', label='Gebäude heute (AV)'), Patch(fc='none', ec='#c0139b', ls='--', label='Analyseperimeter')]
    fig.legend(handles=h, loc='upper left', bbox_to_anchor=(lx, 0.97), frameon=False, fontsize=7, title=titel, title_fontsize=7.5, alignment='left')
    fig.savefig(datei, dpi=300, bbox_inches='tight', pad_inches=0.03)

zeichne('herkunft', 'Abb21_Herkunft_Behoerdenmodell.png')
zeichne('band', 'Abb22_Band_Pruefung_Behoerdenmodell.png')
print('ok')
