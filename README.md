# Höhenkurven aus historischen Plänen der Stadt Luzern

Dieses Repository gehört zur Bachelor-Thesis «Ermittlung des gewachsenen Terrains im Baubewilligungsverfahren: Analyse der verfügbaren Grundlagen in der Stadt Luzern» (FHNW, Hochschule für Architektur, Bau und Geomatik).

Die Skripte erfassen Höhenkurven aus gescannten historischen Plänen der Stadt Luzern (ca. 1890–1972) als Vektordaten. Sie verwenden klassische Bildverarbeitung, Labels oder ein trainiertes Modell braucht es nicht. Ergebnis sind DXF-Dateien im Koordinatensystem LV95. Ein zweites Skript rechnet Pläne mit altem Höhenhorizont auf LN02 um.

## Projektübersicht

| Datei | Zweck |
|---|---|
| `hoehenkurven.py` | Planscans (TIF + World-File) → Höhenkurven als 2D-Linien im DXF, dazu ein Kontrollbild je Plan |
| `hk_ln02.py` | 3D-Höhenkurven von Plänen im alten Horizont → LN02 (−3.26 m) |
| `requirements.txt` | benötigte Python-Pakete mit Version |
| `behoerdenmodell/` | Behördenmodell als Band (Kap. 5.8): `behoerdenmodell.py`, Export nach IFC 4.3 und DXF, vollautomatische Herleitung `auto_behoerdenmodell.py` (Kap. 8), Vorlagen pro Testgebiet, Anleitung in `behoerdenmodell/README.md` |

Ablauf der ganzen Bearbeitung:

1. `hoehenkurven.py` erzeugt aus jedem Planscan ein DXF mit den Höhenkurven.
2. Die Linien werden im CAD bereinigt. Danach erhält jede Linie ihre Höhe, das Ergebnis heisst `<Plan>_3d.dxf`. Dieser Schritt ist nicht Teil dieses Repositorys.
3. `hk_ln02.py` verschiebt die 3D-Höhenkurven der Pläne im alten Horizont auf LN02.

### hoehenkurven.py

Das Skript bearbeitet jeden Plan in sechs Schritten:

1. **Tinte finden:** Papier auf Weiss normieren, dunkle Striche mit Black-Top-Hat und Hysterese-Schwelle trennen.
2. **Punkt- und Strichlinien schliessen:** kleine Punkte und Striche, die als Kette hintereinander liegen, verbinden.
3. **Skelett und Linienstücke:** Striche auf 1 Pixel ausdünnen. Lange Linealgeraden (Rahmen, Koordinatengitter) entfernen, Kreuzungen auflösen, kleine Lücken schliessen.
4. **Farbe:** die Tinte der Höhenkurven aus dem Farbhistogramm des Plans bestimmen. Linien in anderer Tinte entfernen (Situation, Schrift, Bleistift neben Tusche).
5. **Verbinden:** Stücke zu durchgehenden Kurven verbinden. Die Richtung der Nachbarkurven führt dabei.
6. **Regeln:** Höhenkurven verlaufen parallel und kreuzen sich nie. Mit Lineal oder Zirkel sind sie nie gezogen. Linien, die dagegen verstossen, fallen weg.

Alle Parameter stehen oben im Skript, gruppiert nach diesen Schritten. Die Masse sind in Papier-mm angegeben. So werden Scans mit 300 und 400 dpi gleich behandelt.

Ausgabe je Plan im Ordner `out/`:

- `<Plan>.dxf`: Höhenkurven als Polylinien auf dem Layer `HOEHENKURVEN`, in LV95 (EPSG:2056). Fehlt das World-File, stehen die Koordinaten in Papier-mm.
- `<Plan>_kontrolle.jpg`: Planscan verkleinert, Höhenkurven magenta, entfernte Linealgeraden blau.

### hk_ln02.py

Zwei Pläne haben noch den alten Horizont (Repère Pierre du Niton 376.86 m): `E03_08-08d0` und `E03_03-08d0_15a0`. In LN02 liegt der Repère auf 373.60 m. Das Skript verschiebt deshalb alle Linien der gewählten Pläne um −3.26 m. Linien auf dem Layer `OHNE_HOEHE` bleiben unverändert. Die Originaldateien bleiben erhalten, die verschobenen Pläne werden in einen eigenen Ordner gespeichert.

## Voraussetzungen

- Windows (getestet mit Windows 11)
- [Anaconda](https://www.anaconda.com/download) oder Miniconda (Anaconda Prompt)
- Python 3.10
- Git (zum Klonen) oder Download als ZIP
- optional: Visual Studio Code

## Installation

### Repository klonen

In der Anaconda Prompt:

```
git clone https://github.com/Pwol99/Bth30-26-WuerstP.git
cd Bth30-26-WuerstP
```

### Umgebung einrichten

Eigene Umgebung mit Python 3.10 erstellen und die Pakete aus `requirements.txt` installieren:

```
conda create -n hoehenkurven python=3.10
conda activate hoehenkurven
pip install -r requirements.txt
```

Bei jedem neuen Öffnen der Anaconda Prompt zuerst wieder `conda activate hoehenkurven` ausführen.

## Behördenmodell (Ordner behoerdenmodell)

`behoerdenmodell.py` fasst die historischen Geländemodelle und das DTM 2024 pro Testgebiet zum massgebenden Terrain als Band zusammen (Flächen unten, mitte, oben). `ifc_export.py` und `dxf_export.py` schreiben das Ergebnis zusätzlich als IFC 4.3 und DXF. `auto_behoerdenmodell.py` leitet das Band ohne Handarbeit aus den Planscans her. Eingaben, Aufruf und Ausgaben stehen in `behoerdenmodell/README.md`. Die Eingabedaten (Geländemodelle, AV, Plantabellen) sind nicht im Repository enthalten, sie liegen in den Anhängen 16, 20 und 22 der Thesis.

```
cd behoerdenmodell
pip install numpy scipy matplotlib pyyaml ezdxf tifffile ifcopenshell
python behoerdenmodell.py allewinde.yaml hinderrain.yaml
python ifc_export.py ausgabe/allewinde/Allewinde_behoerdenmodell.xml --band 0.6
python dxf_export.py ausgabe/allewinde/Allewinde_behoerdenmodell.xml
```

## Daten

Die Planscans und die Ergebnisse sind nicht im Repository enthalten. Die Ordner `Höhenkurven ZIP/` und `out/` sind in `.gitignore` ausgeschlossen.

`hoehenkurven.py` erwartet die Planscans im Ordner `Höhenkurven ZIP` neben dem Skript:

```
Höhenkurven ZIP/
├── E2a60.tif
├── E2a60.tfwx        Georeferenz (World-File von ArcGIS, auch .tfw möglich)
├── M035_04_73_07.tif
├── M035_04_73_07.tfwx
└── ...
```

Der Name der TIF-Datei (ohne `.tif`) ist der Planname. Das World-File muss gleich heissen und Koordinaten in LV95 enthalten.

`hk_ln02.py` braucht einen Ordner mit den 3D-Höhenkurven `<Plan>_3d.dxf` (Polylinien mit Höhe). Den Ordner gibt man beim Start ein.

## Ausführen

Die Anaconda Prompt im Ordner des Repositorys öffnen und die Umgebung aktivieren (`conda activate hoehenkurven`).

### hoehenkurven.py

Alle Pläne in `Höhenkurven ZIP` bearbeiten, fünf gleichzeitig:

```
python hoehenkurven.py
```

Nur einzelne Pläne (Plannamen ohne `.tif`), einer nach dem anderen:

```
python hoehenkurven.py E2a60 M035_04_73_07 -j 1
```

Ergebnis in einen anderen Ordner schreiben, zum Beispiel für einen Testlauf:

```
python hoehenkurven.py E2a60 --ziel D:\Test
```

| Option | Bedeutung | Standard |
|---|---|---|
| `plaene` | Plannamen ohne `.tif` | alle Pläne im Ordner |
| `-j` | so viele Pläne gleichzeitig | 5 |
| `--ziel` | Ausgabeordner | `out` |

Reicht der Arbeitsspeicher nicht für mehrere Pläne gleichzeitig, `-j` verkleinern. Fällt ein Plan mit einem Fehler aus, laufen die übrigen weiter, und die Fehlermeldung erscheint bei diesem Plan.

### hk_ln02.py

```
python hk_ln02.py
```

Das Skript fragt nacheinander:

1. den Ordner mit den 3D-Höhenkurven (Pfad mit oder ohne Anführungszeichen),
2. die Pläne im alten Horizont: Nummern aus der angezeigten Liste, getrennt mit Leerzeichen oder Komma,
3. den Zielordner. Ohne Eingabe (Enter) wird `3D-HK-LN02` neben dem Quellordner verwendet.

Beispiel:

```
Ordner mit den 3D-HK: D:\Bachelorthesis\3D-HK
  1  B3.29_A300_1
  ...
  5  E03_03-08d0_15a0
  ...
 16  E03_08-08d0
  ...
Pläne im alten Horizont (Nummern mit Leerzeichen): 5 16
Zielordner (Enter = 3D-HK-LN02 daneben):
E03_03-08d0_15a0: 20 Linien -3.26 m -> D:\Bachelorthesis\3D-HK-LN02
E03_08-08d0: 58 Linien -3.26 m -> D:\Bachelorthesis\3D-HK-LN02
```

## Hinweise

- Ist auf dem Rechner PostGIS oder ein anderes GIS installiert, zeigen die Umgebungsvariablen `PROJ_LIB`, `PROJ_DATA` oder `GDAL_DATA` oft auf dessen Daten. `hoehenkurven.py` entfernt diese Variablen beim Start, damit rasterio und fiona ihre eigenen Daten verwenden.
- Pfade mit Umlauten und Leerzeichen (z.B. `Höhenkurven ZIP`) funktionieren.

## Getestete Versionen

| Komponente | Version |
|---|---|
| Windows | 11 |
| Python | 3.10.22 |
| numpy | 2.2.6 |
| opencv-python-headless | 5.0.0.93 |
| rasterio | 1.4.4 |
| fiona | 1.10.1 |
| scipy | 1.15.3 |
| shapely | 2.1.2 |
| scikit-image | 0.25.2 |
| ezdxf | 1.4.4 |

## Projektstruktur

```
Bth30-26-WuerstP/
├── hoehenkurven.py      Höhenkurven aus Planscans -> DXF
├── hk_ln02.py           3D-Höhenkurven alter Horizont -> LN02
├── requirements.txt     benötigte Python-Pakete
├── behoerdenmodell/     Behördenmodell als Band mit Export nach IFC 4.3 und DXF (Kap. 5.8, 8)
├── README.md
├── Höhenkurven ZIP/     Planscans (TIF + TFWX), nicht im Repository
└── out/                 Ergebnisse von hoehenkurven.py, nicht im Repository
```
