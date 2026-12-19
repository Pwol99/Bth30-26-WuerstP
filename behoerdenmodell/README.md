# Behördenmodell als Band

Skripte zu Kap. 5.8, 6.6 und 8 der Bachelor-Thesis BTh 30/2026 «Ermittlung des gewachsenen Terrains im Baubewilligungsverfahren». behoerdenmodell.py rechnet das massgebende Terrain pro Testgebiet als drei Flächen: unten, mitte, oben.

Die Thesis zitiert dieses Repository in Version 1.0 (Tag `v1.0`). Die Zeilennummern in Abbildung 12 der Thesis beziehen sich auf `behoerdenmodell.py` in dieser Version.

## Dateien

| Datei | Inhalt | Kap. |
|---|---|---|
| `behoerdenmodell.py` | Herleitung des Bandes, Version 1.2 (mit Übergangszonen) | 5.8, 6.6 |
| `abb_ablauf.py` | Abbildung 12, Ablauf mit Zeilennummern aus behoerdenmodell.py | 5.8 |
| `ifc_export.py` | LandXML des Behördenmodells nach IFC 4.3 | 5.8 |
| `dxf_export.py` | LandXML des Behördenmodells nach DXF R12 (3D-Flächen) | 5.8 |
| `abb_thesis.py`, `abb_3d.py` | Abbildungen zum Behördenmodell | 6.6 |
| `auto_behoerdenmodell.py` | vollautomatische Herleitung, Version 3.0 | 8 |
| `hk_hoehen.py`, `koten.py` | Höhe pro Höhenkurve und Koten per Texterkennung, für auto_behoerdenmodell.py | 8 |
| `vergleich_auto_manuell.py` | Vergleich automatisch gegen manuell | 8 |
| `allewinde.yaml`, `hinderrain.yaml` | Konfiguration behoerdenmodell.py | 5.8 |
| `auto_allewinde.yaml`, `auto_hinderrain.yaml`, `vergleich.yaml` | Konfiguration auto_behoerdenmodell.py und Vergleich | 8 |

## Daten

Eingabedaten und Ergebnisse sind nicht im Repository, da sie Daten der amtlichen Vermessung enthalten. Sie liegen bei der Abgabe der Thesis in den Anhängen. Für einen Lauf werden sie so abgelegt, wie es die Konfigurationen erwarten:

| Anhang | Inhalt | Ablage für den Lauf |
|---|---|---|
| Anhang 16 `A16_HK-Automatisch` | 2D-Höhenkurven aus hoehenkurven.py | Wurzel des Repositorys (nur auto_behoerdenmodell.py) |
| Anhang 20 `A20_Alle-Geländemodelle.xml` | alle Geländemodelle als LandXML | Wurzel des Repositorys |
| Anhang 22 Ordner `daten` | AV, Kontrollflächen, Perimeter, Plantabellen, Knickpunkte | `behoerdenmodell/daten` |
| Anhang 22 Ordner `ausgabe`, `ausgabe_auto`, `abbildungen` | Ergebnisse der Läufe für die Thesis | werden neu erzeugt |
| Anhang 23 | Behördenmodell als LandXML, DXF und IFC | Ergebnis |
## Installation

```
pip install numpy scipy matplotlib pyyaml ezdxf tifffile
pip install ifcopenshell   # nur für ifc_export.py
```

## Aufruf

```
python behoerdenmodell.py hinderrain.yaml allewinde.yaml
```

## Eingaben pro Gebiet

| Eingabe | Format | Inhalt |
|---|---|---|
| Konfiguration | YAML | Pfade, Layer, Parameter (Vorlagen `allewinde.yaml`, `hinderrain.yaml`) |
| Geländemodelle | LandXML aus rmGeomatik | alle historischen Modelle und das DTM 2024 (HK Kanton), Anhang 20 |
| Plantabelle | CSV mit `;` | ein Eintrag pro Modell: Plan-Nr., Plantyp, Zeitstand, Kopie von, nach Baubeginn, NMAD |
| AV | DXF (geschlossene Polylinien je Layer) oder GeoJSON | Analyseperimeter, Gebäude, Strassen, Kontrollflächen |
| DTM statt LandXML | `.asc` oder GeoTIFF | optional, `referenz: {raster: datei}` |
| Baugesuchspunkte | CSV `profil;punkt;E;N;H` | optional, Kontrolle |

Die Spalte `nmad` der Plantabelle ist in den Vorlagen mit den Werten aus Tabelle 8 vorbelegt. Leer lassen heisst: das Skript rechnet die NMAD in der Kontrollfläche selbst. Pläne ohne Kontrollfläche erhalten den Median ihres Plantyps.

## Vor dem ersten Lauf prüfen

1. Modellnamen in der Plantabelle gleich wie in der LandXML (Spalte `modell`).
2. Welche Fläche HK-Kanton und welche HK-Kanton-2 ist (Vorlage: Allewinde HK-Kanton, Hinderrain HK-Kanton-2).
3. Spalte `kopie_von` gleich wie Rolle in Anhang 22 (Vorlage: 13 von 10, 20 von 9/10, 18 und 19 von 17).
4. Layernamen im DXF.
5. `sigma_referenz` (Genauigkeit DTM 2024, Vorlage 0,10 m).
6. `band_wert`: festes Band U in m (Thesis 0,6) oder `auto` (2 × Median NMAD der unabhängigen Pläne mit Kontrollfläche, aufgerundet auf `band_runden`). Mit `band: zelle` gilt die alte Variante U = 2σ pro Zelle.
7. `uebergang`: Breite der Übergangszonen an den Grenzen der Regeln in m (Thesis 5,0, 0 = harte Grenzen wie Version 1.1).

## Ausgaben (Ordner `ausgabe/<gebiet>`)

| Datei | Inhalt | Verwendung |
|---|---|---|
| `_behoerdenmodell.xml` | LandXML mit drei Flächen unten, mitte, oben (1-m-Raster) | Anhang 23, rmGeomatik |
| `_herkunft.csv` | Fläche, Anteil, σ, 2σ und Anteil 2σ > U pro Herkunft | Kap. 6.6 |
| `_plaene.csv` | NMAD, Gewicht, Rolle pro Plan | Anhang 22 |
| `_kreuzvergleich.csv` | NMAD zwischen allen Planpaaren, mögliche Kopien | Kontrolle Unabhängigkeit |
| `_kontrolle_baugesuche.csv` | Knickpunkte im Band ja/nein | Kap. 6.6 |
| `_karte.png` | Herkunft und Prüfung 2σ > U | Abbildung Kap. 6.6 |
| `_protokoll.txt` | Parameter, Datum, Kennzahlen | Wiederholbarkeit |
| `_mitte.asc` usw. | Raster 0,5 m, `_pruefen.asc` = 1 wo 2σ > U | GIS |
| `_gewicht_dtm.asc` | Gewicht des DTM 2024 in der mittleren Fläche (0 bis 1), Übergangszonen zwischen 0 und 1 | Kontrolle |
| `_behoerdenmodell.ifc` | IFC 4.3 mit denselben drei Flächen, erzeugt mit `ifc_export.py` (siehe unten) | Anhang 23, BIM-Software |
| `_behoerdenmodell.dxf` | DXF R12 mit denselben drei Flächen als 3D-Flächen, erzeugt mit `dxf_export.py` (siehe unten) | Anhang 23, CAD |

## IFC 4.3 (ifc_export.py)

`ifc_export.py` wandelt die LandXML-Datei von behoerdenmodell.py in IFC 4.3 (Schema IFC4X3_ADD2) um. Punkte und Dreiecke bleiben unverändert. Aufbau, Farben und Property Set `BTh30_Behoerdenmodell` sind gleich wie bei auto_behoerdenmodell.py: drei IfcGeographicElement TERRAIN (unten, mitte, oben) mit IfcTriangulatedIrregularNetwork, IfcMapConversion auf EPSG:2056, Höhen LN02.

```
pip install ifcopenshell
python ifc_export.py ausgabe/allewinde/Allewinde_behoerdenmodell.xml --band 0.6
python ifc_export.py ausgabe/hinderrain/Hinderrain_behoerdenmodell.xml --band 0.6
```

Anhang 23 ist der Ordner `A23_Behoerdenmodell` mit LandXML, DXF und IFC pro Testgebiet. Die IFC-Dateien (`A23_Behoerdenmodell_Allewinde.ifc`, `A23_Behoerdenmodell_Hinderrain.ifc`) sind so aus den LandXML-Dateien im selben Ordner entstanden.

## DXF (dxf_export.py)

`dxf_export.py` wandelt die LandXML-Datei von behoerdenmodell.py in DXF R12 um. Punkte und Dreiecke bleiben unverändert. Jedes Dreieck wird eine 3D-Fläche (3DFACE) auf dem Layer `unten` (blau), `mitte` (grün) oder `oben` (rot), Lage LV95, Höhe LN02. Zusätzliche Pakete braucht es nicht.

```
python dxf_export.py ausgabe/allewinde/Allewinde_behoerdenmodell.xml
python dxf_export.py ausgabe/hinderrain/Hinderrain_behoerdenmodell.xml
```

Die DXF-Dateien in Anhang 23 (`A23_Behoerdenmodell_Allewinde.dxf`, `A23_Behoerdenmodell_Hinderrain.dxf`) sind so aus den LandXML-Dateien im selben Ordner entstanden.

## 3D-Ansicht (abb_3d.py)

`abb_3d.py` erzeugt Abbildung 22 (Kap. 6.6) aus `ausgabe/<gebiet>/<Gebiet>_mitte.asc`, `_herkunft.asc` und `_pruefen.asc`: mittlere Fläche 2-fach überhöht, eingefärbt nach Herkunft, rot die Zellen mit 2σ > U. Ausgabe `abbildungen/Abb22_3D_Behoerdenmodell.png`.

```
python abb_3d.py
```

## Regel pro Rasterzelle

1. Strassenfläche der AV: DTM 2024.
2. Ausserhalb Gebäude + 3 m und |DTM 2024 − historisch| ≤ 0,5 m: DTM 2024.
3. Sonst gewichtetes Mittel der unabhängigen historischen Pläne, Gewicht 1/NMAD².
4. Pläne mit NMAD > 0,5 m nur dort, wo kein anderer Plan vorliegt.

Band: mitte ± U, überall gleich, auch auf Strassen (Thesis U = 0,60 m).

Übergänge (ab Version 1.2): An den Grenzen der Regeln springt die mittlere Fläche nicht, sondern geht über die Breite `uebergang` (5 m) stetig über. Die Gewichte der Pläne laufen an ihrem Rand aus. Unveränderte Flächen (Regel 2) gehen zum Rand hin in das historische Mittel über. Neben Strassen folgt die Fläche zuerst der heutigen Strassenhöhe und geht dann in das historische Terrain über (Erschliessungsstrasse als Bezugspunkt, KGer LU 7H 21 290). Zuordnung der Zellen, σ und Prüfung 2σ > U bleiben gleich wie in Version 1.1. Das Protokoll nennt die Fläche der Übergangszonen, den Höhenunterschied benachbarter Zellen und die Abweichung vom historischen Mittel neben Strassen.

Genauigkeit einer Zelle: σ = max(σ_int, σ_ext). σ_int = 1/√(Σ 1/NMAD²). σ_ext ist die gewichtete Streuung der Pläne um ihr Mittel. σ prüft das Band: Zellen mit 2σ > U sind im Einzelfall zu prüfen. Fehlt eine historische Grundlage und ist das heutige Terrain verändert, gilt der natürliche Geländeverlauf der Umgebung (§ 112a Abs. 2 lit. a PBG-LU), Einzelfall.


## Automatische Herleitung (auto_behoerdenmodell.py, Version 3.0)

Rechnet das Behördenmodell ohne Handarbeit aus Planscans, AV mit Kontrollflächen und DTM 2024 (Kap. 5.8 und 6.6). Die manuelle Korrektur der Höhenkurven und die Modellierung in rmGeomatik entfallen. Baubewilligungen werden nicht verwendet. Neu in Version 3.0: Koten aus den Planscans (Texterkennung, `koten.py`) geben die Höhe dort, wo das Gelände seit dem Plan verändert wurde.

### Installation

```
pip install numpy scipy matplotlib pyyaml ezdxf tifffile imagecodecs ifcopenshell rapidocr-onnxruntime
```

Die Texterkennung läuft nur für Pläne ohne Zwischenspeicher in `details/texterkennung` (rund 5 bis 40 s pro Plan). Die Zwischenspeicher aus Anhang 22 (`ausgabe_auto/<gebiet>/details/texterkennung`) machen den Lauf ohne Texterkennung wiederholbar.

Nur wenn Höhenkurven neu erfasst werden müssen (Schritt 1), zusätzlich die Pakete aus `requirements.txt` von hoehenkurven.py (opencv-python-headless, rasterio, fiona, shapely, scikit-image).

### Aufruf

```
python auto_behoerdenmodell.py auto_hinderrain.yaml auto_allewinde.yaml
python vergleich_auto_manuell.py vergleich.yaml
```

### Ergebnis pro Gebiet (Ordner `ausgabe_auto/<gebiet>`)

| Datei | Inhalt |
|---|---|
| `<Gebiet>_Behoerdenmodell.xml` | LandXML 1.2 mit drei TIN: unten, mitte, oben (1-m-Maschen, LV95, LN02) |
| `<Gebiet>_Behoerdenmodell.ifc` | IFC 4.3 (IFC4X3_ADD2): dieselben drei TIN als IfcGeographicElement TERRAIN mit IfcTriangulatedIrregularNetwork, IfcMapConversion auf EPSG:2056, Property Set BTh30_Behoerdenmodell |
| `<Gebiet>_protokoll.txt` | Version, Datum, Band U, alle Parameter |
| `details/` | Zwischenergebnisse: Höhenkurven mit Höhe (`hk_3d`), TIN aller Pläne, Kopien, Raster, Karte, Profile, Vergleich |

### Schritte

1. Höhenkurven pro Planscan mit `hoehenkurven.py` (Kap. 5.4). Liegt das 2D-DXF in `hk_2d` (Anhang 16) schon vor, wird es verwendet.
   Koten pro Planscan mit `koten.py`: Texterkennung (RapidOCR) im Bearbeitungsgebiet, verkürzte Schreibweise ergänzt mit dem DTM 2024 (55.65 = 455,65 m, .748 = 474,8 m), Format pro Plan aus dem Anteil plausibler Werte, Lesefehler über die Abweichung zu den Nachbarkoten entfernt. Pläne ohne eigene Koten (Bebauungspläne) erhalten die Koten der übrigen Pläne vor Baubeginn. Liste: `details/<Gebiet>_koten.csv`.
2. Kopien: Höhenkurven zweier Pläne liegen im Median weniger als 0,5 m auseinander. Kopie ist der abgeleitete Plan (Plantyp), sonst der jüngere.
3. Höhe pro Linie mit `hk_hoehen.py`, alle Pläne eines Gebiets gemeinsam:
   - Anker: Median DTM 2024 entlang der Linie, zuerst in den Kontrollflächen (Gewicht × 10), sonst ausserhalb Gebäude + 3 m.
   - Verändertes Gelände: zeigt die Fläche der Abweichungen Kote − DTM entlang der Linie mindestens 0,5 m, gilt als Anker DTM + diese Abweichung (Gewicht × 10). Die Geländeform kommt aus dem DTM, die Höhe aus den Koten.
   - Nachbarn: in Gefällsrichtung liegt die bergseitige Linie eine Äquidistanz höher, die talseitige tiefer. Zwei Stufen nur, wenn Abstand im Plan und Gefälle heute beide eine fehlende Linie zeigen.
   - Gleiche Linien in Kopien erhalten dieselbe Höhe.
   - Ausgleich über alle Anker und Beziehungen, danach wählt jede Linie die Stufe mit den wenigsten Widersprüchen.
   - Äquidistanz aus Gefälle × Abstand der Nachbarn. Horizont aus dem Zeitstand (vor 1910: −3,26 m), ohne Zeitstand aus der Lage der Anker.
   - Keine Höhe: Linien quer zum Gefälle, ohne Anker und Nachbarn, Teilnetze ohne Anker, Widerspruch zu den Nachbarn.
4. TIN pro Plan. Die Grenze folgt den äussersten Linien (Randdreiecke mit Kante über 20 m fallen weg).
5. `behoerdenmodell.py` mit denselben Regeln wie oben.
6. Band unten, mitte, oben als LandXML (TIN) und IFC 4.3.

### Eingaben pro Gebiet

| Eingabe | Format | Inhalt |
|---|---|---|
| Konfiguration | YAML | `auto_hinderrain.yaml`, `auto_allewinde.yaml` |
| Planscans | TIF + World-File (`.tfwx`/`.tfw`, LV95) | `plaene.scans`, nur für Schritt 1 |
| 2D-Höhenkurven | DXF aus hoehenkurven.py | `plaene.hk_2d` (Anhang 16) |
| Plantabelle | CSV mit `;` | `modell;datei;plan_nr;plantyp;zeitstand;nach_baubeginn`, optional `aequidistanz;horizont` |
| DTM 2024 | LandXML-Fläche oder `.asc`/GeoTIFF | `dtm: {landxml: …, flaeche: …}` oder `dtm: {raster: …}` |
| AV | DXF oder GeoJSON | Perimeter, Gebäude, Strassen, Kontrollflächen |

### Vergleich mit der manuellen Herleitung (vergleich_auto_manuell.csv)

| Kennzahl | Hinderrain | Allewinde |
|---|---|---|
| mitte automatisch im manuellen Band (\|d\| ≤ U = 0,60 m) | 93,6 % | 98,2 % |
| Bänder überlappen (\|d\| ≤ 2U) | 97,7 % | 99,97 % |
| Länge der HK mit gleicher Höhe wie manuell | 84,0 % | 96,8 % |

Werte mit behoerdenmodell.py 1.2 (Übergangszonen 5 m). Mit Version 1.1 ohne Übergänge: 90,8 % und 96,9 % im Band. Version 2.0 (ohne Koten): 84,7 % und 94,1 % im Band, 93,2 % und 99,6 % Überlappung.

### Grenzen

- Die Parameter sind an diesen zwei Gebieten eingestellt. Für ein neues Gebiet ist die Übereinstimmung nicht belegt.
- Wo das heutige Terrain aufgeschüttet ist und keine Koten in der Nähe stehen, liegt der Anker im DTM 2024 zu hoch. In der Südostecke von Hinderrain (Aufschüttung rund 3 m) bleibt die automatische Höhe 1,5 bis 2 m über der manuellen.
- Plan 15 (Schönbühl 1917): die östlichen Höhenkurven sind schwarz gezeichnet und werden von hoehenkurven.py nicht erfasst.
- Die Texterkennung liest nicht alle Koten. Lesefehler, die zu den Nachbarkoten passen, bleiben unerkannt.
- Die NMAD in den Kontrollflächen ist für die automatischen Pläne nicht unabhängig, weil die Höhenstufe dort aus dem DTM 2024 stammt.
- Kopien, deren Höhenkurven nicht in der Lage übereinstimmen (Pläne 12 und 13), erkennt der Lagevergleich nicht.
