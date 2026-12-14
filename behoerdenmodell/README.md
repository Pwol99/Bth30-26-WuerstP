# Behördenmodell als Band

Skripte zu Kap. 5.8 und Kap. 6.6 der Bachelor-Thesis BTh 30/2026. behoerdenmodell.py rechnet das massgebende Terrain pro Testgebiet als drei Flächen: unten, mitte, oben.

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
| Geländemodelle | LandXML aus rmGeomatik | alle historischen Modelle und das DTM 2024 (HK Kanton), Anhang 18 |
| Plantabelle | CSV mit `;` | ein Eintrag pro Modell: Plan-Nr., Plantyp, Zeitstand, Kopie von, nach Baubeginn, NMAD |
| AV | DXF (geschlossene Polylinien je Layer) oder GeoJSON | Analyseperimeter, Gebäude, Strassen, Kontrollflächen |
| DTM statt LandXML | `.asc` oder GeoTIFF | optional, `referenz: {raster: datei}` |
| Baugesuchspunkte | CSV `profil;punkt;E;N;H` | optional, Kontrolle |

Die Spalte `nmad` der Plantabelle ist in den Vorlagen mit den Werten aus Tabelle 8 vorbelegt. Leer lassen heisst: das Skript rechnet die NMAD in der Kontrollfläche selbst. Pläne ohne Kontrollfläche erhalten den Median ihres Plantyps.

## Vor dem ersten Lauf prüfen

1. Modellnamen in der Plantabelle gleich wie in der LandXML (Spalte `modell`).
2. Welche Fläche HK-Kanton und welche HK-Kanton-2 ist (Vorlage: Allewinde HK-Kanton, Hinderrain HK-Kanton-2).
3. Spalte `kopie_von` gleich wie Rolle in Anhang 21 (Vorlage: 13 von 10, 20 von 9/10, 18 und 19 von 17).
4. Layernamen im DXF.
5. `sigma_referenz` (Genauigkeit DTM 2024, Vorlage 0,10 m).
6. `band_wert`: festes Band U in m (Thesis 0,6) oder `auto` (2 × Median NMAD der unabhängigen Pläne mit Kontrollfläche, aufgerundet auf `band_runden`). Mit `band: zelle` gilt die alte Variante U = 2σ pro Zelle.

## Ausgaben (Ordner `ausgabe/<gebiet>`)

| Datei | Inhalt | Verwendung |
|---|---|---|
| `_behoerdenmodell.xml` | LandXML mit drei Flächen unten, mitte, oben (1-m-Raster) | Anhang 22, rmGeomatik |
| `_herkunft.csv` | Fläche, Anteil, σ, 2σ und Anteil 2σ > U pro Herkunft | Tabelle 11 |
| `_plaene.csv` | NMAD, Gewicht, Rolle pro Plan | Anhang 21 |
| `_kreuzvergleich.csv` | NMAD zwischen allen Planpaaren, mögliche Kopien | Kontrolle Unabhängigkeit |
| `_kontrolle_baugesuche.csv` | Knickpunkte im Band ja/nein | Kap. 6.6 |
| `_karte.png` | Herkunft und Prüfung 2σ > U | Abbildung Kap. 6.6 |
| `_protokoll.txt` | Parameter, Datum, Kennzahlen | Wiederholbarkeit |
| `_mitte.asc` usw. | Raster 0,5 m, `_pruefen.asc` = 1 wo 2σ > U | GIS |
| `_behoerdenmodell.ifc` | IFC 4.3 mit denselben drei Flächen, erzeugt mit `ifc_export.py` (siehe unten) | Anhang 22, BIM-Software |

## IFC 4.3 (ifc_export.py)

`ifc_export.py` wandelt die LandXML-Datei von behoerdenmodell.py in IFC 4.3 (Schema IFC4X3_ADD2) um. Punkte und Dreiecke bleiben unverändert. Aufbau, Farben und Property Set `BTh30_Behoerdenmodell` sind gleich wie bei auto_behoerdenmodell.py: drei IfcGeographicElement TERRAIN (unten, mitte, oben) mit IfcTriangulatedIrregularNetwork, IfcMapConversion auf EPSG:2056, Höhen LN02.

```
pip install ifcopenshell
python ifc_export.py ausgabe/allewinde/Allewinde_behoerdenmodell.xml --band 0.6
python ifc_export.py ausgabe/hinderrain/Hinderrain_behoerdenmodell.xml --band 0.6
```

Anhang 22 ist der Ordner `A22_Behoerdenmodell` mit LandXML und IFC pro Testgebiet. Die IFC-Dateien (`A22_Behoerdenmodell_Allewinde.ifc`, `A22_Behoerdenmodell_Hinderrain.ifc`) sind so aus den LandXML-Dateien im selben Ordner entstanden.

## Regel pro Rasterzelle

1. Strassenfläche der AV: DTM 2024.
2. Ausserhalb Gebäude + 3 m und |DTM 2024 − historisch| ≤ 0,5 m: DTM 2024.
3. Sonst gewichtetes Mittel der unabhängigen historischen Pläne, Gewicht 1/NMAD².
4. Pläne mit NMAD > 0,5 m nur dort, wo kein anderer Plan vorliegt.

Band: mitte ± U, überall gleich, auch auf Strassen (Thesis U = 0,60 m).

Genauigkeit einer Zelle: σ = max(σ_int, σ_ext). σ_int = 1/√(Σ 1/NMAD²). σ_ext ist die gewichtete Streuung der Pläne um ihr Mittel. σ prüft das Band: Zellen mit 2σ > U sind im Einzelfall zu prüfen. Fehlt eine historische Grundlage und ist das heutige Terrain verändert, gilt der natürliche Geländeverlauf der Umgebung (§ 112a Abs. 2 lit. a PBG-LU), Einzelfall.

## Dateien in diesem Ordner

| Datei | Inhalt |
|---|---|
| `behoerdenmodell.py` | Herleitung des Bandes, Version 1.1 (Thesis Anhang 21) |
| `ifc_export.py` | LandXML des Behördenmodells nach IFC 4.3, Version 1.0 |
| `allewinde.yaml`, `hinderrain.yaml` | Konfiguration der zwei Testgebiete |

Die Eingabedaten (Geländemodelle, AV, Plantabellen, Baugesuchspunkte) und die Ausgaben sind nicht im Repository enthalten. Sie liegen bei der Abgabe der Thesis im Anhang 21 und 22.

