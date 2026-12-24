# Elbkoje – Strömungssimulator Elbe & Mulde bei Dessau-Roßlau

Web-App (PWA) im Stil der Driftkoje. Alle Dateien liegen im Hauptordner, keine Unterordner.
Gewässer: Elbe (Roßlau–Dessau), Mulde mit Muldewehr und Mündung (Elbe-km 259,5), Wallwitzhafen, Leopoldshafen, Ölhafen und Industriehafen Roßlau.

**KEINE Navigationskarte.** Tiefen, Kolke und Sandbänke sind Modellwerte ohne Peilung.

## Auf GitHub Pages veröffentlichen
1. Neues Repository `Elbkoje` anlegen, alle Dateien hochladen (Add file → Upload files).
2. Settings → Pages → Branch `main`, Ordner `/ (root)` → Save.
3. Nach ca. 1 Minute: `https://feuerfuchs89.github.io/Elbkoje/`. Auf dem Handy „App installieren“.

Lokal testen: `python3 -m http.server 8080` im Ordner, dann http://localhost:8080 (der Rechenkern läuft als Web Worker und braucht einen Webserver, `file://` geht nicht).

## Daten
- **Gewässer, Buhnen, Wehre, Hafennamen:** OpenStreetMap über Overpass, einmal geladen und im Browser gespeichert („Modell“ → „OSM-Daten neu laden“ holt frische Daten).
- **Ersatz:** Ist Overpass nicht erreichbar, lädt die Elbkoje `../See-Editor/dessau-revier.json` aus der Seekoje (Revier `dessau` dort per Action bauen).
- **Pegel live (PEGELONLINE, WSV):** Wasserstand Roßlau und Dessau, Abfluss Vockerode (Elbe oberhalb der Mulde) und Aken. Mulde-Abfluss ≈ Aken − Vockerode. Gibt es eine WSV-Vorhersage (WV), erscheint sie im Reiter „Pegel“ und in der Prognose.
- Hauptwerte Pegel Dessau (2010/2020): MNW 83 cm, MW 187 cm, MHW 467 cm, HHW 746 cm (2013).

## Metergenaue Ufer und echte Sohle: DGM-W Elbe 2022
Liegt in der Seekoje `dessau-dgmw.json` + `dessau-dgmw.bin` (Action „DGM-W Dessau“ im See-Editor), lädt die Elbkoje das amtliche
Geländemodell des Wasserlaufs (BfG/WSV, Laserscanning + Echolot 2021/2022, 1 m, CC BY 4.0, DHHN2016):
- Wasserspiegel entlang der Elbe linear zwischen den Pegeln Roßlau und Dessau (Pegelnullpunkte 53,846 / 52,961 m NHN), Mulde mit Gefälle ab der Mündung.
- Tiefe = Wasserspiegel − gemessene Sohle. Damit stimmen Uferlinie, Buhnen (überströmt ja/nein), Kolke, Sandbänke und Vorlandüberflutung bei jedem Pegel.
- Ebene „Uferlinie metergenau (DGM-W)“ zeichnet ab Zoom 14 die Wasserlinie aus dem 2-m-Raster (ab Zoom 17 bildschirmgenau).
- Wo das DGM-W keine Daten hat (Mulde oberhalb der Aue, Häfen außerhalb), rechnet die Elbkoje weiter mit dem Modell.

## Physik (engine.js)
1. **Tiefe (Modell):** Querprofil aus dem Uferabstand, Talwegtiefe = Wert bei MW + (Pegel − MW). In Kurven Quergefälle nach Rozovskii: Prallhang tief (Kolk), Gleithang flach (Bank). Mulde-Tiefe wächst mit dem Abfluss, Elbe-Hochwasser staut in die Mündung zurück.
2. **Hauptströmung:** reibungsdominiertes Potenzialmodell ∇·(h^5/3/n ∇φ) = Q (Manning-Leitfähigkeit), gelöst mit vorkonditioniertem CG auf Grob- und Feingitter. Massenerhaltung exakt, unterhalb der Mündung fließt Elbe + Mulde.
3. **Buhnen:** sperren, bis der Pegel die Krone (Standard MW + 0,2 m) überströmt. **Wehr:** Überfall mit kleiner Wassertiefe → schnelles Wasser → Kolk im Unterwasser.
4. **Wirbel/Kehrwasser:** Totwasserzonen (Häfen, Buhnenfelder, Ablösungen) bekommen eine Stromfunktion ∇²ψ = −ω, angetrieben von der Scherung am Stromstrich. Drehsinn aus der Strömungsrichtung, Stärke ≈ 35 % der Geschwindigkeit nebenan.
5. **Sohle:** Sohlschub τ = ρ g n² u² / h^1/3, Shields-Zahl, Geschiebe nach Meyer-Peter/Müller, Spiralströmung nach Engelund (Sand wandert zur Kurveninnenseite), Exner-Gleichung mit Upwind-Flüssen. In Kehrwassern zusätzlich Schwebstoff-Verlandung.
6. **Prognose:** Hochrechnung der lokalen Tendenz über 7 Tage bis 1 Jahr mit Sättigung und Kalibrierfaktor (Standard 0,03), dazu „Änderung gegenüber Mittelwasser“. Keine Langzeit-Morphodynamik – Ergebnis = Lage und Größenordnung.

Grenzen: Über etwa MHW strömt Wasser über die Vorländer; ohne Geländemodell rechnet die Elbkoje nur im Flussschlauch (Geschwindigkeiten und Kolke dann überschätzt). Keine Brückenpfeiler, keine Schiffswellen.

## Bedienung
- Oben: Gewässer wählen (springt zum Hafen/Abschnitt), Pegelkarte (antippen → Reiter Pegel), „Ebenen“ für Partikel, Farbflächen (Geschwindigkeit, Tiefe, Sohlbelastung, Tendenz, Prognose) und Marker.
- Rechts: Zoom, Ausschnitt, 📍 GPS-Standort live, 📏 Strecke messen. Wasser antippen zeigt Tiefe, Strömung, Froude-Zahl, Sohlbelastung und Tendenz an dieser Stelle.
- Reiter „Modell“: Tiefen (auch je Hafen), Buhnenkrone, Rauheit, Korngröße, Kurven- und Walzenstärke, Rasterweite.

## Dateien
`index.html` (Oberfläche), `engine.js` (Rechenkern, Web Worker), `sw.js`, `manifest.webmanifest`, Icons.

## Quellen & Lizenzen
© OpenStreetMap-Mitwirkende (ODbL 1.0) · Pegel: Wasserstraßen- und Schifffahrtsverwaltung des Bundes (WSV), PEGELONLINE · Leaflet (BSD-2).
