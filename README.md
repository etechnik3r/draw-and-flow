# Draw & Flow – Physik-Demo

Browser-Demo: Striche zeichnen, Wasser/Sand regnen oder schütten lassen, Bälle setzen, Wind mit Böen. Das Verhalten ergibt sich aus einer positionsbasierten Partikelsimulation (keine Formerkennung). Maßstab: 1 m = 250 px.

Starten: `index.html` im Browser öffnen. Keine Abhängigkeiten. Mehrere Rechen-Threads gibt es nur über http(s) (z. B. GitHub Pages); direkt als Datei geöffnet rechnet ein Thread.

## Bedienung

Schlanke Icon-Leiste oben: Zeichnen, Radieren, Ball, Schütten · Material (Wasser/Sand) · Regen · Aufgaben · Ansicht · Rückgängig · nächste Demo (1/5 … 5/5) · Pause · Zahnrad.

- **Stift und Radierer** in drei Größen: lange drücken (Maus: Rechtsklick oder erneut klicken). Der Radierer schneidet Striche nur dort auf, wo gewischt wird. Rückgängig stellt sie wieder her.
- **Zoom und Verschieben:** zwei Finger (Pinch). Am PC: Mausrad zoomt am Zeiger, rechte/mittlere Maustaste oder Leertaste + Ziehen verschiebt, Tasten `+` `−` `0`. Die Welt ist doppelt so breit und hoch wie der Bildschirm; das Rahmen-Symbol wechselt zwischen Startansicht und ganzer Welt.

Zahnrad-Menü (Einstellungen werden im Browser gespeichert):

- **Max. Partikel** 5 000 – 500 000 (Standard 75 000); das ist die Obergrenze, die Anzeige unten rechts nennt die aktuelle Menge. *Welt mit Maximum füllen* legt ein Becken mit so vielen Partikeln an. *Auto-Leistung* hält den Nachschub an, solange das Gerät ruckelt (unter etwa 20 Bilder/s)
- **Ansicht** technisch (Standard) / realistisch: Wasser als Fläche mit Lichtbrechung, Tiefenfärbung, Glanz und Gischt, Sand aus einzeln beleuchteten Körnern (nass dunkler). Rein optisch, die Physik ist gleich
- **Körnung** normal / fein (Standard) / sehr fein: 1-, 2- bzw. 4-mal so viele Partikel pro Fläche. Aufgaben laufen immer mit „normal“
- **Dämpfung** (Viskosität), **Präzision** (Teilschritte pro Bild), **Regenstärke**
- **Wind** und Böen, **Ball** (leicht/schwer, S/M/L), Statistik/Debug, Partikel leeren, Alles löschen

## Aufgaben (Fahnen-Symbol)

Bernsteinfarbene Striche gehören zur Aufgabe und lassen sich nicht radieren. Unten zeigt eine Leiste Fortschritt, Zeit und verbrauchte Tinte; gelöste Aufgaben werden abgehakt.

1. **Becher füllen** – eine Rinne leitet den Strahl in den Becher
2. **Ball ins Ziel** – Bahn über die Mauer in den Korb (liegt der Ball still, kommt ein neuer)
3. **Boot heben** – Wasser in den Schacht leiten, bis der Ball über die Linie schwimmt (Auftrieb)
4. **Sandburg im Wind** – in 6 s kommt Sturm, ein Windschutz muss 70 % der Burg 15 s halten
5. **Gerecht teilen** – ein Strahl, zwei Becher

## Demo-Szenen

1. **Kaskade** – Becher laufen über die niedrigere Kante in den nächsten über
2. **Trichter: Wasser gegen Sand** – gleiche Engstelle, Wasser läuft druckabhängig, Sand rieselt gleichmäßig und bildet einen Kegel
3. **Kommunizierende Röhren** – verschieden breite und schiefe Kammern, überall gleicher Pegel
4. **Dammbruch** – Tor öffnet sich, die Flutwelle läuft durchs Tal und kommt zur Ruhe
5. **Schleuse** – Tore öffnen und schließen im Wechsel, das Boot wird gehoben und gesenkt

## Physik in Kürze

- Positionsbasierte Dynamik mit 8 Teilschritten pro Bild (feine Körnung f: 8/f, Druckkonstanten relativ zur Tropfengröße × 1/f², damit der Pegel gleich bleibt).
- Wasser–Wasser: *Double Density Relaxation* (Clavet et al. 2005), Druck aus lokaler Dichte, nur abstoßend. Harte Kugelkontakte allein verklemmen im Ruhezustand wie ein Glas (Pegel gleichen sich nicht aus, Bälle bleiben unter Wasser).
- Viskosität (XSPH) als einstellbare Dämpfung: Schwappen klingt ab, das Becken wird still.
- Sand: harte Kontakte mit Coulomb-Reibung, Schock-Propagation und Vorstabilisierung (stabile Haufen). Kontakte sind plastisch: Eine aufgelöste Überlappung beschleunigt ein Korn höchstens mit 4 g, sonst spritzen dichte Haufen.
- Ruheerkennung für Sand (Haftreibung): Ein Korn, das eine halbe Sekunde lang nicht vom Fleck kommt und von flachem Boden oder einem ruhenden Korn getragen wird, rastet ein. Bewegte Nachbarn, Bälle, Wind, Strömung und geänderte Striche wecken es.
- Schüttwinkel: Liegt ein Korn seitlich steiler als 45° frei, haftet es nicht und rollt ab. Runde Körner ohne Drehung türmen sich sonst auf über 70°. Gerieselte Kegel haben so etwa 45–50° Neigung.
- Sand im Wasser: Der Tropfen weicht dem Korn aus (Verdrängung, der Pegel steigt). Auftrieb nach Archimedes mit Korndichte 2,65 (Quarz) und Widerstand relativ zum umgebenden Wasser: Ein Einzelkorn sinkt mit ≈ 0,4 m/s und setzt sich als Sediment am Boden ab. Körner wirken fürs Wasser als Randpartikel (zählen in der Dichte, drücken mit dem Wasserdruck; Akinci et al. 2012). Eingeschlossenes Porenwasser wird schrittweise herausgedrückt und durch Darcy-Reibung gebremst; sonst schießt es mit Tausenden px/s heraus.
- Bälle im Wasser: Auftrieb nach Archimedes aus dem eingetauchten Anteil plus Strömungswiderstand; Rollen mit Haftreibung.

## Rechenleistung

- `src/sim.c`: heiße Schleifen in C, als WebAssembly mit SIMD (4 Paare pro Befehl) in `index.html` eingebettet. Nach Änderungen `src/build.sh` ausführen (braucht clang, wasm-ld, python3).
- Partikel werden alle zwei Teilschritte nach Gitterzellen sortiert; Nachbarn liegen damit im Speicher hintereinander.
- Bis zu 8 Threads über geteilten Speicher. Die Paarschleifen laufen in waagerechten Bändern, erst die geraden, dann die ungeraden, ohne Sperren.
- `sw.js` setzt die dafür nötigen Kopfzeilen (COOP/COEP); beim ersten Besuch lädt die Seite deshalb einmal neu.
- Partikel zeichnet WebGL2 (Ersatz: Canvas-Pfade).
- Realistische Ansicht (`makeReal`): Partikel als weiche Flecken zu einem Dichtefeld summieren, daraus Licht von oben (grob aufgelöst), Putzwand mit Schatten und Sandkörnern und zuletzt das Wasser mit Normalen aus dem Dichtegefälle. Das Dichtefeld nutzt Gleitkomma-Texturen, sonst 10 oder 8 Bit; ganz ohne WebGL2 gibt es eine vereinfachte Fassung auf dem Prozessor.

Messung (Xeon 2,1 GHz, 4 vCPU, Körnung normal, ms pro Simulationsschritt):

| | vorher, 5 000 | jetzt, 5 000, 1 Thread | jetzt, 75 000, 1 Thread | jetzt, 75 000, 4 Threads |
|---|---|---|---|---|
| Wasser | 13 | 4 | 81 | 29 |
| Sand | 38 | 10 | 131 | 47 |

Für 60 Bilder/s müssen es unter etwa 13 ms sein. „Fein“ kostet bei gleicher Partikelzahl rund das 1,5-Fache.
