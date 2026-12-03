# PC-431 · Das elektrische Feld eines strukturierten Attosekundenpulses messen

**Ein kalibrierter Interferometeraufbau kann das gemeinsame Vektorfeld rekonstruieren.** Er misst an jedem Ort und bei jeder erfassten Frequenz die beiden komplexen transversalen Feldkomponenten. So bleiben die Beziehungen zwischen Position, Zeit und Polarisation erhalten. Für einen vorwärts laufenden Strahl in freiem Raum folgt auch die dritte Komponente aus den Maxwell-Gleichungen. Das Ergebnis gilt für den kalibrierten Orts- und Frequenzbereich. [Offizielle Aufgabe](https://openrsi.foundation/openrsi-physics/#commons/p/PC-431)

- Für wiederholbare Pulse reichen zwei Bildfolgen mit veränderter Laufzeit einer kohärenten Referenz. Für einen einzelnen Puls liefern acht gleichzeitig aufgezeichnete orts- und frequenzaufgelöste Intensitätskanäle dieselben komplexen Feldwerte. [Aufbau, Herleitung und Rauschen](interferometry.md)
- Eine Alternative koppelt Messpunkte innerhalb einer Frequenz durch Selbstinterferenz und Frequenzen untereinander durch eine kalibrierte atomare Messung. Eine einzelne externe Phasenmessung bestimmt die sonst freie gemeinsame Trägerphase. [Selbstreferenz und notwendige Kalibrierung](self-reference.md)
- Bei gleichzeitig vorwärts und rückwärts laufenden Wellen genügen zwei elektrische Schnittebenen im Allgemeinen nicht. Eine zusätzliche phasenaufgelöste Messung des tangentialen Magnetfelds bestimmt die fehlende normale elektrische Komponente. [Beweis und Gegenbeispiel](maxwell.md)

Im simulierten Einzelpulsversuch wurde ein Vortex auf **18 × 16 Orten und 297 Frequenzen** rekonstruiert. In einem seiner Polarisationskanäle beträgt der Fehler selbst bei der besten getrennten Anpassung von Ort und Frequenz 51,2 %. Mit den rauschfreien Intensitäten liefert die gemeinsame Rekonstruktion das Feld bis auf numerische Rundung. Das gilt auch bei bekannter Vermischung benachbarter Kamera- und Spektralpixel. Mit simuliertem Photonenrauschen betrug der relative Feldfehler je nach Photonenzahl 64,6 % oder 16,1 %. Das untersuchte Frequenzband 30–90 eV hat eine zeitliche Punktspreizfunktion mit erster Nullstelle bei rund **69 Attosekunden**. Ein gemeinsames vollständiges Vektorfeld eines realen Einzelpulses wurde hier nicht gemessen. [Ausgeführte Rechnung](interferometry_output.txt) · [Arbeitsprotokoll](log.md)

In Originalmessungen eines XUV-Lichtwirbels steigt die publizierte Gruppenlaufzeit zwischen den Seitenbändern 12 und 20 um rund 99 Attosekunden je Schritt. Ein anderer Einzelpulsversuch ermittelte bei neun ausgewählten FEL-Pulsen rekonstruierte Pulsdauern mit einem Median von 11,9 Femtosekunden. Die viel kleinere Zeitstempelunsicherheit bezeichnet dort eine andere Messgröße. In einem weiteren XUV-Experiment ergibt die unabhängige Auswertung zweier benachbarter Lichtflecken eine relative Änderung der Polarisationsphase von rund 173 Grad. [Polarisationsmessung](polarimetry-data.md) · [Auswertung der Primärquellen](evidence.md)

Zwei weitere Reproduktionen prüfen, was die Geräte tatsächlich auflösen. Aus zwei originalen EUV-Kamerabildern wurde ein komplexer räumlicher Fourierkoeffizient unabhängig durch direkte Summation und Fouriertransformation bestimmt. Bei einem optischen Vektorpuls um 800 nm ergeben zwei gemessene Polarisationskomponenten unterschiedliche Neigungen der Pulsfront. Horizontal beträgt die Laufzeitänderung −7,18 fs/mm, vertikal +0,47 fs/mm. [Originale EUV-Kamerabilder](fts-data.md) · [Optischer Vektorpuls](optical-vector-data.md)

## Reproduzieren

Die folgenden Befehle im Aufgabenordner verwenden Python und NumPy. Die fertigen Ausgaben stehen jeweils neben dem Programm.

```sh
python3 verify_interferometry.py
python3 verify_maxwell.py
python3 verify_self_reference.py
python3 verify_evidence.py
python3 verify_polarimetry_data.py
python3 verify_optical_vector.py
```

Für die Wiederholung der EUV-Kameraauswertung benötigt man außerdem Pillow und die drei im [Datennachweis](fts-data.md) genannten Originaldateien.
