# Vertikale Phasenspirale in Gaia DR4: vorab registrierter Test

Dieses Repository enthält eine Vorab-Registrierung und die eingefrorene Auswertung dazu. Frage, Statistik, Null und
Entscheidungsschwellen standen fest, bevor Gaia DR4 (02.12.2026) erschien. Getestet wird an Sternen, die in DR3 keine
Radialgeschwindigkeit hatten.

**Einordnung.** Replikations- und Methodentest, keine neue Astrophysik. Alle Zahlen aus DR3 in `outputs/` stammen von
denselben Sternen wie die Literatur und sind Entwicklung (Hälfte A) bzw. Generalprobe (Hälfte B), keine Bestätigung.

## Die zwei Fragen

- **F1:** Steigt der kinematische Wickelzeit-Schätzer t_wind der einarmigen Spirale (m=1) mit dem Führungsradius
  R_g* = 7–10 kpc auch in den DR4-Neusternen? Kleinster interessierender Effekt 50 Myr/kpc.
- **F2:** Wickelt die zweiarmige Mode (m=2) im Fenster L_z = 1350–1550 kpc km/s, hängt ihre Phase also von Ω_z ab,
  oder ist sie stationär?

Regeln, Varianten, Entscheidung und bekannte Schwächen: [`docs/dr4_preregistration.md`](docs/dr4_preregistration.md).

## Inhalt

| Pfad | Inhalt |
|---|---|
| `docs/dr4_preregistration.md` | Registrierung v1.0 |
| `scripts/45`–`55`, `_common.py`, `spiral.py` | Auswertungskette: Stichprobe, Wirkungen, Statistik, Auswahlkarte, Mocks, Varianten, Entscheidung |
| `scripts/51`, `52` | DR3-Liste der bekannten RV-Sterne, DR4-Download mit Neustern-Kennzeichnung |
| `scripts/56_freeze_export.py` | erzeugt den öffentlichen Schnappschuss |
| `config/` | Release, Spaltenzuordnung, Schnitte, Frame, Schwellen; SHA-256 der DR3-Liste; Paketversionen |
| `outputs/` | in Abschnitt 9 eingetragene DR3-Werte (Hälfte A, Generalprobe Hälfte B) |

Aufruf und Reihenfolge stehen in den Kopfkommentaren der Skripte. Die Rohdaten (mehrere GB) sind nicht enthalten.

## Zeitstempel

- Eingefrorener Stand: Tag `prereg-dr4-v1.0` auf Commit `56162d6c713fd31ec07c0d6b61bca67e627c1d9f`, gepusht am
  29.11.2026 um 17:49 UTC.
- Unabhängig von GitHub archiviert bei Software Heritage:
  `swh:1:snp:0f25872fef45575fe292b358b159b1a77182dd08` (29.11.2026, 17:50 UTC).
- `EXPORT_MANIFEST.txt` nennt den SHA-256 jeder Datei des eingefrorenen Stands.

Der eingefrorene Stand enthielt außerdem Entwicklungsdateien (frühere Analysen, Notizen, Arbeitsrichtlinien,
Projektübersicht). Ein späterer Commit hat sie aus dem aktuellen Stand entfernt. Am Inhalt der Registrierung und der
Auswertungskette ändert das nichts, sie sind bytegleich mit dem Tag. Verweise der Registrierung auf entfernte Dateien
lassen sich im Tag nachlesen. Spätere Bugfixes nach Abschnitt 8 der Registrierung kommen als eigene, begründete Commits.
