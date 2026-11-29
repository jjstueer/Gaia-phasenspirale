# Vertikale Phasenspirale in Gaia DR4: vorab registrierter Test

Vorab-Registrierung und Auswertung eines Tests der vertikalen Phasenspirale der Milchstraße an Sternen, die erst mit
Gaia DR4 (02.12.2026) eine Radialgeschwindigkeit erhalten. Replikations- und Methodentest; die DR3-Werte in `outputs/`
sind Entwicklung und Generalprobe, keine Bestätigung.

## Fragen

- **F1:** Steigt der kinematische Wickelzeit-Schätzer t_wind der einarmigen Spirale (m=1) mit dem Führungsradius
  R_g* = 7–10 kpc? Kleinster interessierender Effekt 50 Myr/kpc.
- **F2:** Wickelt die zweiarmige Mode (m=2) im Fenster L_z = 1350–1550 kpc km/s (Phase abhängig von Ω_z), oder ist
  sie stationär?

Hypothesen, Statistik, Null, Schwellen und Entscheidung: [`docs/dr4_preregistration.md`](docs/dr4_preregistration.md).

## Inhalt

| Pfad | Inhalt |
|---|---|
| `docs/dr4_preregistration.md` | Registrierung v1.0 |
| `scripts/45`–`55`, `_common.py`, `spiral.py` | Auswertung: Stichprobe, Wirkungen, Statistik, Auswahlkarte, Mocks, Varianten, Entscheidung |
| `config/` | Release, Spalten, Schnitte, Frame, Schwellen, Paketversionen |
| `outputs/` | DR3-Werte aus Abschnitt 9 der Registrierung |

## Zeitstempel

Tag `prereg-dr4-v1.0`, archiviert bei Software Heritage am 29.11.2026:
`swh:1:rel:6f15056015d7eb31cf383bfda3c9af85b87d9457`.
