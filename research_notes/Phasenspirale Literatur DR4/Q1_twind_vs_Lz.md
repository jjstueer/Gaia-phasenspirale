# Q1: Ist t_wind der Phasenspirale konstant über L_z / R_g? (Stand 2026-11-16)

Quellen: arXiv-Abstracts, Widmark+2025 Volltext (HTML, ~100k von 119k Zeichen gelesen). Übrige Volltexte nicht gelesen.

## 1. Tabelle

| Paper | arXiv | Jahr | t_wind vs L_z/R | Signifikanz | Systematiken |
|---|---|---|---|---|---|
| Antoja+ (Gaia DR3) | 2212.11987 | 2022/23 | 0.3-0.9 Gyr (Mittel 0.5); inkonsistent über L_z und Windungen; steigt systematisch mit \|L_z\| und \|Z\| | keine formale Signifikanz im Abstract | Potentialmodell, Selbstgravitation vernachlässigt; Ergebnis robust gegen Potential/Distanz/Temperatur |
| Frankel+ "unwinding the Snail" | 2212.11991 | 2022/23 | t = 0.2-0.6 Gyr, kein eindeutiges t; Widmark+2025 zitiert: "close-to-constant" in L_z-Bins | Residuen mit systematischen Trends | einfaches Modell (eine Störung) |
| Tremaine, Frankel, Bovy | 2212.11990 | 2022/23 | Nur Sekundärquelle: kein einzelnes dynamisches Alter, evtl. viele kleine Störungen. Primärtext nicht gelesen | nicht gefunden | nicht gefunden |
| Darragh-Ford+ (ESCARGOT) | 2302.09086 | 2023 | ca. 350 Myr (R_g 7.5 kpc) bis ca. 600 Myr (R_g 10 kpc), Merkmal bei 9.3 kpc (laut Widmark+2025) | nicht gefunden | Morphologie hängt vom Ort bei Störung ab |
| Alinder+ | 2303.18040 | 2023 | Kein t_wind; Amplitudenpeak L_z ca. 2200-2400, Rotationswinkel ca. 3 Grad pro Grad Azimut | nicht gefunden | nicht gefunden |
| Widmark+ | 2507.19579 | 2025 | t_w ca. 150 Myr (R≈7 kpc) bis ca. 600 Myr (R≈9 kpc); Windung ω fast flach, Anstieg stammt aus exp. Skalenlänge-Faktor (Gl. 28) | keine formalen Fehler; hohe Streuung, viele Randproben "dubios" | Selbstgravitation, vertikales Potential (Γ, einige 10 %), Skalenlänge 2.2-4.2 kpc, Z⊙ fix, Selektion drückt Amplituden |
| Chiba, Frankel, Hamilton | 2503.20869 | 2025 | Kein t_wind; zweiarmige Spirale, stationär rotierend (nicht windend) via Resonanzen | nicht gefunden | Gilt für innere Scheibe, R_g ca. 6.2 kpc |
| Asano & Antoja | 2510.11801 | 2025/26 | N-Body: Verzögerung ca. 0.3 Gyr lokal; Alter nach Korrektur ca. 0.6-1.2 Gyr | Simulation, keine Fehler im Abstract | Selbstgravitation unterschätzt Anregungszeit |
| Tavangar+ II | 2609.09543 | 2026 | t_wind ist verzerrter Schätzer; Verzögerung bis ca. 800 Myr innen, vernachlässigbar außen; Störung ca. 1 Gyr (Makrospirale) | nicht gefunden | Selbstgravitation; nur Gaia DR3, Radialgeschwindigkeits-Limit |
| Tavangar+ I | arXiv-ID nicht gefunden (ApJ 1005, 2026) | 2026 | t_wind nur Untergrenzen; zuverlässigste Werte in der Außenscheibe | nicht gefunden | Selbstgravitation |
| Frankel+ Workshop-Review | 2603.09015 | 2026 | keine t_wind-Aussage im Abstract | nicht gefunden | nicht gefunden |

Nicht gefunden (kein t_wind(L_z)-Ergebnis verifiziert): Widmark 2021-22 (Oberflächendichte-Papers), Hunt 2021/2022, Li & Widrow, Gandhi+ 2022, Guo+ 2022/2024, Bland-Hawthorn & Tepper-Garcia, Darling & Widrow 2019, Widrow 2023 (nur über 2510.11801 zitiert).

## 2. Verdikt Q1: TEILWEISE BEANTWORTET

Die Literatur zeigt kein konstantes t_wind. Antoja+ (2212.11987) findet inkonsistente, mit |L_z| steigende Zeiten. Darragh-Ford+ (2302.09086) findet 350 bis 600 Myr, Widmark+ (2507.19579) 150 bis 600 Myr, also einen Radialtrend. Frankel+ (2212.11991) findet dagegen nahezu konstante Werte (0.2-0.6 Gyr). Die Studien widersprechen sich, und Widmark+ nennt keinen überzeugenden Grund. Dazu ist t_wind nach Asano & Antoja (2510.11801) und Tavangar+ (2609.09543) wegen Selbstgravitation ein verzerrter, radiusabhängiger Schätzer (innen bis ca. 0.7-0.8 Gyr Verzögerung). Ein beobachteter Trend ist daher nicht automatisch mehrere Ereignisse, und Konstanz wäre nicht automatisch ein Ereignis. Tavangar+ II kommen auf ein einziges Ereignis (ca. 1 Gyr) mit radiusabhängiger Verzögerung. Das ist mit Q1 vereinbar, aber nicht unabhängig bestätigt. Keine der gefundenen Arbeiten testet vorab registriert und mit neuen Sternen.

## 3. Was ein unabhängiger DR4-Test noch bringt

- Echte Konfirmation: Hypothese und Analyseplan vor dem Datenzugriff festlegen, Test an Sternen, die in DR3 fehlten. Alle bisherigen Messungen nutzen dieselben DR3-Radialgeschwindigkeitssterne.
- Mehr Sterne mit Radialgeschwindigkeit, damit R_g<6 und >11 kpc nicht "dubios" bleiben (Widmark+ 2507.19579).
- Ein gemeinsames Modell, das Selbstgravitation (Lag-Parameter vs R_g) einbezieht, mit formalen Unsicherheiten statt Punktschätzungen, und ein Test, ob eine Störungszeit plus radiusabhängige Verzögerung die Daten besser erklärt als mehrere Störungen.
