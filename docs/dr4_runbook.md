# Ablauf am DR4-Release (ab Mi 2.12.2026, 12:00 CET)

Stand 29.11.2026 (Registrierung v0.9.11). Die Regeln stehen in `docs/dr4_preregistration.md`. Diese Datei sagt nur, was in welcher
Reihenfolge läuft. Abweichungen gelten nur fürs Spalten-Mapping und für dokumentierte Fehlerbehebungen (Abschnitt 8).

## 0. Vorher (bis 1.12.)

- Die DR3-RV-Liste liegt in `data/spiral/dr3_rv_list/dr3_rv_source_ids.npy`. Ihr SHA-256 muss
  `config/dr3_rv_list.sha256` entsprechen (siehe Abschnitt 9).
- Das ESA-Archiv ist ab 25.11. 12:00 offline. Bis dahin muss alles erledigt sein, was es braucht. Seit v0.9.5 (20.11.) muss
  51 mit der Liste ohne Parallaxenschnitt neu laufen und danach der `52 --test` mit der neuen Liste (Stempel). Der
  `52 --test` vom 20.11. mit der alten Liste liegt in `data/spiral/ingest_test_pre_stamp_2026-11-20`. Erledigt am
  24.11. mit Vorfilter 0.54 und Config-Stempel: 44.160 Zeilen in den Pixeln 0/200/400, alle bitgleich mit der lokalen
  Tabelle (der Lauf vom 21.11. mit 0.55 hatte 43.747; die Differenz sind genau die 413 Sterne mit 0.54 < parallax ≤ 0.55).
  Der Lauf vom 21.11. liegt in `data/spiral/ingest_test/dr3_pre_config_stamp_prefilter055_2026-11-21`.

## 1. Config auf DR4 umstellen (nur Mapping)

Datei `config/release.json`:
- `"release": "DR4"` setzen.
- `sources.DR4.archive_table` und `archive_columns` gegen das freigegebene DR4-Datenmodell prüfen (eingetragen nach
  dem Entwurf vom 20.05.2026: gleiche Namen wie DR3, `archive_columns` leer).
- `sources.DR4.crossmatch` prüfen (Tabelle `gaiadr4.dr3_neighbourhood`, Spalten `source_id` und `dr3_source_id`
  nach dem Entwurf; Abschnitt 9 ist ausgefüllt, bei Abweichung nur das Mapping ändern und vermerken).
- `sources.DR4.astrometry_where` (`astrometric_params IN (31, 95)`, Registrierung v0.9.11) prüfen: Spaltenname und
  Codes 31 = 5p, 95 = 6p.
- `sources.DR4.previous.old_where` muss gleich `WHERE` in `51_dr3_rv_list.py` bleiben.
- 48 zählt mit `sources.DR4.archive_table` auf `sources.DR4.selection_tap` (ARI-Spiegel). Falls ARI DR4 noch nicht
  spiegelt, dort das ESA-Archiv eintragen und die Laufzeit neu messen. Der Dienst steht seit 29.11. in
  `tap.stamp` des Zählordners: Ein Wechsel mitten im Lauf wird abgewiesen (Ordner wegschieben, neu zählen).
- 48 und 52 brechen ab, wenn das erste Pixel jedes Threads scheitert (falsche Spalte oder Tabelle, Dienst ohne
  DR4), statt alle Pixel durchzuwiederholen (48 sonst etwa 43 h). Sterne mit G < 0 lässt 48 mit Hinweis weg (gb = −1
  ist die Siegelzeile; 49 nutzt nur G-Klassen 0–34). Scheitert in 52 nur das abschließende Gesamt-COUNT (Zeitlimit),
  bleibt der Download gültig: Jeder ID-Bereich wurde schon gegen sein COUNT geprüft; 52 später erneut starten.

## 2. Download und Neusterne

```
py scripts/52_release_ingest.py --test --pixels 0 200 400
py scripts/52_release_ingest.py                (im Hintergrund, setzt nach Abbruch fort)
```
- Der Test muss ohne Fehler durchlaufen, und `n_xm >= 0` muss nur für Kandidaten gelten.
- Der volle Lauf bricht sofort ab, wenn die DR3-Liste fehlt oder nicht zu `config/dr3_rv_list.sha256` passt. Geprüft
  werden N, Sortierung und SHA-256; das dauert etwa 6 s.
- Rohdaten- und Ausgabeordner tragen je eine Datei `dr3_rv_list.stamp` mit dem SHA-256 der Liste, mit der sie
  gebaut wurden. Passt der Stempel nicht oder liegen Parquet-Dateien ohne Stempel im Ordner, bricht 52 ab. Dann den
  Ordner beiseiteschieben, nicht löschen. Grund: Beim Fortsetzen werden fertige Pixel wiederverwendet, und ihre
  Neustern-Flags hängen von der Liste ab. Ebenso trägt jeder Ordner `config.stamp` (SHA-256 aus SELECT, WHERE,
  HEALPix-Level, Frame, Zylinderschnitten und Crossmatch-Tabelle). Wer nach einem Abbruch die Config ändert, muss
  den Ordner ebenfalls beiseiteschieben. Nicht abgedeckt sind Codeänderungen an `_common.galactocentric`.
- Laufzeit der Zuordnung: Gemessen am 20.11. auf DR3–DR2 dauerten 2000 IDs etwa 20 s (ESA, IN-Liste). Bei
  1 Mio. Kandidaten sind das rund 2,8 h pro Thread, mit drei Threads etwa 1 h. Wie viele Kandidaten es gibt, ist
  unbekannt.
- Ein Join der Zuordnungstabelle mit `gaia_source` scheitert am Zeitlimit des ESA-Archivs. Deshalb fragt 52 nur
  Kandidaten ab, und zwar als IN-Liste.
- Der Endcheck vergleicht die Gesamtzahl mit COUNT(*) des Archivs. Weicht sie ab, ist das ein Abbruch, kein
  Weiterrechnen.

## 3. Stichprobe und Wirkungen

```
py scripts/45_spiral_sample.py               druckt: eigene ID in DR3-Liste / nur über Zuordnung / Neusterne
py scripts/46_actions.py --test --pot V0
py scripts/46_actions.py --pot V0
```

## 4. Auswahlkarte (Abschnitt 4: C = Neusterne / alle)

```
py scripts/48_selection_counts.py --test      8 Pixel; zeigt n_all, n_rv, n_new und die Zeit
py scripts/48_selection_counts.py             12 288 Pixel, drei Abfragen je Pixel (Hintergrund)
py scripts/49_selection_map.py                schreibt numerator = n_new in C_map.npz
```
- Scheitert ein Pixel nach vier Versuchen, läuft 48 weiter und bricht am Ende mit der Liste der fehlenden Pixel ab.
  Ein neuer Aufruf holt nur diese nach.
- Der Ordner `data/spiral/selection_<release>/` trägt `query.stamp` (SHA-256 der drei Abfragetexte: Tabelle,
  Spalten-Mapping, RV-Schnitte, G-Grenze, old_where, Crossmatch). Passt er nicht oder liegen Zähldateien ohne
  Stempel im Ordner, bricht 48 ab: Ordner beiseiteschieben. Grund: Wer nach einem Teillauf z. B. die
  Crossmatch-Spalte korrigiert, würde sonst alte und neue `n_new` mischen. Den DR3-Ordner vom 20.11. hat der
  Stempel am 24.11. nachträglich bekommen, nachdem die Pixel 0, 3000, 7000 und 12287 neu abgefragt identisch waren.
- `n_new` wird serverseitig gezählt (NOT EXISTS gegen die DR3-Liste, eigene ID und Zuordnung).
- Geprüft am 20.11. als DR3 gegen DR2 auf Pixel 3000: Der Server zählt 311 von 443. Lokal aus den geladenen IDs
  nachgerechnet sind es ebenfalls 311. Davon sind 5 Sterne nur über die Zuordnung alt.
- Laufzeit DR3: 2–7 s pro Pixel, der dichte Pixel 10500 braucht 27 s. Mit 4 Threads geschätzt etwa 4 h, nicht
  gemessen.
- 50 bricht ab, wenn die Karte für `--half new` fehlt oder `n_rv` als Zähler hat. Es gibt keinen stillen Rückfall
  auf C = 1.
- Je Release gibt es genau eine Karte (`data/spiral/selection_<release>/C_map.npz`). Unter DR4 hat sie den Zähler
  `n_new`. Läufe von 50 für die Hälften A/B unter DR4 lehnt 50 deshalb mit Karte ab; sie gehen nur mit `--flat` und
  sind explorativ (die Bestätigung ist allein `--half new`). 55 entscheidet für Hälften nie mit `n_new`.
- Vor dem ersten DR4-Lauf: `GAIA_RELEASE_CONFIG` darf nicht gesetzt sein (Stand 29.11.: weder Prozess noch Benutzer
  noch System). Ist sie gesetzt, schreibt `_common` eine NOTE-Zeile nach stderr; dann abbrechen.
- In `data/spiral/mocks_dr3/` liegen Entwicklungsordner von Hälfte A (`A_V0_flat`, `*_scale20`). 55 liest nur
  `<half>_V0`; sie stören nicht und werden nicht gelöscht.

## 5. Registrierter Test (V0)

```
py scripts/50_spiral_mocks.py --test --half new --pot V0
py scripts/50_spiral_mocks.py --full --half new --pot V0        (Hintergrund, lang)
py scripts/50_spiral_mocks.py --plot --half new --pot V0
```
Außerhalb von DR3 verlangen 47 und 50 `--half` ausdrücklich. Ein Aufruf ohne `--half` bricht ab, statt still auf Hälfte A der DR4-Daten zu laufen. Hälfte A enthält dort auch Neusterne.

Ein Ring mit weniger als 2 Neusternen läuft seit 29.11. als ungültiger Platzhalter durch (Zeile `too few stars, invalid (no mocks)`), statt 50 abstürzen zu lassen. Er zählt gegen das F1-Tor (mindestens 8 von 12). 53 führt ihn mit t̂ = nan. Ein F2-Fenster mit weniger als 2 Sternen bricht ab. Registrierung Abschnitt 8, v0.9.12.

55 entscheidet seit 29.11. nur, wenn 50 und 53 aus demselben Release stammen wie `config/release.json` und die Neusterne mit der n_new-Karte aus 49 liefen. Mit `--flat` (C = 1) verweigert 55 die Entscheidung, denn Null-Variante B ist nicht eingetragen und nicht implementiert. Eine Hälfte mit der n_new-Karte wird ebenfalls abgelehnt. Bei einer Ablehnung: 49 für das richtige Release prüfen und 50/53 neu laufen lassen, nicht 55 umgehen.

50 legt Zwischenstufen in `data/spiral/mocks_<release>/<half>_<pot>/` ab. Der Ordner trägt einen Fingerabdruck von Daten, Auswahlkarte und Mock-Einstellungen. Passt er nicht mehr, bricht 50 ab: Dann den Ordner löschen und neu rechnen, nie den Fingerabdruck von Hand anpassen. Der DR4-Lauf beginnt in einem leeren Ordner.

Ausgaben einer DR4-Ausführung tragen die Endung `_dr4` (z. B. `outputs/50_mocks_new_V0_dr4.png`, `outputs/45_spiral_sample_counts_dr4.csv`), damit die DR3-Dateien erhalten bleiben. Das Ergebnis wird sofort committet, egal wie es ausfällt, einschließlich `outputs/50_results_new_V0_dr4.json` (50 schreibt die Kopie von `results.json` seit 25.11. selbst nach `outputs/`). Die Systematik-Varianten folgen danach nach Abschnitt 5.

## 6. Varianten und Entscheidung

```
py scripts/46_actions.py --pot V1                  Wirkungen im Potential V1 (MWPotential2014), für Variante V1
py scripts/53_spiral_variants.py --half new        (eine Ladung zur Zeit)
py scripts/55_decision.py --half new               JA / NEIN / nicht entscheidbar nach Abschnitt 6
```
55 rechnet nichts neu. Es bricht ab, wenn eine Variante fehlt oder V0 aus 53 nicht zu 50 passt.

## Generalprobe am 29.11. (DR3, Hälfte B, genau einmal)

```
py scripts/50_spiral_mocks.py --test --half B --pot V0
py scripts/50_spiral_mocks.py --full --half B --pot V0         (N_min aus config, nicht neu bestimmt)
py scripts/50_spiral_mocks.py --plot --half B --pot V0
py scripts/53_spiral_variants.py --half B
py scripts/55_decision.py --half B
```
Vorher committen; Ergebnis sofort committen, auch bei Fehlern: `outputs/50_results_B_V0.json` (Kopie von `data/spiral/mocks_dr3/B_V0/results.json`, das unter `data/` nicht versioniert ist), `outputs/50_mocks_B_V0.png`, `outputs/53_spiral_variants_B.*`, `outputs/55_decision_B.*`. Bugfixes danach nur als dokumentierte Fehlerbehebung.

Erledigt am 29.11. (einmal, Ergebnis in Abschnitt 9 der Registrierung): F1 JA, F2 nicht entscheidbar (V5a Nord −22), gleiches Muster wie Hälfte A. Der `--full`-Lauf brach nach Ring 2 mit dem Sitzungsende ab und wurde fortgesetzt (Stufen je eigener Seed, Fingerabdruck geprüft; Vermerk in `outputs/logs_generalprobe/50_full_B_V0.log`).

## Trockenlauf

Am 20.11. lief die Kette 45 → 46 → 47 → 50 `--test --half new` auf einem falschen DR4 (10 % von Hälfte A, Neustern-Markierung zufällig, Auswahlkarte von DR3 als `n_new` umetikettiert) über die Umgebungsvariable `GAIA_RELEASE_CONFIG` ohne Fehler durch. Die Sperren in 50 greifen bei fehlender Karte und bei Zähler `n_rv`. 49 lief mit erfundenen `n_new`-Zählungen (halbe `n_rv`) und schreibt `numerator = n_new`. Nicht getestet: 48 mit `n_new` gegen einen echten DR4-Server.

Am 24.11. lief die ganze Kette auf einem neu gebauten falschen DR4 (394 236 Sterne aus 10 % von Hälfte A, davon
275 583 zufällig als Neusterne, Spalte `n_xm` ergänzt) ohne Absturz: 45 → 46 (V0, V1) → 50 `--test/--full/--plot`
→ 53 → 55, alle mit `--half new`. `50 --full` dauerte 2,5 min. Behoben: 53 stürzte ab, wenn das F1-Tor in V0
verfehlt wird (vorher per Stub gezeigt), und die Kopfzeile von 55 nannte Neusterne „Hälfte new“. Die Ergebnisse des
falschen DR4 (F1 und F2 JA) sagen nichts: dieselben Sterne wie die Suchhälfte A. Dateien danach gelöscht.

Am 29.11. (nach den Bugfixes v0.9.12 und der Konsistenzprüfung in 55) lief dieselbe Kette auf derselben
Fake-Tabelle noch einmal, mit einer neu aus `config/release.json` gebauten Config (nur Release-Name und Tabellenpfad
geändert) und der DR3-Karte mit Zähler `n_new`. Ergebnis: ohne Absturz in 4,5 min; 55 lässt die `n_new`-Karte durch;
b, ΔZ_2 und alle Entscheidungen aller Varianten bit-gleich mit dem 24.11. (neu nur die S6-Diagnose). Die Fixes ändern
den gültigen Pfad also nicht. Dateien danach gelöscht.

## Offene Prüfpunkte

1. **Rand der DR3-Liste.** Erledigt mit v0.9.5: Die Liste enthält alle DR3-RV-Sterne ohne Parallaxenschnitt. Nach
   dem Release trotzdem prüfen: Neusterne, deren eigene ID in `gaiadr3.gaia_source` eine RV hat, müssen 0 sein.
   Der Download-Vorfilter ist seit v0.9.8 `parallax > 0.54` (vorher 0,55, schnitt die Zylinderecke).
2. **ARI-Spiegel für DR4.** Ob und wann er DR4 enthält, ist offen. Sonst läuft 48 über das ESA-Archiv, das am
   Release-Tag überlastet sein dürfte.
3. **σ_RV-Grenze der DR3-Tabelle.** Erledigt am 24.11. Die lokale DR3-Tabelle wurde mit `radial_velocity_error < 5`
   gebaut, registriert ist ≤ 5 (45 und der DR4-Vorfilter in 52 nutzen ≤ 5). ARI-Zählung im Vorfilter-Volumen
   (`parallax > 0.54`, `parallax_over_error >= 10`, `ruwe < 1.4`): genau 2 Sterne mit σ_RV = 5,0, beide außerhalb
   r_cyl ≤ 1000 pc (1065 und 1214 pc). Die DR3-Stichprobe ist also mit der Registrierung identisch, Hälften und
   Mocks bleiben gültig.
4. **RV-Spalten in DR4.** Laut Datenmodell-Entwurf (gelesen 29.11.) trägt `gaia_source` `radial_velocity`,
   `radial_velocity_error` und `radial_velocity_origin`. Also gilt Registrierung Abschnitt 2, erste Zeile, ohne `rv_table`.
   Am 02.12. zuerst `SELECT TOP 1 * FROM gaiadr4.gaia_source` ansehen. Fehlt `radial_velocity` doch, gilt die zweite
   Zeile: `sources.dr4.rv_table` setzen (`table`, `columns`, `id`; `_common.ArchiveCols`). Achtung: `all_source_rvs`
   enthält auch ungültige Zeilen; dort hießen die Spalten `radial_velocity_single` und `radial_velocity_single_is_valid`,
   der Gültigkeitsfilter müsste dann als Mapping mit hinein.
5. **DR4–DR3-Zuordnung.** Tabelle `dr3_neighbourhood` (2 448 832 159 Zeilen, 0, 1 oder mehrere DR3-Partner innerhalb 2″).
   Spalten laut Entwurf `source_id` (DR4) und `dr3_source_id`, seit 29.11. in `config/release.json`. Am 02.12. prüfen.
   Neu seit v0.9.11: `sources.DR4.astrometry_where = "astrometric_params IN (31, 95)"` (5p/6p, Registrierung
   Abschnitt 2). Am 02.12. prüfen, dass die Spalte so heißt und die Codes stimmen; sonst nur Mapping anpassen.
6. **source_id-Kodierung.** Laut Entwurf kodiert die DR4-`source_id` weiter HEALPix-Stufe 12 in den Bits 36–63
   (Index = source_id / 2^35), wie in DR3. Die COUNT(*)-Endprüfung bleibt trotzdem Pflicht.
7. **Archiv-Grenzen.** Das ESA-Archiv erlaubt 5 gleichzeitige Jobs (52 nutzt 3). Öffnung am 02.12. ab 12:00 MEZ.
8. **Datenmodell-Entwurf.** Entwurf (Stand 20.05.2026, veröffentlicht 26.06.2026,
   `gaia-dr4-prerelease-draft-data-model_2026-06-26.zip`, 2,8 MB) am 29.11. geladen und gelesen (nicht im Repo).
   Ergebnisse in den Punkten 4–6 und Registrierung v0.9.11. Am 02.12. gegen das freigegebene Modell prüfen.
