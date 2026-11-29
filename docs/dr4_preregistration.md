# Vorab-Registrierung: Vertikale Phasenspirale in Gaia DR4

| Feld | Wert |
|---|---|
| Version | 1.0 (eingefroren; Inhalt gleich v0.9.12, Abschnitt 9 vollständig) |
| Datum dieser Fassung | 29.11.2026, v1.0 (eingefroren), v0.9.12, v0.9.11 und v0.9.10 (24.11.2026: v0.9.9, v0.9.8, v0.9.7 und v0.9.6 (20.11.2026: v0.9.5, v0.9.4 und v0.9.3 (v0.9.2 und v0.9.1: 19.11.2026; v0.9: 16.11.2026))) |
| Einfrieren | spätestens 01.12.2026, 18:00 MEZ (DR4-Release: 02.12.2026, ca. 12:00 MEZ) |
| Commit-Hash | Tag `prereg-dr4-v1.0` im öffentlichen Repository; interner Hash in `EXPORT_MANIFEST.txt` |
| Öffentlicher Zeitstempel | Push eines Schnappschusses des eingefrorenen Commits mit Tag `prereg-dr4-v1.0` in ein öffentliches Repository vor dem 02.12.2026. Der Schnappschuss enthält keine privaten Notizen und keine Historie (`scripts/56_freeze_export.py`, `docs/freeze_checklist.md`). `EXPORT_MANIFEST.txt` nennt den internen Commit-Hash und den SHA-256 jeder Datei. |
| Autor | ein Studierender, ein PC mit 16 GB RAM |

**Einordnung.** Das ist ein **Replikations- und Methodentest**, keine neue Astrophysik. Alle bisherigen Messungen der
Phasenspirale nutzen dieselben DR3-RVS-Sterne. Der Mehrwert liegt allein darin, dass (a) Fragen, Statistik und
Schwellen vor dem Release feststehen und (b) auf Sternen getestet wird, die in DR3 keine Radialgeschwindigkeit hatten.
Mit hoher Wahrscheinlichkeit erscheinen innerhalb von Tagen nach DR4 Arbeiten etablierter Gruppen zum selben Thema
(`research_notes/Phasenspirale Literatur DR4/C_DR4_scope.md`). Priorität in der Sache wird nicht beansprucht.

**Was diese Registrierung ausdrücklich nicht testet.** Ob die Spirale von einem oder mehreren Ereignissen stammt.
Wegen der Selbstgravitation der Scheibe ist t_wind ein verzerrter, R_g-abhängiger Schätzer (Asano & Antoja
arXiv:2510.11801; Tavangar+ arXiv:2609.09543; beide nur auf Abstract-Ebene gelesen). Konstanz ≠ ein Ereignis, Trend ≠
viele Ereignisse. Ein Selbstgravitationsmodell wird hier nicht gebaut. Die alte Frage „t_wind konstant über L_z?“
(H1 der Strategie vom 16.11.) ist deshalb gestrichen. t_wind heißt hier immer: **kinematischer Schätzer im festen
Potential**, nicht „Alter der Störung“.

---

## 1. Die zwei registrierten Fragen

### F1 – Richtungs-Replikation des t_wind(R_g)-Trends (m=1)

> Steigt der kinematische t_wind-Schätzer der einarmigen Spirale mit dem Führungsradius im Bereich
> R_g* = 7,0–10,0 kpc auch in den DR4-Neusternen, bei eingefrorener Pipeline?

- **H0:** Steigung b ≤ 0 (kein Anstieg; alle Ringe haben dieselbe kinematische Wickelzeit).
- **H1:** b > 0. Die Richtung stammt aus der DR3-Literatur und ist fest, egal was die eigene DR3-Messung zeigt:
  ca. +100 Myr/kpc (Darragh-Ford+ arXiv:2302.09086: ca. 350 Myr bei 7,5 kpc bis ca. 600 Myr bei 10 kpc; Zahlen über
  Widmark+ 2025 zitiert), ca. +225 Myr/kpc (Widmark+ arXiv:2507.19579: ca. 150 Myr bei 7 kpc bis ca. 600 Myr bei
  9 kpc, ohne formale Fehler), „steigt mit |L_z|“ (Antoja+ arXiv:2212.11987).
- **Kleinster interessierender Effekt:** b_min = 50 Myr/kpc (die Hälfte des schwächeren Literaturwerts).

### F2 – Wickelt die zweiarmige Mode (m=2) oder ist sie stationär?

> Hängt die Phase der m=2-Mode in (√J_z, θ_z) im festen Fenster L_z = 1350–1550 kpc km/s von Ω_z ab
> (Wickeln), oder ist sie von Ω_z unabhängig (stationär rotierendes Muster)?

- **H0:** Phase der m=2-Mode unabhängig von Ω_z (stationär; schließt „reines Selektionsmuster“ ein).
- **H1:** Phase wächst linear mit Ω_z, Steigung t_2 ≥ 20 Myr (kinematisches Wickeln wie bei m=1).
- Hintergrund: m=2 lokal bei L_z ≈ 1450 ± 50 kpc km/s beobachtet (Alinder+ arXiv:2407.04286; „rotiert wie m=1“).
  Ein Theoriepapier sagt stationär rotierend, nicht windend (Chiba+ arXiv:2503.20869, R_g ≈ 6,2 kpc). Ein direkter
  Test wurde in der Literaturrecherche nicht gefunden (Status Q2(a): offen). Das Fenster ist aus der Literatur
  gesetzt, nicht aus eigener Datensichtung.

Beide Antworten sind informativ, **sofern** die Power-Bedingung aus Abschnitt 6 erfüllt ist. Ist sie es nicht, lautet
das Ergebnis „nicht entscheidbar“ und wird genau so berichtet.

---

## 2. Daten, Volumen, Qualitätsschnitte (fest)

| Größe | Festlegung |
|---|---|
| Quelle | `gaia_source` DR4 (bzw. DR3 für die Generalprobe), nur Zeilen mit `radial_velocity IS NOT NULL` |
| RV-Quelle in DR4 (v0.9.10) | Fehlen `radial_velocity` oder `radial_velocity_error` in DR4-`gaia_source`, kommen beide aus der DR4-Tabelle `all_source_rvs`, verknüpft über gleiche DR4-`source_id` (gleiches Release, gleiche IDs). Stichprobe = Sterne in `gaia_source` mit RV aus `all_source_rvs`; alle anderen Spalten und Schnitte kommen aus `gaia_source`. Die Auswahlkarte C zählt n_all weiter in `gaia_source`. Abweichende Spaltennamen fallen unter das Mapping aus Abschnitt 8. Steht die RV in `gaia_source`, gilt die erste Zeile unverändert. |
| Entfernung | 1/Parallaxe, **ohne** Nullpunktkorrektur. DR4 liefert laut Datenmodell-Entwurf eine Spalte `tentative_parallax_bias`; sie wird nicht angewandt, damit DR3 und DR4 gleich behandelt werden (Pipeline muss releasegleich sein) |
| Volumen | Zylinder um die Sonne: r_cyl ≤ 1000 pc, \|z\| ≤ 1500 pc (z nach Abzug von z_sun). Nie eine Kugel. |
| Astrometrie | `parallax_over_error` ≥ 10; `ruwe` < 1,4; 5- oder 6-Parameter-Lösung (DR3: in `gaia_source` ohnehin nur solche mit Parallaxe; DR4: `astrometric_params IN (31, 95)`, siehe Abschnitt 8, v0.9.11) |
| Radialgeschwindigkeit | `radial_velocity_error` ≤ 5 km/s |
| Farbe/Helligkeit | kein Schnitt |
| Vertikale Wirkung | 2 ≤ J_z ≤ 50 kpc km/s (darunter sind Winkel durch Messfehler unbestimmt) |
| L_z | positiv = prograd (Projektkonvention v_φ < 0 wird einmal umgerechnet; galpy-Vorzeichen per Sonnen- und Kreisbahntest belegt) |
| Download-Vorfilter (ADQL) | `parallax > 0.54` mas plus obige Qualitätsschnitte; Zylinder wird lokal geschnitten (der Vorfilter liegt unter der geometrischen Untergrenze des Zylinders, 0,5495 mas; v0.9.8) |

**Rahmen (Basis V0):** R0, z_sun, Sonnengeschwindigkeit wie in `config/release.json` (Projektrahmen R0 = 8,122 kpc);
die Zahlenwerte werden beim Einfrieren in Abschnitt 9 kopiert. Potential McMillan17 (galpy, auf einem (R, z)-Gitter
ausgewertet). **Vertikale Wirkung J_z, Frequenz Ω_z und Winkel θ_z im 1D-Vertikalpotential Φ(R, z) − Φ(R, 0) am
momentanen R** (separable Näherung; `scripts/46_actions.py`). θ_z = 0 bei z = 0 aufsteigend, wachsend mit der Zeit.
Ω_z in rad/Myr. *Änderung vom 16.11. gegenüber v0.9:* ursprünglich `actionAngleStaeckel`; die galpy-C-Erweiterung
lädt unter Python 3.14 nicht, reines Python ist für 7,85 Mio. Sterne zu langsam. Staeckel ist eine spätere,
nicht registrierte Systematik-Prüfung. Die Mocks nutzen dieselbe Abbildung, Schätzer und Null bleiben konsistent.

**L_z-Ringe für F1** (potentialunabhängig; R_g* := L_z / 233 km/s ist nur eine Buchführungskonvention):

| Ring | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| R_g* (kpc) | 7,00–7,25 | –7,50 | –7,75 | –8,00 | –8,25 | –8,50 | –8,75 | –9,00 | –9,25 | –9,50 | –9,75 | –10,00 |
| L_z unten (kpc km/s) | 1631,00 | 1689,25 | 1747,50 | 1805,75 | 1864,00 | 1922,25 | 1980,50 | 2038,75 | 2097,00 | 2155,25 | 2213,50 | 2271,75 |

Obergrenze Ring 12: 2330,00. **Fenster für F2:** 1350 ≤ L_z < 1550 kpc km/s (ein einziges Fenster). F1 und F2 nutzen
disjunkte Sterne.

**Bestätigungsmenge (primär):** DR4-Sterne, die alle Schnitte erfüllen und in DR3 **keine** Radialgeschwindigkeit
hatten: weder die eigene `source_id` noch das DR3-Gegenstück laut offizieller DR4–DR3-Zuordnungstabelle steht in der
Liste aller DR3-Quellen mit `radial_velocity IS NOT NULL` (33 812 183, die veröffentlichte Zahl der DR3-RV-Sterne).
Die Liste wird vor dem 01.12. heruntergeladen, ihr SHA-256 steht in Abschnitt 9.
*Änderung vom 20.11. (v0.9.5), vor jedem Blick auf DR4, Code-Review:* bis v0.9.4 enthielt die Liste nur DR3-Quellen
mit `parallax > 0.4` mas (21 616 148). Ein DR3-RV-Stern mit DR3-Parallaxe ≤ 0,4 mas, dessen DR4-Parallaxe über den
Download-Vorfilter 0,55 mas steigt, wäre als Neustern gezählt worden, obwohl er in DR3 eine RV hatte. ESA-COUNT vom
20.11.: 12 196 035 DR3-RV-Sterne haben Parallaxe ≤ 0,4 oder keine; davon 79 589 mit Parallaxe + 2σ > 0,55
(162 636 mit 3σ). Die Liste ohne Parallaxenschnitt entspricht dem Zweck der Definition („in DR3 keine RV“).

**Sekundär (so gekennzeichnet):** alle DR4-Sterne mit denselben Schnitten; außerdem nur die Altsterne (DR3-RV
vorhanden) mit DR4-Messwerten. Sekundäre Zahlen ändern die Entscheidung nicht.

**Ehrliche Einschränkung der Bestätigungsmenge.** Die Neusterne sind keine Zufallshälfte. Sie sind schwächer
(Prognose G_RVS 14–16,2, offizielle Zahl nicht gefunden), im lokalen Volumen also überwiegend leuchtschwächere Zwerge
mit größeren RV-Fehlern und anderer Auswahlfunktion. Eine Bestätigung ist deshalb stark (anderer Tracer, andere
Auswahl). Eine Nicht-Bestätigung kann auch an Population oder Auswahl liegen und beweist keinen DR3-Artefakt.
Wie viele Neusterne den Schnitt σ_RV ≤ 5 km/s im Volumen überleben, ist unbekannt. Reicht es nicht, greift
„nicht entscheidbar“.

---

## 3. Statistik (für beide Fragen dieselbe Grundgröße)

Für eine Sternmenge S (ein Ring oder das F2-Fenster) und Mode m ∈ {1, 2}:

- **Entwickelte Rayleigh-Statistik**
  Z_m(t) = (2/N) · | Σ_j exp[ i·m·(θ_z,j − Ω_z,j · t) ] |², Summe über die N Sterne in S,
  auf dem festen Gitter t = −1500 … +1500 Myr in 5-Myr-Schritten.
  Jeder Stern wird mit seiner eigenen Frequenz um die Zeit t „zurückgedreht“. Eine Spirale mit
  θ_z = θ_0 + Ω_z·t_w erzeugt ein Maximum bei t = t_w. Das ist der unwrapping-freie Schätzer der
  **Phasen-gegen-Ω_z-Steigung** (dψ_m/dΩ_z = t). Numerisch gleichwertig erlaubt: Vorsummieren in ≥ 2000 Ω_z-Bins.
- **Amplitude und Phase:** A_m(t) = sqrt(2·Z_m(t)/N), ψ_m(t) = arg(Σ …)/m.
- **Zeitumkehr-Eigenschaft (zentral):** Ist die Phase von Ω_z unabhängig (stationäres Muster, Selektionsmuster,
  falsches z_sun/W_sun), dann ist Z_m(t) exakt gerade in t. Nur echtes Wickeln bricht die Symmetrie. Der Bereich
  t < 0 ist damit eine eingebaute Kontrolle.
- **Diagnose (kein Entscheidungskriterium):** binweise Fourier-Koeffizienten c_m,k = ⟨exp(i·m·θ_z)⟩ in 12 gleich
  breiten √J_z-Bins, Phase ψ_m,k gegen medianes Ω_z,k als Abbildung.

**F1-Statistik.**
1. Je Ring r: t̂_r = argmax des zeitungeraden Anteils D_1(t) = Z_1(t) − Z_1(−t) über t ∈ [100, 1500] Myr.
   *Änderung vom 17.11. nach Entwicklungshälfte A:* Der Rohwert argmax Z_1(t) lief in äußeren Ringen auf den
   Fensterrand (100 Myr), weil dort stationäre m=1-Muster mit Maximum bei t = 0 dominieren (Nord/Süd-Ungleichgewicht,
   W_sun-Versatz). Solche Muster sind in t gerade und fallen aus D_1 exakt heraus.
2. Ring gültig, wenn N_r ≥ N_min (Regel in Abschnitt 9) und max Z_1 auf [100, 1500] über dem 99-%-Quantil
   der phasengemischten Mocks liegt.
3. b = Steigung der gewichteten linearen Regression von t̂_r gegen die Ringmitte R_g* über alle gültigen Ringe,
   Gewichte w_r = N_r. Zusätzlich Theil-Sen-Steigung als Schätzer-Gegenprobe.
4. *Änderung vom 19.11. (v0.9.2), nach Ansicht von Hälfte A:* zweite Null für b. Die t̂_r werden über die gültigen
   Ringe permutiert; Ringmitten und Gewichte bleiben an ihrem Platz. 10⁵ Permutationen,
   p_perm = (1 + #{b_perm ≥ b}) / (10⁵ + 1). In die Holm-Familie geht **p_F1 = max(p_H0, p_perm)** ein
   (Schnitt-Vereinigungs-Test: F1 ist nur signifikant, wenn beide Nullen verworfen werden; das hält das Niveau ohne
   weitere Korrektur). Grund: Abschnitt 10, Punkt 8. Die F1-H0-Mocks verwerfen nur „ein einziges kinematisches Alter“,
   nicht „kein Trend“. Die Permutation prüft „t̂ hängt nicht von R_g* ab“ bei der beobachteten Streuung zwischen den
   Ringen. Das Ergebnis auf Hälfte A (p ≈ 3·10⁻⁵) war bekannt, bevor die Regel geschrieben wurde; daher gekennzeichnet
   als Änderung nach Ansicht. Die Änderung macht ein F1-JA nur schwerer, nie leichter.

**F2-Statistik.**
- ΔZ_2 = max Z_2(t) über t ∈ [+20, +1500] minus max Z_2(t) über t ∈ [−1500, −20].
- Dazu berichtet: t̂_2 (argmax auf [20, 1500]), ψ_2 und A_2 bei t = 0, und t̂_1 im selben Fenster.
- *Änderung vom 17.11. nach Entwicklungshälfte A:* Die Asymmetrie von Z_2 liegt bei |t| ≈ 50 Myr (Hälfte A:
  Z_2(+50) ≈ 4470, Z_2(−50) ≈ 3260); die ursprüngliche Grenze 100 Myr hätte sie ausgeschlossen. Untergrenze jetzt
  20 Myr (4 Gitterschritte, außerhalb des Kerns bei t = 0). Ob die Asymmetrie Wickeln oder ein v_z-Versatz ist,
  entscheiden Mocks und Variante V3, nicht diese Zahl.

---

## 4. Null und Power aus Mocks

**Bauprinzip.** Die Mocks entstehen im Wirkungs-Winkel-Raum aus den echten Sternen der jeweils getesteten Menge:
(R, φ, J_R, L_z, J_z, Ω_z, M_G, Parallaxenfehler) bleiben, nur θ_z wird neu gezogen aus

p(θ_z) ∝ C(z(θ_z)) · [1 + a·cos(m·(θ_z − ψ_0 − Ω_z·t_inj))].

- **C = empirische Auswahl:** Anteil der Sterne mit RV und allen Schnitten an allen `gaia_source`-Sternen je
  HEALPix-Pixel (Level 5) und G-Bin (0,5 mag, G ≤ 17,5), aus dem Archiv gezählt (in source_id-Blöcken). Der Mock-Stern
  bekommt über eine 1D-Vertikaltabelle (z, v_z)(J_z, θ_z) am eigenen R seine neue Position, daraus Pixel, Entfernung,
  scheinbares G und Parallaxen-S/N; Volumen- und S/N-Schnitt werden wie in den Daten angewandt. Extinktionsänderung
  längs z wird vernachlässigt (benannte Schwäche).
- *Ergänzung vom 19.11. (Umsetzung, `scripts/49_selection_map.py`, `scripts/spiral.py`):* Zellen mit weniger als
  50 Sternen (alle `gaia_source`) nehmen das Verhältnis des Elternpixels auf Level 3, dann 1, dann 0 (gleicher G-Bin);
  G ≥ 17,5 hat C = 0. Die Auswahl je Stern wird auf K = 64 gleich breiten θ_z-Bins tabelliert (innerhalb eines Bins
  gleichverteilt), die Modulation wird exakt per Verwerfung aufgeprägt. Sterne, deren Auswahl in allen Bins null ist,
  bleiben gleichverteilt und werden gezählt.
- *Ergänzung vom 19.11. (Injektionsregel):* Amplitude und Phase einer injizierten Mode („wie gemessen“) = gemessene
  komplexe Summe minus Mittel der P-Mocks bei derselben Zeit t. Sonst würde der Auswahlabdruck, den die Mocks schon
  enthalten, doppelt gezählt. F1: bei t̂_r je Ring; F2-H0: bei t = 0; F2-Power: beim argmax von Z_2 über |t| ≤ 1500.
- *Änderung vom 20.11. (v0.9.3), Umsetzungsfehler, gefunden mit der echten Auswahlkarte auf Hälfte A:*
  (a) Der Faktor [1 + a cos …] multipliziert die Auswahl, die Differenzregel oben gilt nur in erster Ordnung. Mit
  starker Auswahl-Mode (F2-Fenster: a ≈ 0,31 bei ψ = 0) verfehlten die F2-H0-Mocks das gemessene Z_2(0) um 30 %
  (3824 gegen 2917). Die stationäre Amplitude und Phase werden deshalb iteriert (4 Schritte à 10 Mocks, eigener Seed),
  bis das Mittel der Mock-Summen bei t = 0 die gemessene komplexe Summe trifft (`calib_static` in
  `scripts/50_spiral_mocks.py`; Hälfte A: a = 0,167 → 0,193, Z_2(0) der Mocks danach 2871 gegen 2917).
  (b) Die F2-Power-Mocks tragen den kalibrierten stationären Term aus F2-H0 **und** die windende Mode. Deren Amplitude
  und Phase = gemessene Summe minus Mittel der **F2-H0**-Mocks (nicht der P-Mocks) beim argmax von Z_2. Vorher fehlte
  der stationäre Term in den Power-Mocks, und die Power war mit einer anderen Null gerechnet als der p-Wert.
- Für die Bestätigungsmenge wird C aus DR4 gezählt (Neusterne / alle). Die **Vorschrift** ist eingefroren, die Karte
  entsteht zwangsläufig nach dem Release.
- **Validierung vor dem Einfrieren:** mindestens 5 Mocks vollständig als (z, v_z) durch die Wirkungsberechnung der
  Daten (`46_actions.py`) zurückgerechnet; Z_m(t) muss mit dem Kurzweg innerhalb der Mock-Streuung übereinstimmen.
  Sonst gilt Null-Variante B. *Änderung vom 19.11.:* ursprünglich galpy-Staeckel; folgt aus der Änderung vom 16.11. in
  Abschnitt 2 (Daten und Mocks nutzen dieselbe vertikale Näherung, Staeckel ist dort nicht mehr der Datenweg).

| Mock-Typ | Inhalt | Anzahl (Minimum) | Zweck |
|---|---|---|---|
| P – phasengemischt | a = 0 | 1000 je Menge | Ring-Gültigkeit (F1), Nachweis-Tor m=2 (F2) |
| F1-H0 | m=1, **ein** Alter t_0 in allen Ringen (t_0 = gewichtetes Mittel der t̂_r der getesteten Menge), Amplitude je Ring wie gemessen | 1000 | Nullverteilung von b; p-Boden 1/1001 |
| F1-Perm (19.11.) | keine Mocks: Permutation der gemessenen t̂_r über die gültigen Ringe (Abschnitt 3, F1 Punkt 4) | 10⁵ (je Power-Mock 10⁴) | zweite Nullverteilung von b |
| F1-Power | wie F1-H0, aber t(R_g*) = t_0 + b_inj·(R_g* − 8,5), b_inj ∈ {50, 100, 225} Myr/kpc; ein Power-Mock zählt als Treffer, wenn max(p_H0, p_perm) ≤ Schwelle | 200 je Wert | Power |
| F2-H0 | m=2 stationär (t_inj = 0), Amplitude A_2(0) und Phase ψ_2(0) wie gemessen | 1000 | Nullverteilung von ΔZ_2 |
| F2-Power | F2-H0-Term plus m=2 windend, t_inj ∈ {50, 200, 400} Myr, Amplitude so, dass max A_2 dem gemessenen entspricht (Regel vom 20.11. oben) | 200 je Wert | Power |

p-Werte: p = (1 + Anzahl Mocks mit Statistik ≥ beobachtet) / (n + 1), einseitig. Unter 1000 H0-Mocks wird keine
Entscheidung getroffen. Power-Unsicherheit bei 200 Mocks: ≤ 3,5 Prozentpunkte.

**Null-Variante B (Rückfall, nur wenn bis 30.11. so in Abschnitt 9 eingetragen):** steht die Auswahlkarte nicht oder
scheitert die Validierung, dann F2-Null durch 1000 Permutationen von Ω_z unter den Sternen des Fensters (bricht jede
Phase–Ω_z-Kopplung, erhält die θ_z-Verteilung samt Selektion), F1-Null durch Mocks ohne C. Welche Variante gilt, wird
vor dem Release festgelegt und danach nicht gewechselt.

**Was die Mocks nicht leisten:** Sie kalibrieren Schätzer, Auswahl und Rauschen im **kinematischen** Bild. Sie
enthalten keine Selbstgravitation, keine RV-Fehler-Systematik und kein Potential außer dem angenommenen.

---

## 5. Systematik-Varianten und wie sie in die Entscheidung eingehen

| Kürzel | Variante | F1 | F2 |
|---|---|---|---|
| V0 | Basis (McMillan17, Projektrahmen) | Entscheidung | Entscheidung |
| V1 | MWPotential2014 statt McMillan17 (Rahmen unverändert) | ja | ja |
| V2 | R0 = 8,275 kpc statt 8,122 kpc | ja | ja |
| V3 | z_sun und W_sun je Teilprobe angepasst (Median von v_z; Median von z für r_cyl < 300 pc) statt fest | ja | ja |
| V4a/b | Hälften nach galaktischer Länge l < 180° / l ≥ 180° | ja | ja |
| V5a/b | Nord (z > 0) / Süd (z < 0) | **nein** | ja |

Zu V5: Ein Nord/Süd-Schnitt halbiert den θ_z-Bereich. Für m=1 ist die Fourier-Statistik dann nicht definiert, für m=2
(Periode π) bleibt sie es. Deshalb Nord/Süd nur bei F2. Für F1 ersetzen die Längen-Hälften diesen Test.

**Regel.** Der p-Wert kommt aus V0. Ein „Ja“ zählt nur, wenn die Punktschätzung in **allen** anwendbaren Varianten
dasselbe Vorzeichen hat (F1: b > 0, auch Theil-Sen; F2: ΔZ_2 > 0). Sonst lautet das Ergebnis „nicht robust“ und wird
wie „nicht entscheidbar“ behandelt. Berichtete Fehler: σ_tot² = σ_stat² + σ_syst², mit σ_stat = Streuung der
H0-Mocks (zur Kontrolle: Bootstrap über Sterne, 200 Ziehungen) und σ_syst = halbe Spannweite über V1–V3.
*Änderung vom 19.11. (v0.9.2), nach Ansicht von Hälfte A:* Für F1 gilt σ_stat = max(Streuung der F1-H0-Mocks,
Streuung der Permutationsverteilung). Die H0-Mocks allein (Hälfte A: ca. 2 Myr/kpc) unterschätzen die Unsicherheit
von b um mehr als eine Größenordnung (Abschnitt 10, Punkt 8) und hätten ein F1-NEIN zu leicht gemacht. Die
Permutationsstreuung enthält bei echtem Trend auch dessen Varianz; das macht NEIN schwerer, nie leichter.
*Präzisierung vom 24.11. (v0.9.6), vor der Berechnung jeder Variante auf Daten (Code: `scripts/53_spiral_variants.py`):*
(a) Ringmenge: b wird in jeder Variante über die in **V0** gültigen Ringe gerechnet; t̂_r und N_r kommen aus der
Variante, die Gültigkeit (N_min, P99) wird nicht je Variante neu abgeleitet. Grund: Die Regel fragt nach dem Vorzeichen
der Punktschätzung; eine neu abgeleitete Gültigkeit würde in V4 (halbe Sternzahl) daraus eine Power-Frage machen.
(b) σ_syst = halbe Spannweite über **V0–V3** (V0 eingeschlossen; kann σ_syst nur vergrößern, macht NEIN schwerer).
(c) Umsetzung: V2 rechnet die galaktozentrischen Größen exakt in den Rahmen mit R0 = 8,275 kpc um (v_sun und z_sun
unverändert), L_z neu, Sterne wechseln also den Ring; V3 verschiebt z um den Median von z der Sterne mit r_cyl < 300 pc
und v_z um den Median von v_z, jeweils über die getestete Menge vor dem J_z-Schnitt, dann Wirkungen neu.

---

## 6. Entscheidungsregel

**Familie:** genau zwei Tests, p_F1 und p_F2 (p_F1 = max(p_H0, p_perm), Abschnitt 3). Familienweises α = 0,05, **Holm**: der kleinere p-Wert muss ≤ 0,025
sein; nur dann wird der größere gegen 0,05 geprüft. Eine Frage, deren Tor nicht passiert wird, geht mit p = 1 ein.

**Tore (keine Tests der Familie, sie schalten nur frei):**
- F1: mindestens 8 der 12 Ringe gültig.
- F2: m=2 im Fenster nachgewiesen, d. h. max Z_2(t) über |t| ≤ 1500 Myr liegt über dem 99-%-Quantil von Rausch-Mocks
  (gleiche Sterne, θ_z gleichverteilt, C = 1). *Änderung vom 20.11. (v0.9.4), nach Inspektion von Hälfte A:* bis
  v0.9.3 hieß es „der P-Mocks“ (mit Auswahlkarte). Mit echtem C prägt die Auswahl allein mehr m=2 auf, als die Daten
  zeigen; das Tor wäre unpassierbar gewesen (Abschnitt 10, Punkt 10d). Das Tor fragt nur, ob überhaupt m=2 messbar
  ist; ob es windet, entscheidet ΔZ_2 gegen F2-H0. Jeder Power-Mock muss dasselbe Tor passieren.

| Frage | Ergebnis | Bedingung |
|---|---|---|
| F1 | **JA** (Trend repliziert) | Tor passiert, Holm-signifikant, b > 0 in allen Varianten |
| F1 | **NEIN** (Trend nicht repliziert) | Tor passiert, nicht signifikant, und b + 1,645·σ_tot < 50 Myr/kpc |
| F1 | nicht entscheidbar | alles andere (Tor verfehlt, nicht robust, oder Obergrenze ≥ 50 Myr/kpc) |
| F2 | **JA** (m=2 wickelt) | Tor passiert, Holm-signifikant, ΔZ_2 > 0 in allen Varianten |
| F2 | **NEIN** (stationär) | Tor passiert, nicht signifikant, und Power ≥ 0,80 für t_inj = 50 Myr bei Schwelle 0,025 |
| F2 | nicht entscheidbar | alles andere (m=2 in den Neusternen nicht nachgewiesen, nicht robust, Power < 0,80) |

**Zusatz zu F2-NEIN:** Liegt ψ_2(0) innerhalb 2σ bei 0 oder π/2 (Muster symmetrisch zur z- und v_z-Achse), heißt das
Ergebnis „stationär, von einem Selektionsmuster nicht unterscheidbar“. Ein in |z| abhängiger Verlust erzeugt genau so
ein Muster. Nur eine Phase abseits davon stützt ein physikalisch stationäres Muster.

*Umsetzung und Präzisierung vom 24.11. (v0.9.7), vor Hälfte B und DR4; auf Hälfte A ändert sie kein Ergebnis:*
`scripts/55_decision.py` wendet diesen Abschnitt mechanisch auf die Ausgaben von 50 (V0) und 53 an, Schwellen in
config `decision`. (a) „Alle anwendbaren Varianten“ heißt V0 und V1–V4b für F1 (b und Theil-Sen > 0), V0 und V1–V5b für
F2; V0 einzuschließen macht JA nur schwerer. (b) σ von ψ_2(0) war undefiniert und ist jetzt das Sternrauschen des
Fourier-Koeffizienten, σ_ψ = 1/(2·√Z_2(0)) (aus Z = 2|C|²/n, Var Re C = Var Im C = n/2). Auswahl- und Rahmenfehler
fehlen darin, σ_ψ ist also zu klein. Das macht die stärkere Lesart („Phase abseits der Achsen“) leichter, nicht
schwerer; sie wird deshalb nur zusammen mit ψ_2(0) und σ_ψ berichtet, nie als eigener Befund. Hälfte A (Entwicklung,
kein Test): F1 JA, F2 nicht entscheidbar (V5a negativ, Abschnitt 10 Punkt 11); ψ_2(0) = 0,013 ± 0,009, auf der Achse.

**Bedeutung.**
- F1-JA: Der Anstieg des kinematischen Schätzers mit R_g ist kein Artefakt der DR3-RVS-Sterne. Keine Aussage über die
  Zahl der Ereignisse.
- F1-NEIN: Der Anstieg ist in einem unabhängigen Tracer nicht da. Dann hängt er an Stichprobe/Auswahl/Population, und
  Deutungen der DR3-Trends (mehrere Ereignisse **oder** R_g-abhängige Verzögerung) stehen auf dünnerem Boden.
- F2-JA: Die m=2-Mode phasenmischt wie eine kinematische Spirale; spricht gegen ein rein stationäres Muster in diesem
  Fenster. t̂_2 gegen t̂_1 wird berichtet, aber nicht getestet.
- F2-NEIN: Kein Wickeln oberhalb der Nachweisgrenze; vereinbar mit einem stationären Muster (Chiba+) **oder** mit
  einem Selektionsmuster (siehe Zusatz).
- Nicht entscheidbar: wird mit Power-Kurve und Obergrenze berichtet. Das ist ein Ergebnis über die Methode, nicht über
  die Galaxie.

---

## 7. Sekundäre Auswertungen (vorab benannt, ohne Einfluss auf die Entscheidung, ohne p-Wert-Behauptung)

- S1: F1 und F2 auf allen DR4-Sternen und auf den Altsternen allein.
- S2: Verhältnis t̂_2 / t̂_1 im F2-Fenster (Q2(a) der Literaturnotiz).
- S3: Profil A_2(0) und max A_2 über L_z = 1100–2400 kpc km/s in 100er-Schritten (Lokalisierung der m=2-Mode).
- S4: Lage relativ zu Balkenresonanzen für Ω_b ∈ {24, 33, 41, 49} km/s/kpc. Die Spanne (Korotation 4,8–9,4 kpc)
  ist zu groß für einen scharfen Test; nur als Tabelle.
- S5: t̂_r je Ring auch als Tabelle mit Fehlern, Vergleich mit den Literaturwerten.
- S6 (v0.9.8, Definition v0.9.9, 24.11.): Leck-Diagnose zu V5 (Abschnitt 10 Punkt 11). Nur Diagnose, ändert keine
  Entscheidung, kein p-Wert. Je Ω-Bin wird die Sterndichte auf dem θ_z-Halbkreis (z > 0 ⇔ 0 < θ_z < π) per kleinsten
  Quadraten mit 1, cos kθ, sin kθ für k ≤ 2 angepasst; der m=2-Koeffizient ersetzt e^{2iθ} in Z_2 (`spiral.arc_kernel`,
  auf dem Vollkreis identisch mit e^{2iθ}). Das entfernt das m=1-Leck, nicht ein m=3-Leck, das es verstärkt. Die
  Rauschvarianz steigt um den Faktor 12. Berichtet werden ΔZ_2 roh und korrigiert, je mit Bootstrap-Streuung
  (200 Ziehungen, Seed in `config/release.json`, beschreibend, kein kalibrierter Null-Test). Code: 53, Ausgabe in 55.
  v0.9.8 nannte einen gemeinsamen Fit von m = 1, 2 und 3: Auf dem Halbkreis ist er schlecht konditioniert
  (Rauschfaktor 453) und damit unbrauchbar. Die Änderung auf k ≤ 2 ist nach Ansicht von Hälfte A erfolgt, berührt
  aber keine Entscheidung.

Alles Weitere (Azimut-Sektoren, Populationen, Selbstgravitation) ist explorativ und wird so gekennzeichnet.

## 8. Erlaubte Abweichungen

Nur Spaltennamen-Mapping DR3→DR4, die Zuordnung DR4–DR3 für die Neustern-Definition, und dokumentierte Bugfixes
(jeder mit eigenem Commit **vor** dem Blick auf die betroffene Teststatistik). Jede andere Änderung macht das
betroffene Ergebnis explorativ. Die Generalprobe auf DR3-Hälfte B (Abschnitt 9) ist der Schutz dagegen, Bugs erst an
DR4 zu finden.

**Bugfix-Protokoll** (Code folgt der Regel; die Regel selbst bleibt unverändert):
- 20.11., `50_spiral_mocks.py`: Das F1-Tor (mindestens 8 von 12 gültigen Ringen, Abschnitt 6) wurde nur gespeichert, nicht angewandt. p_F1 ging auch bei verfehltem Tor in Holm ein, statt mit p = 1. Jetzt gilt p = 1. Auch jeder F1-Power-Mock muss dasselbe Tor passieren. Auswirkung auf Hälfte A: keine. Die Daten haben 12 von 12 gültigen Ringen, und keiner der 1200 gespeicherten H0- und Power-Mocks hat weniger als 11.
- 20.11., `50_spiral_mocks.py`, Mock-Zwischenspeicher: Gespeicherte Mock-Stufen wurden bisher wiederverwendet, ohne zu
  prüfen, ob Daten, Auswahlkarte, Mock-Einstellungen oder die Injektion noch dieselben sind. Gefunden im Testordner
  `A_V0_flat_scale20`: Seine F2-Power-Stufen vom 19.11. stammen aus der alten Injektionsregel (vor dem stationären Term
  vom 20.11.). Ein Neulauf hätte die neuen Injektionsparameter neben alte Power-Werte geschrieben (dZ2 bei 400 Myr
  4485 statt neu gerechnet 132). Jetzt trägt jeder Ordner einen Fingerabdruck von Daten, C und Mock-Einstellungen,
  und jede Stufe speichert ihre Injektion. Eine Abweichung stoppt den Lauf. Ältere Stufen ohne diesen Eintrag stehen in
  `results.json` unter `stages_injection_unverified`. Geprüft: Die F2-Power-Stufen von `A_V0` (Quelle der DR3-Power in
  Abschnitt 9) passen zur aktuellen Regel. Ein unabhängiger Neulauf (1/20 der Mocks) ergibt bei t_inj = 50/200/400
  ein dZ2 von 1455 ± 50 / 190 ± 58 / 122 ± 44 gegen gespeichert 1476 ± 10 / 145 ± 9 / 172 ± 9. Mit der alten Regel
  wären es Tausende. Der Ordner `A_V0_flat` (19.11.) entspricht der alten Regel. Aus ihm wird keine F2-Zahl zitiert.
- 29.11. (v0.9.12), `50_spiral_mocks.py`, `53_spiral_variants.py`, `45_spiral_sample.py`, kleine Mengen in der Bestätigungsmenge (gefunden bei der Code-Prüfung des Neustern-Pfads, vor jedem Blick auf DR4): (a) Ein F1-Ring mit weniger als 2 Sternen (oder nur einem Ω_z-Wert) ließ 50 abstürzen (Division durch max − min von Ω_z in der Binning-Stufe), ebenso den Plot von 50. Ein solcher Ring ist nach Abschnitt 9 ohnehin ungültig (N < N_min); er wird jetzt ohne Mocks als ungültig geführt (t̂ = nan, max Z₁ = −∞). Ein F2-Fenster mit weniger als 2 Sternen bricht mit klarer Meldung ab (F2 undefiniert). (b) 53 brach für alle Varianten ab, sobald ein Ring in einer Variante leer war, auch wenn V0 ihn als ungültig führt. Jetzt t̂ = nan für diesen Ring; ist ein in V0 gültiger Ring leer, ist b der Variante undefiniert und die Vorzeichenregel (Abschnitt 5) gilt für sie als nicht erfüllt. (c) 45 ließ fehlende Zuordnungs-Zähler (`n_xm` = NaN) durch; jetzt Abbruch wie bei `n_xm` < 0. Auswirkung auf DR3: keine. In Hälfte A und B hat jeder Ring mindestens 20 003 Sterne; der Plot von Hälfte B, aus dem Zwischenspeicher neu gezeichnet, ist bytegleich. Offline mit synthetischen Sternen geprüft (leerer Ring, Ring mit einem Stern, gültiger Ring leer in einer Variante).

**Regeländerung vor dem Einfrieren** (keine Bugfix-Abweichung, sondern Entwurfsänderung v0.9.5, vor jedem Blick auf DR4):
- 20.11., Abschnitt 2, Neustern-Definition: Die DR3-RV-Liste enthält jetzt alle DR3-RV-Sterne statt nur `parallax > 0.4`
  mas. Grund und Zahlen stehen in Abschnitt 2. `config/release.json` (`old_where`, serverseitige n_new-Zählung in 48)
  folgt derselben Definition. Die DR3-Auswahlkarte C (49) ist davon nicht berührt: Für DR3 zählt 48 kein n_new
  (C = n_rv / n_all). Der DR2-Eintrag in `old_where` dient nur dem Test von 48 (DR3 gegen DR2) und wurde mit angepasst. Die alte Liste (N = 21 616 148, SHA `7fcbf384…7809`)
  bleibt als `data/spiral/dr3_rv_list_plx04/` liegen und dient dem Download als Teilmenge.
- 24.11. (v0.9.8), Abschnitt 2, Download-Vorfilter: `parallax > 0.55` schnitt in den registrierten Zylinder. Der
  fernste Punkt (r_cyl = 1000 pc, z = −1500 pc nach z_sun, also heliozentrisch etwa −1521 pc) liegt bei 1820 pc,
  0,5495 mas, numerisch über `_common.galactocentric` bestimmt. Die Schale 1818–1820 pc in der Südecke fehlte also in
  DR4, nicht aber in DR3 (die DR3-Stichprobe kommt aus der lokalen Tabelle ohne diesen Vorfilter; kleinster Wert dort
  0,5508 mas). Neu `parallax > 0.54`; 52 bricht ab, wenn der Vorfilter über der konservativen Grenze 0,5488 mas liegt.
  Erwartete Wirkung: höchstens einzelne Sterne, die meist am J_z-Schnitt ohnehin herausfallen. Hälfte A, Mocks und
  Auswahlkarte sind nicht berührt (keiner davon liest den Vorfilter).
- 24.11. (v0.9.9), Abschnitt 7, S6: Definition festgelegt (k ≤ 2 statt m = 1, 2, 3, Begründung dort). Nur
  Diagnose; alle registrierten Zahlen von 53 auf Hälfte A sind nach dem Einbau bytegleich.

- 29.11. (v0.9.10), Abschnitt 2, RV-Quelle in DR4: Die ESA-Inhaltsseite zu DR4 (gelesen 29.11.) nennt `gaia_source` eine Qualitäts-Teilmenge von etwa 2 Mrd. Quellen und führt eine eigene Tabelle `all_source_rvs` mit Ergebnissen der Spektroskopie-Pipeline für alle Quellen. Ob `gaia_source` die RV-Spalten selbst trägt, ist vor dem Release nicht belegt. Die neue Zeile in Abschnitt 2 legt für beide Fälle vorab fest, woher die RV kommt. Es ist eine Entwurfsänderung vor jedem Blick auf DR4, kein Bugfix. DR3, Hälfte A, Hälfte B und die Mocks sind nicht berührt.
- 29.11. (v0.9.11), Abschnitt 2, Umsetzung für DR4 nach dem Datenmodell-Entwurf (Stand 20.05.2026, gelesen 29.11., vor jedem Blick auf DR4-Daten): (a) `gaia_source` trägt `radial_velocity` und `radial_velocity_error` (Herkunft in `radial_velocity_origin`), also gilt die erste Zeile der RV-Regel, ohne `rv_table`. (b) DR4-`gaia_source` führt die beste Astrometrie aus allen DPAC-Ketten zusammen, auch Doppelstern-Lösungen (`astrometry_origin` nss_*, `astrometric_params` mit Beschleunigungs- oder Bahnbits). Die registrierte Bedingung „5- oder 6-Parameter-Lösung“ galt in DR3 stillschweigend und wird für DR4 als `astrometric_params IN (31, 95)` (31 = 5p, 95 = 6p) umgesetzt, in 52 (Download) und in 48 für n_rv und n_new, damit C zur Stichprobe passt; n_all bleibt ohne. In DR3 leistete das `ruwe < 1,4` mit: `ruwe` ist dort laut DR3-Dokumentation nur für 5p/6p-Lösungen belegt (in diesem Projekt nicht eigens geprüft); in DR4 ist `ruwe` aus dem AGIS-Fit auch für Quellen mit NSS-Astrometrie definiert, deshalb die ausdrückliche Bedingung. Das ist die Umsetzung einer bestehenden Regel, keine neue Schnittentscheidung. (c) Spaltennamen der Zuordnungstabelle eingetragen (Abschnitt 9). (d) Die Begründung in der Zeile „Entfernung“ ist korrigiert: DR4 liefert eine vorläufige Parallaxenkorrektur, sie wird nicht angewandt. Alle DR3-Abfragetexte und der 48-Stempel sind bytegleich; Hälfte A, Hälfte B und die Mocks sind nicht berührt.

## 9. Eingetragene Werte (Regeln standen fest, Zahlen aus DR3-Hälfte A; vollständig seit 29.11.2026)

DR3 wird nach `source_id`-Hash (Seed in `config/`) in A (Entwicklung) und B (Generalprobe) geteilt. Alle Zahlen dieses
Abschnitts stammen nur aus Hälfte A und Mocks. Hälfte B wird genau einmal, am 29.11., mit der eingefrorenen Pipeline
ausgewertet; das Ergebnis wird als „DR3-Generalprobe, gleiche Sterne wie die Literatur“ berichtet.

| Platzhalter | Regel | Wert |
|---|---|---|
| R0, z_sun, (U, V, W)_sun, vo, ro | Kopie aus `config/release.json` | R0 = 8,122 kpc; z_sun = 20,8 pc; (U, V, W)_sun = (12,9; 245,6; 7,78) km/s; V0: McMillan17, ro = 8,21 kpc, vo = 233,1 km/s |
| N_min je Ring | kleinstes N, bei dem eine injizierte m=1-Spirale mit der in Hälfte A gemessenen Amplitude in ≥ 90 % von 200 Mocks mit \|t̂ − t_inj\| < 50 Myr zurückkommt | 20.11. (Hälfte A, V0, echtes C; Gitter 2000/4000/…/128 000, also „2000“ = „≤ 2000“): Ringe 1–12 = 8000, 2000, 2000, 2000, 4000, 4000, 4000, 8000, 4000, 2000, 2000, 2000. Für DR4 gilt N_min je Ring unverändert (die DR4-Amplitude ist vorab unbekannt; die DR3-Amplitude ist die Regel). Werte in config `mocks.Nmin_frozen`; 50 bestimmt N_min nur für DR3-Hälfte A neu, jede andere Menge (Hälfte B, Neusterne) nimmt die Config-Werte (Code-Korrektur vom 20.11.: vorher hätte 50 N_min mit der Amplitude der getesteten Menge neu bestimmt, gegen diese Regel) |
| Null-Variante | A (Auswahl-Mocks), falls Validierung bestanden; sonst B | **A.** Rundreise-Validierung bestanden (max \|ΔZ₁\| ≤ 0,01). Kontrolle auf Hälfte A: F2-Ergebnis hängt nicht von der Nullwahl ab (Daten über allen 100 Kontrollen unter A-uniform, A-nach-M_G-geschichtet und B-Permutation); das ist eine Entwicklungsprüfung, kein Test |
| Vorzeichenkonvention θ_z, Ω_z | durch Injektion belegt: injiziertes t_inj > 0 ergibt Maximum bei t > 0 | belegt: ja (19.11., Hälfte A, C = 1: m=1 in Ring 6, t_inj = 150/300/600 → t̂ = 155/300/600; m=2 im F2-Fenster, t_inj = 50/200/400 → t̂_2 = 55/200/400) |
| SHA-256 der DR3-RV-source_id-Liste | `gaiadr3.gaia_source` mit `radial_velocity IS NOT NULL` (seit v0.9.5 ohne Parallaxenschnitt), ESA-Archiv, je HEALPix-Bereich gegen COUNT(*) geprüft (`scripts/51_dr3_rv_list.py`); SHA-256 der aufsteigend sortierten `source_id` als Dezimal-ASCII, eine je Zeile, `\n` (LF, nicht CRLF) nach jeder Zeile | v0.9.5 (21.11.): N = 33 812 183 (= veröffentlichte Zahl; 768 Pixel je gegen COUNT(*), Summe = N), SHA-256 `975445a1110647e077dd36cd4be6b9548a738f01d84582c12394dbd7e6c82a5b` (unabhängig mit `np.savetxt` + `sha256sum` nachgerechnet; auch in `config/dr3_rv_list.sha256`). Ersetzt: v0.9.4-Liste mit Parallaxenschnitt, N = 21 616 148, SHA-256 `7fcbf384cf048b31b0c27ab224f4b739d80574bc8b3bfbc1f03685b7d6a37809` |
| galpy-/numpy-/astropy-Versionen | `pip freeze` in `config/` | `config/pip_freeze.txt` (19.11.): Python 3.14.0, galpy 1.12.0, numpy 2.5.4, astropy 8.0.1, astropy_healpix 2.0.1, scipy 1.18.1, pandas 3.0.6 |
| DR3-Power (Hälfte A, informativ) | Power F1 bei 100 Myr/kpc; Power F2 bei 400 Myr | 20.11. (V0, echtes C, 200 Mocks, Schwelle 0,025): F1 bei 100 Myr/kpc 1,00 (zurückgewonnen 99,6 ± 1,7); F2 bei 400 Myr 0,01 (blind für späte kleine Moden, Abschnitt 10 Punkt 10c). Zusatz: F1 bei 50 Myr/kpc 1,00; F2 bei 50 Myr 1,00. F2-Power mit Tor v0.9.4 je Mock gerechnet (unverändert, Punkt 10d) |
| Name der DR4–DR3-Zuordnungstabelle | aus dem DR4-Datenmodell, sobald veröffentlicht; sonst am 02.12. als Spalten-Mapping | `gaiadr4.dr3_neighbourhood` (ESA-DR4-Inhaltsseite, gelesen 29.11.; 0, 1 oder mehrere DR3-Partner je DR4-Quelle innerhalb 2″, also kein Join auf gleiche `source_id`). Spalten laut Datenmodell-Entwurf (Stand 20.05.2026, gelesen 29.11.): `source_id` (DR4) und `dr3_source_id`; in `config/release.json` eingetragen. Es zählt jede Zeile, `probable_match` wird nicht benutzt. Neustern = kein Partner mit DR3-RV, wie in Abschnitt 2. Am 02.12. gegen das freigegebene Modell prüfen (nur Mapping). |
| Ergebnis der Generalprobe (DR3-Hälfte B) | genau ein Lauf am 29.11. mit der eingefrorenen Pipeline (50 `--full`, 53, 55); berichtet als „DR3-Generalprobe, gleiche Sterne wie die Literatur“ (Reproduktion, kein Test an unabhängigen Sternen) | 29.11. (V0, P/H0/Power = 1000/1000/200, N_min aus config): **F1 JA** (12/12 Ringe, p_F1 = 0,000999, Holm erfüllt, Vorzeichen in V0–V4b gleich; b = 97,2 ± 41,9 Myr/kpc, davon stat. 35,9, syst. 21,7; obere Grenze 166,2). **F2 nicht entscheidbar** (Tor erfüllt, p = 0,000999, Holm erfüllt, aber V5a Nord ΔZ₂ = −22 gegen V0 = 1221 ± 154: Vorzeichen nicht in allen Varianten gleich; ψ₂(0) = 0,023 ± 0,010, nicht auf der Achse). Gleiches Muster wie Hälfte A (F1 JA, b = 97,6 ± 40,8; F2 nicht entscheidbar, Nord −88). Die Hälften teilen dieselbe DR3-Auswahl; die Wiederholung schließt Stichprobenrauschen der Hälfte A aus, nicht eine Auswahlursache. Dateien: `outputs/50_results_B_V0.json`, `outputs/53_spiral_variants_B.*`, `outputs/55_decision_B.*`, `outputs/logs_generalprobe/`. Der 50-Lauf wurde nach Ring 2 durch das Sitzungsende unterbrochen und mit denselben Stufen-Seeds fortgesetzt (Vermerk im Log); kein zweiter Lauf |

Ist die Power auf DR3-Hälfte A für **beide** Fragen unter 0,5, wird das hier vermerkt. Die Registrierung bleibt dann
gültig, aber die ehrliche Erwartung ist „nicht entscheidbar“, sofern DR4 nicht deutlich mehr Sterne liefert.

## 10. Bekannte Schwächen (vorab)

1. Keine Selbstgravitation: t_wind ist ein Schätzer, kein Alter.
2. Keine Parallaxen-Nullpunktkorrektur; bei 1–1,8 kpc Entfernungsfehler von wenigen Prozent.
3. Auswahlkarte ohne Extinktion längs z; RV-Fehler der schwachen Neusterne nicht fortgepflanzt (nur Schnitt).
4. Vertikale (separable) Näherung statt Staeckel; Ω_z-Fehler gehen direkt in t ein. V1 fängt nur einen Teil davon ab.
5. Die Literaturwerte, die H1 von F1 und das Fenster von F2 festlegen, wurden überwiegend nur aus Abstracts und
   Sekundärzitaten entnommen (siehe `research_notes/Phasenspirale Literatur DR4/`).
6. Azimutale Phasendrehung (Alinder+ 2023: ca. 3° je Grad Azimut, nicht geprüft) verschmiert das Signal im
   1-kpc-Zylinder um bis zu ca. ±20°. Das senkt die Amplitude, verschiebt t̂ aber nicht systematisch.
7. *Ergänzt 19.11. (Kurzlauf Hälfte A, 1/20 der Mocks, C = 1):* Die F1-Power bei steilen Steigungen ist durch die
   Fenstergrenze 100 Myr begrenzt. Mit t_0 ≈ 263 Myr liegen bei b_inj = 225 Myr/kpc die inneren Ringe bei t ≤ 66 Myr,
   ihr t̂ ist dann zufällig. Das betrifft nur die berichtete Power, nicht die Entscheidungsregel.
   *Präzisiert 19.11. (Volllauf, C = 1):* Ring 1 bekommt t_inj = −46 Myr, also ein negatives Alter; sein ungerader
   Anteil kehrt sich um, und t̂ streut zwischen 470 und 1480 Myr (10.–90. Perzentil). Die Ringe 2 und 3 kleben an der
   Grenze von 100 Myr. Das gefittete b liegt bei −28 ± 82 Myr/kpc. Gegen H0 allein kämen 0,38 der Mocks durch
   (Ring 1 landet zufällig hoch); mit der kombinierten Regel max(p_H0, p_perm) sind es 0,00 (Schwelle 0,025) und
   0,04 (Schwelle 0,05). Beide Zahlen sind nicht interpretierbar. Für alle Ringe gilt t_inj ≥ 100 Myr
   nur bis b ≈ (t_0 − 100)/1,375 ≈ 120 Myr/kpc. Darüber ist die Power von F1 nicht definiert, nicht null.
8. *Ergänzt 19.11.:* Die F1-H0-Mocks (ein Alter, rein kinematisch) streuen in b nur um ca. 2 Myr/kpc. Die Residuen der
   Daten um die Gerade sind ca. 58 Myr rms. Das Kinematik-Modell beschreibt die Streuung zwischen Ringen also nicht.
   Ein p-Wert aus dieser Null misst „nicht ein einziges kinematisches Alter“, nicht „kein Trend“. Gegenprobe auf Hälfte A:
   Permutation der t̂_r über die Ringe ergibt p ≈ 3·10⁻⁵ (10⁵ Permutationen), Streuung 35 Myr/kpc.
   Konsequenz (v0.9.2): Permutations-Null und σ_stat für F1 neu geregelt (Abschnitt 3, F1 Punkt 4; Abschnitt 5).
   Dasselbe gilt für die F1-Power: Die Power-Mocks enthalten die zusätzliche Streuung zwischen Ringen nicht und
   überschätzen die Power (Hälfte A, C = 1, kombinierte Regel: 1,00 bei b_inj = 50 und 100; b_inj = 225 siehe
   Punkt 7). Die berichtete Power ist eine Obergrenze.
9. *Ergänzt 19.11.:* Die Permutation setzt austauschbare t̂_r voraus. Die Gewichte bleiben an ihrem Platz, aber die
   t̂ äußerer, kleiner Ringe (Hälfte A: 20.000–40.000 Sterne gegen bis zu 260.000) sind verrauschter und können in
   einen schweren Platz rutschen. Das verbreitert die Permutationsverteilung (konservativ für JA). Mit 8–12 Ringen ist
   sie grob, aber 12! Anordnungen reichen für den p-Boden 1/(10⁵ + 1).
10. *Ergänzt 20.11. (Hälfte A, echte Auswahlkarte, Diagnose außerhalb der Pipeline; Lesart am selben Tag korrigiert):*
    Im F2-Fenster **sagt die Auswahlkarte ein etwa doppelt so starkes stationäres m=2 voraus, wie gemessen wird.**
    Bei t = 0: Daten a = 0,148, ψ = 0,01 (Überschuss in der Mittelebene); Auswahl-Mocks P a = 0,315, ψ = 0,00; mit C = 1
    ist a = 0,000. Gleiche Phase, halbe Amplitude. Die Differenz Daten minus Mocks liegt deshalb bei ψ ≈ π/2; je M_G-Bin
    a = 0,29 / 0,26 / 0,05 / 0,25 / 0,33 / 0,10 / 0,11 (M_G < 0, 0–1, …, 4–5, > 5), in V1 ähnlich. *Korrektur:* Die
    erste Fassung dieses Punkts nannte das ein „Muster an den Umkehrpunkten, das die Auswahlkarte nicht erklärt“. Das
    war irreführend: Es ist kein eigener Überschuss an den Umkehrpunkten, sondern ein zu großer Mittelebenen-Abdruck
    im Auswahlmodell, relativ zu den Daten. Kandidaten: C zu steil in |b| oder G (z. B. in C fehlende Extinktion längs z,
    die mittelebenennahe Sterne in Wirklichkeit weniger benachteiligt als modelliert, oder eine farbabhängige RVS-Grenze),
    eine Winkelverzerrung der vertikalen Näherung, oder Physik. Folgen:
    (a) Für ΔZ_2 ist ein stationäres Muster mit reellen Koeffizienten (ψ = 0 oder π/2) im Erwartungswert symmetrisch.
    Auf Hälfte A liegt das gemessene ΔZ_2 = 1207 über allen 100 Kontrollen in drei Nullen: Variante A mit einem
    stationären Term (Kontrollen 118 ± 90), A mit einem Term je M_G-Bin (96 ± 95) und Variante B, Ω_z-Permutation
    (−0,3 ± 61). Die Wahl der Null ändert den Befund hier nicht. Hälfte A ist die Entwicklungsmenge; das ist kein Test.
    (b) Das H0-Mittel von ΔZ_2 ist unter Variante A positiv (Hälfte A, Volllauf kalibriert: 181 ± 122, 1000 Mocks), weil die gemessene
    Phase bei t = 0 knapp neben π/2 liegt (1,558) und so einen Teil der Asymmetrie in die Null trägt. Das ist konservativ.
    (c) ΔZ_2 vergleicht globale Maxima. Liegt eine kleine windende Mode spät (t_inj ≥ 200 Myr), bleibt ihr Peak
    (Hälfte A: a = 0,037, Z_2 ≈ 180) unter der Schulter des stationären Musters bei |t| = 20 Myr (Z_2 ≈ 2900), und
    ΔZ_2 sieht sie nicht. Volllauf (200 Mocks, Schwelle 0,025): Power 1,00 bei t_inj = 50 Myr, 0,01 bei 200 und
    0,01 bei 400 Myr. Die NEIN-Regel hängt nur an t_inj = 50 Myr; für späte Moden ist F2 auf diesen Sternen blind,
    nicht negativ.
    (d) **Das F2-Tor bis v0.9.3 verfehlte auf Hälfte A mit echtem C:** max Z_2 der Daten 4468, 99-%-Quantil der
    P-Mocks 13 681. Jenes Tor verglich die gesamte m=2-Stärke mit dem Auswahlabdruck allein und setzte stillschweigend
    voraus, dass die Auswahl kaum m=2 aufprägt (mit C = 1 wahr, mit echtem C nicht). F2 wäre „nicht entscheidbar“
    gewesen, obwohl ΔZ_2 = 1207 über allen 1000 H0-Kontrollen liegt (181 ± 122). **Änderung v0.9.4 (20.11., nach
    Inspektion von Hälfte A, Entscheidung der Projektleitung):** Das Tor prüft jetzt gegen Rausch-Mocks (C = 1).
    Ergebnis auf Hälfte A: max Z_2 = 4468 gegen 99-%-Quantil 17, Tor passiert; Power mit Tor je Mock unverändert
    (1,00 / 0,01 / 0,01 bei 50 / 200 / 400 Myr), weil jeder Power-Mock das Tor passiert. Ehrliche Einordnung: Bei
    N ≈ 266 000 ist dieses Tor fast trivial; es fängt nur ein zu kleines Fenster ab (Rauschen), nicht den
    Auswahlabdruck. Gegen den Auswahlabdruck schützt allein ΔZ_2 gegen F2-H0 (mit kalibriertem statischem Term).
11. *Ergänzt 24.11. (v0.9.6, Hälfte A, erster Lauf von `scripts/53_spiral_variants.py`; keine Regeländerung):*
    **F2 fällt auf Hälfte A durch die Vorzeichenregel von Abschnitt 5, F1 nicht.** ΔZ_2 = 1207 (V0), 1307 (V1),
    1302 (V2), 1165 (V3), 503 / 586 (V4a/b), **−88 (V5a Nord)** / 1245 (V5b Süd). F1: b = 98 (V0), 95, 81, 121,
    66 / 137 Myr/kpc (V1, V2, V3, V4a/b), Theil-Sen 28–71, alle > 0. σ_syst (halbe Spannweite V0–V3): b 20, ΔZ_2 71.
    **Methodische Schwäche von V5 bei F2:** Ein Nord/Süd-Schnitt ist ein Schnitt auf einen θ_z-Halbkreis, und dort sind
    e^{iθ} und e^{2iθ} nicht orthogonal (∫₀^π e^{−iθ} dθ = −2i). Die m=1-Spirale sickert in Z_2. Mocks auf den Sternen des
    F2-Fensters (C = 1, 30–40 Ziehungen): reine m=1-Spirale wie gemessen (a = 0,085, t = 80 Myr), kein m=2 → ΔZ_2 =
    +104 ± 24 (Nord) und +96 ± 18 (Süd), voll +0,5 ± 4; mit zusätzlich windendem m=2 (a = 0,183, t = 50 Myr) verschiebt
    der Kreuzterm Nord und Süd gegenläufig (1471 ± 86 gegen 2041 ± 86; ohne m=1 1658 / 1656). In den Daten liegen Nord
    und Süd ±666 um ihr Mittel, mehr als dieses einfache Modell (±285), das die Daten auch insgesamt nicht trifft
    (ΔZ_2 3314 statt 1207). **Ob der Nord/Süd-Unterschied Leck oder Physik ist, ist offen.** Gesichert ist nur: V5
    prüft für F2 nicht allein die Robustheit gegen Nord/Süd-Auswahl, sondern mischt m=1 ein. Die Regel bleibt bis zu
    einer dokumentierten Entscheidung, wie registriert; jede Änderung daran wäre eine Änderung nach Ansicht von Hälfte A,
    die ein F2-JA leichter macht, und ist als solche zu kennzeichnen.
    **Entscheidung der Projektleitung vom 24.11. (v0.9.8, nach Ansicht von Hälfte A): Die Regel bleibt wie registriert.**
    V5a/b zählen bei F2 zur Vorzeichenregel. Ein leckkorrigierter Wert wird nur als Diagnose S6 (Abschnitt 7)
    berichtet. Damit bleibt F2 auf Hälfte A „nicht entscheidbar“. Der Preis: Ein reines m=1-Leck kann in DR4 ein F2-JA
    verhindern, nie eines erzeugen. Die Regel ist also streng, aber nicht nachträglich zugunsten von JA verschoben.
    S6 auf Hälfte A (v0.9.9): ohne m=1-Leck V5a −68 ± 223 (roh −88 ± 149), V5b 1024 ± 262 (roh 1245 ± 113), ± =
    Bootstrap. Das m=1-Leck erklärt den Nord/Süd-Unterschied damit nicht; offen bleiben ein m=3-Leck, eine
    Nord/Süd-Selektion und echte Physik.
12. *Ergänzt 24.11. (Hälfte A, V0, echtes C; `scripts/54_h0_calibration.py` auf den gecachten H0-Stufen von 50, keine
    Sterndaten; Kriterium vor dem ersten Lauf im Skriptkopf festgelegt; keine Regeländerung):* **F1 hält α unter seiner
    eigenen Null, aber deutlich konservativ.** Jeder der 1000 F1-H0-Mocks (ein Alter t0 in allen Ringen) wird wie Daten
    behandelt: p_perm aus seinen eigenen 10 000 Ring-Permutationen, p_H0 leave-one-out gegen die anderen 999, p_F1 =
    max. Anteil p_F1 ≤ 0,025: 0 von 1000 (Kriterium ≤ 0,035 erfüllt); auch bei α = 0,1 ist es 0. Ursache: t̂ hat unter
    H0 je Ring einen festen Versatz gegen t0 (−11,9 bis +8,0 Myr, Rauschen je Ring nur 2–8 Myr), also sind die t̂ nicht
    austauschbar. Das Muster ergibt b = −2,4 ± 1,6, die Permutationsnull streut ±3,4 um 0, und p_perm liegt meist bei
    0,6–0,9. Folge: p_perm allein ist hier zu streng; die Schranke setzt p_H0, das diese Versätze mitmodelliert (deshalb
    das Maximum). Der Versatz von −2,4 Myr/kpc ist gegen das gemessene b = 98 vernachlässigbar. p_H0 und p_F2 (leave-one-out)
    sind durch Austauschbarkeit exakt gleichverteilt; das prüft nur den Code. **Nicht geprüft:** eine Neukalibrierung
    des H0-Rezepts (t0, Ringamplituden, stationärer m=2-Term) auf Pseudodaten, und andere Nullformen (etwa t0 je Ring
    verschieden). Die Größe von F2 unter H0 ist damit nicht belegt, nur die Rangrechnung.
