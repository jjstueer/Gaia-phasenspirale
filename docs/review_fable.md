# Wissenschaftliches Review – Stand 16.11.2026

Grundlage: vier fokussierte Reviews (Belegkette, Statistik, Phasenspirale, Datenbasis), je nur mit den
zugewiesenen Dateien, plus Flowchart-Inhalt (`docs/flowchart/content.json`), Archiv-Index und Projektnotizen.
Kein Code wurde neu gelesen oder gerechnet. Zahlen stammen aus `outputs/43_step26_summary.csv` und den
Logs der Code-Bereinigung vom selben Tag.

**Gesamturteil:** Das Projekt ist methodisch ehrlicher geworden (Kalibrierung, Rücknahme der AF06-8σ),
hat aber **noch kein neues astrophysikalisches Ergebnis**. Alles Astrophysikalische ist Reproduktion
bekannter Literatur. Neu sind bisher nur methodische Befunde. Das Hauptziel, die Phasenspirale, ist
der am wenigsten entwickelte Teil, und der vorhandene Zeitansatz (09) ist im Prinzip falsch.

---

## A. Vor DR4 beheben (bis 2.12.2026)

| # | Problem | Erklärung | Betroffen | Fix |
|---|---|---|---|---|
| 1 | **Die Zeitbestimmung der Spirale ist prinzipiell falsch** | 09 leitet eine Zeit aus ω_z = σ_vz/σ_z und einer absoluten Phase ab. Die absolute Phase trägt keine Zeitinformation (mod 2π, unbekannte Startphase). Zeit kommt nur aus der *differentiellen* Aufwicklung θ_z(J_z) = θ₀ + Ω_z(J_z)·t. σ_vz/σ_z ist kein Frequenzmaß: Der Wechsel von Std zu MAD verschob T_z von 87 auf 74 Mio. Jahre. | Spirale (Hauptziel) | Wirkungs-Winkel-Koordinaten (J_z, θ_z, Ω_z) aus McMillan17 via galpy. Zeit aus der Steigung dθ/dΩ_z entlang des Spiralkamms. |
| 2 | **Die Asymmetrie-Karte sieht nur die Hälfte der Physik** | A(z,v_z) = Daten minus Punktspiegelung behält nur ungerade (einarmige, „bending“) Moden. Zweiarmige „breathing“-Spiralen (Hunt+22, bei kleinem L_z) heben sich exakt weg. Gerade diese trennen innere Ursachen (Balken, Spiralarme) von äußeren. Außerdem reagiert A in erster Ordnung auf Fehler in z_sun (~5 pc ⇒ 1,5–5 % Asymmetrie) und W_sun (0,3–0,5 km/s) – so groß wie die Spirale selbst. | Spirale | Dichte in (√J_z, θ_z) relativ zum θ_z-Mittel, Fourier-Moden m=1 und m=2. (z₀, v_z0) je Teilprobe fitten statt fest annehmen. |
| 3 | **Alle Orte werden zusammengeworfen** | Der 500-pc-Zylinder mischt Führungsradien. Phase und Steigung der Spirale hängen von L_z und Azimut ab (Hunt+22, Antoja+23, Alinder+23). Stapeln verwischt sie und mittelt die Zeit. | Spirale | In L_z-Ringen (ΔR_g ≈ 0,2–0,3 kpc) arbeiten, mit DR4 zusätzlich in Azimut-Sektoren. |
| 4 | **Die Farbtrennung ist keine Alterstrennung** | Der bp_rp-Median trennt in einer RVS-begrenzten Probe Zwerge/Abzweigpunkt von Riesen, dazu Rötung. Auch die Erwartung im Flowchart ist falsch: Alle Sterne, die beim Stoß existierten, wurden gleichzeitig gestoßen. Kalte Populationen zeigen schärfere Spiralen wegen ihrer engen J_z-Verteilung, nicht wegen kürzerer Zeit. | Spirale (Population) | XP-Metallizitäten (Andrae+23) oder Alter für Abzweigpunkt-/Unterriesen-Sterne. Die Begründung im Flowchart korrigieren. |
| 5 | **Für zentrale Korrekturen fehlen Spalten** | Die Abfrage holt keine Eingaben für Parallaxen-Nullpunkt (`nu_eff_used_in_astrometry`, `pseudocolour`, `ecl_lat`, `astrometric_params_solved`), RV-Korrekturen (`grvs_mag`, `rv_template_teff`) und die RVS-Auswahlfunktion (`phot_rp_mean_mag`). | alle | Ergänzende Abfrage, per source_id angehängt. Das ist Voraussetzung für die Punkte 6–7. |
| 6 | **Keine Nullpunkt-Korrektur, S/N > 5 im Halo** | Im 500-pc-Raum ≤ 1–2 % (unkritisch). Bei 2–3 kpc werden Entfernungen um 4–10 % überschätzt. Das verschiebt Halo-Energien um einige 10³ km²/s², so viel wie der Abstand zwischen Trümmergruppen. | Halo-Energien, weite Probe | Lindegren-Nullpunkt (`gaiadr3-zeropoint`), S/N > 10 für Halo-Arbeit, Bailer-Jones-Distanzen nur als Gegenprobe. |
| 7 | **RVS-Auswahlfunktion nicht modelliert** | Bei großem \|z\| dominieren Riesen. Nord-Süd-Unterschiede in Extinktion und Gedränge erzeugen z-ungerade Reste im Prozentbereich, also eine Scheinspirale. Die Gewichte hängen nur von r_cyl ab und korrigieren keinen z- oder farbabhängigen Verlust. | Spirale, Populationen, Chemie | Billiger Test zuerst: Nord-/Süd-Hälften und Teilproben mit fester absoluter Helligkeit. Danach `gaiaunlimited` (RVS-Auswahlfunktion, Castro-Ginard+23). |
| 8 | **Die Kalibrierung ist ein Ranking, kein kalibrierter Test** | Kontrollfenster sind echte Daten mit eigener Struktur, keine Nullprobe. Bei n = 30 bedeutet p ≈ 0,03 nur „über allen 30 Kontrollen“. Dichte allein ist die falsche Nuisance-Größe, weil Wavelets auf Krümmung reagieren. „Nachgewiesen“ (95-%-Perzentil, interpoliert) und p sind nicht konsistent definiert. | Bewegungsgruppen, AF06 | Siehe Punkt 11. Vor DR4 nötig ist nur der Teil für den einen vorab registrierten AF06-Test. |
| 9 | **Überaussagen im Flowchart** | „AF06 mit rund 8σ“ (mW1), „Hercules mit 32σ“ (mL2), „alle drei Werkzeuge finden dieselben Gruppen“ (rL), „GES [M/H] ≈ −1“ (rH), „vor dem Rechnen festgeschrieben“ (nWL). Details in `docs/claims_ledger.md`. | Außendarstellung | `content.json` korrigieren, bevor das PDF an Dritte geht. |
| 10 | **Kein Versionsstand, kein dauerhafter Ordner** | Ohne git lässt sich eine Vorab-Registrierung nicht belegen (kein Zeitstempel, kein Hash). Der Arbeitsordner verschwindet mit der Sitzung. | alles | Projekt in einen echten Ordner verschieben, `git init`, Registrierungsdokument vor dem 2.12. committen. |

## B. Später (nach DR4 oder vor einer Veröffentlichung)

| # | Problem | Erklärung | Betroffen | Fix |
|---|---|---|---|---|
| 11 | Statistik publikationsreif machen | Methode bisher: p aus dem Rang gegen Kontrollen, Injektion nur als Erwartungswert, eine 95-%-Grenze, die bei Abwärtsschwankung 0 wird, 48 korrelierte Tests ohne Mehrfachtest-Korrektur. | Bewegungsgruppen | (a) Eine Primärmethode benennen (Wavelet lokal, alle Sterne), Rest als Konsistenzchecks. (b) Parametrischer Bootstrap: glattes Modell, ≥ 2000 Poisson-Realisierungen durch dieselbe Pipeline; echte Kontrollen nur zur Validierung. (c) Krümmung des glatten Modells abziehen. (d) Holm oder Benjamini-Hochberg über die Fenster. (e) Poisson-Injektionen (≥ 100 je f), f bei 50 % und 95 % Power angeben. (f) CLs-Obergrenzen für alle Fenster. (g) `detected` ⇔ p ≤ α. |
| 12 | Der Misch-Test ist ein Unschärfefilter, kein physikalisches Null | Er erhält beide Randverteilungen exakt und alles breiter als ~15 km/s. Rücken bei fast konstantem v_φ (Hercules, Sirius, Hyaden-Bögen) landen im Null. Signal kontaminiert sein eigenes Null. Er ist nicht unabhängig vom Wavelet. | Bewegungsgruppen | Nur noch als Konsistenzcheck mit benannter Blindheit verwenden. Nicht als zweiten Beweis zählen. |
| 13 | Halo-Chemie mit GSP-Spec allein | [α/Fe] metallarmer Sterne aus GSP-Spec ist nicht belastbar. Die GES-α-Armut verschwand nach Kalibrierung. Das Helmi-α (−0,2 dex) beruht auf 10–13 Sternen gegen eine extrapolierte Scheibenreferenz. | Halo | Einfrieren. Später APOGEE/GALAH mit N ≥ 50 je Gruppe, Referenz = Halo-Feldsterne gleicher [M/H]. |
| 14 | Galpy-Vorzeichen und Frames | Projekt: v_φ < 0 prograd. galpy: linkshändig, positiv prograd. R0 8,122 vs. 8,21 kpc ist dagegen kosmetisch (ΔΦ ≈ 600 km²/s²). | Halo-Energien, künftig Spirale | Einmal mit einem Testobjekt (Sonne, Kreisbahn) prüfen und im Code festhalten. Bei Punkt 1 zwingend. |
| 15 | Keine Fehlerfortpflanzung | Kein Monte Carlo über Astrometrie- und RV-Fehler. RV-Fehler in DR3 sind unterschätzt (Babusiaux+23). | alle Endzahlen | Monte-Carlo-Ziehungen in der DR4-Pipeline. |
| 16 | `_common.py` behauptet, die Sonnenbewegung werde in 11 explizit übergeben | Das stimmt nicht. 11 nutzt die astropy-Defaults, die gleich sind, aber versionsabhängig. | alle | `galcen_v_sun` in 11 festschreiben, wenn 11 für DR4 ohnehin angepasst wird. |

## Was gut ist (behalten)
- Die Kalibrierung mit eingesetzten Test-Gruppen hat zwei echte Fehler aufgedeckt: die AF06-8σ und die GES-α-Armut als Kalibrierartefakt. Diese Denkweise trägt das Projekt.
- Die Dead-End-Disziplin mit `archive/` und Begründung je Sackgasse.
- Gemeinsamer Code in `_common.py`. Die Ausgaben tragen jetzt die Nummer ihres Skripts.
