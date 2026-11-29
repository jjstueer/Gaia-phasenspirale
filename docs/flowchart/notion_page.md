<callout icon="🌌" color="blue_bg">
	**Die Idee in drei Sätzen**
	1. Ein Stoß hat vor einigen hundert Millionen Jahren viele Scheibensterne gleichzeitig vertikal angeschubst; weil Sterne mit großem Ausschlag langsamer pendeln, hat sich das Muster in Höhe gegen Vertikalgeschwindigkeit zu einer Spirale aufgewickelt.
	2. Das Projekt stellt der Spirale zwei feste Fragen: Wird die gemessene Wickelzeit mit dem Bahnradius größer (F1), und wickelt sich auch die zweiarmige Mode auf (F2)?
	3. Fragen, Statistik und Schwellen werden vor dem DR4-Release eingefroren und dann an Sternen geprüft, die in DR3 keine Radialgeschwindigkeit hatten. Das ist ein Replikations- und Methodentest, keine neue Astrophysik.
</callout>

*Zwei feste Fragen an die Spirale, kalibriert an Mock-Sternen, getestet an Sternen, die erst DR4 mit Geschwindigkeit liefert*

## Der Weg von den Daten zu den Ergebnissen

Von oben nach unten: Daten, Pendelgrößen, eine gemeinsame Statistik, dann die zwei Fragen F1 und F2 mit ihrer Kalibrierung, danach Registrierung, Generalprobe und DR4-Test. Die rechte Spalte fasst die eingefrorenen früheren Spuren zusammen. Sie sind abgeschlossen und laufen nicht weiter; ihre wichtigste Lehre (keine Signifikanz ohne kalibrierte Null) steckt in der Kalibrierung. Gestrichelte Kästen sind noch zu tun. Kästen mit dicker Linie sind Zwischenergebnisse auf DR3-Hälfte A, der Suchmenge; sie sind keine Bestätigung. Die Zahl vor jedem Kasten verweist auf die Erklärung auf den folgenden Seiten. Der rot umrandete Kasten mit dem Schild „Hier arbeite ich gerade“ zeigt, woran gerade gearbeitet wird; er wird bei jedem Arbeitsschritt nachgeführt. Die Nummern verweisen auf die Erklärungen weiter unten.

```mermaid
flowchart TB
  classDef S fill:#eef1f5,stroke:#4a5a6e,color:#142030,stroke-width:1.5px
  classDef Snext fill:#ffffff,stroke:#4a5a6e,color:#142030,stroke-width:1.5px,stroke-dasharray:5 4
  classDef Sres fill:#eef1f5,stroke:#4a5a6e,color:#142030,stroke-width:3px
  classDef A fill:#e3f4f1,stroke:#0d7a70,color:#142030,stroke-width:1.5px
  classDef Anext fill:#ffffff,stroke:#0d7a70,color:#142030,stroke-width:1.5px,stroke-dasharray:5 4
  classDef Ares fill:#e3f4f1,stroke:#0d7a70,color:#142030,stroke-width:3px
  classDef W fill:#ecebfd,stroke:#4c47d9,color:#142030,stroke-width:1.5px
  classDef Wnext fill:#ffffff,stroke:#4c47d9,color:#142030,stroke-width:1.5px,stroke-dasharray:5 4
  classDef Wres fill:#ecebfd,stroke:#4c47d9,color:#142030,stroke-width:3px
  classDef L fill:#fbefe1,stroke:#a95807,color:#142030,stroke-width:1.5px
  classDef Lnext fill:#ffffff,stroke:#a95807,color:#142030,stroke-width:1.5px,stroke-dasharray:5 4
  classDef Lres fill:#fbefe1,stroke:#a95807,color:#142030,stroke-width:3px
  classDef H fill:#fbe6ef,stroke:#b5195b,color:#142030,stroke-width:1.5px
  classDef Hnext fill:#ffffff,stroke:#b5195b,color:#142030,stroke-width:1.5px,stroke-dasharray:5 4
  classDef Hres fill:#fbe6ef,stroke:#b5195b,color:#142030,stroke-width:3px
  gaia["<b>1 · Gaia DR3 · Sterne mit Radialgeschwindigkeit im Zylinder um die Sonne</b><br/>r_cyl ≤ 1 kpc, |z| ≤ 1,5 kpc · nach source_id-Hash in Hälfte A (Suche) und B (Generalprobe) geteilt"]
  aa["<b>2 · Pendelgrößen J_z, θ_z, Ω_z</b><br/>vertikale Näherung im McMillan17-Potenzial · sortiert nach Drehimpuls L_z"]
  zm["<b>3 · Wickelstatistik Z_m(t)</b><br/>jeden Stern um die Zeit t zurückdrehen · echtes Wickeln bricht die Zeitsymmetrie"]
  subgraph TA["Frage F1: Wickelzeit gegen Radius (m = 1)"]
    direction TB
    qF1["<b>4 · Steigt die Wickelzeit mit dem Radius?</b><br/>Steigung b von t̂ gegen R_g* über 12 L_z-Ringe, 7–10 kpc"]
    nullF1["<b>5 · Zwei Nullen für F1</b><br/>H0-Mocks und Permutation der Ringe · p_F1 = max(p_H0, p_perm)"]
    aF1["<b>6 · Hälfte A: b ≈ 98 Myr/kpc</b><br/>Suchmenge, echte Auswahlkarte · Theil-Sen 49 · über allen 1000 Kontrollen"]
  end
  subgraph TW["Frage F2: Wickelt die zweiarmige Mode? (m = 2)"]
    direction TB
    qF2["<b>7 · Wickelt die zweiarmige Mode?</b><br/>ein festes Fenster L_z 1350–1550 kpc km/s · ΔZ₂"]
    nullF2["<b>8 · Null für F2</b><br/>H0-Mocks: ein stationäres Muster gibt ΔZ₂ ≈ 0"]
    aF2["<b>9 · Hälfte A: ΔZ₂ über allen Mocks</b><br/>Suchmenge, echte Auswahlkarte · t̂₂ ≈ 50 Myr · Tor neu gegen Rauschen"]
  end
  subgraph TL["Kalibrierung: Auswahl, Mocks, Power"]
    direction TB
    selmap["<b>10 · Auswahlkarte C</b><br/>Anteil der Sterne mit RV je Himmelspixel und G-Bin"]
    mocks["<b>11 · Mock-Sterne</b><br/>phasengemischt (Null H0) und mit eingesetzter Spirale (Power)"]
    power["<b>12 · Power</b><br/>F1: b = 50 und 100 Myr/kpc → 1,00 · F2: 1,00 bei 50 Myr, 0,01 bei 200 und 400 Myr"]
  end
  subgraph TH["Eingefrorene Spuren (abgeschlossen)"]
    direction TB
    frozenGroups["<b>19 · Bewegungsgruppen, lokal und weit</b><br/>Reproduktion: Hercules, Sirius, Hyaden, Plejaden"]
    frozenHalo["<b>20 · Halo-Trümmer</b><br/>GES-Kinematik reproduziert · α-Armut war ein Kalibrierartefakt"]
    lessons["<b>21 · Lehre: erst die Null, dann die Zahl</b><br/>8σ (AF06) und 32σ (Hercules) zurückgenommen"]
  end
  prereg["<b>15 · Vorab-Registrierung einfrieren · 1.12., 18:00</b><br/>v0.9.11 steht · Abschnitt 9 vollständig · DR4-Datenmodell-Entwurf eingearbeitet (5p/6p-Filter, Spaltennamen) · Export-Skript geprüft · offen: öffentlicher Name, Push durch Projektleitung"]
  hardening["<b>13 · DR4-Pfad trocken getestet und gehärtet</b><br/>Probelauf mit Fake-Release · keine stillen Ausfälle · Caches mit Fingerabdruck · Runbook"]
  probe["<b>14 · Generalprobe auf DR3-Hälfte B · 29.11.</b><br/>eine Auswertung mit der fertigen Pipeline, echte Auswahlkarte"]
  dr4["<b>16 · DR4 · 2.12.: Test an den Neusternen</b><br/>Sterne mit Radialgeschwindigkeit in DR4, aber nicht in DR3 · Auswertung 12.–14.12."]
  out["<b>17 · Einseitiger Bericht · 19.–21.12.</b><br/>Ja = Replikation; Nein und „nicht entscheidbar“ werden genauso berichtet"]
  nottested["<b>18 · Was hier nicht behauptet wird</b><br/>kein Stoßdatum, keine Scheibenmasse, nicht „ein oder viele Stöße“"]
  gaia --> aa
  aa --> zm
  zm --> qF1
  zm --> qF2
  gaia -.->|"Archivzählung"| selmap
  selmap --> mocks
  qF1 --> nullF1
  qF2 --> nullF2
  mocks -.->|"H0 für F1 und F2"| nullF2
  mocks --> power
  nullF1 --> aF1
  nullF2 --> aF2
  aF1 --> probe
  aF2 --> probe
  power --> probe
  hardening --> probe
  probe --> prereg
  prereg --> dr4
  dr4 --> out
  frozenGroups --> frozenHalo
  frozenHalo --> lessons
  lessons -.->|"kalibrierte Null"| selmap
  class gaia S
  class aa S
  class zm S
  class qF1 A
  class qF2 W
  class selmap L
  class mocks L
  class nullF1 A
  class nullF2 W
  class power L
  class aF1 Ares
  class aF2 Wres
  class prereg Snext
  class hardening Snext
  class probe Snext
  class dr4 Snext
  class out Sres
  class nottested S
  class frozenGroups H
  class frozenHalo H
  class lessons H
```

> **▶ Hier arbeite ich gerade** (aktualisiert 29.11.2026, 03:06): DR4-Pfad trocken getestet und gehärtet – Regressionslauf Fake-DR4 45→55: bit-gleich mit 24.11.; wartet auf --name für das Einfrieren

## Die Schritte im Einzelnen

### Gemeinsamer Weg

<details>
<summary>1 · Gaia DR3 · Sterne mit Radialgeschwindigkeit im Zylinder um die Sonne</summary>
	*r_cyl ≤ 1 kpc, |z| ≤ 1,5 kpc · nach source_id-Hash in Hälfte A (Suche) und B (Generalprobe) geteilt*
	**Warum dieser Schritt?** Für die Spirale braucht man Höhe z und Vertikalgeschwindigkeit v_z jedes Sterns, also das volle 6D-Bild. Das gibt es nur für Sterne, deren Radialgeschwindigkeit Gaia gemessen hat. Ein Zylinder statt einer Kugel um die Sonne ist Pflicht: Eine Kugel reicht wegen z_sun ≈ 21 pc nach oben und unten verschieden tief und erzeugt eine falsche Oben-unten-Asymmetrie.
	**Was genau passiert:** Schnitte: Parallaxe mindestens 10-mal größer als ihr Fehler, RUWE < 1,4, Fehler der Radialgeschwindigkeit ≤ 5 km/s, Entfernung als 1/Parallaxe. Die Sterne werden per Hash ihrer Gaia-Kennung mit festem Seed in zwei Hälften geteilt. In Hälfte A wird entwickelt und gesucht. Hälfte B wird genau einmal, am 29.11., mit der eingefrorenen Pipeline ausgewertet.
</details>

<details>
<summary>2 · Pendelgrößen J_z, θ_z, Ω_z</summary>
	*vertikale Näherung im McMillan17-Potenzial · sortiert nach Drehimpuls L_z*
	**Warum dieser Schritt?** Jeder Stern pendelt durch die Mittelebene. Statt Höhe und Geschwindigkeit beschreibt man das Pendeln durch seine Amplitude (Wirkung J_z), seine Phase (Winkel θ_z) und seine Frequenz Ω_z. Eine aufgewickelte Spirale heißt dann einfach: Die Phase hängt von der Frequenz ab. Das Spielzeugbild zeigt, wie ein Stoß im Phasenraum sichtbar bleibt, während er sich in der Höhe allein wegmittelt.
	**Was genau passiert:** J_z, θ_z und Ω_z werden im eindimensionalen Vertikalpotenzial Φ(R, z) − Φ(R, 0) am momentanen Radius berechnet (Skript 46). Das ist eine Näherung; Staeckel-Wirkungen sind eine spätere Systematik-Prüfung, weil die galpy-C-Erweiterung hier nicht lädt. Nach L_z wird sortiert, weil Sterne mit verschiedenem Drehimpuls auf verschiedenen Radien kreisen und verschieden schnell pendeln.
</details>

<details>
<summary>3 · Wickelstatistik Z_m(t)</summary>
	*jeden Stern um die Zeit t zurückdrehen · echtes Wickeln bricht die Zeitsymmetrie*
	**Warum dieser Schritt?** Man braucht eine Zahl, die misst, wie gut sich die Sterne zu einer Spirale ordnen, ohne ein Spiralmodell anzupassen.
	**Was genau passiert:** Z_m(t) = (2/N)·|Σ exp[i·m·(θ_z − Ω_z·t)]|² auf t = −1500 … +1500 Myr. Eine Spirale, die sich seit t_w aufwickelt, gibt ein Maximum bei t = t_w. Zentral: Ein Muster, dessen Phase nicht von Ω_z abhängt (stationäres Muster, Auswahleffekt, falsches z_sun), ergibt ein Z_m(t), das in t exakt gerade ist. Nur echtes Wickeln erzeugt einen ungeraden Anteil Z_m(t) − Z_m(−t). Der Bereich t < 0 ist damit eine eingebaute Kontrolle. Bild: Hälfte A, je L_z-Ring.
</details>

### Frage F1: Wickelzeit gegen Radius (m = 1)

<details>
<summary>4 · Steigt die Wickelzeit mit dem Radius?</summary>
	*Steigung b von t̂ gegen R_g* über 12 L_z-Ringe, 7–10 kpc*
	**Warum dieser Schritt?** Mehrere DR3-Arbeiten finden, dass die gemessene Wickelzeit nach außen größer wird (etwa +100 bis +225 Myr/kpc). F1 fragt, ob sich diese Richtung an neuen Sternen wiederholt. Ein Ja ist eine Replikation. Es sagt nicht, ob es ein oder mehrere Stöße waren: Die Selbstgravitation der Scheibe verzögert das Aufwickeln radiusabhängig, deshalb ist t_wind ein verzerrter kinematischer Schätzer und kein Ereignisdatum.
	**Was genau passiert:** Je Ring: t̂ = Maximum des ungeraden Anteils von Z_1 auf 100–1500 Myr. Ring gültig bei genug Sternen und einem Signal über dem 99-%-Quantil der Mocks. b = gewichtete Regression von t̂ gegen die Ringmitte (Gewicht = Sternzahl); Theil-Sen als Gegenprobe. Kleinster interessierender Effekt: 50 Myr/kpc.
</details>

<details>
<summary>5 · Zwei Nullen für F1</summary>
	*H0-Mocks und Permutation der Ringe · p_F1 = max(p_H0, p_perm)*
	**Warum dieser Schritt?** Die H0-Mocks verwerfen nur „eine einzige Wickelzeit für alle Ringe“. Sie sagen nicht, ob t̂ mit dem Radius wächst oder nur von Ring zu Ring streut. Deshalb gibt es seit v0.9.2 eine zweite Null.
	**Was genau passiert:** Die t̂ werden über die gültigen Ringe vertauscht, Ringmitten und Gewichte bleiben fest (10⁵ Permutationen). F1 zählt nur als signifikant, wenn beide Nullen verworfen werden. Diese Regel wurde nach Ansicht von Hälfte A eingeführt und ist so gekennzeichnet; sie macht ein Ja nur schwerer.
</details>

<details>
<summary>6 · Hälfte A: b ≈ 98 Myr/kpc · Ergebnis</summary>
	*Suchmenge, echte Auswahlkarte · Theil-Sen 49 · über allen 1000 Kontrollen*
	**Warum dieser Schritt?** Hälfte A dient der Entwicklung. Ihr Ergebnis ist keine Bestätigung: Es stammt aus denselben DR3-Sternen wie die Literatur, und die Regeln wurden teils nach Ansicht dieser Daten geschrieben.
	**Was genau passiert:** Volllauf: gewichtete Steigung 97,6 Myr/kpc, Theil-Sen 49,3 Myr/kpc. Der Faktor 2 zeigt, wie stark einzelne Ringe ziehen: Die vier äußeren, kleinen Ringe liegen unter der Geraden. p_H0 = 0,001 ist der Boden bei 1000 Mocks, der Wert liegt also über allen 1000 Kontrollen; p_perm = 2·10⁻⁵ (10⁵ Permutationen). Das ist eine Reproduktion der Literaturrichtung, nicht mehr.
</details>

### Frage F2: Wickelt die zweiarmige Mode? (m = 2)

<details>
<summary>7 · Wickelt die zweiarmige Mode?</summary>
	*ein festes Fenster L_z 1350–1550 kpc km/s · ΔZ₂*
	**Warum dieser Schritt?** Neben der einarmigen Spirale gibt es lokal eine zweiarmige Mode (m = 2). Eine Arbeit sagt, sie rotiert wie die einarmige, ein Theoriepapier sagt, sie ist stationär. Einen direkten Test haben wir in der Literatur nicht gefunden. Das Fenster stammt aus der Literatur, nicht aus eigener Datensichtung.
	**Was genau passiert:** ΔZ₂ = maximaler ungerader Anteil von Z_2(t). Stationär (auch ein reines Auswahlmuster) heißt ΔZ₂ ≈ 0; Wickeln heißt ΔZ₂ > 0. F1 und F2 nutzen verschiedene Sterne.
</details>

<details>
<summary>8 · Null für F2</summary>
	*H0-Mocks: ein stationäres Muster gibt ΔZ₂ ≈ 0*
	**Warum dieser Schritt?** Wenn die zweiarmige Mode stationär ist oder nur aus der Auswahl kommt, darf ΔZ₂ nicht größer sein als in Mocks ohne Wickeln.
	**Was genau passiert:** p = Rang des gemessenen ΔZ₂ unter den H0-Mocks; der kleinste mögliche Wert ist 1/(n+1). F1 und F2 bilden eine Familie mit Holm-Korrektur (Schwellen 0,025, dann 0,05).
</details>

<details>
<summary>9 · Hälfte A: ΔZ₂ über allen Mocks · Ergebnis</summary>
	*Suchmenge, echte Auswahlkarte · t̂₂ ≈ 50 Myr · Tor neu gegen Rauschen*
	**Warum dieser Schritt?** Auf Hälfte A ist der ungerade Anteil der m = 2-Statistik größer als in allen H0-Mocks, auch mit echter Auswahlkarte und einem kalibrierten stationären Term. Das sieht nach Wickeln aus; auf der Suchmenge ist es aber nur ein Hinweis.
	**Was genau passiert:** ΔZ₂ = 1207 gegen 181 ± 122 in 1000 H0-Mocks; p = 0,001 ist der Boden, der Wert liegt über allen 1000 Kontrollen. Das alte Tor (m = 2 stärker als der Auswahlabdruck allein) war mit echter Karte unpassierbar, weil die Karte mehr m = 2 vorhersagt, als die Daten zeigen. Seit v0.9.4 (geändert nach Ansicht von Hälfte A) prüft das Tor nur noch gegen Rauschen; bei 266 000 Sternen ist es damit fast trivial. Gegen den Auswahlabdruck schützt allein ΔZ₂ gegen H0.
</details>

### Kalibrierung: Auswahl, Mocks, Power

<details>
<summary>10 · Auswahlkarte C</summary>
	*Anteil der Sterne mit RV je Himmelspixel und G-Bin*
	**Warum dieser Schritt?** Gaia misst Radialgeschwindigkeiten nicht für alle Sterne gleich: Der Anteil hängt von Helligkeit und Himmelsrichtung ab. Eine solche Auswahl kann Muster in (z, v_z) erzeugen. Die Mocks müssen dieselbe Auswahl erleiden wie die Daten, sonst kalibrieren sie die falsche Null.
	**Was genau passiert:** Zählung im Gaia-Archiv je HEALPix-Pixel (Stufe 5) und 0,5-mag-G-Bin: alle Sterne gegen Sterne mit RV und denselben Qualitätsschnitten (Skripte 48, 49). Dünn besetzte Zellen nehmen den Wert des Elternpixels. Stand 20.11.: fertig, alle 12 288 Pixel gezählt. Auffällig: Mit dieser Karte sagen die Mocks etwa doppelt so viel zweiarmiges Muster in der Mittelebene voraus, wie die Daten zeigen (0,315 gegen 0,148, gleiche Phase). Die Ursache ist offen (z. B. Extinktion längs z, farbabhängige RVS-Grenze).
</details>

<details>
<summary>11 · Mock-Sterne</summary>
	*phasengemischt (Null H0) und mit eingesetzter Spirale (Power)*
	**Warum dieser Schritt?** Ohne kalibrierte Null ist keine Zahl ein Beleg. Die Mocks zeigen, welche Werte die Statistik ohne Spirale annimmt und wie oft eine echte Spirale gefunden würde.
	**Was genau passiert:** Die echten Sterne behalten J_z, Ω_z und L_z; nur die Phase θ_z wird neu gewürfelt (H0), anschließend wird die Auswahlkarte C angewendet und dieselbe Pipeline läuft. Für die Power wird eine Spirale bekannter Wickelzeit eingesetzt. 1000 Mocks je Ring und Fenster, 200 je Power-Wert. Skript 50; das Bild zeigt den Volllauf auf Hälfte A mit echter Auswahlkarte.
</details>

<details>
<summary>12 · Power</summary>
	*F1: b = 50 und 100 Myr/kpc → 1,00 · F2: 1,00 bei 50 Myr, 0,01 bei 200 und 400 Myr*
	**Warum dieser Schritt?** Ein Nein ist nur informativ, wenn der Test ein Ja hätte finden können. Deshalb wird vorher gemessen, wie oft eingesetzte Spiralen erkannt werden.
	**Was genau passiert:** Volllauf auf Hälfte A mit echter Auswahlkarte, 200 Mocks je Wert, Schwelle 0,025. F1: Die Power-Mocks enthalten die zusätzliche Streuung zwischen den Ringen nicht, die Werte sind Obergrenzen; über b ≈ 120 Myr/kpc ist der Test nicht definiert (negatives Alter im innersten Ring). F2: Eine früh eingesetzte Mode (50 Myr) wird immer gefunden; eine späte, kleine Mode (200 oder 400 Myr) verschwindet unter dem stationären Muster. Für späte Moden ist F2 also blind, nicht negativ. Die Nein-Regel hängt deshalb nur an 50 Myr.
</details>

### Gemeinsamer Weg

<details>
<summary>13 · DR4-Pfad trocken getestet und gehärtet · nächster Schritt · ▶ Hier arbeite ich gerade</summary>
	*Probelauf mit Fake-Release · keine stillen Ausfälle · Caches mit Fingerabdruck · Runbook*
	**Warum dieser Schritt?** Am 2.12. bleibt keine Zeit, Fehler im Einlesen, in der Auswahlkarte oder in den Caches zu suchen. Ein Fehler, der still falsche Sterne oder alte Zwischenergebnisse durchlässt, würde den registrierten Test verfälschen, ohne dass es auffällt. Deshalb wird der ganze Weg vorher auf einem künstlichen Release durchgespielt.
	**Was genau passiert:** Release-agnostischer Einlesepfad (52) mit Neustern-Markierung: Ein Stern zählt nur als neu, wenn weder seine eigene Kennung noch ein Zuordnungspartner in der DR3-RV-Liste steht, und 45 bricht ab, wenn die Zuordnung für einen Stern gar nicht abgefragt wurde. Auswahlkarte (48/49) mit Zählern für Neusterne, Tabelle und Dienst aus der Config. Mock-Cache von 50 mit Fingerabdruck über Daten, Auswahlkarte, Mock-Zahl und Config; Vertikaltabellen an Potential und Gitter gebunden; --half ohne Default außerhalb von DR3. Ablauf am Release-Tag in docs/dr4_runbook.md. Getestet mit Fake-Config und synthetischen Tabellen, nie mit Hälfte B.
</details>

<details>
<summary>14 · Generalprobe auf DR3-Hälfte B · 29.11. · nächster Schritt</summary>
	*eine Auswertung mit der fertigen Pipeline, echte Auswahlkarte*
	**Warum dieser Schritt?** Bugs sollen vor dem Einfrieren auffallen, nicht an den DR4-Daten. Was die Probe aufdeckt, wird bis zum 1.12. behoben und dokumentiert.
	**Was genau passiert:** Hälfte B wird genau einmal ausgewertet. Das Ergebnis wird als „DR3-Generalprobe, gleiche Sterne wie die Literatur“ berichtet und ist keine unabhängige Bestätigung.
</details>

<details>
<summary>15 · Vorab-Registrierung einfrieren · 1.12., 18:00 · nächster Schritt</summary>
	*v0.9.11 steht · Abschnitt 9 vollständig · DR4-Datenmodell-Entwurf eingearbeitet (5p/6p-Filter, Spaltennamen) · Export-Skript geprüft · offen: öffentlicher Name, Push durch Projektleitung*
	**Warum dieser Schritt?** Wer erst schaut und dann Fenster und Schwellen setzt, findet fast immer etwas. Erst eine öffentlich datierte Festlegung vor dem Release macht den DR4-Test zu einem echten Test.
	**Was genau passiert:** docs/dr4_preregistration.md: Fragen, Statistik, Nullen, Holm-Familie, Power-Bedingung, Datenschnitte. Der eingefrorene Commit bekommt das Tag prereg-dr4-v1.0 und wird vor dem 2.12. öffentlich gepusht. Danach sind nur Spalten-Zuordnung und dokumentierte Bugfixes erlaubt; alles andere ist explorativ.
</details>

<details>
<summary>16 · DR4 · 2.12.: Test an den Neusternen · nächster Schritt</summary>
	*Sterne mit Radialgeschwindigkeit in DR4, aber nicht in DR3 · Auswertung 12.–14.12.*
	**Warum dieser Schritt?** Diese Sterne hat noch keine Spiralanalyse gesehen. Sie sind unabhängig von den DR3-Messungen, aber keine Zufallshälfte: lichtschwächer, mit größeren RV-Fehlern und eigener Auswahl.
	**Was genau passiert:** Download mit denselben Schnitten, neue Auswahlkarte, eingefrorene Pipeline. Reichen die Sterne nicht für die Power-Bedingung, lautet das Ergebnis „nicht entscheidbar“ und wird genau so berichtet.
</details>

<details>
<summary>17 · Einseitiger Bericht · 19.–21.12. · Ergebnis</summary>
	*Ja = Replikation; Nein und „nicht entscheidbar“ werden genauso berichtet*
	**Warum dieser Schritt?** Ziel ist ein kurzer, ehrlicher Bericht: was vorher festgelegt war, was herauskam, was es bedeutet und was nicht.
	**Was genau passiert:** Mit hoher Wahrscheinlichkeit erscheinen kurz nach DR4 Arbeiten etablierter Gruppen zum selben Thema. Der Wert dieses Projekts liegt im Verfahren (Registrierung vor dem Release, Test an Neusternen), nicht in einer Priorität.
</details>

<details>
<summary>18 · Was hier nicht behauptet wird</summary>
	*kein Stoßdatum, keine Scheibenmasse, nicht „ein oder viele Stöße“*
	**Warum dieser Schritt?** Die Wickelzeit im festen Potenzial ist wegen der Selbstgravitation der Scheibe kein Datum des Stoßes. Ob sie konstant ist oder steigt, unterscheidet nicht zwischen einem und mehreren Ereignissen.
	**Was genau passiert:** Ein Selbstgravitationsmodell wird nicht gebaut; die Scheibenmasse wird nicht bestimmt. Frühere Formulierungen wie „Zeit des Stoßes und Masse der Scheibe“ sind im Behauptungsbuch als widerlegt geführt.
</details>

### Eingefrorene Spuren (abgeschlossen)

<details>
<summary>19 · Bewegungsgruppen, lokal und weit</summary>
	*Reproduktion: Hercules, Sirius, Hyaden, Plejaden*
	**Warum dieser Schritt?** Diese Spur hat geprüft, ob die Methoden bekannte Strukturen wiederfinden. Das tun sie; Neues hat sie nicht gefunden.
	**Was genau passiert:** Die vier klassischen Gruppen liegen im Wavelet über allen ~30 Kontrollfenstern gleicher Sterndichte (lokal und im weiten L_z-Raum). Das Wavelet erkennt Gruppen ab 12–18 % der lokalen Sternzahl, der Misch-Test erst ab 36–80 % (methodisch). AF06/g1 ist nach Mehrfachtest kein Hinweis (p = 0,07 als einer von 48 Tests). Die Arcturus-Obergrenze ist nicht informativ. Eingefroren am 16.11.
</details>

<details>
<summary>20 · Halo-Trümmer</summary>
	*GES-Kinematik reproduziert · α-Armut war ein Kalibrierartefakt*
	**Warum dieser Schritt?** Diese Spur hat bekannte Verschmelzungsreste (Gaia-Enceladus, Helmi-Ströme, Sequoia/Thamnos) über ihre Bahnen ausgewählt.
	**Was genau passiert:** Gaia-Enceladus: Anisotropie β ≈ 0,84 (Literatur 0,86; Hinweis, die Auswahl baut β teilweise ein). Die scheinbare α-Armut verschwand nach der DPAC-Kalibrierung. Helmi-α bleibt bei 10–13 Sternen offen. Für metallarme Sterne braucht es APOGEE oder GALAH. Eingefroren am 16.11.
</details>

<details>
<summary>21 · Lehre: erst die Null, dann die Zahl</summary>
	*8σ (AF06) und 32σ (Hercules) zurückgenommen*
	**Warum dieser Schritt?** Die eingefrorenen Spuren haben zwei Fehler gezeigt, die jetzt die Phasenspirale schützen.
	**Was genau passiert:** Erstens: Rohe Poisson- oder Wavelet-„σ“ sind keine Signifikanz; erst der Vergleich mit Kontrollen oder Mocks ist eine. Zweitens: Fenster, die nach Sichtung der Daten festgelegt werden, sind nicht vorab registriert. Beides ist in die Mocks und die Registrierung eingeflossen.
</details>

## Offene Fragen

Zu diesen Fragen wäre ich für Hinweise, Literatur oder Kritik dankbar – gern direkt als Kommentar auf dieser Seite.

1. Power-Mocks: Die Streuung von t̂ zwischen den Ringen (≈ 58 Myr auf Hälfte A) fehlt in den eingesetzten Spiralen. Wie baut man sie realistisch ein, ohne die Daten der Suchmenge in die Power zu kopieren?

2. F1 bei steilem Anstieg: Für b = 225 Myr/kpc fällt die Power auf 0, weil die eingesetzten Zeiten an die Fenstergrenze stoßen. Sollte das Bezugsalter aus der Literatur (≈ 480 Myr bei 8,5 kpc) statt aus den eigenen Daten kommen?

3. F2: Auf Hälfte A ist die zweiarmige Mode bei t = 0 kräftig (A₂ ≈ 0,15) und ΔZ₂ groß. Wie stark kann eine J_z-abhängige Auswahl einen ungeraden Anteil vortäuschen, und reicht die empirische Auswahlkarte, um das auszuschließen?

4. Neusterne: Wie viele DR4-Sterne ohne DR3-Radialgeschwindigkeit überleben σ_RV ≤ 5 km/s im 1-kpc-Zylinder? Gibt es eine offizielle Prognose der DR4-RVS-Grenzhelligkeit?

5. Systematik: Wie groß ist der Unterschied zwischen vertikaler Näherung und Staeckel-Wirkungen für t̂ in den äußeren Ringen?
