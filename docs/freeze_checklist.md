# Einfrieren und öffentlicher Zeitstempel (bis Di 01.12.2026, 18:00 MEZ)

Stand 29.11.2026. Die Regeln stehen in `docs/dr4_preregistration.md`. Diese Liste regelt nur den Ablauf.

**Warum ein Schnappschuss statt der Historie.** Das interne Repository enthält private Notizen. Außerdem trägt jeder
der rund 70 Commits die private Autor-E-Mail. Öffentlich wird deshalb ein sauberer Schnappschuss des eingefrorenen
Commits (`scripts/56_freeze_export.py`). Sein `EXPORT_MANIFEST.txt` nennt den internen Commit- und Tree-Hash und
den SHA-256 jeder exportierten Datei. So lässt sich der Schnappschuss später gegen das interne Repository prüfen.
Der öffentliche Zeitstempel ist der Push mit Tag `prereg-dr4-v1.0` vor dem 02.12.

## Ablauf

| # | Schritt | Wer | Prüfung |
|---|---|---|---|
| 1 | Generalprobe Hälfte B berichtet und committet (Abschnitt 9, 50/53/55) | Claude | Ergebnis-JSON und Plots im Commit |
| 2 | Abschnitt 9 vollständig: `grep -n "einzutragen" docs/dr4_preregistration.md` ergibt keinen offenen Platzhalter | Claude | leer |
| 3 | Entscheidung: `docs/strategy.md` öffentlich oder nicht (Standard: nicht, enthält Bewerbungs- und Kontaktpläne) | Projektleitung | `config/public_export.json`; **entschieden 29.11.: bleibt privat** |
| 4 | GitHub-noreply-Adresse beschaffen: GitHub → Settings → Emails → „Keep my email addresses private“, Adresse der Form `<ID>+<name>@users.noreply.github.com` | Projektleitung | enthält `noreply`; **liegt vor (29.11.)** |
| 5 | Registrierung auf Version 1.0, Datum, Kopfzeile „Commit-Hash“: „Tag `prereg-dr4-v1.0` im öffentlichen Repository; interner Hash in `EXPORT_MANIFEST.txt`“. Commit | Claude | `git log -1` |
| 6 | `py scripts/56_freeze_export.py --check --email <noreply>` | Claude | 0 Treffer „private string“ und „excluded path“ |
| 7 | `py scripts/56_freeze_export.py --out ..\Gaia-Phasenspirale-public --name "<Name>" --email <noreply>` | Claude | Ausgabe nennt Commit und Tag |
| 8 | Leeres öffentliches GitHub-Repository anlegen (ohne README/Lizenz), dann im Export-Ordner `git remote add origin <URL>` und `git push -u origin main --tags` | Projektleitung (Anmeldung bei GitHub selbst) | Tag auf GitHub sichtbar, Zeit vor 01.12. 18:00 |
| 9 | Öffentliche URL und öffentlichen Commit-Hash eintragen: Kopfzeile der Registrierung (eigener Commit, nur diese Zeile) und `docs/claims_ledger.md` | Claude | Diff eine Zeile |

Nach Schritt 7 ändert sich am Export nichts mehr. Spätere Bugfixes (Abschnitt 8) kommen als eigene Commits ins
öffentliche Repository, jeder vor dem Blick auf die betroffene Teststatistik.

## Was ausgeschlossen wird (config/public_export.json)

- private Notizen zu Gruppen und Kontakten (`reports/…`, `research_notes/…` mit diesem Thema);
- `docs/strategy.md` (entschieden 29.11., Schritt 3);
- Volltexte fremder Paper (`koppelman2019_text.txt`, `thamnos2019_text.txt`);
- lokale Werkzeug-Einstellungen (`.claude/`);
- die Ausschlussliste selbst (sie nennt die privaten Dateien).

`data/` und große Zwischenstände sind ohnehin nicht im Repository. In Textdateien ersetzt das Skript den lokalen
Benutzernamen, den git-Namen und die git-E-Mail durch `<user>`; sie stehen in Logs und Ausgaben in absoluten Pfaden.
Die Zeichenketten liest es zur Laufzeit und speichert sie nicht. Vorher schützt es die öffentlichen Zeichenketten (die
noreply-Adresse aus `--email` und den GitHub-Namen darin): Der lokale Benutzername kann ein Teilstring des
GitHub-Namens sein und würde ihn sonst verstümmeln (eingebaut 29.11., synthetisch geprüft). Eine Endprüfung durchsucht jede exportierte Datei,
auch die Binärdateien, und stoppt bei einem Treffer.

Trockenlauf 29.11. (nach Hälfte B, mit `--email`): 247 Dateien exportiert, 11 ausgeschlossen, 30 Textdateien
bereinigt, 0 Treffer „private string“ und „excluded path“. Hinweise auf tote Verweise (harmlos): `CLAUDE.md` und
diese Liste nennen `docs/strategy.md`, `56_freeze_export.py` nennt `config/public_export.json`.
