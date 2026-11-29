# Archiv – Sackgassen und abgeschlossene Nebenfragen

Nicht Teil der aktiven Pipeline. Nur hineinschauen, wenn ein bestimmtes Stück Code gebraucht wird.
Die Skripte laufen hier nicht direkt (die Pfade zeigen auf `../data`). Zum Ausführen zurück nach `scripts/` kopieren.

`FINDINGS_LOG_history.md` ist das vollständige Verlaufsprotokoll bis 13.11.2026, inklusive der Korrekturen am Ende.

| Skript | Warum archiviert | Wiederverwendbarer Code |
|---|---|---|
| 01_query_gaia, 02_transform | 300-pc-Version, ersetzt durch 10/11 | – |
| 13_velocity_substructure_residual | Weichzeichner als Hintergrund: Methodenfehler | – |
| 14_velocity_substructure_gmm | 2-Gauß-Fit ohne Konvergenz, verrauscht | – |
| 15_spots_of_interest (+ k3/k4/k5) | mehr Komponenten schlucken echte Gruppen; k3–k5 mit Achsen-Bug (iy, ix) | Schwellwert-Regionen (find_regions) |
| 16_spots_of_interest_weighted | Zwischenschritt | `compute_completeness_weights` (Original; Kopien in 19, 25, 27) |
| 17_spots_of_interest_filtered | ersetzt durch 18 | Bruchteil-Schwelle gegen Kern-Artefakte |
| 21_hdbscan_clustering | redundante zweite Meinung | HDBSCAN-Persistenz über Seeds |
| 24_vphi275_feature, 28_vphi210_feature | GMM-Kontrast zur Identifikation; nach Konvergenz-Fix nicht tragfähig | U,V ↔ v_φ,v_R Umrechnung |
| 24_arcturus_chemistry_test | Arcturus-Frage abgeschlossen (null) | sauberste Version: [α/Fe]-Residuum bei gleichem [M/H] und logg gegen Nachbarbänder |
| 29_helmi_sequoia_chemistry_test | ersetzt durch 34/35 | – |
| 30_ges_chemistry_calibrated | Ergebnis null | DPAC-Kalibrierung Recio-Blanco+2023 (Kopie steckt auch in 35) |
| 32_ges_chevron_vr_asymmetry | Ergebnis null, durch mittleres v_R erklärt | (v_R, v_z)-Spiegelasymmetrie-Karte |
| 33_wolf630_check | Ergebnis null, Teil des Horns | – |
| 37_af06_lz_randomized_null | Mock-Korrektur ungültig (Mock trifft Fenster um −33 % nicht) | Zufalls-Null in (L_z, v_R) mit R-Strata – Ausgangspunkt für einen driftbewussten Null-Test |
| 38_wide_volume_blind_search | kein gültiger Nulltest | – |
| 42_lz_ridge_1d (2026-11-16) | 1D-L_z-Profil hat überall ±30 % Rücken; Werte hängen vom Spline-Knotenabstand ab (Sirius +6 → +21 %) | Spline-Untergrund in log(Zahl) mit Knoten (LSQUnivariateSpline) |
| Schnelltest-Ausgaben 39/40/41 (2026-11-16) | nur Smoke-Tests | – |

`archive/outputs/` enthält die zugehörigen Graphen, Logs, Tabellen und die .npz-Caches von 37.
Die Daten in `data/` (auch `gaia_dr3_6d_300pc` und `27_randomized_null_cache`) wurden nicht verschoben.
