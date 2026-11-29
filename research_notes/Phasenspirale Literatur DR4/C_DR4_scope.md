# C: Gaia DR4 scope vs. phase-spiral questions (checked 2026-11-16)

## 1. DR4 release and content (ESA)
- Release: **2 December 2026, ~12:00 CET**, based on 66 months (DR3: 34 months). cosmos.esa.int/web/gaia/release, /data-release-4 (banner).
- Data span: 25 Jul 2014 to 20 Jan 2020. About 2.8 billion sources processed; gaia_source about 2.0 billion rows. cosmos.esa.int/web/gaia/dr4 (page updated 14 Sep 2026).
- Epoch data, all NEW: epoch_astrometry (about 1.3e11 rows), epoch_photometry, XP epoch spectra, **rvs_epoch_spectrum (6.9e9 rows)**, **rvs_mean_spectrum (2.5e8 rows)**, all_source_rvs (3.1e8 rows), many ap_* astrophysical-parameter tables (incl. ap_rvs, ap_chem), about 400 TB in total (same page).
- RV count, G_RVS limit, astrometric precision gain: **nicht gefunden** on ESA pages. all_source_rvs has 312 M rows, but whether these all carry an RV is unclear.
- Pre-release forecasts only (not official DR4 numbers): more than 100 M RV stars, G_RVS down to 16.2 (arXiv:2206.05902, DR3 RV paper; arXiv:1804.09372). DR3 baseline: 33.8 M RVs to G_RVS=14 (arXiv:2206.05902). Epoch RVs: ESA's news says RV time series are included (ESA release text, via search snippet; not verified on the page itself).

## 2. Announced or published DR4 plans for the phase spiral
- Frankel, Semczuk, Antoja et al., arXiv:2603.09015 (9 Mar 2026), Lorentz Center workshop summary. It lists open questions and invites the community to join projects. It has **no DR4 mention** (checked abstract page only).
- Alinder, McMillan & Bensby, arXiv:2407.04286 (5 Jul 2024): the two-armed spiral rotates with phase angle and is seen only around R about 8.5 kpc, Lz about 1450 km/s kpc. The snippet says it is deferred to "future deeper Gaia releases" (not verified in full text).
- The angular-momentum-spiral paper, arXiv:2501.04095, expects more RV stars in DR4 (snippet only).
- Antoja et al. 2023, arXiv:2212.11987 (22 Dec 2022): no DR4 mention. Gaia Collaboration, Drimmel et al., arXiv:2206.06207 (A&A 674, A37): no DR4 plan found.
- DPAC "performance verification" papers for DR4: **nicht gefunden** (ESA lists 22 PV tables, but no phase-spiral paper announced).
- Focused Product Releases: nothing phase-spiral related found.

## 3. Sample size
- Local RV sample, DR4 vs DR3 by volume: **nicht gefunden**. Only the factor of at least 3 in total (more than 100 M vs 34 M) from the pre-release forecast.
- The gain comes mostly from fainter stars (G_RVS 14 to 16.2). These are farther away, so the local gain for 500 pc to 2 kpc is not quantified. Stars new in DR4 (with RV) number at least about 70 M by this forecast, but are not quantified within 2 kpc.
- Epoch RVs and a doubled number of observations improve RV precision (ESA text, secondary).

## 4. Benchmark: speed of DR3 papers (DR3 on 13 Jun 2022)
- Gaia Collab., Drimmel et al.: arXiv:2206.06207 (released with DR3, same day).
- Hunt, Johnston et al., "Multiple phase spirals...": arXiv:2206.06125 (about 13 Jun 2022, ID-based, same week). Two-armed spiral reported here.
- Antoja et al., arXiv:2212.11987 (22 Dec 2022, about 6 months).
- ESCARGOT, arXiv:2302.09086 (Feb 2023). Also arXiv:2303.06393 (Mar 2023, not identified).
- Phase-spiral work appeared within days of DR3. Expect the same for DR4.

## Verdict
- Q1 (t_wind constant across Lz): Antoja 2023 already found t_wind inconsistent across Lz and heights with DR3. No announced DR4 target by others found, but it is an obvious follow-up (workshop paper 2603.09015 lists open questions). The scoop risk is **high** (days to weeks).
- Q2 (m=2 timing/bar resonance): the theory papers (Chiba, Frankel & Hamilton arXiv:2503.20869; arXiv:2506.04705) and Alinder 2024 already target it. The scoop risk is **high**. A DR4 test is an implied future step, not an announced collaboration target.
- What a pre-registered DR4 test adds: an independent confirmation set (new RV stars only), predictions fixed before the data is seen, so no look-elsewhere/forking-paths problem. It is also quick to execute for a team with prepared code, which counters the speed of competitors. Priority comes from pre-registration, not novelty.
