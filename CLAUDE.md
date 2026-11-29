# Arbeitsrichtlinie – Gaia-Milchstraßen-Projekt

The user writes German. Answer in German, show your reasoning, and correct overclaims openly, including your own.
Main goal: the vertical phase spiral, DR4-ready (DR4: 2026-12-02). Strategy: `docs/strategy.md`. Claims: `docs/claims_ledger.md`.
Review of open problems: `docs/review_fable.md`. Send every finished plot to the user with SendUserFile.

## How to state claims
- No significance without a calibrated null. Raw Poisson or wavelet "σ" values are never quoted as evidence: the 8σ for AF06 and 32σ for Hercules were both wrong.
- p from a rank among n controls has a floor of 1/(n+1). Say "above all n controls", not "clearly".
- Running N methods on the same stars is not N independent confirmations. Chemistry from GSP-Spec comes from the same RVS sample.
- Name the multiplicity: windows × methods × samples. A single p = 0.07 out of 48 tests is not a hint.
- Label every result as reproduction (literature), methodological, or new astrophysics. Most of this project is reproduction; say so.
- Upper limits: state the definition. A limit of 0 on a downward fluctuation is not informative.
- Every external statement (flowchart, PDF, email) must appear in `docs/claims_ledger.md` with its status.

## Checks before reporting any number
1. Is it robust to the estimator? Compare std against MAD, and overlapping against non-overlapping controls.
2. Is it robust to the sample? Check north/south halves, an absolute-magnitude-limited subsample, and the cylinder (never a sphere around the Sun).
3. Does it survive the frame choices: z_sun, W_sun, R0, and the galpy sign (project: vphi < 0 prograde; galpy: positive prograde)?
4. For chemistry: are the values DPAC-calibrated (`_common.merge_chem`), is the reference sample independent of the tested stars, and is N stated?
5. If a number changed by more than ~2× after a code change, find the cause before reporting it.

## Pre-registration discipline
- Before looking at new data (DR4, a new subsample), write hypotheses, windows or bins, statistic, null, and success threshold into a file and commit it with git. Only then load the data.
- Search in one half, confirm in the other: split randomly by a hashed source_id with a fixed seed in `config/`. DR3 is the search set; stars new in DR4 are the confirmation set.
- Windows frozen after inspecting the data are "frozen after inspection", not pre-registered.
- Deviations from a registration are allowed only for column mapping and documented bug fixes; everything else is labelled exploratory.

## When to stop a thread
Stop and archive a thread when any of these holds:
- the calibrated test shows the method cannot reach the needed sensitivity;
- results depend on a free tuning choice (knots, bins, smoothing) by more than their error;
- the thread does not serve the phase spiral and is listed as frozen in `docs/strategy.md`.
Move scripts and outputs to `archive/` and add one line to `archive/README.md` with the reason and any reusable code. Do not read `archive/` unless you need a specific snippet.

## Shared code
- All shared code goes in `scripts/_common.py`: paths, frame constants, loaders, completeness weights, wavelet, chemistry (`merge_chem`, `quality_mask`, `alpha_residual`), weighted stats. Never copy these functions into a script again.
- `scripts/nulltest.py` holds the step-26 calibration rule (`calib_limits`); `scripts/wideplane.py` holds the wide (L_z, v_R) grid.
- Every output file starts with its script's number (`NN_name.png`). New scripts take the next free number.
- The pipeline must be release-agnostic: put the data release, column map, solar parameters and potential in config, not in code.
- A backup of the code from before the cleanup is in `archive/scripts_vor_aufraeumen_2026-11-16.zip`.

## Delegation
- The main thread plans, reviews and spot-checks. Subagents do bounded work from a self-contained brief: exact files, exact edits, and an explicit acceptance test (for example "numbers identical to before" or "N = 2,797,749").
- Use Haiku for mechanical refactors and runs, with at most 3 scripts per agent. Use Sonnet for literature or web research and reading-heavy review. Use Opus or Fable (or the main thread) for physics and statistics judgement.
- RAM is 16 GB, and the 19M-star table costs several GB per load. Never run more than 3 agents that load it at once, and never let an agent start parallel background runs of heavy scripts.
- The main thread spot-checks every number change an agent reports as large. In the 2026-11-16 cleanup, a wrong brief broke the per-subset weights in script 21 and only the spot-check caught it.
- Keep briefs short. Tell the agent what not to read (`archive/`, `outputs/` images, `data/`).

## Known traps
- **sklearn GaussianMixture:** the default tol does not converge on this data. Use `tol=1e-7, max_iter=500`.
- **galpy units:** bare floats are natural units. Pass astropy Quantities plus ro/vo. McMillan17 has ro = 8.21 kpc, while our frame uses R0 = 8.122 kpc (an offset of about 600 km²/s², minor).
- **Sphere versus cylinder:** a sphere around the Sun creates a false up–down asymmetry. Always use `r_cyl_sun_pc`.
- **Completeness weights:** compute them per analysed subset (a bright or colour-selected subset has its own distance profile). They depend only on r_cyl and do not correct z- or colour-dependent losses.
- **GSP-Spec:** always apply the DPAC calibration (Recio-Blanco+2023). Raw [α/Fe] faked a GES α-poorness. [α/Fe] of metal-poor stars is not reliable without APOGEE/GALAH.
- **Disk reference:** the disk is |vphi − (−230)| < 30 km/s within 500 pc. Never use a low-|L_z| cut, which selects halo stars (bug fixed in 34).
- **Distances:** 1/parallax has no zero-point correction yet and S/N > 5. This is fine within 500 pc but biased at 2–3 kpc (halo energies).
- **Phase-spiral timing:** σ_vz/σ_z is not a frequency. Time comes only from differential winding in (J_z, θ_z), and the asymmetry map is blind to m = 2 modes.
- **Windows:** p and "detected" must use the same definition (p ≤ α).
- **Long runs:** 27 and the full modes of 39/40 take more than 30 minutes. Run them in the background and only when needed. 22 queries the Gaia archive and must not run by accident.
- **Archive row limits:** ARI sync TAP returns at most 2000 rows and ESA anonymous async jobs at most 50,000, both silently. Check every download against COUNT(*) (pattern in `51_dr3_rv_list.py`). The ESA archive is offline from 2026-11-25 12:00 CET until DR4.
- **Workspace:** the current folder belongs to the session. Move it to a permanent folder with git before relying on it.
