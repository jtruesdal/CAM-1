# PPE run registry

Every experiment run for the SCAM PPE framework: where it is, why it was run, what it showed, and which
scripts produced the result. Results are summarized here and explained in `PPE_DESIGN_FINDINGS.md`; scripts
are in `scripts/` (exact versions, see `scripts/README.md`); data products are in the layout of
`PPE_DATA.md`. Add a row for every new experiment, and update the status of old ones.

Locations (Derecho): case directories `/glade/campaign/cgd/amp/jet/cases/<case>`; run directories
`/glade/derecho/scratch/jet/<case>/run`; CIME tests `/glade/derecho/scratch/jet/<test>.<test-id>`.
Code: `compassdev` (`jtruesdal/CAM-1`) at the commit given; ne30np4 = `ne30_ne30_mg17`.

## Experiments

| ID | Case(s) / test(s) | Purpose | Configuration and key settings | Result | Scripts | Findings | Status |
|---|---|---|---|---|---|---|---|
| E01 | `PPE.seg.2002-08-25.A`, `PPE.seg.2002-09-01.B` | first CAMIOP test segments (spin-up, noise floor) | `F2000climo_SROF`, `CAM_NML_USE_CASE=UNSET`, ERA5 nudging, `-camiop` | failed at the first history write (`tsec` bug); configuration turned out to be a hybrid (1850 oxidants, strat. aerosol cycled at 1990) | `ppe_segment_v2`–`v4` (superseded) | §2 | superseded; delete |
| E02 | `HA.ne3.*` | reproduce the `-camiop` history abort at ne3 | ne3, debug, with/without `-camiop`, history variants | only `-camiop` aborts; cause `tsec` written into the averaged file; fixed (`8c69c623b`), `HA.ne3.camiop` then succeeds | `hist_abort_v1.sh` | §2 | done; delete |
| E03 | `CHK.fscamcamfrc`, `PPE.ref.fhist.nocamiop` | namelist checks (not built) | `FSCAMCAMFRC`; `FHIST_DARTC6` without `-camiop` | `UNSET` hybrid vs `2000_cam6`; `-camiop` changes only the H₂O CH₄-oxidation file (2000 climatology) | `camiop_nml_diff_v1.sh` | §2 | keep `PPE.ref.fhist.nocamiop` (reference namelist) |
| E04 | `PPE.hist.2002-08-25.A` (job 8305972), `PPE.hist.2002-09-01.B` (8305977) | spin-up length; forcing for E05–E09 | `FHIST_DARTC6`, `hist_cam6`, ERA5 nudging (6 h), `-camiop` with the `tsec` fix, normal `ext_frc_specifier`, fast input data; A 37 days, B 30 days | atmosphere ~3 d, fast physics 3–7 d, aerosols 3–5 weeks, land months; 1.2 min/model day on 512 tasks; 941 / 764 GB (global CAMIOP 24 GB/day) | `ppe_segment_v5.sh`, `fix_camiop_h2o_v1.sh`, `fastroot_hist_v1.sh`, `fast_install_cdf5_v1.sh`, `spinup_compare_v2.py` | §3 | keep until the long-run design is settled (scratch) |
| E05 | `ppe_camiop_sites/` (from E04 A) | single-column forcing for Manus, Nauru, Darwin, Barrow, SGP | nearest column on `ncol` and `ncol_d`; 2002-08-25 – 10-01, 1777 samples | 5 files × 19.5 MB; one pass over 38 files (80–140 s per file) | `camiop_extract_v2.py` (time later fixed with `nccopy -u`); use `camiop_extract_v3.py` | §7 | keep → `ppe/…/camiop/sites/` |
| E06 | `PPE.nf.manus` (job 8342125) | SCAM base case: replay fidelity | `HIST_CAM60%SCAMCAMFRC_…_SESP`, Manus, 30 days from 2002-08-25, inputs copied from E04 A | first run off by 0.25 K from step 1 (`Model_Times_Per_Day` not copied); with it **exact for 30 days, optimized** | `ppe_noise_v4.sh` (`base`), `scam_diffs_v3.py`, `atmlog_diff_v2.sh` | §6.1 | keep (noise-floor base) |
| E07 | `PPE.nf.t1`, `PPE.nf.t2` | isolate the replay difference | 1-day clones of E06: t1 global daily file, t2 extracted file; `BFBFLAG=TRUE` | t1 stops at day end (a daily file lacks the next 00Z sample); `BFBFLAG` no effect; t2 exact once `Model_Times_Per_Day` set | `nf_trial_v1.sh`, `scam_diffs_v3.py` | §6.1 | done; delete |
| E08 | `SCT_D_Ln9…FHIST_DARTC6…scm_prep_ERAnudge_hist_manus.hist1`, `SCT_Ln9…_opt.hist2` | does SCAM replay the 3-D column in the historical configuration? | local testmods (Manus, ERA5 nudging, `hist_cam6`, normal `ext_frc_specifier`); debug and optimized | both exact (`TDIFF` = `QDIFF` = 0) | `make_hist_testmod_v1.sh`, `make_hist_opt_testmod_v1.sh` | §6.1 | done |
| E09 | `PPE.nf.manus.p01`–`p07` | noise floor | `--keepexe` clones of E06, `pertlim` ±5e-15 … 3e-14 | saturates within ~1 day; daily-mean spread/variability: PRECT 0.005, LHFLX 0.004, CLDTOT 0.03, FLNT 0.045, FSNT 0.215; Nudge_T 0.001–0.046 K/d | `ppe_noise_v4.sh` (`member`), `scam_diffs_v3.py`, `noise_floor_v1.py` | §6.2, §6.3 | keep |
| E10 | `PPE.land.ERA5_20090101_228_01` (L1, job 8385914), `PPE.land.ERA5_20030101_096_01` (L2, 8385915) | observed-weather land states for 2002–2008; land memory | Betacast ERA5 land spin-up adjusted to the F case's CLM; L1 1990–2009, L2 1995–2003; trimmed stream lists, monthly history; 3 nodes, premium | L1 9.8 h, L2 4.2 h; at SGP, Barrow, Darwin fluxes and soil water forget the start in 2–3 years, so L1's states are good for the PPE sites; N mid/high-latitude deep soil water and permafrost keep memory > 7 years | `nl.landspinup.derecho.ppe`, `ppe_land_adjust_v1.sh`, `ppe_land_clone_v1.sh`, `ppe_land_streams_v1.py`, `ppe_land_hist_v1.sh`, `land_memory_v1.py`, `land_sites_v1.py`, `ppe_land_install_v1.sh` | §4.2 | done; L1 restarts 2001-11 – 2009-01 → `ppe/…/initial/clm/ERA5_L1` |
| E11 | `PPE.land.iot1`, `PPE.land.test1n` (first L1/L2 submissions 8383244, 8383298 stopped) | why the first land runs stalled | 2-day and 1-day clones of L1 | DATM file search through the 1950–2024 lists (time axis 1.1 s per file), plus an hourly history tape; after the fixes 28.5 simulated years/day on 1 node | `ppe_land_iotest_v1.sh`, `ppe_land_testcase_v1.sh` | §4.2 | done; delete |
| E12 | `PPE.landab.L1` (jobs 8393958, then 8394540), `PPE.landab.def` (8393960, then 8394541; the first pair stopped at step 1: nudging data moved) | coupled land A/B: does the land state matter once coupled, and for how long? | nudged FHIST_DARTC6, 2002-01-01, 40 days, no `-camiop`; land from L1's 2002-01-01 restart vs the default file | running | `ppe_landab_v1.sh`, `spinup_compare_v2.py` | §4.2 | running |
| E13 | `PPE.mid.M` (3-D, job 8394482), `PPE.mid.s0`, `PPE.mid.s10`, `PPE.mid.s10.darwin` (SCAM) | SCAM members starting in the middle of a forcing run, and switching columns by case settings only | 3-D CAMIOP run from 2002-01-01 (L1 land) with restarts every 5 days; SCAM from day 0 (control) and day 10 (ncdata = that day's CAMIOP file, finidat = the 3-D CLM restart); the day-10 member cloned to Darwin with only `PTS_LAT`/`PTS_LON` changed, on one combined forcing file | planned | `ppe_segment_v6.sh`, `camiop_extract_v5.py` (`--ids 1,4,6`), `ppe_noise_v6.sh` (`--site`), `scam_diffs_v3.py` | — | planned |
| E14 | `PPE.prod.2002` | a year of global CAMIOP (2002) for collaborators and the reference column set | `ppe_production_v1.sh`: FHIST_DARTC6 ne30, ERA5 nudging, `-camiop`, `write_camiop` + `inithist = 'MONTHLY'`, monthly restarts, L1 land, 1 month per job | running | `ppe_production_v1.sh`, `camiop_extract_v5.py` | §4, `PPE_DATA.md` | running |
| E15 | `PPE.prod.j0`, `PPE.prod.j0r`, `PPE.prod.s0201` (SCAM, Manus) | exact replay of the production year; SCAM restart; start from a monthly cam.i | j0 from 2002-01-01 (2 days); j0r 1 day + restart + 1 day; s0201 from the 2002-02-01 cam.i | j0 exact (96 steps); j0r bit-for-bit with j0 after the restart fixes; s0201 not exact (0.16 K day 1, 0.04 K day 3) | `scam_diffs_v3.py`, cprnc | §6.1a | done |

## Running the framework correctly: checklist

Each item cost us a failed or wrong run once.

**3-D forcing runs**

- Use the historical configuration (`FHIST_DARTC6` for CAM6) with its standard use case; never
  `CAM_NML_USE_CASE=UNSET`.
- `-camiop` builds need the `tsec` history fix (`compassdev` `8c69c623b` or later).
- `-camiop` replaces the H₂O-from-CH₄-oxidation forcing with a year-2000 climatology that a historical run
  cannot read past 2000: put the normal FHIST `ext_frc_specifier` in `user_nl_cam`
  (`scripts/fix_camiop_h2o_v1.sh`).
- Nudging: ERA5 hourly, `Nudge_Force_Opt = 1`, `Model_Times_Per_Day = 48`, coefficients 0.1667 (τ = 6 h).
- `DIN_LOC_ROOT=/glade/campaign/cgd/amp/jet/inputdata_fast`; extend the mirror for any new configuration
  (`scripts/fastroot_hist_v1.sh`).
- Global CAMIOP costs 24 GB per model day; extract the columns and delete the global files.

**SCAM members**

- Create them from the `%SCAMCAMFRC` compset (`scripts/ppe_noise_v4.sh`): CAM's files give `-scam camfrc`,
  one task, `PTS_DOMAINFILE=mesh` and the ne3 container.
- Copy from the forcing case: `ncdata`, CLM `finidat` **with** `use_init_interp`/`init_interp_method`,
  `ext_frc_specifier`, and **every** nudging setting including `Model_Times_Per_Day`.
- After setup, the `atm_in`/`lnd_in` comparison with the forcing case must list no differences other than
  SCAM, history and container settings.
- The unperturbed member must replay exactly (`scripts/scam_diffs_v3.py`: "never"); check that before any
  PPE member.
- Single-column jobs run in `develop`: `JOB_WALLCLOCK_TIME` ≤ 6 h (we use 2 h).
- Discard each member's first day for noise-sensitive statistics; wind nudging tendencies are not a metric
  in replay (winds come from the forcing).

**Forcing files**

- Extract with `scripts/camiop_extract_v3.py` (fixed time dimension); run it through `qcmd` with
  `python3 -u`.
- A SCAM run needs the forcing sample at its end time: a file must extend past the run's last step.

**Land initial states**

- Betacast's ERA5 land spin-up with `scripts/nl.landspinup.derecho.ppe`, then
  `scripts/ppe_land_adjust_v1.sh` before submitting; the `lnd_in` comparison must show no configuration
  differences.

- Trim the DATM stream file lists to the run's years (`scripts/ppe_land_streams_v1.py`): the full
  1950–2024 lists cost 1.1 s per file in time-axis reads before the first step.
- Keep one monthly history tape (`scripts/ppe_land_hist_v1.sh`); Betacast's hourly forcing diagnostics
  slow the run many times over.
- Set `USER_JOB_PRIORITY` in the Betacast namelist (version 2): a queued job's priority cannot be changed.
- Before using L1's states at new columns, check their land memory with `scripts/land_sites_v1.py`.

- The ERA5 nudging data moved on 2026-12-04 to `/glade/campaign/cesm/community/StormSPEED/ERA5_nudging_input_1h/`;
  a case made before then stops at its first step ("Missing Nudging File"): run `scripts/ppe_nudgepath_v1.sh`
  on it (and on any case used as a template, e.g. for `--keepexe-from` or as a SCAM member's forcing case).
  The data run through 2008-12-31 (`Nudge_End_Day = 31` from `ppe_segment_v7.sh`).

**General**

- Builds through `qcmd` on Derecho; Izumi batch jobs need `#PBS -V` (CIME needs Python ≥ 3.9).
- `ERROR: No variable …` lines from Betacast's `auto-script.sh` (old MCT names) are harmless with nuopc.
- Debug on one node: CIME allows at most 63 tasks in `develop` on Derecho, so one-node tests use `main` for
  20 minutes (`scripts/ppe_land_testcase_v2.sh`); measure suspected I/O costs directly before running.
