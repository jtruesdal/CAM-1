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
| E10 | `PPE.land.ERA5_20090101_228_01` (L1, job 8383244), `PPE.land.ERA5_20030101_096_01` (L2, job 8383298) | observed-weather land states for 2002–2008 (Betacast) | offline `HIST_DATM%GSWP3v1_CLM50%SP…` with ERA5 DATM (0.5°), ne30np4, from `clmi.BHIST.2000-01-01` (`init_interp`), `clm5_0_cam6.0`, transient land use, monthly restarts, 1990-01-01 – 2009-01-01; `lnd_in` identical to E04's apart from history (`hist_fincl2`, daily forcing diagnostics) and **one emission setting: `megan_use_gamma_sm = .false.`** (the I compset runs CLM's MEGAN biogenic-VOC emissions, which our F case builds without, `-no-megan`; the emissions only go to the atmosphere for chemistry and do not feed back on the land state with satellite phenology, so the restarts are unaffected) | in progress | `nl.landspinup.derecho.ppe`, `ppe_land_adjust_v1.sh` (Betacast `0264e0c`, `auto-script.sh 0 0 20090101 228 1 -1 -1`); L2 = `ppe_land_clone_v1.sh` (`--keepexe` clone of L1, 1995-01-01 + 96 months, `lnd_in` identical); both premium (`JOB_PRIORITY`; Betacast's `USER_JOB_PRIORITY` was unset, and a queued job's priority cannot be changed) | §4.1 | running |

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

**General**

- Builds through `qcmd` on Derecho; Izumi batch jobs need `#PBS -V` (CIME needs Python ≥ 3.9).
- `ERROR: No variable …` lines from Betacast's `auto-script.sh` (old MCT names) are harmless with nuopc.
