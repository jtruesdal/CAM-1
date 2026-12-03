# SCAM PPE: design findings from step 0 (November 2026)

This document records what the step-0 experiments for the nudged single-column (SCAM) perturbed-parameter
ensemble (PPE) showed, and how the results change the experimental design. It complements `PPE_GUIDE.md`
(the workflow and its checks); the check numbers below (0.4, 0.5, 0.9) refer to that guide.

**Goal of the PPE.** A tool for developing parameterization tunings for CAM's standard configurations
(CAM6 now, CAM7 later) that improve how CAM represents the range of *observed* environments. SCAM columns
replay a nudged 3-D CAM run (ERA5 nudging) through CAMIOP forcing, so that each perturbed-parameter member
sees the observed large-scale environment while its own physics responds to the parameter change. The
primary metrics are the nudging tendencies (the "missing physics" the nudging has to supply) together with
precipitation, clouds, surface fluxes and top-of-atmosphere radiation.

All experiments were run on Derecho with the `compassdev` branch of CAM (`jtruesdal/CAM-1`, commit
`e682f308a` and its predecessors), ne30np4 (`ne30_ne30_mg17`), ERA5 nudging every step toward hourly
analyses (`Nudge_Times_Per_Day = 24`, `Model_Times_Per_Day = 48`, coefficients 0.1667 for U, V, T, Q).

---

## 1. The original design: short CAMIOP segments with a spin-up window

The plan for 2002–2008 was to generate the forcing as **84 monthly 3-D CAMIOP segments**, each run
independently from default initial files, with **a few spin-up days prepended** so that each segment would
reach a realistic, nudged state before the days used by the PPE. The segments would write global CAMIOP
output every step, from which the forcing for each PPE site would be extracted. The SCAM members would then
replay each segment, after a further short spin-up to reach their noise floor.

Step 0 was to settle three things before production:

- how many spin-up days a segment needs (A vs B comparison, below);
- the SCAM noise floor (check 0.5): the spread among members that differ only by a round-off perturbation;
- whether optimized builds can be used for production (check 0.9).

## 2. Configuration choices made along the way

**Historical configuration instead of `F2000climo` with `CAM_NML_USE_CASE=UNSET`.** The earlier test
configuration (`F2000climo_SROF` with no namelist use case) turned out to be a hybrid: **1850 oxidants**,
stratospheric aerosol cycled at 1990, fixed greenhouse-gas mixing ratios, and historical emission files. For
a PPE meant to confront CAM with observed environments, the forcing runs now use the standard historical
configuration:

| Role | Compset | Use case |
|---|---|---|
| 3-D forcing runs | `FHIST_DARTC6` = `HIST_CAM60_CLM50%SP_CICE%PRES_DOCN%DOM_SROF_SGLC_SWAV_SESP` | `hist_cam6` |
| SCAM members | `HIST_CAM60%SCAMCAMFRC_CLM50%SP_CICE%PRES_DOCN%DOM_SROF_SGLC_SWAV_SESP` | `hist_cam6` |
| later, CAM7 | `FHISTC_LTso` and a `%SCAMCAMFRC` version (needs `%SCAM` modifiers for `CAM70`, and `SROF`/`SGLC` instead of MOSART/DGLC) | `hist_cam_lt` |

This gives **observed SST and sea ice** (HadOIBl, 1850–2021), transient greenhouse gases (`SERIAL` LBC
file), transient oxidants, stratospheric aerosol and CMIP6 emissions, and the CMIP6 solar file. Observed SST
matters for a nudged PPE: with a climatological ocean, the nudging tendencies would absorb surface-flux
errors as if they were physics errors.

**Problems found and fixed on the way** (all needed for the forcing runs to work):

- **`tsec` history bug in `-camiop` builds** (CAM): `tsec` exists only in a tape's instantaneous file but
  was written into every file, hitting `time_bounds` in the averaged one ("NetCDF: Index exceeds dimension
  bound"). Every `-camiop` run with averaged history fields aborted at the first write. Fixed on
  `compassdev` (`8c69c623b`); also present upstream (`cam6_4_221`).
- **`-camiop` changes a run's inputs** (CAM): the `camiop="1"` namelist defaults replace the transient
  H₂O-from-CH₄-oxidation forcing with a year-2000 climatology file; in a historical run CAM then looks for a
  non-existent "next" file (`…c160220.nc`) past 2000 and aborts. Workaround: give the forcing runs (and the
  SCAM members) the normal FHIST `ext_frc_specifier` in `user_nl_cam`
  (`fix_camiop_h2o_v1.sh`). Proposed clean-up: make CAMIOP output a run-time choice (`inithist = 'CAMIOP'`)
  and remove the CPP flag and the `camiop="1"` defaults.
- **CDEPS single-column bug**: DOCN (and DICE) did not export `nx`/`ny` for an all-land column; fixed on
  the `cdeps1.0.101_scolfix` fork tag.

## 3. The spin-up experiment

**Setup.** Two 3-D segments, identical except for their start date, both started from the default initial
files (`ncdata` = the F2000climo ne30 state, `finidat` = a CLM historical state valid **2000-01-01**):

- **A**: 2002-08-25, 37 days (job `8305972`);
- **B**: 2002-09-01, 30 days (`--keepexe` clone of A, job `8305977`).

Their 30 common days (2002-09-01 to 09-30) were compared day by day (`spinup_compare_v2.py`): for each field,
the area-weighted global RMS of the daily-mean difference A−B, normalized by A's spatial variability. When B
has spun up, the difference falls to the level set by chaotic divergence alone (its plateau). The exact
definitions are in Appendix A.

**Cost.** About **1.2 minutes of wall time per model day** at ne30 on 512 tasks (A: 37 days in 45 minutes),
with global CAMIOP output every step. Output: **941 GB** for A (about 24 GB per day of CAMIOP, 0.5 GB per
step) and 764 GB for B.

**Results.**

| Category | Fields | Normalized RMS A−B: day 1 → day 3 → day 30 | Spin-up |
|---|---|---|---|
| Nudged state | T, Q, U, V, PS | T 0.34 → 0.006 → 0.001; U 1.22 → 0.008 → 0.001; Q 0.51 → 0.012 → 0.002 | **~3 days**; site T differences below 0.03 K by day 3 (Manus, Nauru); Darwin (coastal land) ~2 weeks to reach 0.01 K |
| Fast physics | CLOUD, CLDTOT, PRECC, PRECL, FLNT, FSNT | CLDTOT 1.40 → 0.23 → 0.17; CLOUD 1.63 → 0.20 → 0.13; FSNT 3.0 → 0.10 → 0.04 | **3–7 days** to a chaotic floor (not memory) |
| Aerosols (MAM4 number) | num_a1 … num_a4 | num_a3 2.7 → 0.63 → 0.010; num_a4 1.4 → 0.36 → 0.012; num_a1 0.96 → 0.59 → 0.027; num_a2 1.08 → 0.97 → 0.077 (still falling) | **3–5 weeks**; Aitken mode (num_a2) not converged at day 30 |
| Surface fluxes | LHFLX, SHFLX, TS | LHFLX 2.7 → 0.16 → 0.03; SHFLX 3.7 → 0.40 → 0.07 (still falling) | **weeks**, set by the land state |
| Land | H2OSOI, TSOI, EFLX_LH_TOT, FSH | H2OSOI 0.26 → 0.25 → **0.13 (plateau, never converges)**; TSOI 0.36 → 0.21 → 0.04 (still falling) | **months** |

**What it means.**

- The atmosphere spins up quickly under nudging; a few days would do for the state.
- **Aerosols and land do not.** Aerosol number concentrations need 3–5 weeks; deep soil moisture keeps a
  memory far beyond 30 days. The A–B soil-moisture difference levels off at 0.13 and stays there because it
  is the difference of 7 days of evolution from the same initial state, and deep soil barely changes in a
  month.
- **Both segments' land states are unrealistic**: both start from a January 2000 file for a run in
  September 2002. The A–B comparison therefore *underestimates* the land problem.
- Through the surface fluxes this reaches the atmospheric columns the PPE uses (Darwin's slower
  convergence).

**Consequence for the design: prepending spin-up to each short segment does not work.** It would cost months
of model time per segment for the land and over a month for aerosols, 84 times over.

## 4. The revised design

1. **One continuous, spun-up historical 3-D run** with ERA5 nudging, starting early enough for the land and
   aerosols (e.g. **mid-2001 or earlier** for a 2002–2008 PPE period), run through 2008, writing **restart
   files** at the start of each PPE window (e.g. monthly). Without global CAMIOP output this is cheap: at
   about 1.2 minutes per model day, roughly **7 hours of wall time per model year** on 512 tasks.
2. **CAMIOP forcing only where and when the PPE needs it**: either written by the continuous run for the
   chosen columns (section 7), or by short **branch runs** from its restarts for the PPE windows. Every
   segment then starts from a fully spun-up land, aerosol and atmospheric state and needs no spin-up of its
   own.
3. **SCAM members start from the same state as their forcing**: for a window starting mid-run, the SCAM
   case must read the 3-D run's state at that date (`ncdata` from the 3-D `cam.i` file, CLM `finidat` from
   the 3-D land restart, with the 3-D run's `use_init_interp`/`init_interp_method`), not the default initial
   files.
4. **SCAM members need ~1 day for the noise floor** (section 6); the first day of each member is excluded
   from noise-sensitive statistics.
5. **Parameter changes that act on slow components** (aerosol activation and scavenging, anything affecting
   soil moisture) keep evolving for weeks in the SCAM member's own column; windows must be long enough for
   those, or the analysis restricted to fast-responding metrics.

### 4.1 Initial states for the land and the aerosols

**Land.** Betacast's land spin-up (an offline CLM forced by ERA5, `PPE_RUNS.md` E10) gives an
observed-weather land state for any date: run L1 covers 1990–2009 with monthly restarts, i.e. a land state for
the start of every PPE window in 2002–2008. Run L2 (from 1995) measures how long the land remembers its
initial state. The CLM configuration matches the F case's (historical CLM50 SP, `clm5_0_cam6.0`, transient
land use). Remaining caveat: offline forcing uses observed precipitation and radiation, so once coupled the
soil moisture adjusts toward CAM's own climate over weeks to months; the coupled A/B test at 2002-01-01
(spun-up vs default land) will measure that.

**Aerosols.** Starting from a climatologically reasonable aerosol state does not shorten their spin-up:
MAM4 aerosols are set by the recent weather (emissions, transport and above all wet removal), so they need
3–5 weeks under nudging (Aitken mode longer) whatever the start. A continuous run pays this once: either
January 2002 is its aerosol spin-up, or ERA5 nudging files for the last ~6 weeks of 2001 let it start in
mid-November 2001. Independent windows each need ~5 weeks of lead (~45 minutes of compute at ne30). An
aerosol reanalysis (MERRA-2, CAMS) mapped onto MAM4 modes would be the aerosol counterpart of the land
spin-up, but is research work and not planned.

### 4.2 Design question: aerosols in the SCAM members

Each member's aerosols are prognostic in its own column. A parameter change that alters precipitation
(convection, cloud microphysics) also changes wet removal, so the member's aerosols drift away from the
3-D column's over the following weeks and change its clouds through aerosol–cloud interactions. A window of
a few weeks then mixes the parameter's **direct** effect with a **partly developed aerosol feedback** whose
size depends on the window length. Two options:

- **let the aerosols evolve**: the more complete response, but window-length dependent and slow to develop;
- **tie the members' aerosols to the 3-D column's**: SCAM can relax chosen fields toward the forcing file
  (`scm_relaxation`, `scm_relax_fincl`; the `scam_camfrc` defaults already list the MAM4 species, and the
  CAMIOP files carry them). This isolates the fast physics, the PPE's main target, and removes the aerosol
  feedback as an uncontrolled factor.

To decide with numbers: repeat the noise floor (section 6.2) with relaxed aerosols, and run one
parameter-perturbed pair with and without relaxation, comparing the size and time development of the
response in the PPE metrics.

## 5. Fast SCAM input data, and why the design is now feasible

SCAM runs are short and run on one core, so their **initialization** used to dominate their cost. Two
changes cut it:

- **The fast input-data mirror.** Many CAM input files (all CMIP6 emission files, ndep, solar, DMS, …) are
  classic netCDF with an UNLIMITED time dimension, so the time coordinate is interleaved with the data and
  `tracer_data` touches the whole file to read its time axis at every start. `nccopy -u` rewrites them with
  fixed dimensions (identical data, contiguous variables). The mirror is a tree of symbolic links to the
  central input data in which those files are replaced by converted copies (CDF5 where a variable exceeds
  the classic-format limits once the time dimension is fixed). Answers are identical (BASELINE PASS).
  Measured: Derecho CAM initialization **94 s → 25 s**; an Izumi test's run time **4,124 s → 248 s**. The
  Derecho mirror now covers every slow-layout input of the historical PPE configuration (44 converted, 25
  links, plus the solar and two vertical emission files installed as CDF5).
- **The phase-1 input stash** (time-subset emission files): `cam_init_phys_init` **116 s → 31 s**,
  bit-for-bit. It was built for the F2000 configuration's files; a historical version would need rebuilding.

With these, a **30-day SCAM member runs in roughly 20 minutes on one core** (Manus, optimized), and the 3-D
forcing cost is dominated by the model, not its inputs. That is what makes many members × many sites ×
many windows affordable.

**Using the mirror.** In a case:

```
./xmlchange DIN_LOC_ROOT=/glade/campaign/cgd/amp/jet/inputdata_fast      # Derecho
./xmlchange DIN_LOC_ROOT=/project/amp/jet/inputdata_fast                 # Izumi
```

or for tests: `create_test … --input-dir <mirror>`. Single-column (SCAM) cases on Derecho run in the
`develop` queue, so their run time limit must fit it:

```
./xmlchange JOB_WALLCLOCK_TIME=02:00:00 --subgroup case.run
```

Files the mirror has not converted still work through their links, at the old speed. To extend it for a new
configuration, list the input files of the case's `CaseDocs/atm_in` and convert what is new
(`fastroot_hist_v1.sh` / `mk_fastroot.sh`; `fast_install_cdf5_v1.sh` for files that need CDF5).
The ERA5 nudging files are read from `Nudge_Path` directly and are not affected by `DIN_LOC_ROOT`.

## 6. Replay fidelity and the noise floor

### 6.1 Exact replay

A nudged SCAM member replays its 3-D column **bit for bit**: the optimized SCAM base case (`PPE.nf.manus`,
`pertlim = 0`, Manus) reproduced segment A's optimized 3-D column exactly (`TDIFF` = `QDIFF` = 0) for all
**1,440 steps (30 days)**, from the extracted single-column forcing file. The CAM single-column test in the
historical configuration (`SCT`, Manus, ERA5 nudging) is exact both in **debug** (`hist1`) and **optimized**
(`hist2`) builds. So **optimized builds can be used for both the forcing runs and the members** (check 0.9),
and any difference between PPE members comes from their parameters and perturbations, not from the replay.

Requirements found on the way (all in `ppe_noise_v4.sh`):

- the SCAM case must read **exactly the forcing case's inputs**: `ncdata`, CLM `finidat` together with its
  `use_init_interp`/`init_interp_method` (setting `finidat` by hand otherwise turns the interpolation off),
  `ext_frc_specifier`, and **every nudging setting**, including **`Model_Times_Per_Day`**, which is not
  named `Nudge_…`. Without it SCAM nudged with the default sampling and the column was off by up to 0.25 K
  from the first step;
- after setup, compare the SCAM case's `atm_in` and `lnd_in` with the forcing case's, excluding only the
  SCAM, history and container settings; the list of other differences must be empty;
- `BFBFLAG` makes no difference to the replay;
- the "co2/ch4/f11 volume mixing ratio = 0" lines in a SCAM `atm.log` are only the startup report: in
  CAMIOP replay the greenhouse gases are read from the IOP file every step (also in exact runs).

### 6.2 Noise floor

Eight members at Manus (the base case and seven with `pertlim` = ±5e-15 … 3e-14), 30 days from 2002-08-25,
analysed with `noise_floor_v1.py` (daily means on tape 1; statistics over days 2–30).

**How quickly the noise floor is reached** (member `p01`, `pertlim = 1e-14`, difference from the exact
column):

| Time | Size of the difference | Where |
|---|---|---|
| step 1 (30 min) | 10⁻¹³–10⁻¹⁰ K aloft; **10⁻⁶–10⁻⁵ K below 500 hPa**, q ~10⁻⁹ kg/kg | moist physics amplifies the 10⁻¹⁴ perturbation ~10⁶× in one step |
| step 3 (first hourly radiation call after the start) | **~10⁻³ K over the whole column**, stratosphere included | different clouds change radiative heating everywhere |
| step 6 (3 h) | ~10⁻² K | |
| day 1 | **0.1–0.2 K** (column maximum), 2–3×10⁻⁴ kg/kg | **saturated**: the noise floor |
| days 2–30 | 0.1–0.34 K, 10⁻⁴–8×10⁻⁴ kg/kg; nearly zero in suppressed periods (Sep 4–7) | held by the nudging |

**Expected range of the noise floor (daily means, days 2–30):**

| Metric | Member spread | Base day-to-day variability | Ratio |
|---|---|---|---|
| Precipitation (PRECT) | 0.012 mm/d | 2.2 mm/d | 0.005 |
| Latent heat flux (LHFLX) | 0.31 W/m² | 75 W/m² | 0.004 |
| Sensible heat flux (SHFLX) | 0.05 W/m² | 4.2 W/m² | 0.011 |
| Total cloud (CLDTOT) | 0.008 | 0.25 | 0.031 |
| Net LW at TOA (FLNT) | 0.39 W/m² | 8.7 W/m² | 0.045 |
| Net SW at TOA (FSNT) | 2.2 W/m² (up to 5.5 on rainy days) | 10.3 W/m² | **0.215** |

| Profile (member spread, daily means) | Range over the column | Largest at |
|---|---|---|
| T | 0.0002–0.012 K | 887 hPa (top of the boundary layer) |
| Q | ~0–0.022 g/kg | 887 hPa |
| CLOUD | ~0–0.006 | upper troposphere (143 hPa) |
| Nudge_T | 0.001–0.046 K/d (variability 0.3–1.2 K/d) | 887 hPa |
| Nudge_Q | ~0–0.08 g/kg/d (variability up to 2.7 g/kg/d in the lower troposphere) | 887 hPa |
| Nudge_U, Nudge_V | ~10⁻¹⁶ (zero) | not a free quantity in replay (winds from the forcing) |

**What the noise floor says for the design.**

- **The PPE approach is validated**: the replay is exact, and the intrinsic noise of a member is a few
  percent of the day-to-day variability or less for precipitation, surface fluxes, cloud cover, OLR and
  the T/Q nudging tendencies. A parameter change whose effect is comparable to a few percent of the
  day-to-day variability is detectable in a **single realization**.
- **TOA shortwave is the exception** (noise ~20 % of variability, up to 5 W/m² on rainy days): SW-based
  targets need averaging over days and/or a few members per parameter set.
- **The noise is regime-dependent**: large in convective periods, nearly zero in suppressed ones. A member's
  sensitivity should be judged against the noise *for the same days*, and windows should sample a range of
  regimes.
- **Noise is largest at the top of the boundary layer** (~890 hPa), in both temperature and moisture
  tendencies: tuning targets there need the most samples.
- **Wind nudging tendencies are not a usable metric in replay mode** (`scm_use_obs_uv`: winds come from the
  forcing). The PPE's nudging metrics are Nudge_T and Nudge_Q.
- **Discard the first day** of each member for noise-sensitive statistics (noise spin-up ~1 day).
- To do: the same at land sites (SGP, Darwin), where land–atmosphere coupling may amplify differences more.

### 6.3 Nudging strength and the signal a parameter change must overcome

**The nudging setup.** CAM's nudging adds, to each nudged variable X, the relaxation tendency

    F_nudge = (Nudge_Xcoef / Nudge_Step) * (X_target - X_model)

(`nudging.F90`), with `Nudge_Step = 86400 / Nudge_Times_Per_Day`. Our settings:

| Setting | Value | Meaning |
|---|---|---|
| `Nudge_Times_Per_Day` | 24 | hourly ERA5 targets (`Nudge_Step` = 3600 s) |
| `Nudge_Force_Opt` | 1 | target linearly interpolated in time between analyses |
| `Model_Times_Per_Day` | 48 | the model state is sampled every 30-minute step |
| `Nudge_Ucoef`, `Vcoef`, `Tcoef`, `Qcoef` | 0.1667 | relaxation time scale τ = 3600 s / 0.1667 = **6 hours** |
| `Nudge_Uprof` … `Qprof` | 1 | the same strength at all levels and columns |
| `Nudge_PScoef` | 0 | surface pressure not nudged |

With a 30-minute step, each step removes 1800/21600 ≈ **8 %** of a deviation from the target. That is exactly
the per-step decay seen in the replay test before `Model_Times_Per_Day` was fixed, and in the noise-floor
member between radiation calls. In SCAM replay the winds come from the forcing (`scm_use_obs_uv`), so only
T and Q are effectively nudged in the member.

**Where a parameter change shows up.** If a parameter change alters the column's physics tendency by ΔF
(say in K/day), the nudging opposes it. After a few τ (i.e. within the first day) a near-balance sets in:

- the **nudging tendency changes by about −ΔF**: the full signal appears in `Nudge_T`/`Nudge_Q`;
- the **state** moves only by about ΔF·τ: 1 K/day of extra heating shifts T by only ~0.25 K.

This is why the PPE uses the nudging tendencies as primary metrics: with 6-hour nudging they carry the whole
physics change, while the state (and hence the environment the column sees) stays close to ERA5.

**What a change has to overcome.** From the noise floor (6.2), the daily-mean `Nudge_T` noise is
0.001–0.046 K/day (largest near 890 hPa) and `Nudge_Q` up to 0.08 g/kg/day. A parameter change whose
tendency effect is a few times that, roughly **≥0.1–0.15 K/day** near the top of the boundary layer and
much less above, is detectable in a single member's daily mean; averaging N independent days lowers the
noise by about √N. Typical tuning-parameter changes to convection, cloud macrophysics or the boundary-layer
scheme change heating and moistening by tenths of K/day to several K/day in active regimes, well above this
floor; in suppressed regimes both the noise and the signal become small.

**How the nudging strength sets the noise floor (expected, to be tested).** The same relaxation damps the
chaotic divergence between members:

- **stronger nudging** (smaller τ) keeps members closer together in their *state*, but the nudging tendency
  needed to do so scales like (state difference)/τ, so the *tendency* noise grows; for a randomly forced
  deviation the state noise scales roughly like √τ and the tendency noise like 1/√τ;
- **weaker nudging** lets members drift further apart and away from ERA5: larger state noise, smaller
  tendency noise, and a physics change can then feed back on its environment, mixing the parameter's direct
  effect with the column's response to a different state.

Since the signal in the nudging tendency (≈ −ΔF) does not depend on τ once a few τ have passed, the
signal-to-noise ratio of the tendency metrics is expected to improve roughly like √τ, at the cost of a
less-constrained, less-observed environment. 6 hours is a compromise between the two. The relation is easy
to measure with the existing machinery: repeat the 8-member Manus noise floor with `Nudge_Tcoef`/`Qcoef` =
0.0833 (12 h) and 0.333 (3 h), with matching forcing segments.

## 7. CAMIOP output volume and alternatives

Global ne30 CAMIOP every step costs **0.5 GB per step, ~24 GB per model day**: for 2002–2008 about
**60 TB**. The PPE needs only selected columns: one Manus column for 37 days is **19.5 MB** (≈0.5 MB per
column per day), i.e. about 1.4 GB per column for 2002–2008, or ~135 GB for 100 columns. CAMIOP must stay
**every step** for an exact replay (it carries the state and the dynamical forcing).

Alternatives, in order of preference for production:

1. **CAM writes the columns directly (column output).** CAM's history can write only selected columns
   (`fincl#lonlat` on a tape carrying the CAMIOP fields). The continuous run then writes kilobytes to
   megabytes per day, with no global files. Two things need a short test: whether the dynamics-grid
   (`ncol_d`) CAMIOP fields work with column output, and **post-processing** the result into the layout SCAM
   expects for a CAMIOP file (one column per horizontal dimension `ncol`/`ncol_d` with `lat`/`lon`,
   `lat_d`/`lon_d`, the `tsec`/`bdate` time variables, the scalar series such as `co2vmr`, and variable names
   without column-output suffixes). SCAM selects the nearest column in a CAMIOP file, so one file may hold
   many columns.
2. **Regional boxes or column sets over regimes.** To avoid over-fitting the tuning to a few sites, write
   columns covering a range of regimes: tropical warm pool (Manus, Nauru), tropical land (Darwin),
   subtropical stratocumulus and trade-cumulus regions, midlatitude land (SGP) and storm tracks, and the
   Arctic (Barrow); either as lists of columns or as lat/lon boxes, with training and validation sets drawn
   from different columns and dates.
3. **Global CAMIOP for selected windows only, extracted and then deleted.** Branch runs for the PPE windows
   write global files; `camiop_extract_v3.py` extracts all sites in **one pass** (whole-variable reads,
   80–140 s per daily file on Derecho; 5 sites × 38 files in ~1 hour; 941 GB → 5 × 19.5 MB), and the global
   files are removed. Simple and already working; the cost is temporary storage and the extraction pass.
4. **Rechunked global files** (`nccopy -k nc4 -c time/48,lev/58,ncol/512,ncol_d/512`) if global files must
   be kept for later site selection: later extractions then read only a few chunks. The conversion itself
   reads and rewrites every file once.

## 8. CAPT-style use

The results also support **CAPT-style** experiments (short hindcasts that isolate fast-physics errors):

- the nudged 3-D state is close to the analysis within ~3 days, and SCAM replays it exactly, so SCAM runs
  started from the continuous run's state at any date are analysis-constrained;
- the round-off noise saturates within ~1 day and is small for most metrics, so **many short (2–5 day)
  SCAM runs** from many start dates and sites can measure a parameter's effect on fast physics, with the
  first day excluded and the noise floor of section 6 as the significance threshold;
- land and aerosol states come from the spun-up continuous run, so short runs do not drift through slow
  spin-up within their few days;
- turning off the nudging in the SCAM member after day 1 (free-running from the replayed state) would give
  the classic CAPT error growth relative to the 3-D/analysis column.

## 9. Tools

All of these are in `scripts/` (exact versions, with md5 sums in `scripts/README.md`); `PPE_RUNS.md` says
which experiment used which, and `PPE_DATA.md` where the data they produce are kept.

| Tool | Purpose |
|---|---|
| `ppe_segment_v5.sh` | 3-D forcing segment (historical configuration, ERA5 nudging, CAMIOP) |
| `fix_camiop_h2o_v1.sh`, `camiop_nml_diff_v1.sh` | normal FHIST external forcings for `-camiop` cases; namelist diff with and without `-camiop` |
| `fastroot_hist_v1.sh`, `mk_fastroot.sh`, `fast_install_cdf5_v1.sh` | extend the fast input-data mirror |
| `spinup_compare_v2.py` | day-by-day A−B comparison of two segments |
| `camiop_extract_v3.py` | site forcing files from global CAMIOP (one pass, all sites) |
| `ppe_noise_v4.sh` | SCAM base case and `pertlim` members, inputs copied from the forcing case and checked |
| `scam_diffs_v3.py` | replay fidelity: TDIFF/QDIFF per day, first nonzero step, profiles |
| `noise_floor_v1.py` | member spread of the PPE metrics, by day and level |
| `atmlog_diff_v2.sh` | compare two runs' `atm.log` setups (input files, reported settings) |

---

## Appendix A. Analysis methods

**Spin-up comparison (`spinup_compare_v2.py`, Appendix B).** For each field X and each common day d, with
daily means X_A and X_B on the ne30 columns i (and, for 3-D fields, all levels k) and column areas w_i
(times land fraction for CLM fields):

    D(d) = sqrt( Σ w_i (X_A − X_B)² / Σ w_i )          RMS difference A−B
    V(d) = sqrt( Σ w_i (X_A − mean_w(X_A))² / Σ w_i )   spatial RMS variability of A
    R(d) = D(d) / V(d)                                   normalized difference (dimensionless)

The sums run over every column and level (levels weighted equally, not by mass). V is the standard deviation
of the field's own pattern on that day, so R compares the A−B difference with the size of the field's
structure: R ≈ 0 for identical runs, R ≈ √2 for two unrelated states with the same variability. Normalizing
makes fields with different units comparable. For 3-D fields, V includes the vertical structure (for T,
roughly 30 K from surface to stratosphere), so a normalized T difference of 0.001 corresponds to an RMS
difference of a few hundredths of a kelvin. The spin-up length S of a field is the first day after which R
stays within 1.2× its plateau (the median of the last 7 days); for fields already at a very small floor this
criterion is too strict (it counts a drift from 0.002 to 0.001 as "not converged"), so the R values
themselves are the result, and S is only a guide. At three sites the column-mean |T_A − T_B| is also given.

**Single-column forcing (`camiop_extract_v3.py`, Appendix C).** For each site, the nearest column on each
horizontal dimension (`ncol`, `ncol_d`) by great-circle distance; one pass over the daily CAMIOP files, each
variable read whole and every site's column taken from it; time concatenated; variables without a horizontal
dimension copied (time series per step, others once). The output's time dimension has a **fixed** size (the
total number of samples, counted first), not UNLIMITED: a record layout would interleave every
time-dependent variable, so reading one variable's whole series (SCAM reads the time axis at startup) would
touch the whole file, the same slow layout the fast input-data mirror removes. (Version 2, used for the
Manus forcing in section 6, wrote an UNLIMITED time dimension; `nccopy -u` converts such files without
changing their data.)

**Replay fidelity (`scam_diffs_v3.py`, Appendix D).** SCAM's `TDIFF` and `QDIFF` (the member's T and Q
minus the forcing column's, written every step): per step the maximum absolute value over the column, then
the first step where it is nonzero and the maximum per day; optionally the values by level for the first
steps.

**Noise floor (`noise_floor_v1.py`, Appendix E).** For the base case and its `pertlim` members (n = 8),
daily means on tape 1 at the column. For each metric and day d: the base value and the sample standard
deviation across the n members, s(d). Summary over days 2…N (day 1 excluded as the noise's spin-up):
the mean spread s̄ = mean_d s(d), the base case's day-to-day variability σ = std_d(X_base(d)), and the ratio
s̄/σ. For profiles the same at each level. s(d) is the noise floor of a single member's daily mean; σ is the
size of the day-to-day changes the PPE metrics are meant to capture.

## Appendix B. Spin-up comparison: `spinup_compare_v2.py`

```python
#!/usr/bin/env python3
"""spinup_compare_v2.py CASE_A CASE_B [--run-root DIR] [--plateau-days N]

Spin-up length of a PPE forcing segment: CASE_B starts later than CASE_A (same configuration).
For every model day both have daily means for (CAM h0, CLM h0), report the global, area-weighted
RMS difference A-B, normalized by the spatial RMS variability of A on that day (dimensionless, so
fields can be compared), and at the sites the absolute difference of the column mean.  The spin-up
length S per field is the first day from which the difference stays within 1.2 x its plateau (the
median of the last N days, default 7): before that, B still remembers its initial state.
"""
import argparse, glob, os, re, sys
import numpy as np
from netCDF4 import Dataset

ap = argparse.ArgumentParser()
ap.add_argument('a'); ap.add_argument('b')
ap.add_argument('--run-root', default='/glade/derecho/scratch/jet')
ap.add_argument('--plateau-days', type=int, default=7)
args = ap.parse_args()
CAMV = ['T', 'Q', 'U', 'V', 'CLOUD', 'num_a1', 'num_a2', 'num_a3', 'num_a4',
        'PS', 'TS', 'PRECC', 'PRECL', 'CLDTOT', 'LHFLX', 'SHFLX', 'FLNT', 'FSNT']
CLMV = ['H2OSOI', 'TSOI', 'EFLX_LH_TOT', 'FSH', 'SNOWDP']
SITES = {'manus': (-2.06, 147.43), 'nauru': (-0.521, 166.916), 'darwin': (-12.425, 130.892)}

def files(case, pat):
    fs = sorted(glob.glob(os.path.join(args.run_root, case, 'run', f'{case}.{pat}.*.nc')))
    out = {}
    for f in fs:
        m = re.search(r'\.(\d{4}-\d\d-\d\d)-\d{5}\.nc$', f)
        if m:
            out[m.group(1)] = f
    return out

def nearest(lat, lon, t):
    d = np.pi / 180.
    h = np.sin(0.5*d*(lat - t[0]))**2 + np.cos(d*t[0])*np.cos(d*lat)*np.sin(0.5*d*(lon - t[1]))**2
    return int(np.argmin(h))

def compare(pat, varlist, hdim, label):
    fa, fb = files(args.a, pat), files(args.b, pat)
    days = sorted(set(fa) & set(fb))
    # the file dated after the last full day holds only the final step: not a daily mean
    days = [d for d in days if not (d == days[-1] and len(days) > 1 and d.endswith('-01') and d > days[0])] if days else days
    if not days:
        print(f'{label}: no common days ({len(fa)} files for A, {len(fb)} for B)'); return
    res = {v: [] for v in varlist}
    site = {s: [] for s in SITES}
    with Dataset(fa[days[0]]) as d:
        w = np.asarray(d['area'][:], np.float64).ravel() if 'area' in d.variables else None
        if 'landfrac' in d.variables:
            lf = np.asarray(d['landfrac'][:], np.float64).ravel()
            w = w * np.where(np.isfinite(lf), lf, 0.0)
        lat = np.asarray(d['lat'][:], np.float64).ravel() if 'lat' in d.variables else None
        lon = np.asarray(d['lon'][:], np.float64).ravel() if 'lon' in d.variables else None
        sidx = {s: nearest(lat, lon, t) for s, t in SITES.items()} if (lat is not None and lat.size == w.size) else {}
    for day in days:
        with Dataset(fa[day]) as da, Dataset(fb[day]) as db:
            for v in varlist:
                if v not in da.variables or v not in db.variables:
                    res[v].append(np.nan); continue
                xa = np.ma.filled(da[v][:].astype(np.float64), np.nan).reshape(-1, w.size)
                xb = np.ma.filled(db[v][:].astype(np.float64), np.nan).reshape(-1, w.size)
                ok = np.isfinite(xa) & np.isfinite(xb) & (w > 0)
                ww = np.broadcast_to(w, xa.shape)[ok]
                dif = np.sqrt(np.sum(ww * (xa - xb)[ok]**2) / np.sum(ww))
                mean = np.sum(ww * xa[ok]) / np.sum(ww)
                var = np.sqrt(np.sum(ww * (xa[ok] - mean)**2) / np.sum(ww))
                res[v].append(dif / var if var > 0 else np.nan)
                if v == 'T' and sidx:
                    for s, i in sidx.items():
                        site[s].append(float(np.nanmean(np.abs(xa[:, i] - xb[:, i]))))
    print(f'\n== {label}: {len(days)} common days, {days[0]} .. {days[-1]}')
    print('   normalized global RMS difference A-B by day (day 1 = first common day); S = days to discard before the difference stays at its plateau')
    print('   %-12s' % 'field' + ''.join('%7d' % (k + 1) for k in range(len(days))) + '   S')
    n = args.plateau_days
    for v in varlist:
        r = np.array(res[v])
        if np.all(np.isnan(r)):
            continue
        plateau = np.nanmedian(r[-n:]) if len(r) >= n else np.nan
        s = '-'
        if np.isfinite(plateau):
            within = r <= 1.2 * plateau + 1e-30
            for k in range(len(r)):
                if np.all(within[k:]):
                    s = str(k); break
        print('   %-12s' % v + ''.join('%7.3f' % x for x in r) + '   ' + s)
    if any(site.values()):
        print('   T at sites, mean |A-B| over the column (K)')
        for s, vals in site.items():
            print('   %-12s' % s + ''.join('%7.3f' % x for x in vals))

compare('cam.h0a', CAMV, 'ncol', 'CAM daily means')
compare('clm2.h0a', CLMV, 'lndgrid', 'CLM daily means (land, area x landfrac weighted)')
```

## Appendix C. Single-column forcing extraction: `camiop_extract_v3.py`

```python
#!/usr/bin/env python3
"""camiop_extract_v3.py CASE OUTDIR [--sites NAME:LAT:LON,...] [--run RUNDIR]

Cut a PPE segment's global CAMIOP files (CASE.cam.h1i.<date>-00000.nc, one per model day) down to
single columns, one file per site for the whole segment: OUTDIR/<CASE>.<site>.camiop.nc.

For each site the nearest column is found separately on each horizontal dimension (ncol_d with
lat_d/lon_d, ncol with lat/lon), by great-circle distance; every variable keeps its dimensions with
the horizontal one reduced to 1, so SCAM reads the file like the global one (its reader accepts any
set of columns).  Variables without a horizontal dimension are copied (time-dependent ones
concatenated along time).  Output format: 64-bit offset netCDF.
Default sites: Manus, Nauru, Darwin, Barrow, SGP.
"""
import argparse, glob, math, os, sys
import numpy as np
from netCDF4 import Dataset

SITES = 'manus:-2.06:147.43,nauru:-0.521:166.916,darwin:-12.425:130.892,barrow:71.323:203.389,sgp:36.605:262.515'
ap = argparse.ArgumentParser()
ap.add_argument('case'); ap.add_argument('outdir')
ap.add_argument('--sites', default=SITES)
ap.add_argument('--run', default=None, help='run directory (default /glade/derecho/scratch/jet/CASE/run)')
a = ap.parse_args()
run = a.run or f'/glade/derecho/scratch/jet/{a.case}/run'
files = sorted(glob.glob(os.path.join(run, f'{a.case}.cam.h1i.*.nc')))
if not files:
    sys.exit(f'no CAMIOP files {a.case}.cam.h1i.*.nc in {run}')
sites = [(s.split(':')[0], float(s.split(':')[1]), float(s.split(':')[2])) for s in a.sites.split(',')]
os.makedirs(a.outdir, exist_ok=True)
HDIMS = {'ncol_d': ('lat_d', 'lon_d'), 'ncol': ('lat', 'lon')}

def nearest(lats, lons, tlat, tlon):
    d = math.pi / 180.
    h = np.sin(0.5*d*(lats - tlat))**2 + np.cos(d*tlat)*np.cos(d*lats)*np.sin(0.5*d*(lons - tlon))**2
    return int(np.argmin(h))

with Dataset(files[0]) as d0:
    cols = {}   # site -> {hdim: index}
    for name, tlat, tlon in sites:
        cols[name] = {}
        for hd, (vla, vlo) in HDIMS.items():
            if hd in d0.dimensions and vla in d0.variables:
                la = np.asarray(d0[vla][:], np.float64); lo = np.asarray(d0[vlo][:], np.float64)
                i = nearest(la, lo, tlat, tlon)
                cols[name][hd] = i
                print(f'{name:8s} {hd:7s} column {i+1:6d} at {la[i]:9.4f} {lo[i]:9.4f}')
    tdim = [d for d, v in d0.dimensions.items() if v.isunlimited()]
    tdim = tdim[0] if tdim else 'time'

# one pass over the daily files: each variable is read whole (large contiguous reads; a single column
# of a (time, lev, ncol) variable would be one small read per time and level) and every site's column
# is taken from it
outs = {}
# total number of time samples, so the output's time dimension can be fixed (not UNLIMITED): a
# record (unlimited) layout interleaves every time-dependent variable, and reading one variable's
# whole series (SCAM reads the time axis at startup) then touches the whole file
ntotal = 0
for f in files:
    with Dataset(f) as d:
        ntotal += len(d.dimensions[tdim])
with Dataset(files[0]) as d0:
    for name, _, _ in sites:
        out = os.path.join(a.outdir, f'{a.case}.{name}.camiop.nc')
        o = Dataset(out, 'w', format='NETCDF3_64BIT_OFFSET')
        o.setncatts({k: d0.getncattr(k) for k in d0.ncattrs()})
        o.setncattr('camiop_extract', f'{name}: columns {cols[name]} (0-based) from {len(files)} daily files of {a.case}')
        for dn, dm in d0.dimensions.items():
            if dn == tdim:
                o.createDimension(dn, ntotal)
            elif dn in HDIMS:
                o.createDimension(dn, 1)
            else:
                o.createDimension(dn, len(dm))
        for vn, v in d0.variables.items():
            nv = o.createVariable(vn, v.dtype, v.dimensions)
            nv.setncatts({k: v.getncattr(k) for k in v.ncattrs() if k != '_FillValue'})
        outs[name] = (out, o)
nt = 0
for k, f in enumerate(files):
    with Dataset(f) as d:
        d.set_auto_mask(False)
        n = len(d.dimensions[tdim])
        for vn, v in d.variables.items():
            dims = v.dimensions
            data = v[...] if dims else v[...]
            for name, (out, o) in outs.items():
                if any(dn in HDIMS for dn in dims):
                    sl = tuple(slice(cols[name][dn], cols[name][dn] + 1) if dn in HDIMS else slice(None) for dn in dims)
                    part = data[sl]
                else:
                    part = data
                if tdim in dims:
                    idx = [slice(None)] * len(dims); idx[dims.index(tdim)] = slice(nt, nt + n)
                    o[vn][tuple(idx)] = part
                elif k == 0:
                    o[vn][...] = part
    nt += n
    print(f'{k+1:3d}/{len(files)} {os.path.basename(f)}: {nt} time samples so far', flush=True)
for name, (out, o) in outs.items():
    o.close()
    print(f'wrote {out}: {nt} time samples')
```

## Appendix D. Replay fidelity: `scam_diffs_v3.py`

```python
#!/usr/bin/env python3
"""scam_diffs_v3.py CASE [CASE...] -- replay fidelity of SCAM runs: TDIFF and QDIFF (SCAM minus the
forcing column, written every step on the case's h1i tape).  Per day: max |TDIFF| (K) and max |QDIFF|
(kg/kg) over the column, and the first step where either is nonzero."""
import glob, os, sys
import numpy as np
from netCDF4 import Dataset, num2date
SCR = '/glade/derecho/scratch/jet'
args = sys.argv[1:]
nprof = 0
if '--profile' in args:
    i = args.index('--profile'); nprof = int(args[i + 1]); del args[i:i + 2]
for case in args:
    files = sorted(glob.glob(f'{SCR}/{case}/run/{case}.cam.h1i.*.nc'))
    if not files:
        print(f'== {case}: no h1i files'); continue
    t_all, td, qd = [], [], []
    for f in files:
        with Dataset(f) as d:
            tv = d['time']
            if len(tv) == 0:
                continue   # a file opened at the end of the run, without records
            t_all += [str(x)[:16] for x in num2date(tv[:], tv.units, getattr(tv, 'calendar', 'noleap'))]
            td.append(np.abs(np.asarray(d['TDIFF'][:])).reshape(len(tv), -1).max(axis=1))
            qd.append(np.abs(np.asarray(d['QDIFF'][:])).reshape(len(tv), -1).max(axis=1))
    td = np.concatenate(td); qd = np.concatenate(qd)
    nz = np.nonzero((td > 0) | (qd > 0))[0]
    first = f'step {nz[0]} ({t_all[nz[0]]})' if len(nz) else 'never'
    print(f'== {case}: {len(td)} steps, first nonzero difference: {first}')
    print(f'   max |TDIFF| {td.max():.3e} K   max |QDIFF| {qd.max():.3e} kg/kg')
    if nprof:
        # TDIFF and QDIFF by level for the first nprof steps (first file), with the level pressure
        with Dataset(files[0]) as d:
            T = np.asarray(d['TDIFF'][:nprof]).reshape(min(nprof, len(d['time'])), -1)
            Q = np.asarray(d['QDIFF'][:nprof]).reshape(T.shape[0], -1)
            p = None
            if 'lev' in d.variables:
                p = np.asarray(d['lev'][:])
        print('   TDIFF (K) by level, first steps  [lev hPa: step 1, 2, ...]')
        for k in range(T.shape[1]):
            if np.any(T[:, k] != 0) or np.any(Q[:, k] != 0):
                lab = f'{p[k]:8.2f}' if p is not None else f'{k:8d}'
                print(f'   {lab}  T ' + ' '.join(f'{x:9.2e}' for x in T[:, k]) + '   Q ' + ' '.join(f'{x:9.2e}' for x in Q[:, k]))
    days = sorted(set(s[:10] for s in t_all))
    print('   day         max|TDIFF| K   max|QDIFF| kg/kg')
    for day in days:
        i = [k for k, s in enumerate(t_all) if s.startswith(day)]
        print(f'   {day}   {td[i].max():.3e}      {qd[i].max():.3e}')
```

## Appendix E. Noise floor: `noise_floor_v1.py`

```python
#!/usr/bin/env python3
"""noise_floor_v1.py BASE [--members PREFIX] [--skip-days N]

Noise floor of a set of SCAM members (BASE and the cases named BASE.p*, or PREFIX*), from their daily
means on history tape 1 (cam.h0a): for each PPE metric, the spread among the members, day by day.

  surface/TOA metrics (PRECT, CLDTOT, LHFLX, SHFLX, FLNT, FSNT): per day the base value and the
     standard deviation across members; then, over the days after the first N (spin-up, default 1),
     the mean spread and the ratio of that spread to the base case's day-to-day variability
  profiles (T, Q, CLOUD, Nudge_T, Nudge_Q, Nudge_U, Nudge_V): by level, the member spread averaged over
     the same days, next to the base case's day-to-day variability at that level
"""
import argparse, glob, os, sys
import numpy as np
from netCDF4 import Dataset

SCR = '/glade/derecho/scratch/jet'
SURF = [('PRECT', 86400e3, 'mm/d'), ('CLDTOT', 1.0, 'frac'), ('LHFLX', 1.0, 'W/m2'), ('SHFLX', 1.0, 'W/m2'),
        ('FLNT', 1.0, 'W/m2'), ('FSNT', 1.0, 'W/m2')]
PROF = [('T', 1.0, 'K'), ('Q', 1e3, 'g/kg'), ('CLOUD', 1.0, 'frac'), ('Nudge_T', 86400.0, 'K/d'),
        ('Nudge_Q', 86400e3, 'g/kg/d'), ('Nudge_U', 86400.0, 'm/s/d'), ('Nudge_V', 86400.0, 'm/s/d')]

ap = argparse.ArgumentParser()
ap.add_argument('base')
ap.add_argument('--members', default=None, help='case-name prefix of the members (default BASE.p)')
ap.add_argument('--skip-days', type=int, default=1)
a = ap.parse_args()
prefix = a.members or a.base + '.p'
cases = [a.base] + sorted(os.path.basename(d) for d in glob.glob(f'{SCR}/{prefix}*') if os.path.isdir(d))

def load(case):
    fs = sorted(f for f in glob.glob(f'{SCR}/{case}/run/{case}.cam.h0a.*.nc'))
    out, lev = {}, None
    for f in fs:
        with Dataset(f) as d:
            if len(d['time']) == 0:
                continue
            if lev is None and 'lev' in d.variables:
                lev = np.asarray(d['lev'][:])
            for name, _, _ in SURF + PROF:
                if name in d.variables:
                    v = np.asarray(d[name][:], dtype=float)
                    v = v.reshape(v.shape[0], -1) if v.ndim <= 2 or name in [s[0] for s in SURF] else v.reshape(v.shape[0], v.shape[1])
                    out.setdefault(name, []).append(v)
    return {k: np.concatenate(v, axis=0) for k, v in out.items()}, lev

data, lev = {}, None
for c in cases:
    d, l = load(c)
    if d:
        data[c] = d; lev = lev if lev is not None else l
    else:
        print(f'   (no daily means for {c}, left out)')
cases = [c for c in cases if c in data]
if len(cases) < 3:
    sys.exit(f'need the base and at least 2 members with output; have {cases}')
nd = min(data[c]['PRECT'].shape[0] for c in cases)
s = a.skip_days
print(f'== noise floor: {len(cases)} cases ({cases[0]} and {len(cases) - 1} members), {nd} days; '
      f'statistics over days {s + 1}..{nd}')

print('\n   daily means at the column: base value / standard deviation across the members')
print('   day ' + ''.join(f'{n:>22s}' for n, _, _ in SURF))
print('       ' + ''.join(f'{"(" + u + ")":>22s}' for _, _, u in SURF))
for k in range(nd):
    row = []
    for n, f, _ in SURF:
        x = np.array([data[c][n][k, 0] for c in cases]) * f
        row.append(f'{x[0]:11.3f} /{x.std(ddof=1):9.3f}')
    print(f'   {k + 1:3d} ' + ''.join(f'{r:>22s}' for r in row))
print('\n   over days %d..%d:  mean member spread | base day-to-day variability | ratio' % (s + 1, nd))
for n, f, u in SURF:
    X = np.array([data[c][n][s:nd, 0] for c in cases]) * f          # (case, day)
    spread = X.std(axis=0, ddof=1).mean()
    var = X[0].std(ddof=1)
    print(f'   {n:8s} {spread:12.4f} {u:7s} | {var:12.4f} | {spread / var if var > 0 else np.nan:7.3f}')

print('\n   profiles over days %d..%d: mean member spread (base day-to-day variability), selected levels' % (s + 1, nd))
names = [p for p in PROF if all(p[0] in data[c] for c in cases)]
print('   lev hPa' + ''.join(f'{n + " (" + u + ")":>24s}' for n, _, u in names))
nl = data[cases[0]][names[0][0]].shape[1]
for k in range(0, nl, max(1, nl // 16)):
    row = []
    for n, f, _ in names:
        X = np.array([data[c][n][s:nd, k] for c in cases]) * f
        row.append(f'{X.std(axis=0, ddof=1).mean():10.3g} ({X[0].std(ddof=1):9.3g})')
    lab = f'{lev[k]:7.1f}' if lev is not None else f'{k:7d}'
    print(f'   {lab}' + ''.join(f'{r:>24s}' for r in row))
```
