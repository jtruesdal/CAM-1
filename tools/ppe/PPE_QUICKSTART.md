# PPE quick start: a SCAM perturbed-parameter experiment on the 2002 CAMIOP data

From nothing to an analyzed ensemble at one or more columns, using the global CAMIOP year 2002
(`PPE.prod.2002`) and the fast input data. Steps marked **(tested)** were run as written; the others
are new. Background and results: `PPE_GUIDE.md`, `PPE_DESIGN_FINDINGS.md`; runs: `PPE_RUNS.md`.

There are two ways to build an ensemble, and they share steps 0-3:

- **scripted members** (step 4): one CIME case per member (`--keepexe` clones), for noise-floor members and
  single parameter changes;
- **the TOML workflow** (step 5): one built base case, members as plain run directories with patched
  namelists, a Latin hypercube over many parameters, metrics from the nudging tendencies. This is the
  workflow for a parameter ensemble.

Step 6 lays out how to design and run a PPE with either.

## 0. Setup (Derecho)

```
source ~/workbench/scam_env.csh           # or: module load conda; conda activate scamppe
```

- Code: branch `compassdev` of `jtruesdal/CAM-1` (SCAM column search, exact CAMIOP replay, SCAM restarts).
- Builds go through `qcmd`; scripts and checks need the `scamppe` Python environment (netCDF4, numpy,
  xarray). Below, `$S` is `.../cam6_4_207_compassdev.102726/tools/ppe/scripts` and `$T` is
  `.../tools/ppe`; in bash use `S=...`, in tcsh `set S = ...`, or write the paths out.
- Cases are created in `$PPE_CASES` (default `/glade/campaign/cgd/amp/jet/cases`); runs write to the
  user's scratch (`/glade/derecho/scratch/$USER/<case>/run`, executable in `.../<case>/bld/cesm.exe`).

### New users

The scripts default to the original user's locations; everyone else sets these (tcsh: `setenv NAME value`;
bash: `export NAME=value`), for example in their shell start-up file:

| Variable | Meaning | Default |
|---|---|---|
| `PPE_CAMROOT` | CAM checkout to build from (`compassdev`; your own clone, or a shared one you can read) | `/glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726` |
| `PPE_CASES` | your case directory (must exist) | `/glade/campaign/cgd/amp/jet/cases` |
| `PPE_FORCING_CASES` | where the forcing run's case is (read only) | `/glade/campaign/cgd/amp/jet/cases` |
| `PPE_FAST` | the fast input-data mirror (read only) | `/glade/campaign/cgd/amp/jet/inputdata_fast` |
| `PPE_PROJECT` | your account for the jobs | `P93300042` |
| `PPE_SCRATCH` | where `scam_diffs_v4.py` and `noise_floor_v2.py` find runs | `/glade/derecho/scratch/$USER` |

Then check, once, that you can read everything a case reads and write where cases go:

```
python3 $S/ppe_access_check_v1.py /glade/campaign/cgd/amp/jet/cases/PPE.smoke.004 \
    /glade/campaign/cgd/amp/jet/cases/PPE.prod.2002 --file FORCING.nc
```

It must end with `0 problems`. A Python environment with netCDF4, numpy and xarray is needed (e.g. a copy
of the `scamppe` conda environment); the TOML configuration's `case`, `base_rundir`, `exe`, `env_file` and
`ppe_root` point to your own base and scratch.

## 1. The forcing data

The 3-D run `PPE.prod.2002` (nudged FHIST, ne30, 2002) wrote CAMIOP output every step and a CAM
initial file on the 1st of every month. Its global files are in
`/glade/campaign/cesm/community/COMPASS_INFORM/FHIST_DARTC6.ne30_ne30_mg17/PPE.prod.2002/`
(see its `README.md`). SCAM reads one file holding the columns it needs:

- the 101 reference columns for 2002: `PPE.prod.2002.ref2002.camiop.nc` (`scripts/sites_reference_v2.txt`
  lists the IDs, names and groups; `REFERENCE_COLUMNS.md` describes them);
- or a file for other columns or days, from the global files **(tested)**:

```
camiop_extract_v8.py PPE.prod.2002 OUTDIR --run RUNDIR --ids 4,6 --combined NAME
```

`--run` may be a directory of links to the days you need; each column is written once and the file
records `site_columns = "ID:name:column;…"`, so a case selects its column with `--site ID`.

Extraction cost (Derecho, 2026-12-09): the global file of a day is 25 GB and has to be read whole; v8
reads it sequentially, **~23-31 s per day** in one process on a `develop` node, so a year takes
**~2.5-3 h** (use `qcmd -l walltime=05:00:00`; the default `qcmd` queue allows 6 h). Several workers on
one node do not help (`--workers 32`: less throughput than one process); leave `--workers` at 1. The
script refuses truncated daily files. Earlier versions: v5 hangs for hours on large outputs, v6/v7 read
2.35 times slower.

## 2. A base case and the exactness check (tested)

```
bash $S/ppe_noise_v8.sh base PPE.mine.004 FORCING.nc PPE.prod.2002 2002-01-01 2 --site 4
qcmd -A P93300042 -l walltime=01:00:00 -- bash -c "cd /glade/campaign/cgd/amp/jet/cases/PPE.mine.004 && ./case.build | tail -n 1 && ./case.submit | tail -n 1"
python3 $S/scam_diffs_v4.py PPE.mine.004
```

Check after setup: the script compares the case's `atm_in`/`lnd_in` with `PPE.prod.2002`'s; the only
difference allowed is `write_camiop`. After the run, `scam_diffs_v4.py` must report
`first nonzero difference: never` (TDIFF = QDIFF = 0): the column replays the 3-D run exactly.
History: tape 1 (`h0a`) daily means of the PPE metrics; tape 2 (`h1i`) every step: T, Q, TDIFF, QDIFF,
`Nudge_T`, `Nudge_Q` (what the TOML analysis reads); tape 3 (`h2a`, from v8 on) hourly means of the
quantities observations measure: precipitation, clouds, water paths, surface and TOA radiation, surface
fluxes, physics heating and moistening (`PPE_GUIDE.md` §7.6). A 1-day run takes under a minute.

## 3. Starting later than 2002-01-01

SCAM is exact only from the forcing run's start. For later dates, run a **control** per column from
2002-01-01 with a restart on the 1st of every month, and branch members from those restarts (SCAM
restarts are bit-for-bit, tested):

```
bash $S/ppe_control_v3.sh PPE.ctl2002 FORCING.nc PPE.prod.2002 2002-01-01 12 4 1 6
```

(Build the first case, `PPE.ctl2002.004`, through `qcmd`; the others are `--keepexe` clones.) Do not start
from a monthly `cam.i`: it holds the post-physics state, and the column is off by a few tenths of a
kelvin for ~3 days. Branching TOML members from a control's restarts is not supported yet (step 5).

## 4. Scripted members

A member is a `--keepexe` clone of the base that differs only in its namelist:

```
bash $S/ppe_noise_v8.sh member PPE.mine.004 PPE.mine.004.m01 0.0 --site 4
echo "zmconv_c0_ocn = 0.0045" >> /glade/campaign/cgd/amp/jet/cases/PPE.mine.004.m01/user_nl_cam
```

- `pertlim` (the third argument) gives initial-condition noise members for the noise floor;
- parameters go into `user_nl_cam`; anything that changes the build (e.g. a different physics package)
  needs its own base;
- one executable serves every column: `--site ID` changes only `PTS_LAT`/`PTS_LON`.

## 5. The TOML workflow (tested: smoke test, 2026-12-09)

The base is a step-2 case that has run once (its run directory holds the namelists the members copy, and
its output is the reference for `m0000`). One configuration file per experiment and column; start from
`$T/ppe_config.example.toml`. For a step-2 base the paths are:

```
case        = "/glade/campaign/cgd/amp/jet/cases/PPE.mine.004"
base_rundir = "/glade/derecho/scratch/jet/PPE.mine.004/run"
exe         = "/glade/derecho/scratch/jet/PPE.mine.004/bld/cesm.exe"
env_file    = "/glade/campaign/cgd/amp/jet/cases/PPE.mine.004/.env_mach_specific.sh"
ppe_root    = "/glade/derecho/scratch/<you>/scam_ppe/<experiment>/<column>"

[analysis]
tape = "h1i"           # required for ppe_noise_v7/v8 bases: Nudge_T is also on h0a and h2a
```

Then:

```
python3 $T/ppe_sample.py CONFIG       # members.csv: m0000 (the base's values) + Latin hypercube
python3 $T/ppe_setup.py CONFIG        # one directory per member; "N rundir paths rewritten" must be > 0
python3 $T/ppe_run.py CONFIG --name NAME
qsub <ppe_root>/NAME.pbs               # members run in parallel; DONE or FAILED in each directory
python3 $S/hist_bfb_v1.py <base run dir> <ppe_root>/m0000    # must print == BFB
python3 $T/ppe_analyze.py CONFIG      # ppe_metrics.nc and a table relative to m0000
```

- A parameter can be varied only if it appears exactly once in the base's `atm_in` (`ppe_setup.py` stops
  otherwise): check with `grep -i NAME <base run dir>/atm_in`. CAM's build-namelist writes the ZM,
  CLUBB and MG defaults there (checked for `zmconv_c0_ocn` and `zmconv_ke`; check the others once).
- `[run]`: on Derecho a small ensemble fits the `develop` queue (`queue = "develop"`, `ncpus` = members
  at once, `mem`); a large one uses `main` (128 cores). Each member's `time.txt` records its run time
  and peak memory: check it on a small ensemble before setting `max_parallel` for a large one.
- `[run] stop` overrides the run length of every member (in `nuopc.runconfig`); the base's run length
  and start date are the default. Members start at the base's start date.
- Members write their output next to their namelists; `cesm.log` and `atm.log` explain a FAILED member.

## 6. Designing and running a PPE

Recommendations from the measurements so far (`PPE_DESIGN_FINDINGS.md` §3, §4.3, §6). Numbers in
brackets are what was measured or used; the rest are starting points to revise as results come in.

**Parameters and members.**

- First wave: a Latin hypercube over **5-8 parameters** that act on the fast physics (ZM convection,
  CLUBB, MG microphysics; ranges from Eidhammer et al. 2024, as in the example configuration), about
  **10 members per parameter** plus `m0000` (`PPE_GUIDE.md` §7.3; e.g. 60-80 members for 7 parameters).
  All 11 parameters of the example configuration need ~110 members.
- Log-scale parameters spanning an order of magnitude or more (`scale = "log"`); the rest linear.
- One member per parameter set is enough for precipitation, surface fluxes, cloud cover, OLR and the
  T/Q nudging tendencies: their noise is a few percent of the day-to-day variability or less
  [PRECT 0.005, LHFLX 0.004, CLDTOT 0.031, FLNT 0.045]. **TOA shortwave** is the exception [0.215]:
  average over days or run 2-3 members per set if FSNT matters.
- Later waves: sample only the region not ruled out by history matching (`PPE_GUIDE.md` §7.8).

**Noise floor.** With every experiment and column, run **4-8 `pertlim` members** [8 at Manus,
`pertlim` 5e-15 to 3e-14] (step 4) and compute the floor with `noise_floor_v2.py` over the same days as the
analysis. The noise is regime-dependent (large in convective periods, near zero in suppressed ones) and
largest at the top of the boundary layer (~890 hPa); a parameter effect counts only where it is clearly
above the floor for the same days.

**Spin-up and analysis window.**

- **Member spin-up: 1 day.** Members diverge to the noise floor within a day, and the nudging balance
  (tau = 6 h) is set within a few tau. Use `spinup_hours = 24`.
- **Aerosols: skip January.** The forcing run starts on 2002-01-01, and its aerosols spin up over 3-5
  weeks (Aitken mode longer). Analyze from **February** on, from **mid-February** for aerosol-sensitive
  work. Until members can branch from a control's restarts (step 3), a TOML experiment runs from
  2002-01-01 and skips January in the analysis: `spinup_hours = 744` (to Feb 1) or `1080` (to Feb 15).
- **Within a member, aerosols evolve freely.** A parameter that changes precipitation changes wet removal,
  and the member's aerosols drift from the 3-D column's over weeks. Undecided (`PPE_DESIGN_FINDINGS.md`
  §4.3): relax the aerosols to the forcing column (`scm_relaxation`) to isolate the fast physics, or let
  them evolve. Until it is decided, keep analysis windows to **~1 month** and say which was used.
- **Window length:** about a month per window samples several convective and suppressed periods; use
  windows in different seasons for the annual cycle (the 2002 forcing covers the year).

**Columns.**

- Each column is its own base case (a `--keepexe` clone with `--site ID`, run once) and its own
  `ppe_root`; use the same `[params]` and `seed`, so every column has the same members.
- Start with the ARM sites (group A, IDs 1-7: SGP, North Slope, Manus, Nauru, Darwin, Eastern North
  Atlantic) for training, and keep columns of the same regimes from groups C and D for validation
  (`REFERENCE_COLUMNS.md`: split training and validation within each regime).
- Land columns (SGP, Darwin) have slower surface fluxes (weeks); the noise floor there is not measured yet.

**Metrics and analysis.**

- Primary: `Nudge_T` and `Nudge_Q` from the every-step tape. With 6-hour nudging a physics change ΔF
  shows up almost entirely as −ΔF in the nudging tendency, while the state moves only ~ΔF·tau. Wind
  nudging tendencies are zero in replay (winds come from the forcing) and are not a metric.
- `ppe_analyze.py`: per member, the mass-weighted `bias` (systematic correction) and `tot` (total
  correction) over 100-1000 hPa, relative to `m0000`; per-level profiles in `ppe_metrics.nc`.
- Detectable in a single member's daily mean: roughly **≥0.1-0.15 K/day** near the top of the boundary
  layer, much less aloft; averaging N days lowers the noise by about √N.
- Not yet in the tools: aggregation over columns and windows, the noise floor as a per-metric
  uncertainty, emulators and history matching (`PPE_GUIDE.md` §7.5-7.8). Nudging metrics can reward
  compensating errors: also compare precipitation, cloud and radiation with observations (§7.6).

**Cost.** A SCAM member runs a model day in seconds [1-day smoke base: 18 s CPU including startup]; a
month per member is minutes, so ensembles of ~100 members × several columns × a few windows fit in a few
node-hours. The extraction (step 1) and the controls (step 3) are the slow parts.

## 7. Interpreting the results

- A parameter change matters only where it exceeds the noise floor: over days 2-30 the spread of
  `pertlim` members relative to the day-to-day variability is 0.005 (PRECT), 0.004 (LHFLX), 0.011 (SHFLX),
  0.031 (CLDTOT), 0.045 (FLNT), 0.215 (FSNT).
- Nudging (tau = 6 h) keeps the column near ERA5: a parameter's signal is mostly in the nudging
  tendencies, not in the state.
- Aerosols spin up in January and are CAM's own (not observed): use February on, mid-February on for
  aerosol-sensitive work.
- Within a member, aerosols evolve freely unless relaxed to the 3-D column (§4.3 of the findings).

## 8. Checklist when something is off

- Not exact from step 0: the case's inputs differ from the forcing run's (compare `atm_in`/`lnd_in`;
  common causes: `Model_Times_Per_Day`, `ext_frc_specifier`, `finidat`/`use_init_interp`).
- Not exact after a mid-run start: started from a `cam.i` instead of a control's restart.
- Land column with an ocean-only result (or the reverse): the column's surface fractions come from
  the meshes (`PTS_DOMAINFILE = mesh`); check `PTS_LAT`/`PTS_LON` and the `--site` ID.
- TOML `m0000` not BFB with the base: a file the run needs is not copied into the member directories
  (`RUN_FILES` in `ppe_common.py`), or the base's run directory changed after the base run.
- `ppe_analyze.py` stops with "Nudge_T is on tapes h0a, h1i": set `[analysis] tape = "h1i"`.
- `ppe_setup.py` stops with "expected exactly one": the parameter is not in the base's `atm_in` (or twice).
