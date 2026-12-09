# PPE quick start: a SCAM perturbed-parameter experiment on the 2002 CAMIOP data

From nothing to an analyzed ensemble at one or more columns, using the global CAMIOP year 2002
(`PPE.prod.2002`) and the fast input data. Steps marked **(tested)** were run as written; the others
are new. Background and results: `PPE_GUIDE.md`, `PPE_DESIGN_FINDINGS.md`; runs: `PPE_RUNS.md`.

## 0. Setup (Derecho, tcsh)

```
source ~/workbench/scam_env.csh           # or: module load conda; conda activate scamppe
set S = /glade/campaign/cgd/amp/jet/collections/cam6_4_207_compassdev.102726/tools/ppe/scripts
```

- Code: branch `compassdev` of `jtruesdal/CAM-1` (SCAM column search, exact CAMIOP replay, SCAM restarts).
- Builds go through `qcmd`; scripts and checks need the `scamppe` Python environment (netCDF4, numpy).
- Cases are created in `/glade/campaign/cgd/amp/jet/cases`; runs write to scratch.

## 1. The forcing data

The 3-D run `PPE.prod.2002` (nudged FHIST, ne30, 2002) wrote CAMIOP output every step and a CAM
initial file on the 1st of every month. Its global files are in
`/glade/campaign/cesm/community/COMPASS_INFORM/FHIST_DARTC6.ne30_ne30_mg17/PPE.prod.2002/`
(see its `README.md`). SCAM reads one file holding the columns it needs:

- the 101 reference columns for 2002: `PPE.prod.2002.ref2002.camiop.nc` (`scripts/sites_reference_v2.txt`
  lists the IDs, names and groups);
- or a file for other columns or days, from the global files **(tested)**:

```
camiop_extract_v5.py PPE.prod.2002 OUTDIR --run RUNDIR --ids 4,6 --combined NAME
```

`--run` may be a directory of links to the days you need; each column is written once and the file
records `site_columns = "ID:name:column;…"`, so a case selects its column with `--site ID`.

## 2. A base case and the exactness check (tested)

```
bash $S/ppe_noise_v6.sh base PPE.mine.004 FORCING.nc PPE.prod.2002 2002-01-01 2 --site 4
qcmd -A P93300042 -l walltime=01:00:00 -- bash -c "cd /glade/campaign/cgd/amp/jet/cases/PPE.mine.004 && ./case.build | tail -n 1 && ./case.submit | tail -n 1"
python3 $S/scam_diffs_v3.py PPE.mine.004
```

Check after setup: the script compares the case's `atm_in`/`lnd_in` with `PPE.prod.2002`'s; the only
difference allowed is `write_camiop`. After the run, `scam_diffs_v3.py` must report
`first nonzero difference: never` (TDIFF = QDIFF = 0): the column replays the 3-D run exactly.

## 3. Starting later than 2002-01-01

SCAM is exact only from the forcing run's start. For later dates, run a **control** per column from
2002-01-01 with a restart on the 1st of every month, and branch members from those restarts (SCAM
restarts are bit-for-bit, tested):

```
bash $S/ppe_control_v1.sh PPE.ctl2002 FORCING.nc PPE.prod.2002 2002-01-01 12 4 1 6
```

(Build the first case, `PPE.ctl2002.004`, through `qcmd`; the others are `--keepexe` clones.) Do not start
from a monthly `cam.i`: it holds the post-physics state, and the column is off by a few tenths of a
kelvin for ~3 days.

## 4. Members

A member is a `--keepexe` clone of the base that differs only in its namelist:

```
bash $S/ppe_noise_v6.sh member PPE.mine.004 PPE.mine.004.m01 0.0 --site 4
echo "zmconv_c0_ocn = 0.0045" >> /glade/campaign/cgd/amp/jet/cases/PPE.mine.004.m01/user_nl_cam
```

- `pertlim` (the third argument) gives initial-condition noise members for the noise floor;
- parameters go into `user_nl_cam`; anything that changes the build (e.g. a different physics package)
  needs its own base;
- one executable serves every column: `--site ID` changes only `PTS_LAT`/`PTS_LON`.

## 5. Analysis

- noise floor from `pertlim` members **(tested)**: `noise_floor_v1.py BASE --members PREFIX --skip-days 1`;
- metrics from the nudging tendencies: `tools/ppe/ppe_analyze.py CONFIG` (`Nudge_T` in K/day,
  `Nudge_Q` in g/kg/day): the time mean (systematic error) and RMS profiles, mass-weighted over
  100-1000 hPa, each relative to the default member (`PPE_GUIDE.md` §7.5; config example
  `ppe_config.example.toml`).

## 6. Interpreting the results

- A parameter change matters only where it exceeds the noise floor: over days 2-30 the spread of
  `pertlim` members relative to the day-to-day variability is 0.005 (PRECT), 0.004 (LHFLX), 0.011 (SHFLX),
  0.031 (CLDTOT), 0.045 (FLNT), 0.215 (FSNT).
- Nudging (tau = 6 h) keeps the column near ERA5: a parameter's signal is mostly in the nudging
  tendencies, not in the state.
- Aerosols spin up in January and are CAM's own (not observed): use February on, mid-February on for
  aerosol-sensitive work.
- Within a member, aerosols evolve freely unless relaxed to the 3-D column (§4.3 of the findings).

## 7. Checklist when something is off

- Not exact from step 0: the case's inputs differ from the forcing run's (compare `atm_in`/`lnd_in`;
  common causes: `Model_Times_Per_Day`, `ext_frc_specifier`, `finidat`/`use_init_interp`).
- Not exact after a mid-run start: started from a `cam.i` instead of a control's restart.
- Land column with an ocean-only result (or the reverse): the column's surface fractions come from
  the meshes (`PTS_DOMAINFILE = mesh`); check `PTS_LAT`/`PTS_LON` and the `--site` ID.
