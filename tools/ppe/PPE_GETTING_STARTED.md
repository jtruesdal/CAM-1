# SCAM PPE framework: getting started

*For new users. Code: `jtruesdal/CAM-1`, branch `compassdev` (2026-12-09 or later). Contact: John (`jtruesdal`).*

This framework runs perturbed-parameter ensembles (PPEs) of SCAM, CAM's single-column model, at
columns cut out of a nudged 3-D CAM run. Each SCAM column replays the 3-D run **exactly** (bit for
bit) with default parameters, so every difference in a member comes from its parameters. Members
are scored by the nudging tendencies (how hard ERA5 nudging has to pull the column back) and,
increasingly, against observations at the same place and time.

## 1. Where things are

**Documentation** (in the code, `tools/ppe/` on `compassdev`):

| File | What it is |
|---|---|
| `PPE_QUICKSTART.md` | step by step, from the forcing data to an analyzed ensemble; **step 0 "New users"**, step 5 the TOML workflow, step 6 how to design a PPE |
| `PPE_GUIDE.md` | background: design, metrics, analysis plan (emulators, history matching), observations (§7.6) |
| `PPE_DESIGN_FINDINGS.md` | what has been measured: exact replay, noise floor, nudging, aerosol spin-up |
| `REFERENCE_COLUMNS.md`, `scripts/sites_reference_v2.txt` | the 101 reference columns (IDs, names, groups) |
| `scripts/README.md` | every script with its version and md5 |

**Forcing data** (SCAM's input; read-only, on campaign storage):

```
/glade/campaign/cesm/community/COMPASS_INFORM/FHIST_DARTC6.ne30_ne30_mg17/PPE.prod.2002/camiop_sites/
    PPE.prod.2002.ref2002.camiop.nc          all 101 reference columns, 2002-01-01 to 2003-01-01, every 30 min (15 GB)
    PPE.prod.2002.ref2002_2days.camiop.nc    the same columns, 2002-01-01 and 02 only (for tests of up to 1 day)
```

A case picks its column with `--site ID` (IDs in `sites_reference_v2.txt`). The global CAMIOP files of
the whole year are in `.../PPE.prod.2002/` (25 GB per day); you only need them for columns that are not
among the 101 (`camiop_extract_v8.py`, quick start step 1).

**The forcing run** (its namelists are copied into every SCAM case; read-only):
`/glade/campaign/cgd/amp/jet/cases/PPE.prod.2002`.

**A working example** of everything below: base case `/glade/campaign/cgd/amp/jet/cases/PPE.smoke.004`
(Manus, 1 day) and its TOML ensemble in `/glade/derecho/scratch/jet/scam_ppe/smoke/` (config
`ppe_smoke.toml`, members `m0000`-`m0004`, `ppe_metrics.nc`).

## 2. Setup (once)

1. **Code.** Either clone your own:

   ```
   git clone -b compassdev https://github.com/jtruesdal/CAM-1.git /glade/work/$USER/CAM-compassdev
   cd /glade/work/$USER/CAM-compassdev && ./bin/git-fleximod update
   ```

   or use the shared checkout read-only (the default; see `PPE_CAMROOT` below).

2. **Python.** An environment with Python 3.11+, numpy, netCDF4, xarray (and `nccopy`, for extraction):

   ```
   module load conda
   conda create -n scamppe -c conda-forge python=3.12 numpy netcdf4 xarray libnetcdf
   conda activate scamppe
   ```

3. **Environment variables** (bash: `export NAME=value`; tcsh: `setenv NAME value`), e.g. in your
   shell start-up file:

   | Variable | Set to |
   |---|---|
   | `PPE_CAMROOT` | your clone (or leave unset for the shared checkout) |
   | `PPE_CASES` | your case directory, e.g. `/glade/work/$USER/cases` (create it) |
   | `PPE_PROJECT` | your project code |
   | `PPE_FORCING_CASES`, `PPE_FAST` | leave unset (the shared forcing case and input-data mirror) |
   | `PPE_SCRATCH` | leave unset (your scratch, `/glade/derecho/scratch/$USER`) |

   Below, `$S` is `$PPE_CAMROOT/tools/ppe/scripts` and `$T` is `$PPE_CAMROOT/tools/ppe` (write the paths
   out if you leave `PPE_CAMROOT` unset).

4. **Access check.** Can you read everything a case reads, and write where cases go?

   ```
   python3 $S/ppe_access_check_v1.py /glade/campaign/cgd/amp/jet/cases/PPE.smoke.004 \
       /glade/campaign/cgd/amp/jet/cases/PPE.prod.2002 \
       --file /glade/campaign/cesm/community/COMPASS_INFORM/FHIST_DARTC6.ne30_ne30_mg17/PPE.prod.2002/camiop_sites/PPE.prod.2002.ref2002.camiop.nc
   ```

   It must end with `0 problems`; otherwise send the list to John (it names every path you can't read).

## 3. Quick start, part 1: a base case and the exactness check (~30 min)

A 1-day SCAM run at Manus (ID 4) from the 2-day test file (`PPE.me.004` is your case's name):

```
bash $S/ppe_noise_v8.sh base PPE.me.004 \
    /glade/campaign/cesm/community/COMPASS_INFORM/FHIST_DARTC6.ne30_ne30_mg17/PPE.prod.2002/camiop_sites/PPE.prod.2002.ref2002_2days.camiop.nc \
    PPE.prod.2002 2002-01-01 1 --site 4
```

Expect: `create_newcase` and `case.setup` output, then a summary (`STOP_N: 1`, `PTS_LAT` about −1.84,
`PTS_LON` about 147.83, the `iopfile`), then `atm_in differences from PPE.prod.2002`: the only line
listed must be `write_camiop = .true.`.

Build and run (builds go through `qcmd`, never on the login node):

```
qcmd -A $PPE_PROJECT -l walltime=01:00:00 -- bash -c "cd $PPE_CASES/PPE.me.004 && ./case.build | tail -n 1 && ./case.submit | tail -n 1"
```

Expect `MODEL BUILD HAS FINISHED SUCCESSFULLY` (a line about FTorch's `buildlib` is harmless) and
`Submitted job case.run with id ...`. The run takes about a minute once it starts. Then:

```
python3 $S/scam_diffs_v4.py PPE.me.004
ls /glade/derecho/scratch/$USER/PPE.me.004/run/*.cam.h*.nc
```

Expect `first nonzero difference: never` (TDIFF = QDIFF = 0: the column replays the 3-D run exactly)
and four history files: `h0a` (daily means), `h0i`, `h1i` (every step, incl. `Nudge_T`, `Nudge_Q`) and
`h2a` (hourly means of the fields observations measure: precipitation, clouds, water paths, surface
and TOA radiation, surface fluxes, physics heating).

## 4. Quick start, part 2: a TOML ensemble and its analysis (~20 min)

Five members (the base's parameters plus a 4-member Latin hypercube over two convection parameters),
1 day each. Write the configuration (replace `<you>` and `<project>`; `$PPE_CASES` written out):

```
mkdir -p /glade/derecho/scratch/<you>/scam_ppe/smoke
cat > /glade/derecho/scratch/<you>/scam_ppe/smoke/ppe_smoke.toml << EOF
case = "<PPE_CASES>/PPE.me.004"
base_rundir = "/glade/derecho/scratch/<you>/PPE.me.004/run"
exe = "/glade/derecho/scratch/<you>/PPE.me.004/bld/cesm.exe"
env_file = "<PPE_CASES>/PPE.me.004/.env_mach_specific.sh"
ppe_root = "/glade/derecho/scratch/<you>/scam_ppe/smoke"

[sampling]
n_members = 4
seed = 20261209

[run]
machine = "derecho"
account = "<project>"
queue = "develop"
job_priority = "regular"
walltime = "00:30:00"
max_parallel = 5
ncpus = 8
mem = "40GB"

[params.zmconv_c0_ocn]
range = [0.01, 0.1]
scale = "log"

[params.zmconv_ke]
range = [1.0e-6, 1.0e-5]
scale = "log"

[analysis]
spinup_hours = 6
p_range_hpa = [100.0, 1000.0]
tape = "h1i"
EOF
```

Then (`CONFIG` = the file above):

```
python3 $T/ppe_sample.py CONFIG
python3 $T/ppe_setup.py CONFIG
python3 $T/ppe_run.py CONFIG --name smoke
qsub /glade/derecho/scratch/<you>/scam_ppe/smoke/smoke.pbs
```

Expect: `members.csv` with `m0000` (the base's values, 0.03 and 5e-6) and four members; five lines
`mNNNN: created (10 rundir paths rewritten)`; a job ID. When it has finished:

```
ls /glade/derecho/scratch/<you>/scam_ppe/smoke/m000?/DONE
python3 $S/hist_bfb_v1.py /glade/derecho/scratch/<you>/PPE.me.004/run /glade/derecho/scratch/<you>/scam_ppe/smoke/m0000
python3 $T/ppe_analyze.py CONFIG
```

Expect five `DONE` files; `== BFB` (member `m0000` reproduces the base bit for bit); and a table with
`m0000` at 1.000 and the other members' bias and total nudging relative to it, plus `ppe_metrics.nc`.
The numbers mean nothing yet (1 day, 6 h spin-up); this checks that the chain works.

## 5. From here

- **Designing a real experiment:** `PPE_QUICKSTART.md` step 6 (parameters and members, noise-floor
  members, spin-up: 1 day per member and January for the aerosols, analysis windows, columns, metrics,
  cost). For a run longer than 1 day, use the year file instead of the 2-day file.
- **Parameters** can be varied if they appear once in the base's `atm_in`
  (`grep -i NAME <base run dir>/atm_in`); `ppe_config.example.toml` has 11 ZM, CLUBB and MG parameters
  with ranges from Eidhammer et al. (2024).
- **Other columns:** one base per column (`--site ID`), same `[params]` and `seed`, its own `ppe_root`.
- **Known limits:**
  - TOML members start at the base's start date (2002-01-01); starting later from a control run's
    restarts is planned, not yet supported.
  - Observation-based metrics are not in the tools yet (the hourly `h2a` tape is the first step;
    `PPE_GUIDE.md` §7.6).
  - Aerosols evolve freely in each member; whether to relax them to the forcing column is still open.

Questions and problems: John (`jtruesdal`). If you change or add scripts, please keep to the convention in
`scripts/README.md` (new behavior → new version number, never edit a listed version in place).
