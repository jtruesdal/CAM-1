# PPE data layout

Official location of the data the SCAM PPE framework uses and produces (Derecho, campaign storage, not
purged):

```
/glade/campaign/cgd/amp/jet/ppe/
  README.md                           points here
  FHIST_DARTC6.ne30_ne30_mg17/        one directory per configuration (compset alias . grid)
    MANIFEST.md                       every product: what, from which run (PPE_RUNS.md ID), script, commit
    initial/
      clm/ERA5_L1/                    CLM states from the Betacast ERA5 land run L1 (finidat), 1st of each
                                      month 2001-11 – 2009-01: 87 files, ~1 GB each, ~89 GB
      cam/                            CAM states at window starts (cam.i)
      restarts/YYYY-MM-DD/            full 3-D restart sets for branch runs
    camiop/
      sites/<start>_<end>/            extracted single-column forcing, <case>.<site>.camiop.nc (fixed time)
      columns/<set>/                  multi-column CAMIOP files (camiop_extract_v5 --combined, by reference ID), e.g. the
                                      reference set of REFERENCE_COLUMNS.md, one file per set and period
    nudging/                          ERA5 nudging files we produce ourselves (e.g. late 2001)
    analysis/<ID>/                    results of an experiment: outputs (text, small netCDF) and
      scripts/                        a frozen copy of the scripts that produced them (with md5 sums)
  land_spinup/                        provenance of the Betacast land runs (summaries, logs)
  inputdata_fast -> /glade/campaign/cgd/amp/jet/inputdata_fast
```

**Configuration directories.** Every product depends on the compset and grid, so everything lives under
`<compset alias>.<grid>`. CAM7 work will get its own, e.g. `FHISTC_LTso.<grid>/`.

**What stays elsewhere**

| Data | Location | Why |
|---|---|---|
| case directories | `/glade/campaign/cgd/amp/jet/cases/<case>` | CIME's place; names `PPE.<kind>.<details>` |
| run directories, global CAMIOP | `/glade/derecho/scratch/jet/<case>/run` | large and temporary: extract, then delete |
| fast input-data mirror | `/glade/campaign/cgd/amp/jet/inputdata_fast` | a full `DIN_LOC_ROOT`, shared with StormSPEED (linked here) |
| ERA5 nudging, 2002–2008 | `/glade/campaign/cesm/community/StormSPEED/ERA5_nudging_input_1h/2002-2008/ne30np4/L32/` | StormSPEED's set (`ERA5_x_ne30np4_L32_rgC2_WO.%y-%m-%d-%s.nc`), hourly 2002-01-01 00Z – 2008-12-31 23Z; moved here on 2026-12-04 from `/glade/campaign/cesm/stormspeed/…` (cases made before then: `scripts/ppe_nudgepath_v1.sh`) |
| ERA5 land forcing (DATM, 0.5°, 1950–2024) | `/glade/campaign/cgd/amp/zarzycki/DATM_FORCING/ERA5/` | Colin Zarzycki's set, used by Betacast |
| scripts | `tools/ppe/scripts/` on `compassdev` | one versioned source; `analysis/<ID>/scripts/` holds frozen copies |

**Rules**

- Every file added gets a line in the configuration's `MANIFEST.md`: path, what it is, the run it came from
  (`PPE_RUNS.md` ID and case), the script and version that made it, and the `compassdev` commit.
- Forcing files have fixed (not UNLIMITED) time dimensions (`nccopy -u` if needed).
- An experiment's results go to `analysis/<ID>/`, with the scripts that produced them copied into
  `analysis/<ID>/scripts/` from `tools/ppe/scripts/` at the time they were run.
- Large intermediate data (global CAMIOP, full histories) do not go here.

## Using the production CAMIOP data (E14, 2002)

Run `PPE.prod.2002`: global ne30 CAMIOP every step for 2002 (daily files, ~24 GB each, in
`/glade/derecho/scratch/jet/PPE.prod.2002/run`), a CAM initial file (`cam.i`) and restarts on the 1st of
every month.

- **Aerosols spin up in January.** They start from a year-2000 climatological state; use data from
  February on, and from mid-February for work sensitive to aerosols (the Aitken mode adjusts slowest).
- **The aerosols are CAM's own.** Nudging constrains T, Q, U and V only; aerosol removal follows CAM's
  precipitation, and emissions are CMIP6 historical. Comparisons with observed aerosols or
  aerosol–cloud measurements see CAM's aerosol state.
- **SCAM members start on the 1st of a month.** The CAMIOP files hold aerosol tendencies, not values;
  a member's initial state, aerosols included, comes from that month's `cam.i` (`ncdata`), and its land
  state from the CLM restart of the same date (`finidat`).
- **Within a member, aerosols evolve freely** unless relaxed to the 3-D column
  (`PPE_DESIGN_FINDINGS.md` §4.3).

