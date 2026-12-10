# PPE scripts

The exact versions of the scripts used in the PPE experiments (`PPE_RUNS.md`). **Never edit a script in
place**: a change makes a new version (`_v2`, `_v3`, …), so every experiment record keeps pointing at the
code that produced its results. The md5 sums identify the copies that were run on Derecho.

| Script | Purpose | Used in | md5 |
|---|---|---|---|
| `ppe_segment_v5.sh` | create a 3-D CAMIOP forcing segment (FHIST_DARTC6, ERA5 nudging, `-camiop`) | E04 | `34ba4cb4c70763ba4b4dba01285eb181` |
| `fix_camiop_h2o_v1.sh` | give `-camiop` cases the normal FHIST `ext_frc_specifier` | E04 | `ad03df0a7941a663542622af9f4e5166` |
| `camiop_nml_diff_v1.sh` | namelist of a case with vs without `-camiop` (reference case `PPE.ref.fhist.nocamiop`) | E03 | `b53f10a5c8134ae0686b6ea3a512beaa` |
| `fastroot_hist_v1.sh` | extend the fast input-data mirror to a case's `atm_in` files (calls `mk_fastroot.sh` from the fast-inputdata handoff, `~/ss_tools/fastroot/`) | E04 | `a7121d935c007eacd1d0b4e6472a80ba` |
| `fast_install_cdf5_v1.sh` | install one CDF5 fixed-dimension copy in the mirror (files over the classic limits) | E04 | `ace3c003f7dd19cc5e4d4c950ef21aa4` |
| `hist_abort_v1.sh` | ne3 reproducers of the `-camiop` history abort (`tsec`) | E02 | `d7268e3e150e110a035d42707fa972d6` |
| `spinup_compare_v2.py` | day-by-day A−B comparison of two segments (spin-up) | E04 | `202c8333412f272abc8a24c23f9a721a` |
| `camiop_extract_v2.py` | site forcing files from global CAMIOP (one pass; UNLIMITED time) | E05 | `b4141436df581eb9bcc871b5e4713a60` |
| `camiop_extract_v3.py` | the same with a fixed time dimension (use this) | after E05 | `7009217284cf0a098a48f6ad1aabe332` |
| `ppe_noise_v4.sh` | SCAM base case and `pertlim` members, inputs copied from the forcing case and checked | E06, E09 | `2acdf39f42830da6032310c1bd52178f` |
| `nf_trial_v1.sh` | short replay trials (other forcing file, `BFBFLAG`) as `--keepexe` clones | E07 | `5a47f34ca1176e314d0e472b12fa158c` |
| `scam_diffs_v3.py` | replay fidelity: `TDIFF`/`QDIFF` per day, first nonzero step, profiles | E06, E07, E09 | `bbf5e9d087e3c43b3cf440907898e29e` |
| `atmlog_diff_v2.sh` | compare two runs' `atm.log` setups (input files, reported settings) | E06 | `1cca4b0915dcd8b27e869ffebdd189e1` |
| `make_hist_testmod_v1.sh` | local SCT testmod: historical configuration at Manus | E08 | `345e69af4cb5cdde0a1154fd40135a15` |
| `make_hist_opt_testmod_v1.sh` | the same without CAM's `-debug` (optimized SCT) | E08 | `5c9b5f3cdeb7461ec22b497da7ed646e` |
| `noise_floor_v1.py` | member spread of the PPE metrics by day and level | E09 | `e958f57798446ab76b4f7915a9626522` |
| `nl.landspinup.derecho.ppe` | Betacast `auto-script.sh` namelist for the ERA5 land spin-up | E10 | `acd633f2ac9b2bc5c299cf45883274bf` |
| `ppe_land_adjust_v1.sh` | adjust the Betacast I case to our CLM configuration and compare `lnd_in` | E10 | `dd50cc490275c8b8c7ba4581ef2c3428` |
| `ppe_land_clone_v1.sh` | `--keepexe` clone of a built land case with another start (L2 from L1); `lnd_in` compared | E10 | `53a044da934156e691a3d8d5521ac9c7` |
| `nl.landspinup.derecho.ppe.v2` | version 2 of the Betacast namelist: `USER_JOB_PRIORITY=premium` | next land runs | `fd3f4a69bb91bf990e4f39970f3eaa70` |
| `ppe_land_streams_v1.py` | trim a land case's DATM stream file lists to the run's years | E10 | `49245a172a1b148e6794c54ecd8a8dbb` |
| `ppe_land_hist_v1.sh` | one monthly history tape with the convergence-analysis fields, no hourly tape | E10 | `a9cfacf67f3367880672ec8dfe811268` |
| `ppe_land_iotest_v1.sh` | short `--keepexe` clone of a land case for forcing-I/O tests | E11 | `b7b9ccd6e047c5aa25dda2c903221edc` |
| `ppe_land_testcase_v1.sh` | 1-node debugging copy of a land case (as run: `develop`, fixed by hand to `main`) | E11 | `ed36935653a94eab91fbc5532a468b26` |
| `ppe_land_testcase_v2.sh` | the same in `main` (CIME allows ≤ 63 tasks in `develop`) | use this | `085686ff1fa38185d3eb473536d728d8` |
| `land_memory_v1.py` | land memory by region: normalized L2 − L1 by year | E10 | `aab81b74c12d24bc527016f70253640f` |
| `land_sites_v1.py` | land memory at the site columns, against their anomaly variability | E10 | `13aa94a77728eb83a20761bec25c610d` |
| `ppe_land_install_v1.sh` | install L1's restarts and the E10 analysis outputs in the data tree | E10 | `3d118e860ad2fd99ee0d76942b4f8390` |
| `ppe_landab_v1.sh` | coupled land A/B member: nudged FHIST run with a given or the default land initial file | E12 | `98a6722dfad04475e545a4a65e2e2be7` |
| `ppe_segment_v6.sh` | forcing segment v6: `--finidat`, `--rest-days`, automatic H₂O-forcing fix | E13 | `b07517cbb4e9e706ac070bb03b4c5505` |
| `camiop_extract_v4.py` | v3 + `--combined` (all sites as columns of one file), `--sites-file`, `--neighbors N` | E13 | `5f38832fee3c544a4b778c34601860d4` |
| `ppe_noise_v5.sh` | SCAM members v5: `--pts` column choice, `--ncdata`/`--finidat` for mid-run starts, site switch for members | E13 | `4f7117c51b3378a1521ff2ae2d8d1611` |
| `sites_reference_v1.txt` | draft reference column list (`REFERENCE_COLUMNS.md`), `NAME LAT LON` | reference set | `1036b0f02d0d5f9dcc6f82e7a020e8a1` |
| `ppe_segment_v7.sh` | v6 with the moved ERA5 nudging data and nudging through 2008-12-31 | next forcing runs | `1982683bc735100a78fa64078f7f72e3` |
| `ppe_landab_v2.sh` | v1 with the moved ERA5 nudging data and nudging through 2008-12-31 | next land A/B runs | `6d9abe400e4b74446c9390fca9ada336` |
| `ppe_nudgepath_v1.sh` | point existing cases at the moved nudging data; check the start date's file exists | E12, E13 | `eae34e8af2fb9c218a068377169e32a3` |
| `sites_reference_v2.txt` | reference columns v2 with fixed IDs and groups (`ID NAME LAT LON GROUP`), incl. E3SM SCM library cases | reference set | `b63f071762c550bf2b223180b64c55ae` |
| `camiop_extract_v5.py` | v4 + `--ids`/`--groups` from the reference list; combined files hold each column once and record `ID:NAME:column` | reference set, E13 | `1dabd4b2b497b9e2cdc114051bb8467f` |
| `ppe_noise_v6.sh` | v5 + `--site ID` (base and member): the column of that ID in a combined forcing file | E13 | `6a7bb473300aaf5b17da4ca6cfee80d3` |
| `ppe_control_v1.sh` | one SCAM control run per reference column from the forcing run's start, monthly restarts (branch points for members) | production | `b56db0467deef623420c704d7d03eda5` |
| `ppe_production_v1.sh` | continuous CAMIOP forcing run: CAMIOP every step (`write_camiop`), monthly `cam.i` and restarts, one month per job | production | `ff2abc0bb6335faa32d36489d847cadf` |
| `ppe_data_setup_v1.sh` | create the PPE data tree (`PPE_DATA.md`), install the site files and frozen script copies | setup | `9be7bc13f3a17e99c2bce6ae4ab8b0b0` |
| `camiop_extract_v6.py` | v5 writing netCDF-4 classic, converted to 64-bit offset with `nccopy` at the end: v5 spent hours defining a large fixed-time output (each definition moved all allocated data); prints seconds per daily file | production (ref2002) | `29d235508535f1a31740a8f21b670f28` |
| `camiop_extract_v7.py` | v6 + `--workers N`: N processes read and cut daily files, the main process writes in day order (same output); stops on truncated daily files (they read as zeros) and on default-fill values | later years | `c913631d6d35c77c98144813bad323fd` |
| `camiop_extract_v8.py` | v7 + `--read records` (default): each daily file read record by record, i.e. sequentially (v7 read each variable across all records); `--read variables` keeps v7's order. A worker killed by the system stops the run instead of hanging it | later years | `1ef742b3e7776402d8eeafbaaed7d6ec` |
| `ppe_noise_v7.sh` | v6 + `Nudge_T`/`Nudge_Q` every step on tape 2, so a base serves the TOML workflow (`[analysis] tape = "h1i"`) | smoke test, production | `816f9974558d48de3f4fb0a9ec6a8dda` |
| `ppe_control_v2.sh` | v1 with cases from `ppe_noise_v7.sh` (controls can be TOML bases) | production | `28968eaaf129b804a04a8ca29a3484c3` |
| `hist_bfb_v1.py` | exact comparison of the CAM history files of two run directories (TOML `m0000` against its base) | smoke test | `bd14e50caeadbc2f81a2a2597e6cf95f` |
| `ppe_noise_v8.sh` | v7 + paths and account from `PPE_*` environment variables (any user); tape 3 (`h2a`) hourly means of the fields observations measure | production, other users | `0dbc5b54cc273f01a80a3c80d9108a22` |
| `ppe_control_v3.sh` | v2 using `ppe_noise_v8.sh`; `PPE_CASES` | production | `74311e7dc22c04f1013a20e4a5702d55` |
| `scam_diffs_v4.py` | v3 with the runs in `PPE_SCRATCH` (default `/glade/derecho/scratch/$USER`) | any user | `6699fc9f0e2a2b959a7dc2230d23fa57` |
| `noise_floor_v2.py` | v1 with the runs in `PPE_SCRATCH` (default `/glade/derecho/scratch/$USER`) | any user | `b8bd1e53eaf00ef885f69aa991e45c39` |
| `ppe_access_check_v1.py` | can the current user read every input of a case and write where cases go? | new users | `8e0e4cd055472f83b5499a1ec643707f` |

Paths inside the scripts (`CAMROOT`, `CASES`, scratch, the fast mirror) are Derecho's and the original
user's; from `ppe_noise_v8.sh`, `scam_diffs_v4.py` and `noise_floor_v2.py` on they come from `PPE_*`
environment variables (`PPE_QUICKSTART.md`, step 0, New users). Scripts that write output take their output location as an argument.
