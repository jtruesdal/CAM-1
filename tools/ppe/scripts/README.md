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
| `ppe_data_setup_v1.sh` | create the PPE data tree (`PPE_DATA.md`), install the site files and frozen script copies | setup | `9be7bc13f3a17e99c2bce6ae4ab8b0b0` |

Paths inside the scripts (`CAMROOT`, `CASES`, scratch, the fast mirror) are Derecho's and the user's; adapt
them when running elsewhere. Scripts that write output take their output location as an argument.
