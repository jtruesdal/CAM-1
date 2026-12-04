# Reference column set for the SCAM PPE (version 2)

A permanent set of single columns to keep from the global CAMIOP runs, for PPE work on CAM's (and WRF's)
parameterizations. Campaign sites give observations to evaluate against; campaigns target recognizable
regimes whose climate holds from year to year, so sites from campaigns outside 2002–2008 are still useful.
Regime columns without a campaign widen the range of environments and provide **validation columns away
from the training sites** (the main defence against over-fitting).

**Status.** All entries are kept (decision of 2026-12-04), and group E adds the cases of E3SM's SCM IOP
library (`github.com/E3SM-Project/scmlib`, `E3SM_SCM_scripts`, commit `fb2b16c`), with the coordinates from
their run scripts; where a campaign was already listed, its coordinates were replaced by E3SM's (marked
"✓ (… run script)"). Entries marked "check" are still approximate (from memory). Several entries share
one ne30 column (e.g. the SGP campaigns): they keep their own IDs, and the extraction writes each column
once.

**IDs.** Every entry has a fixed ID. The machine-readable list is `scripts/sites_reference_v2.txt`
(`ID NAME LAT LON GROUP`); the scripts take IDs, ID ranges and groups:
`camiop_extract_v5.py … --ids 1-7,23 --combined <set>` or `--groups A,B`, and
`ppe_noise_v6.sh … --site ID` (the column of that ID in a combined forcing file). IDs are never reused or
renumbered: new entries get new IDs at the end.

**How to use them**

- Extract all columns into **one file** (`camiop_extract_v5.py --combined <set>`): SCAM picks the column
  nearest its `PTS_LAT`/`PTS_LON`, so a member's column is chosen by the case settings alone
  (`ppe_noise_v6.sh … --site ID`), with the same executable (to be confirmed by test E12).
- Use **blocks of neighbouring columns** around the main sites (`--neighbors 9`, about 300 km at ne30):
  campaign domains are larger than one ne30 column, and neighbours are extra samples of the same regime.
  To select a neighbour in SCAM, use that column's own `lat_d`/`lon_d` from the file as `PTS_LAT`/`PTS_LON`.
- Split **training and validation columns within each regime**, and across years.
- Size: ~0.5 MB per column per model day (~190 MB per column-year); 200 columns for 7 years ≈ 270 GB.


## A. ARM fixed sites (continuous observations)

| ID | Name | Site / case | Lat | Lon | Regime | Coordinates |
|---|---|---|---|---|---|---|
| 1 | sgp | Southern Great Plains, Lamont OK | 36.605 | -97.485 | midlatitude continental convection, low-level jet, land–atmosphere coupling | ✓ (used) |
| 2 | nsa | North Slope, Utqiaġvik (Barrow) | 71.323 | -156.609 | Arctic coastal, mixed-phase clouds, sea-ice edge | ✓ (used) |
| 3 | oliktok | North Slope, Oliktok Point | 70.495 | -149.886 | Arctic mixed-phase, coastal | check |
| 4 | manus | Tropical W Pacific, Manus | -2.060 | 147.425 | warm pool deep convection | ✓ (used) |
| 5 | nauru | Tropical W Pacific, Nauru | -0.521 | 166.916 | equatorial convection, ENSO-sensitive | ✓ (used) |
| 6 | darwin | Tropical W Pacific, Darwin | -12.425 | 130.892 | monsoon and break-period convection | ✓ (used) |
| 7 | ena | Eastern North Atlantic, Graciosa (Azores) | 39.091 | -28.026 | marine boundary layer, stratocumulus/cumulus | check |

## B. Campaigns inside the PPE period (2002–2008): observations and forcing coincide

| ID | Name | Site / case | Lat | Lon | Regime | Coordinates |
|---|---|---|---|---|---|---|
| 8 | crystalface | CRYSTAL-FACE (Jul 2002), S Florida | 25.5 | -81.0 | subtropical deep convection, anvil cirrus | check |
| 9 | ihop | IHOP_2002 (May–Jun 2002), S Great Plains / OK panhandle | 36.5 | -100.5 | convective initiation, dryline, low-level jet | check |
| 10 | name | NAME (Jul–Aug 2004), Sierra Madre Occidental | 24.0 | -106.5 | N American monsoon, orographic convection | check |
| 11 | mpace | M-PACE (Sep–Oct 2004), North Slope | 70.5 | -154.0 | Arctic mixed-phase (autumn) | ✓ (E3SM MPACE run script) |
| 12 | rico | RICO (Dec 2004–Jan 2005), upwind of Antigua | 17.97 | -61.46 | trade-wind cumulus, warm rain | ✓ (E3SM RICO run script) |
| 13 | masrad | MASRAD AMF (2005), Point Reyes CA | 38.09 | -122.96 | coastal stratocumulus, marine aerosol | check |
| 14 | amma | AMMA / AMF Niamey (2006) | 13.48 | 2.18 | West African monsoon, Sahelian convection, dust | check |
| 15 | samum | SAMUM-1 (May–Jun 2006), Ouarzazate, Morocco | 30.9 | -6.9 | Saharan dust, dry convective boundary layer | check |
| 16 | twpice | TWP-ICE (Jan–Feb 2006), Darwin | -12.4 | 130.9 | tropical monsoon convection (also darwin) | check |
| 17 | cops | COPS / AMF Black Forest (Jun–Aug 2007) | 48.54 | 8.40 | orographic convection, midlatitude land | check |
| 18 | clasic | CLASIC (Jun 2007), S Great Plains | 36.6 | -97.5 | land–cloud coupling, boundary-layer clouds (also sgp) | check |
| 19 | tc4 | TC4 (Jul–Aug 2007), Costa Rica / E Pacific | 10.0 | -84.0 | tropical convection, tropopause layer | check |
| 20 | shouxian | AMF China (2008), Shouxian | 32.56 | 116.78 | East Asian monsoon, polluted aerosol | check |
| 21 | isdac | ISDAC (Apr 2008), North Slope | 71.3 | -156.6 | Arctic mixed-phase (spring), aerosol (also nsa) | check |
| 22 | vocals | VOCALS-REx (Oct–Nov 2008), SE Pacific | -20.0 | -75.0 | subtropical stratocumulus, aerosol–cloud | check |
| 23 | vocals_pa | VOCALS Point Alpha (IMET buoy region) | -20.0 | -85.0 | remote stratocumulus deck | check |

## C. Campaigns outside the period, in regimes with a stable climatology

| ID | Name | Site / case | Lat | Lon | Regime | Coordinates |
|---|---|---|---|---|---|---|
| 24 | coare | TOGA COARE (1992–93), warm pool IFA | -2.1 | 154.69 | warm pool convection, westerly bursts | ✓ (E3SM TOGAII run script) |
| 25 | gate | GATE (1974), tropical E Atlantic | 9.0 | -24.0 | ITCZ convection, easterly waves | ✓ (E3SM GATEIII run script) |
| 26 | bomex | BOMEX (1969), Barbados | 15.0 | -60.0 | trade cumulus (classic LES case) | ✓ (E3SM BOMEX run script) |
| 27 | astex | ASTEX (1992), Azores / Santa Maria | 37.0 | -25.0 | stratocumulus-to-cumulus transition | check |
| 28 | dycoms | DYCOMS-II (2001), NE Pacific | 31.5 | -121.0 | stratocumulus | ✓ (E3SM DYCOMS RF01/RF02 run script) |
| 29 | fire | FIRE (1987), San Nicolas Island | 33.25 | -119.5 | stratocumulus | check |
| 30 | magic_sc | MAGIC (2012–13), LA–Hawaii transect, Sc end | 32.0 | -125.0 | stratocumulus | check |
| 31 | magic_cu | MAGIC, Cu end | 22.0 | -152.0 | trade cumulus | check |
| 32 | oracles | ORACLES (2016–18), SE Atlantic | -15.0 | 5.0 | stratocumulus under smoke | check |
| 33 | lasic | LASIC (2016–17), Ascension Island | -7.97 | -14.35 | Sc–Cu transition, smoke | check |
| 34 | goamazon | GoAmazon (2014–15), Manacapuru | -3.21 | -60.60 | Amazon deep convection, urban plume | check |
| 35 | lba | LBA-TRMM (1999), Rondônia | -10.8 | -62.0 | Amazon wet-season convection | check |
| 36 | dynamo | DYNAMO / AMIE (2011–12), Gan | -0.69 | 73.15 | Indian Ocean, MJO | check |
| 37 | kwajex | KWAJEX (1999), Kwajalein | 8.7 | 167.7 | tropical Pacific convection | check |
| 38 | mc3e | MC3E (2011), S Great Plains | 36.6 | -97.5 | midlatitude convection (also sgp) | check |
| 39 | cacti | CACTI (2018–19), Córdoba, Argentina | -32.13 | -64.73 | orographic deep convection, hail | check |
| 40 | tracer | TRACER (2021–22), Houston | 29.75 | -95.45 | coastal/urban convection, sea breeze | ✓ (E3SM TRACER run script) |
| 41 | sail | SAIL (2021–23), East River CO | 38.96 | -106.99 | mountain snow, orographic precipitation | check |
| 42 | epcape | EPCAPE (2023–24), La Jolla | 32.68 | -117.87 | coastal stratocumulus | ✓ (E3SM EPCAPE cases run script) |
| 43 | gvax | GVAX (2011–12), Nainital, India | 29.36 | 79.46 | Himalayan foothills, monsoon, aerosol | check |
| 44 | sheba | SHEBA (1997–98), Beaufort Sea drift | 76.0 | -165.0 | Arctic ocean / sea ice | check |
| 45 | mosaic | MOSAiC (2019–20), central Arctic drift | 86.0 | 120.0 | central Arctic sea ice | check |
| 46 | comble | COMBLE (2019–20), Andenes, Norway | 69.14 | 15.68 | cold-air outbreaks | check |
| 47 | micre | MICRE (2016–18), Macquarie Island | -54.5 | 158.9 | Southern Ocean supercooled clouds | check |
| 48 | socrates | SOCRATES (2018), S of Tasmania | -55.0 | 145.0 | Southern Ocean boundary-layer clouds | check |
| 49 | aware | AWARE (2015–16), McMurdo | -77.85 | 166.67 | Antarctic clouds | check |

## D. Regime columns without a campaign (coverage, validation)

| ID | Name | Site / case | Lat | Lon | Regime | Coordinates |
|---|---|---|---|---|---|---|
| 50 | nep_sc | NE Pacific deck | 25.0 | -125.0 | stratocumulus | (regime point) |
| 51 | sea_sc | SE Atlantic deck (Namibia) | -15.0 | 5.0 | stratocumulus (see oracles) | (regime point) |
| 52 | nea_sc | Canary deck | 25.0 | -20.0 | stratocumulus | (regime point) |
| 53 | sep_cu | SE Pacific trades | -10.0 | -110.0 | trade cumulus | (regime point) |
| 54 | hawaii_cu | Hawaii trades | 20.0 | -160.0 | trade cumulus | (regime point) |
| 55 | congo | Congo basin | -1.0 | 20.0 | tropical land convection | (regime point) |
| 56 | borneo | Maritime Continent (Borneo) | 0.5 | 114.0 | island convection, diurnal cycle | (regime point) |
| 57 | bob | Bay of Bengal | 15.0 | 90.0 | Indian monsoon, ocean | (regime point) |
| 58 | gangetic | Gangetic plain | 25.0 | 80.0 | Indian monsoon, land, aerosol | (regime point) |
| 59 | meiyu | Yangtze valley | 30.0 | 117.0 | Meiyu/Baiu front | (regime point) |
| 60 | natl_st | North Atlantic storm track | 50.0 | -30.0 | midlatitude cyclones, frontal clouds | (regime point) |
| 61 | npac_st | North Pacific storm track | 45.0 | -170.0 | midlatitude cyclones | (regime point) |
| 62 | so_st | Southern Ocean | -55.0 | 60.0 | storm track, supercooled clouds | (regime point) |
| 63 | sahara | central Sahara | 23.0 | 5.0 | dry convective boundary layer, dust | (regime point) |
| 64 | arabia | Arabian peninsula | 22.0 | 47.0 | dry convective boundary layer | (regime point) |
| 65 | sw_us | US Southwest (Arizona) | 33.0 | -112.0 | dry boundary layer, monsoon onset | (regime point) |
| 66 | tibet | Tibetan Plateau | 32.0 | 90.0 | high terrain, convection | (regime point) |
| 67 | andes | central Andes / Altiplano | -16.0 | -68.0 | high terrain | (regime point) |
| 68 | rockies | Colorado Front Range | 40.0 | -105.5 | orographic, lee convection | (regime point) |
| 69 | summit | Greenland Summit | 72.58 | -38.46 | ice sheet, stable boundary layer | (regime point) |
| 70 | spole | South Pole | -90.0 | 0.0 | Antarctic plateau | (regime point) |
| 71 | labrador | Labrador Sea | 58.0 | -55.0 | cold-air outbreaks, sea-ice edge | (regime point) |
| 72 | barents | Barents Sea | 75.0 | 35.0 | cold-air outbreaks, Arctic marine | (regime point) |
| 73 | siberia | central Siberia (Yakutsk) | 62.0 | 129.7 | continental Arctic land, permafrost | (regime point) |
| 74 | amazon_e | eastern Amazon | -2.0 | -55.0 | rainforest convection (validation for goamazon) | (regime point) |
| 75 | plains_n | northern Great Plains | 46.0 | -100.0 | midlatitude land (validation for sgp) | (regime point) |

## E. E3SM SCM IOP library cases not listed above (coordinates from their run scripts)

| ID | Name | Site / case | Lat | Lon | Regime | Coordinates |
|---|---|---|---|---|---|---|
| 76 | e3_aerosolindirect | E3SM AEROSOLINDIRECT (Shouxian, Nov 2008) | 32.55 | 116.78 | East Asian aerosol–cloud | = shouxian |
| 77 | e3_arm95 | E3SM ARM95 (SGP, Jul 1995) | 36.6 | -97.5 | midlatitude summer convection | = sgp column |
| 78 | e3_arm97 | E3SM ARM97 (SGP, Jun–Jul 1997) | 36.6 | -97.5 | midlatitude summer convection | = sgp column |
| 79 | e3_arm_shallow | E3SM ARM_shallow (SGP, 21 Jun 1997) | 36.6 | -97.5 | continental shallow cumulus | = sgp column |
| 80 | e3_cass | E3SM CASS (SGP, Jul 2000) | 36.605 | -97.485 | continental shallow cumulus | = sgp column |
| 81 | e3_lafe | E3SM LAFE (SGP, Aug 2017) | 36.605 | -97.485 | land–atmosphere feedbacks, shallow Cu | = sgp column |
| 82 | e3_racoro | E3SM RACORO (SGP, May 2009) | 36.6 | -97.5 | continental boundary-layer clouds | = sgp column |
| 83 | e3_sparticus | E3SM SPARTICUS (SGP, Apr 2010) | 36.6 | -97.5 | midlatitude cirrus | = sgp column |
| 84 | e3_sgp | E3SM SGP (Mar 2000) / SGP_continuous (2004–2014) | 36.61 | -97.49 | midlatitude continental, multi-year | = sgp column |
| 85 | e3_lasso | E3SM LASSO_SGP cases (2018–19) | 36.61 | -97.49 | continental shallow cumulus | = sgp column |
| 86 | e3_mc3e | E3SM MC3E (SGP, Apr–Jun 2011) | 36.61 | -97.49 | midlatitude deep convection | = sgp column |
| 87 | e3_atex | E3SM ATEX (Feb 1969) | 15.0 | -35.0 | trade cumulus under inversion | ✓ (E3SM run script) |
| 88 | e3_comble | E3SM COMBLE case (Mar 2020), Norwegian Sea | 74.5 | 10.0 | cold-air outbreak, upstream | new (comble = Andenes site) |
| 89 | e3_darwin | E3SM DARWIN (Nov 2004) | -12.425 | 130.891 | tropical convection (pre-monsoon) | = darwin column |
| 90 | e3_twp06 | E3SM TWP06 (TWP-ICE, Jan–Feb 2006) | -12.425 | 130.891 | monsoon convection | = darwin column |
| 91 | e3_dynamo_amie | E3SM DYNAMO_amie (Gan, Oct–Dec 2011) | -0.63 | 73.1 | Indian Ocean, MJO | = dynamo (close) |
| 92 | e3_dynamo_north | E3SM DYNAMO north sounding array / Revelle (2011) | 3.0 | 76.5 | Indian Ocean, MJO | ✓ (E3SM run script) |
| 93 | e3_goamazon | E3SM GOAMAZON (2014–15) | -3.15 | -59.99 | Amazon convection | = goamazon (close) |
| 94 | e3_isdac | E3SM ISDAC (Apr 2008) | 71.3 | -156.4 | Arctic mixed-phase (spring) | E3SM script has lon 156.4 (sign lost?): use -156.4 |
| 95 | e3_lba | E3SM LBA (Feb 1999) | 3.0 | -60.0 | Amazon convection | E3SM script lat 3.0; LBA-TRMM was in Rondônia (~-10.8, -62): check |
| 96 | e3_magic | E3SM MAGIC case (Jul 2013) | 28.0 | -135.0 | Sc–Cu transition | ✓ (E3SM run script) |
| 97 | e3_mpaceb | E3SM MPACE-B (9 Oct 2004) | 71.75 | -151.0 | Arctic mixed-phase, cold-air outbreak | ✓ (E3SM run script) |
| 98 | e3_cgils_s6 | E3SM CGILS S6 (Jul 2003) | 17.0 | -149.0 | shallow cumulus (CGILS) | ✓ (E3SM run script) |
| 99 | e3_cgils_s11 | E3SM CGILS S11 (Jul 2003) | 32.0 | -129.0 | stratocumulus (CGILS) | ✓ (E3SM run script) |
| 100 | e3_cgils_s12 | E3SM CGILS S12 (Jul 2003) | 35.0 | -125.0 | coastal stratus (CGILS) | ✓ (E3SM run script) |
| 101 | e3_ena | E3SM ENA cases (2017–18) | 39.0916 | -28.0257 | marine boundary layer | = ena |

**Land states.** For land columns outside the tropics, check L1's land memory at the chosen columns with
`scripts/land_sites_v1.py` before relying on L1's states there (`PPE_DESIGN_FINDINGS.md` §4.2).
