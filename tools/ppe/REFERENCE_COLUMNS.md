# Reference column set for the SCAM PPE (draft for review)

A permanent set of single columns to keep from the global CAMIOP runs, for PPE work on CAM's (and WRF's)
parameterizations. Campaign sites give observations to evaluate against; campaigns target recognizable
regimes whose climate holds from year to year, so sites from campaigns outside 2002–2008 are still useful.
Regime columns without a campaign widen the range of environments and provide **validation columns away
from the training sites** (the main defence against over-fitting).

**Status: draft.** The coordinates below are approximate (from memory) and must be checked against each
campaign's documentation before extraction; the "check" column marks them. The machine-readable list is
`scripts/sites_reference_v1.txt` (`NAME LAT LON`, for `camiop_extract_v4.py --sites-file`).

**How to use them**

- Extract all columns into **one file** (`camiop_extract_v4.py --combined <set>`): SCAM picks the column
  nearest its `PTS_LAT`/`PTS_LON`, so a member's column is chosen by the case settings alone
  (`ppe_noise_v5.sh … --pts LAT:LON`), with the same executable (to be confirmed by test E12).
- Use **blocks of neighbouring columns** around the main sites (`--neighbors 9`, about 300 km at ne30):
  campaign domains are larger than one ne30 column, and neighbours are extra samples of the same regime.
  To select a neighbour in SCAM, use that column's own `lat_d`/`lon_d` from the file as `PTS_LAT`/`PTS_LON`.
- Split **training and validation columns within each regime**, and across years.
- Size: ~0.5 MB per column per model day (~190 MB per column-year); 200 columns for 7 years ≈ 270 GB.

## A. ARM fixed sites (continuous observations)

| Name | Site | Lat | Lon | Regime | check |
|---|---|---|---|---|---|
| sgp | Southern Great Plains, Lamont OK | 36.605 | -97.485 | midlatitude continental convection, low-level jet, land–atmosphere coupling | ✓ (used) |
| nsa | North Slope, Utqiaġvik (Barrow) | 71.323 | -156.609 | Arctic coastal, mixed-phase clouds, sea-ice edge | ✓ (used) |
| oliktok | North Slope, Oliktok Point | 70.495 | -149.886 | Arctic mixed-phase, coastal | check |
| manus | Tropical W Pacific, Manus | -2.060 | 147.425 | warm pool deep convection | ✓ (used) |
| nauru | Tropical W Pacific, Nauru | -0.521 | 166.916 | equatorial convection, ENSO-sensitive | ✓ (used) |
| darwin | Tropical W Pacific, Darwin | -12.425 | 130.892 | monsoon and break-period convection | ✓ (used) |
| ena | Eastern North Atlantic, Graciosa (Azores) | 39.091 | -28.026 | marine boundary layer, stratocumulus/cumulus | check |

## B. Campaigns inside the PPE period (2002–2008): observations and forcing coincide

| Name | Campaign (dates) | Lat | Lon | Regime | check |
|---|---|---|---|---|---|
| crystalface | CRYSTAL-FACE (Jul 2002), S Florida | 25.5 | -81.0 | subtropical deep convection, anvil cirrus | check |
| ihop | IHOP_2002 (May–Jun 2002), S Great Plains / OK panhandle | 36.5 | -100.5 | convective initiation, dryline, low-level jet | check |
| name | NAME (Jul–Aug 2004), Sierra Madre Occidental | 24.0 | -106.5 | N American monsoon, orographic convection | check |
| mpace | M-PACE (Sep–Oct 2004), North Slope | 70.5 | -150.0 | Arctic mixed-phase (autumn) | check |
| rico | RICO (Dec 2004–Jan 2005), upwind of Antigua | 18.0 | -61.8 | trade-wind cumulus, warm rain | check |
| masrad | MASRAD AMF (2005), Point Reyes CA | 38.09 | -122.96 | coastal stratocumulus, marine aerosol | check |
| amma | AMMA / AMF Niamey (2006) | 13.48 | 2.18 | West African monsoon, Sahelian convection, dust | check |
| samum | SAMUM-1 (May–Jun 2006), Ouarzazate, Morocco | 30.9 | -6.9 | Saharan dust, dry convective boundary layer | check |
| twpice | TWP-ICE (Jan–Feb 2006), Darwin | -12.4 | 130.9 | tropical monsoon convection (also darwin) | check |
| cops | COPS / AMF Black Forest (Jun–Aug 2007) | 48.54 | 8.40 | orographic convection, midlatitude land | check |
| clasic | CLASIC (Jun 2007), S Great Plains | 36.6 | -97.5 | land–cloud coupling, boundary-layer clouds (also sgp) | check |
| tc4 | TC4 (Jul–Aug 2007), Costa Rica / E Pacific | 10.0 | -84.0 | tropical convection, tropopause layer | check |
| shouxian | AMF China (2008), Shouxian | 32.56 | 116.78 | East Asian monsoon, polluted aerosol | check |
| isdac | ISDAC (Apr 2008), North Slope | 71.3 | -156.6 | Arctic mixed-phase (spring), aerosol (also nsa) | check |
| vocals | VOCALS-REx (Oct–Nov 2008), SE Pacific | -20.0 | -75.0 | subtropical stratocumulus, aerosol–cloud | check |
| vocals_pa | VOCALS Point Alpha (IMET buoy region) | -20.0 | -85.0 | remote stratocumulus deck | check |

## C. Campaigns outside the period, in regimes with a stable climatology

| Name | Campaign (years) | Lat | Lon | Regime | check |
|---|---|---|---|---|---|
| coare | TOGA COARE (1992–93), warm pool IFA | -2.0 | 155.0 | warm pool convection, westerly bursts | check |
| gate | GATE (1974), tropical E Atlantic | 9.0 | -23.0 | ITCZ convection, easterly waves | check |
| bomex | BOMEX (1969), Barbados | 15.0 | -56.5 | trade cumulus (classic LES case) | check |
| astex | ASTEX (1992), Azores / Santa Maria | 37.0 | -25.0 | stratocumulus-to-cumulus transition | check |
| dycoms | DYCOMS-II (2001), NE Pacific | 31.5 | -121.5 | stratocumulus | check |
| fire | FIRE (1987), San Nicolas Island | 33.25 | -119.5 | stratocumulus | check |
| magic_sc | MAGIC (2012–13), LA–Hawaii transect, Sc end | 32.0 | -125.0 | stratocumulus | check |
| magic_cu | MAGIC, Cu end | 22.0 | -152.0 | trade cumulus | check |
| oracles | ORACLES (2016–18), SE Atlantic | -15.0 | 5.0 | stratocumulus under smoke | check |
| lasic | LASIC (2016–17), Ascension Island | -7.97 | -14.35 | Sc–Cu transition, smoke | check |
| goamazon | GoAmazon (2014–15), Manacapuru | -3.21 | -60.60 | Amazon deep convection, urban plume | check |
| lba | LBA-TRMM (1999), Rondônia | -10.8 | -62.0 | Amazon wet-season convection | check |
| dynamo | DYNAMO / AMIE (2011–12), Gan | -0.69 | 73.15 | Indian Ocean, MJO | check |
| kwajex | KWAJEX (1999), Kwajalein | 8.7 | 167.7 | tropical Pacific convection | check |
| mc3e | MC3E (2011), S Great Plains | 36.6 | -97.5 | midlatitude convection (also sgp) | check |
| cacti | CACTI (2018–19), Córdoba, Argentina | -32.13 | -64.73 | orographic deep convection, hail | check |
| tracer | TRACER (2021–22), Houston | 29.67 | -95.06 | coastal/urban convection, sea breeze | check |
| sail | SAIL (2021–23), East River CO | 38.96 | -106.99 | mountain snow, orographic precipitation | check |
| epcape | EPCAPE (2023–24), La Jolla | 32.87 | -117.26 | coastal stratocumulus | check |
| gvax | GVAX (2011–12), Nainital, India | 29.36 | 79.46 | Himalayan foothills, monsoon, aerosol | check |
| sheba | SHEBA (1997–98), Beaufort Sea drift | 76.0 | -165.0 | Arctic ocean / sea ice | check |
| mosaic | MOSAiC (2019–20), central Arctic drift | 86.0 | 120.0 | central Arctic sea ice | check |
| comble | COMBLE (2019–20), Andenes, Norway | 69.14 | 15.68 | cold-air outbreaks | check |
| micre | MICRE (2016–18), Macquarie Island | -54.5 | 158.9 | Southern Ocean supercooled clouds | check |
| socrates | SOCRATES (2018), S of Tasmania | -55.0 | 145.0 | Southern Ocean boundary-layer clouds | check |
| aware | AWARE (2015–16), McMurdo | -77.85 | 166.67 | Antarctic clouds | check |

## D. Regime columns without a campaign (coverage, validation)

| Name | Region | Lat | Lon | Regime |
|---|---|---|---|---|
| nep_sc | NE Pacific deck | 25.0 | -125.0 | stratocumulus |
| sea_sc | SE Atlantic deck (Namibia) | -15.0 | 5.0 | stratocumulus (see oracles) |
| nea_sc | Canary deck | 25.0 | -20.0 | stratocumulus |
| sep_cu | SE Pacific trades | -10.0 | -110.0 | trade cumulus |
| hawaii_cu | Hawaii trades | 20.0 | -160.0 | trade cumulus |
| congo | Congo basin | -1.0 | 20.0 | tropical land convection |
| borneo | Maritime Continent (Borneo) | 0.5 | 114.0 | island convection, diurnal cycle |
| bob | Bay of Bengal | 15.0 | 90.0 | Indian monsoon, ocean |
| gangetic | Gangetic plain | 25.0 | 80.0 | Indian monsoon, land, aerosol |
| meiyu | Yangtze valley | 30.0 | 117.0 | Meiyu/Baiu front |
| natl_st | North Atlantic storm track | 50.0 | -30.0 | midlatitude cyclones, frontal clouds |
| npac_st | North Pacific storm track | 45.0 | -170.0 | midlatitude cyclones |
| so_st | Southern Ocean | -55.0 | 60.0 | storm track, supercooled clouds |
| sahara | central Sahara | 23.0 | 5.0 | dry convective boundary layer, dust |
| arabia | Arabian peninsula | 22.0 | 47.0 | dry convective boundary layer |
| sw_us | US Southwest (Arizona) | 33.0 | -112.0 | dry boundary layer, monsoon onset |
| tibet | Tibetan Plateau | 32.0 | 90.0 | high terrain, convection |
| andes | central Andes / Altiplano | -16.0 | -68.0 | high terrain |
| rockies | Colorado Front Range | 40.0 | -105.5 | orographic, lee convection |
| summit | Greenland Summit | 72.58 | -38.46 | ice sheet, stable boundary layer |
| spole | South Pole | -90.0 | 0.0 | Antarctic plateau |
| labrador | Labrador Sea | 58.0 | -55.0 | cold-air outbreaks, sea-ice edge |
| barents | Barents Sea | 75.0 | 35.0 | cold-air outbreaks, Arctic marine |
| siberia | central Siberia (Yakutsk) | 62.0 | 129.7 | continental Arctic land, permafrost |
| amazon_e | eastern Amazon | -2.0 | -55.0 | rainforest convection (validation for goamazon) |
| plains_n | northern Great Plains | 46.0 | -100.0 | midlatitude land (validation for sgp) |

**Land states.** For land columns outside the tropics, check L1's land memory at the chosen columns with
`scripts/land_sites_v1.py` before relying on L1's states there (`PPE_DESIGN_FINDINGS.md` §4.2).
