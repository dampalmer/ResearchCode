# Formation design

This folder designs a deputy orbit that resolves delay-Doppler ambiguity in bistatic signals of opportunity. The chief is a receiver. The deputy flies a nearby J2-invariant relative orbit. A specular point counts as resolved when the fraction of its ambiguous delay-Doppler pairs that the deputy separates reaches a requested fraction \(R\).

Start from [`run_pipeline.py`](run_pipeline.py). What each other source file does is in [`CODE.md`](CODE.md).

The analytic screen propagates the chief, the deputy, and the transmitters with the J2 mean-element model in this folder. The refinement, the long relative-orbit plot, and the orbit checks propagate with Orekit. Orekit is the numerical propagator for this folder.

## Run

From this directory:

```bash
propagator_orekit/.venv/bin/python run_pipeline.py
```

From the repository root the same command is `Optimizer/propagator_orekit/.venv/bin/python Optimizer/run_pipeline.py`. The script changes into `formation_optimization` before the three stages run.

Edit the block labeled `Inputs` near the top of `run_pipeline.py`. A value written there is used as written. `None`, `""`, and `[]` make the terminal ask for that value. For the switches described below, `False` and the words `off`, `false`, `no`, and `skip` leave the option unused.

The block is already filled with the CYG01 GPS case from the thesis: eight screen starts, a 50 km relative-distance cap, \(R = 0.873\), and the overlap condition on. Starting the script with that block unchanged launches that search. A screen of this size, and the Orekit refinement after it, takes a long time.

A new run names its files from the typed \(R\), so this filled case writes an `r0.873_o1` band. The published thesis results use an older `k0.338` band. The new files sit beside those results and do not replace them. \(R(0.338) = 0.8729197422999667\), which the thesis rounds to 0.873. Typing `0.873` inverts to \(\sigma \approx 0.33813\). To score at \(\sigma = 0.338\) exactly, set `R_CUT` to `0.8729197422999667`.

## What a run does

The design is four relative orbital elements, with the J2-invariant pair held at zero:

\[
x = (\delta\lambda\ \text{in km},\ \delta e_x,\ \delta e_y,\ \delta i_y\ \text{in km}),
\quad \delta a = \delta i_x = 0.
\]

The score \(C\) is the fraction of viable specular points for which the resolved-pair fraction \(R(\sigma)\) is at least `R_CUT`. \(\sigma\) is the signal delay-Doppler geometric index. When the overlap condition is on, a point also has to place the deputy specular point inside that multiple of the three-chip GPS glistening zone. A point that fails the condition lowers \(C\). It does not throw the design out.

The script then runs three stages:

1. **Analytic screen** (`formation_optimization/bayes_opt_roe.py`). Each seed is its own process. It draws `N_INIT` feasible Halton designs and then takes `N_ITER` improvement steps. The specular catalog is built once from the J2 mean-element model and reused for every design.
2. **Orekit refinement** (`formation_optimization/refine_roe_local.py`), when `RUN_REFINE` is true. The best screen design is the seed. A short Bayesian search scores candidates with an Orekit Cowell propagation inside a box `REFINE_LOCAL_FRAC` times the screen envelope.
3. **Relative-orbit plot** (`formation_optimization/plot_refine_diagnostics.py`), only when `REL_DAYS` is a positive number of days. It propagates the refined chief and deputy in Orekit and writes the RTN trajectory. `False` skips the plot and still keeps the refined design.

## Inputs

### Fleets and chief

`CONSTELLATIONS` is the list of transmitter fleets scored together. Each viable specular point of every fleet is one sample. Names are `GPS`, `MUOS`, `Starlink`, `Xona`, `Galileo`, `GLONASS`, `Beidou`, `ORBCOMM`, `Iridium`, `SWARM`, `NOAA`, and `METEOR`. The filled value is `["GPS"]`.

Set exactly one chief. Filling in more than one stops the script.

- `CHIEF_SAT` is a CYGNSS spacecraft number. `1` is CYG01. The mean orbit is the average of that spacecraft's L1 position and velocity from 19:15 UTC to 21:00 UTC on `EPOCH_DATE`. The L1 file has to exist at `../CYGNSS_proximity_app/CYGNSS_data/raw_data/cygXX.ddmi.sYYYYMMDD-000000-eYYYYMMDD-235959.l1.power-brcs.a32.d33.nc`.
- `CHIEF_ELEMENTS` is the mean classical orbit at 19:15 UTC on `EPOCH_DATE`, as `(a_km, e, i_deg, raan_deg, argp_deg, M_deg)`.
- `CHIEF_TLE` is a NORAD two-line element set, either the pair `(line1, line2)` or a path to a file that contains one. The mean elements are advanced from the TLE epoch to 19:15 UTC on `EPOCH_DATE` with the J2 secular rates in `j2_roe_core.py`.

`EPOCH_DATE` is `YYYYMMDD`. It is the calendar day of the chief epoch and of the transmitter catalogs. The thesis day is `20260110`. The clock time of the epoch is fixed at 19:15 UTC inside the chief loader.

### Window and score

`N_ORBITS` is the scoring window. `"repeat"` uses the shortest integer number of chief orbits on which every requested fleet has also completed an integer number of orbits, to within 0.2 percent. A number fixes the window in chief orbits. Catalog samples are every 5 minutes. Specular points with transmitter or receiver incidence above `MAX_INCIDENCE_DEG` are left out. The filled limit is 60 degrees.

`R_CUT` is the resolved-pair fraction a specular point must reach. The search inverts \(R(\sigma)\) over 12 quarter-chip delay bins, out to three chips, and scores \(\sigma\) against that threshold. The filled value is `0.873`.

`OVERLAP_ALPHA` is the overlap condition. The deputy specular point must lie inside this multiple of the three-chip GPS L1 C/A glistening zone, about 879 m of excess path. The zone is the same for every fleet. `1.0` is the thesis setting. `False` or `off` disables the condition.

### Screen

`SEEDS` is one integer per independent screen start. The filled list is `3, 5, 13, 17, 29, 47, 53, 59`.

`N_INIT` is the number of feasible Halton designs drawn before improvement begins. `N_ITER` is the number of improvement steps after that. The filled GPS case uses 20 and 20.

`XI` is \(\xi\), the margin inside expected improvement, in units of compliance \(C\). The acquisition rewards predicted improvement beyond the incumbent by this amount. `0` accepts any predicted gain. A larger value leaves more of the acquisition to regions where the surrogate is uncertain. The GPS and Starlink thesis searches use `0`. The MUOS search uses `0.1`.

`EXPLORE_FRAC` is a separate switch. It is the fraction of the `N_ITER` improvement steps that never maximize expected improvement and are drawn uniformly inside the feasible set. `0` means every improvement step maximizes expected improvement. A uniform draw still replaces a proposal that lands outside the distance box. The MUOS thesis search uses `0.35`, which is 63 of its 180 improvement steps. GPS and Starlink use `0`.

### Distance

`R_MAX_KM` is the largest chief-deputy separation allowed over one relative cycle, in kilometres. `R_MIN_KM` is the keep-out: the smallest separation over that same cycle. `0` or `False` leaves the keep-out unset. These limits are one joint constraint on the whole relative orbit. They are unrelated to `R_CUT`. The filled GPS case is a 50 km cap and no keep-out. The MUOS thesis search uses 1 km and 40 km.

The feasible test propagates the relative orbit in the radial-transverse-normal frame with the analytic J2 model. Single-element extremes only define the box that the initial designs are drawn from. Most of that box fails the joint distance test, and those draws are rejected.

### Refinement and the relative-orbit plot

`RUN_REFINE` turns the Orekit stage on. `REFINE_N_INIT`, `REFINE_N_ITER`, `REFINE_XI`, and `REFINE_EXPLORE_FRAC` are the same quantities as the screen, inside the local box. The first initial design is the screen seed. The filled values are 8, 24, 0, and 0.

`REFINE_LOCAL_FRAC` is the width of that box as a fraction of the screen envelope, centered on the seed. The filled value is `0.1`.

`BASELINE_DLAMBDA_KM` also scores a pure along-track deputy of that many kilometres during refinement. `False` skips it.

`REL_DAYS` is the duration, in days, of the Orekit relative-orbit plot. `False` skips the plot.

### Label

`TAG` is the short name written into the output filenames. `""` or `"auto"` builds one: `nc{orbits}_cygXX` for a CYGNSS chief, and `nc{orbits}_elements` or `nc{orbits}_tle` otherwise. The filled label is `r90_gps`.

## Where the results go

Outputs are written to `formation_optimization/figures/`. For fleets `gps`, band `r0.873_o1`, and tag `r90_gps` the script expects:

- `bayes_opt_roe_Cr0.873_o1_gps_screen_r90_gps_best.json` after the screen
- `refine_orekit_Cr0.873_o1_gps_refine_r90_gps_best.json` after refinement
- `pipeline_Cr0.873_o1_gps_r90_gps_timing.json` with the wall-clock times

The band is `r` plus `R_CUT`, then `_o` plus `OVERLAP_ALPHA` when the overlap condition is on. Each stage also writes a history CSV and a solutions JSON next to the best-design file. The compliance column is still named `C_kappa` so older result files keep loading. New files also carry a column named for the band.

The published refined designs, scored at \(\sigma = 0.338\), are:

- GPS: `formation_optimization/figures/refine_orekit_Ck0.338_o1_gps_refine_r90_gps_best.json`
- MUOS: `formation_optimization/figures/refine_orekit_Ck0.338_o1_muos_refine_map180_muos_dmin_best.json`
- Starlink: `formation_optimization/figures/refine_orekit_Ck0.338_o1_starlink_refine_r90_starlink_best.json`

## Shell entry

`formation_optimization/run_pipeline.sh` runs the same three stages from environment variables. Its defaults are a MUOS and Galileo search on CYG02, and it only accepts a CYGNSS spacecraft number as the chief. Prefer `run_pipeline.py`, which also accepts classical elements and a TLE.

## What the run needs on disk

The interpreter is `propagator_orekit/.venv`. Orekit data live in `propagator_orekit/orekit-data`. A CYGNSS chief reads an L1 file from `../CYGNSS_proximity_app/CYGNSS_data/raw_data`. Transmitter states come from NORAD TLE catalogs. `tx_constellation_propagator.py` looks for those files under `../SOCRATES/orbit/42input`, in `Demo-design`, `TLE2InputFiles`, `Demo-space`, and `Demo-tower`.
