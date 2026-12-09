# Optimizer code

Search this file for a path relative to the `Optimizer` directory. Every heading is one source file, in alphabetical order. Each entry says what the file is for, how it does that work, and what matters when you change or run it.

How to fill in [`run_pipeline.py`](run_pipeline.py) is in [`README.md`](README.md).

The analytic screen, the relative-orbit constraint, and the transmitter ephemerides use the J2 mean-element model in this folder. Orekit, in `propagator_orekit`, is the numerical propagator used by the refinement, the long relative-orbit plot, and the orbit checks.

`propagator_orekit/.venv` and `propagator_orekit/orekit-data` are the interpreter and the Earth-orientation and gravity files. They are not source. Result files under `formation_optimization/figures` are outputs.

## `__init__.py`

Makes `Optimizer` a package and re-exports the transmitter propagator: `TxConstellationPropagator`, `TxConstellationSet`, `TxSatellite`, `dyn_time_from_utc`, `resolve_tle_path`, `J2OrbitElements`, `SUPPORTED_TX_CONSTELLATIONS`, and `propagate_orbit_j2`. Scripts under `formation_optimization` put this directory on `sys.path` and import the modules by name, so they do not need this package init. Use it when another program wants `import Optimizer`.

## `Delay_Doppler/ambiguity_resolvability.py`

Asks, for one refined design, whether the deputy splits the chief's delay-Doppler ambiguity pairs.

Each pair is the two intersections of one chief iso-delay ring with one chief iso-Doppler line. The deputy resolves that pair when its delay differs by at least one delay bin or its Doppler differs by at least one Doppler bin. `analyse_event` computes that separation, a geometry-based index, and a simple model curve. The scatter it writes has two panels, that index and the baseline length. `kappa_from_geometry` and `kappa_model_R` are an older six-ring model. The optimizer's \(R(\sigma)\) lives in `formation_optimization/signal_models.py` and is the one the search maximizes. `phi_doppler_plane_deg` is the deputy's angle out of the plane through the chief, the specular point, and the iso-Doppler direction. It is a predictor column in this diagnostic.

Run it on a saved design when you want this plot. The thesis accuracy comparison is `formation_optimization/true_deputy_specular.py`, which solves the deputy specular point and applies the visibility rule.

## `Delay_Doppler/ddm_from_refined_design.py`

Draws one chief delay-Doppler map and the deputy map on top of it for an Orekit-refined design.

`build_formation_events` rebuilds the scoring geometry: Orekit chief and deputy, the line-of-sight specular catalog for one fleet, and the incidence of each event. If `--n-orbits` is omitted it uses the repeating-track window of the CYGNSS L1 chief. It then keeps the event nearest `--target-incidence-deg` (default 30) and, optionally, inside `--max-sep-km`. `ambiguity_resolvability.py` imports the design loader, the event builder, and the deputy colors from this file. Output names follow the design and the incidence target.

## `Delay_Doppler/delay_doppler_map.py`

Geometry of a delay-Doppler map around one bistatic specular point. Given transmitter and receiver position and velocity in ECEF, it finds the GRS80 specular point and evaluates excess path and Doppler on the surrounding surface. Excess delay is \((\rho(S) - \rho(S_\*)) / c\) with \(\rho = |S - r_t| + |S - r_r|\). Doppler is \(-(1/\lambda)\,d\rho/dt\). The surface is fixed in ECEF, so velocities have to be ECEF rates (`eci_state_to_ecef` does that rotation).

Iso-delay contours are rings about the specular point. Iso-Doppler contours are nearly straight lines across them. Each ring meets each line twice, once on either side of the Doppler-gradient axis. Those two points are the ambiguity pair. `compute_delay_doppler_map`, `plot_delay_doppler_map`, and `_demo_geometry` can run alone. The search does not import this module. The search uses the closed-form \(\sigma\) in `formation_optimization/specular_catalog.py`.

## `Delay_Doppler/verify_delay_doppler_map.py`

Checks `delay_doppler_map.py`. The synthetic tests compare the ECI-to-ECEF velocity against a central difference, the analytic Doppler against a central difference of path length, and the polished specular point against an independent least-squares solve. They also check reciprocity and internal contour consistency. The L1 tests, when a CYGNSS file is available, compare Doppler and the effective scattering region with the onboard geometry. Run this after any change to the map geometry. A failure here is a geometry bug, not a formation-score change.

## `formation_optimization/bayes_opt_roe.py`

The analytic screen. It maximizes SigDDGI compliance over the four free relative elements.

The design is \(x = (\delta\lambda\ \text{km},\ \delta e_x,\ \delta e_y,\ \delta i_y\ \text{km})\) with \(\delta a = \delta i_x = 0\). `MultiConstellationScorer` builds one specular catalog per fleet, pools the viable events, and returns \(C\), the fraction of those events whose \(R(\sigma)\) is at least `--r-cut` and which pass the overlap condition when `--overlap-alpha` is set. Each event is one sample. Events from different transmitters are never averaged together. \(\sigma = |\hat{e}\cdot(\hat{u}_d - \hat{u}_c)| / \sqrt{\delta\tau\, h_e}\), and \(\delta\tau\) is that fleet's own delay bin. The attribute and the CSV column are still named `kappa` / `C_kappa` because published result files use those names. The number stored there is \(\sigma\).

The chief, deputy, and transmitters on this path are the J2 mean-element model. The surrogate is a constant-mean Gaussian process with a Matérn-5/2 kernel and one lengthscale per element, plus a small fixed nugget. `expected_improvement` is \((\mu - y_{\mathrm{best}} - \xi)\,\Phi(z) + \sigma\,\phi(z)\). `optimize_ei` maximizes that with `scipy.optimize`. In `run_bayes_opt`, `explore_frac` picks a random subset of the improvement steps and replaces them with a uniform feasible draw (`draw_feasible_in_envelope`). The other steps call `optimize_ei`. A proposal that leaves the feasible set is jittered and, if it is still outside, replaced by a uniform draw even when `explore_frac` is 0.

`--multi-start-seeds` runs one process per seed. The chief orbit is pickled inside the scorer, so a classical-element or TLE chief reaches the workers. `--r-cut` is inverted to `sigma_min` before the search. Results go to `figures/bayes_opt_roe_C{band}_{fleets}_screen_{tag}_best.json` plus a CSV and a solutions JSON. `run_pipeline.py` is the supported way to call `main`.

## `formation_optimization/contour_ddm_overlay.py`

Draws the local delay-Doppler model against the ellipsoid for the contour check in the thesis. It uses the same six CYG01 GPS specular points as `thesis_revision_metrics.py`. The two panels are the lowest and the highest incidence in that set. Solid curves are bistatic path and Doppler on the GRS80 ellipsoid. Dashed curves are the quadratic excess path and the linear Doppler fit at the specular point, which is the local model behind \(R(\sigma)\). The window is the 80 km square used in that breakdown. Run it when regenerating that thesis figure. It does not search for a design.

## `formation_optimization/cygnss_chief.py`

Loads the chief mean orbit. `load_chief` picks one of three sources from the command-line arguments.

A CYGNSS number reads that spacecraft's L1 file for `CYGNSS_EPOCH_DATE` (default `20260110`, and `run_pipeline.py` sets this before import). The file name is `cygXX.ddmi.sYYYYMMDD-000000-eYYYYMMDD-235959.l1.power-brcs.a32.d33.nc` under `../CYGNSS_proximity_app/CYGNSS_data/raw_data`. Osculating elements from the onboard ECEF state are orbit-averaged from 19:15 UTC to 21:00 UTC. That average is the mean-line chief.

`CHIEF_ELEMENTS` / `--chief-elements` is already the mean state at 19:15 UTC, in SI units on the command line: semimajor axis in metres and angles in radians. `run_pipeline.py` converts the kilometres and degrees typed in the input block. Eccentricity has to be in \([0, 1)\) and the semimajor axis has to be outside the Earth.

`--chief-tle` is parsed by `tx_orbit_j2.tle_to_j2_elements` and advanced to 19:15 UTC with `j2_roe_core.chief_secular_at_time`. The TLE parser and the relative-orbit model use slightly different Earth \(\mu\) values. The advance uses the relative-orbit rates, which are the rates the later analytic propagation uses.

`add_chief_arguments` is what the screen, the refinement, the diagnostics, and `repeating_track.py` call so every stage accepts the same three chief flags. `chief_label` is the string printed in the log. The epoch is read at import time so spawned screen workers inherit the parent's day.

## `formation_optimization/plot_bo_diagnostics.py`

Figures for one finished screen, read from the screen CSV. It writes the best-so-far trace of every start, the expected-improvement value of each improvement query on the best start, posterior-mean and expected-improvement slices in \((\delta\lambda, \delta i_y)\) after the initial design and just before the last improvement step, and the evaluated designs. The compliance column is whichever history column starts with `C_k` or `C_r`, ignoring the raw `C_kappa` sample column. Point it at the CSV the screen just wrote. It does not rescore designs.

## `formation_optimization/plot_c_heatmap_lambda_iy.py`

Evaluates \(C\) on a grid of \((\delta\lambda, \delta i_y)\) with the two eccentricity components held fixed. The default eccentricity is the last saved distance-constrained optimum. `--delta-ex` and `--delta-ey` override it. Only cells that pass the joint distance test are scored. The score uses the same scorer as the screen, including `--r-cut`. Outputs are a PNG and a CSV under `figures/`. This is a map of the objective. It is not a search.

## `formation_optimization/plot_refine_diagnostics.py`

Plots a design that already exists. With a saved best JSON it can rescore SigDDGI on the Orekit catalog and it can propagate the chief-deputy RTN trajectory for `--duration-days`. `--relative-only` skips the catalog and only draws the relative orbit. That is the mode `run_pipeline.py` uses when `REL_DAYS` is set. `--r-cut` defaults to 0.873 and sets the band in the output name. Pass the same chief flags the design was flown with. The script does not run Bayesian optimization.

## `formation_optimization/plot_relative_trajectory.py`

Draws the chief-deputy Hill / RTN trajectory over one relative cycle with the same analytic `propagated_rtn` model the distance constraint uses. `--best` reads a refined JSON. `--csv` can read a screen history and pick a row. The metric-column fallback still lists `C_k0.25`, `C_k0.25_o1`, and `C_kappa` so older files open. This plot uses the analytic relative model. The multi-day Orekit picture is `plot_refine_diagnostics.py`.

## `formation_optimization/refine_roe_local.py`

Orekit local refinement of one screen seed.

It loads the seed from a solutions or best JSON, builds a box of width `--local-frac` times the screen envelope centered on that seed, and runs a short expected-improvement loop inside the box. The first initial design is the seed. The rest of `--n-init` is quasi-random. Distance checks use the analytic RTN propagation. If the local-box corner farthest from the origin is already feasible, later distance checks in that pass are skipped.

Scoring uses Orekit. The mean-line chief and deputy are converted to osculating Cartesian states, the chief is propagated once, and the specular catalog is rebuilt from that chief trajectory. Each candidate deputy is propagated and scored on that catalog. \(C\) is again the fraction of events with \(R(\sigma) \ge\) `--r-cut`, with the overlap condition when it is on. A deputy propagation that fails scores \(C = 0\). The force model is `propagator_orekit/propagate.py`: 20×20 gravity, drag, solar radiation pressure, and Sun and Moon.

`--xi` and `--explore-frac` mean the same thing as in the screen. Defaults are 8 initial designs, 24 improvement steps, and both exploration controls at 0. `--baseline-dlambda-km` also scores a pure along-track deputy. Metadata records `r_cut`, `sigma_min`, and the six chief elements. A CYGNSS number is stored only when that was the chief. Results land in `figures/refine_orekit_C{band}_{fleets}_refine_{tag}_best.json`.

## `formation_optimization/repeating_track.py`

Chooses the scoring window. The window is the shortest integer number of chief orbits \(N_c\) such that every requested fleet also completes an integer number of orbits, to a relative tolerance of \(2\times 10^{-3}\), and \(N_c\) is at most 2000. The chief period is the Keplerian period of the chief semimajor axis. The fleet period is the median period of that fleet's TLEs. One fleet gets its own repeat. Several fleets share the shortest window that closes all of them, so a pooled score still sees each fleet for a whole number of orbits.

`window_for_chief` is what `run_pipeline.py` calls when `N_ORBITS` is `repeat`. The script can also be run directly and accepts the same three chief flags. For a CYG02-class orbit the closure is 31 chief orbits for GPS and for MUOS, 73 for Galileo alone, and 155 when Galileo is pooled with GPS or MUOS. A different chief semimajor axis produces a different window.

## `formation_optimization/roe_design.py`

The map from the four user-facing numbers to the six-element relative state. `_delta0` returns \((\delta a,\ \delta\lambda,\ \delta e_x,\ \delta e_y,\ \delta i_x,\ \delta i_y) = (0,\ \delta\lambda/a,\ \delta e_x,\ \delta e_y,\ 0,\ \delta i_y/a)\). Along-track and cross-track are lengths in metres at this boundary and dimensionless relative elements inside the propagator. `BASE_ALONG_M`, `BASE_DIY_M`, `BASE_DEX`, and `BASE_DEY` are the demonstration formation used by the degree-of-freedom figure and some delay-Doppler pictures. They are not the optimized designs.

## `formation_optimization/roe_distance_bounds.py`

The chief-deputy separation constraint and the feasible initial design.

A design is feasible when, over one relative cycle, the separation stays between `r_min` and `r_max`. The default test is `propagated_rtn`: integrate the relative elements with the analytic J2 model and convert to the RTN frame. `linear` is the first-order map. `propagated_eci` integrates both spacecraft as inertial states of that same analytic model. The screen and the refinement use `propagated_rtn`.

`separable_roe_bounds` finds, for each element with the others at zero, the largest magnitude that still meets the cap. That signed box is only the drawing region. Most combinations inside it fail the joint test. `sample_feasible_init` draws a Halton sequence in the box and rejects infeasible points, using infeasible witnesses to skip regions that are dominated. `DistanceConstraints.is_feasible` is the test the optimizer calls on every proposal. `R_MAX_KM` in the pipeline becomes `--r-max-km`. An unset keep-out leaves `r_min` empty. The default cap in this module is 50 km.

## `formation_optimization/run_pipeline.sh`

The same three stages as `run_pipeline.py`, driven by environment variables. Defaults are MUOS and Galileo, chief CYG02, `R_CUT=0.873`, and the seeds `7 11 19 23 31 37 41 43`. The chief is only `CHIEF_SAT`. Classical elements and a TLE have to go through the Python file. `SKIP_REFINE=1` stops after the screen. Logs go to `logs/` and the timing JSON goes to `figures/`. `PY` overrides the interpreter. The default interpreter is `propagator_orekit/.venv/bin/python`.

## `formation_optimization/sequential_fleet.py`

Scores one receiver against itself 3.5 seconds later, on the CYGNSS mean orbit, for the GPS catalog at \(\sigma_{\min} = 0.338\), overlap \(\alpha = 1\), and incidence at most 60 degrees. The deputy is pure along-track, \(\delta\lambda = a n \Delta t\). It also records the angle between the chief iso-Doppler direction and the along-track and cross-track axes in the tangent plane. This is the sequential, single-spacecraft baseline used in the thesis revision metrics. The cutoff is hardcoded to the published search. It is not read from `run_pipeline.py`.

## `formation_optimization/signal_models.py`

Fleet carrier frequencies, chip rates, the delay bin, and \(R(\sigma)\).

`SIGNALS` maps a fleet name to `(carrier Hz, chip rate Hz, label)`. For a downlink with no spreading code the second number is the occupied bandwidth, so one chip is \(c/B\). `DELAY_BIN_CHIPS` is 0.25, so the delay bin inside \(\sigma\) is a quarter chip of the fleet being scored. `resolvable_fraction` is

\[
R(\sigma) = \frac{\sum_{k=1}^{12} \sqrt{k}\,\sqrt{\max(0,\ 1 - 1/(8 k \sigma^2))}}{\sum_{k=1}^{12} \sqrt{k}}.
\]

`sigma_for_resolvable_fraction` inverts that by bisection. The floor is \(1/\sqrt{96} \approx 0.102\). Below that floor, \(R\) is zero. `outer_ring_path_m` is three chips of GPS L1 C/A for every fleet. That path is the glistening-zone overlap ring. It does not follow the fleet being scored. Adding a fleet means adding it here and adding a TLE catalog that `tx_constellation_propagator.py` can find.

## `formation_optimization/specular_catalog.py`

Builds the specular-point catalog and evaluates \(\sigma\).

Specular points depend on the chief and the transmitters, so they are solved once per chief trajectory and stored as packed event tables. `catalog_from_chief_ecef` is the Orekit path: ECEF chief states in, line-of-sight gate, then a batched specular solve. The analytic screen builds the chief from mean elements through `roe_propagation.py` and the same solver. Samples are every `SAMPLE_DT_S` = 300 s. `N_ORBITS = 31` in this file is only the CYG02 / MUOS example. The pipeline passes the window it computed.

`attach_kappa_geometry` and `kappa_for_catalog` add \(\sigma = |\hat{e}\cdot(\hat{u}_d - \hat{u}_c)| / \sqrt{\delta\tau\, h_e}\). The local variable named `sigma` inside `kappa_for_catalog` is the numerator \(|\hat{e}\cdot\Delta u|\). The returned array is \(\sigma\). Events above the incidence limit are dropped. When the overlap condition is on, a failed overlap is stored as a non-finite \(\sigma\) and counts as unresolved. When the condition is off, those samples are dropped. `_run_angle_case_with_catalog` is the per-design evaluation the screen calls.

## `formation_optimization/specular_point.py`

GRS80 specular-point solver used by the catalog.

The Earth is the GRS80 ellipsoid. `find_specular_point` and `find_specular_points_lean_batch` start from a spherical closed-form guess (`analytic_specular_init`) and polish the estimate until the surface normal bisects the transmitter and receiver directions. `has_grs80_line_of_sight` drops transmitters behind the Earth. `assess_specular_viability` applies the incidence limit and reports whether the solve converged. ECEF and ECI conversions use a z-axis Earth rotation at the dynamic time. This is the solver on both the analytic screen and the Orekit refinement. The map geometry in `Delay_Doppler/delay_doppler_map.py` has its own specular polish for drawing contours.

## `formation_optimization/thesis_revision_metrics.py`

The three GPS checks that support the thesis revision figures: the 3.5-second sequential look, the contour-model breakdown, and a navigation-error rescore.

All three use the CYG01 mean orbit, the GPS repeating-track catalog, \(\sigma_{\min} = 0.338\), overlap \(\alpha = 1\), and incidence at most 60 degrees. The sequential deputy is the same orbit 3.5 s ahead, pure along-track. The contour check compares the local quadratic path and the linear Doppler model with the path and Doppler on the ellipsoid. The navigation check holds the published GPS deputy and shifts its relative state, then recomputes \(C\). Outputs go to `figures/thesis_revision_metrics.json` and `.npz`, and the plots go to `../Documentation/Thesis/graphics`. The cutoffs are the published ones, hardcoded. Regenerating the figures does not rerun the search.

## `formation_optimization/true_deputy_specular.py`

The accuracy check of the fast \(\sigma\) score against a deputy specular-point solve.

For each published refined design (GPS, MUOS, Starlink) it solves the deputy specular point of every chief catalog event and scores the chief ambiguity pairs on that geometry. The deputy sees a surface point when the excess path measured from the deputy specular point is at most the overlap-ring path. A pair with neither point visible is unresolved. A pair with exactly one point visible is resolved. A pair with both visible is resolved when the deputy path differs by at least one delay bin or the deputy Doppler differs by at least 500 Hz. An event counts as truly resolved when the resolved fraction of its pairs is at least \(R(0.338)\) and the true specular separation stays inside the overlap ring.

`SIGMA_MIN`, `OVERLAP_ALPHA`, and the three `CASES` paths are hardcoded to the published `k0.338` designs. This script does not read `run_pipeline.py`. It writes `figures/true_deputy_sp_*.json` and `.npz` and the thesis figures `sim_cyg01_{gps,muos,starlink}_true_specular.png`. A full Starlink pass is large. Run it only when those comparison files need to be rebuilt. The chief and deputy trajectories in this check are Orekit.

## `j2_roe_core.py`

Shared mean-element and relative-element mathematics for the analytic model. Earth constants are \(\mu = 398600.4418\times 10^9\ \mathrm{m}^3/\mathrm{s}^2\), \(J_2 = 1.08262668\times 10^{-3}\), and \(R = 6378137\ \mathrm{m}\).

`ClassicalElements` is \((a, e, i, \omega, \Omega, M)\) with \(\omega\) the argument of perigee and \(\Omega\) the right ascension of the ascending node. `build_j2_params` holds the factors in the first-order secular rates. `chief_secular_at_time` and `chief_secular_classical_history` advance \(\omega\), \(\Omega\), and \(M\). `chief_mean_anomaly_dot` can use the J2-averaged rate or a pure Kepler rate. `osculating_kepler_to_mean_line` and `mean_line_to_osculating_kepler` apply the Kozai short-period correction, which is how an L1 state becomes a mean chief and how a mean deputy becomes an Orekit initial condition. `reconstruct_deputy_from_relative` adds the six relative elements to the chief. `classical_elements_to_eci` and the batch variant produce inertial position and velocity. `inverse_delta_alpha_from_deputy` recovers relative elements from two mean orbits. Change a rate here and both the screen and the TLE-to-epoch advance move together. Orekit does not call these rates during a Cowell step. It receives the osculating state this module built.

## `propagator_orekit/__init__.py`

Marks the Orekit wrapper as a package. Import `propagate` or `runtime` from here. Importing `propagate` starts the Java virtual machine.

## `propagator_orekit/cygnss_onboard.py`

Converts a CYGNSS L1 ECEF position and velocity into an inertial state and into TEME osculating elements. `unix_to_datetime` builds the UTC epoch, `ecef_to_eci_rv` rotates the onboard state, and `rv_to_osculating_coe_teme` returns the classical elements. `cygnss_chief.py` uses this for the mean-line average. The validation scripts use it to compare the onboard ephemeris with an Orekit propagation. Units in the L1 file are metres and metres per second.

## `propagator_orekit/propagate.py`

Numerical Cowell propagation in Orekit. This is the high-fidelity propagator for the refinement and for the orbit checks.

`OrekitPropagationConfig` defaults to a 27.8 kg spacecraft, drag coefficient 2.2, a small ballistic area, solar-radiation coefficient 1.2, and fixed space weather \(F_{10.7} = 230\), \(A_p = 100\). Gravity is a 20×20 Holmes-Featherstone field. Drag uses NRLMSISE-00 with those constant indices, because the bundled space-weather tables do not cover the 2026 epoch. Solar radiation pressure is on, and the Sun and Moon are third bodies. The integrator is Dormand-Prince 8(5,3). States are EME2000. Elements are reported in TEME. Earth-fixed frames use ITRF with IERS 2010 conventions.

`orekit_propagate_rv_history` propagates one initial state onto a time grid. Force models are cached per configuration so each deputy evaluation builds a new propagator and a new initial state without rebuilding gravity. `_FixedMsisParameters` holds the constant solar flux for the atmosphere model. The refinement scorer is the production caller. The validation scripts call it against L1 tracks.

## `propagator_orekit/runtime.py`

Starts the Orekit Java virtual machine once per process and loads `propagator_orekit/orekit-data`. `JAVA_HOME` is set from `jdk4py`, then the virtual machine starts and the data files are registered. A second call returns immediately. Do not point this at another data tree unless you mean to replace the Earth-orientation and gravity files the refinement uses.

## `relative_dynamics_j2.py`

Integrates the six relative elements under first-order J2. The state is \((\delta a,\ \delta\lambda,\ \delta e_x,\ \delta e_y,\ \delta i_x,\ \delta i_y)\). `scipy.integrate.solve_ivp` steps `_rhs_delta_alpha`. At each step the chief is advanced with `chief_secular_at_time`, the deputy is reconstructed, and both \(J_2\) parameter sets are rebuilt so the mean-longitude rate follows the deputy eccentricity. `propagate_relative_dynamics_j2` returns the time grid and the relative state. `roe_propagation.py` is the wrapper the catalog and the distance constraint call. This is the analytic relative model. The Orekit refinement does not use it to score \(C\).

## `roe_propagation.py`

Thin helpers on top of the relative integrator. `propagate_from_chief_and_relative` takes a chief and an initial relative state and returns the chief history, the deputy classical history, and the relative history. `roe_deputy_classical_history` and `roe_classical_element_histories` are the shapes the specular catalog expects. The chief mean-anomaly rate defaults to `j2_averaged`. This module does not know about specular points or about \(C\).

## `run_pipeline.py`

The formation-design entry. The `Inputs` block and the three stages are documented in [`README.md`](README.md).

`resolve` reads that block and asks in the terminal only where a value was left empty. Exactly one of `CHIEF_SAT`, `CHIEF_ELEMENTS`, and `CHIEF_TLE` may be set. `main` sets `CYGNSS_EPOCH_DATE`, changes to `formation_optimization`, and calls `bayes_opt_roe.main`, then `refine_roe_local.main` when refinement is on, then `plot_refine_diagnostics.main` when `REL_DAYS` is a positive number. The chief is passed on each stage's argument list. For classical elements the script converts kilometres to metres and degrees to radians before `--chief-elements`. The screen's filename is derived from `R_CUT`, the overlap multiplier, the fleet names, and `TAG`, and the script stops if that file was not written. The timing JSON records the chief mode, the window, \(R\), the inverted \(\sigma\), and the three stage times.

## `thesis_figures/plot_ddgi_tangent.py`

Draws the tangent-plane schematic used to derive \(R(\sigma)\). Lengths are in units of \(L_e = \sqrt{\delta\tau / h_e}\). Iso-delay contours come from the quadratic excess-path model, including a cross-curvature so the ellipses are rotated relative to the \((\eta, y)\) axes. Iso-Doppler lines are constant \(\eta\). The picture is that model. It is not a measured pass. The output is a thesis graphic.

## `thesis_figures/plot_dof_effects.py`

Shows each free relative element by itself. One panel series steps \(\delta\lambda\), one steps \(\delta e_x\), one steps \(\delta e_y\), and one steps \(\delta i_y\), with \(\delta a = \delta i_x = 0\) and the other free elements at the baseline in `formation_optimization/roe_design.py`. Each panel is the R–T trajectory, the N–T trajectory, and \(|\Delta r|(t)\) from the analytic J2 propagation and the first-order RTN map, on a CYG02 chief. The product is `DOF_test.png` for the thesis. No score is computed.

## `thesis_figures/plot_feasible_region.py`

Pairwise slices of the distance-feasible set. For each pair among \((\delta\lambda,\ \delta e_x,\ \delta e_y,\ \delta i_y)\), the other two coordinates are zero and the joint distance test paints the feasible region. This uses `formation_optimization/roe_distance_bounds.py` only. There is no Bayesian optimization and no specular catalog. Use it to see why the drawing box is much larger than the set the sampler keeps.

## `thesis_figures/plot_roe_map_error.py`

Position error of the first-order relative-element map against the separation of two absolute orbits. The chief is the mean orbit of CYGNSS spacecraft 1. The figure itself does not name the spacecraft. One relative element is stepped at a time. The linear map is the near-circular form with the along-track drift term set to zero, because the comparison is instantaneous. The reference is the Hill-frame separation of the two inertial states. Use it to see where that linear map stops matching the element-wise truth.

## `thesis_figures/plot_sigddgi_R.py`

Plots measured resolved fraction against \(\sigma\) for one GPS catalog, with the analytic \(R(\sigma)\) curve on top. Each row of that catalog is one specular point. The index stored in the file is \(\sigma\) at the quarter-chip bin, and \(R\) is the fraction of the chief ambiguity pairs the deputy resolves there. The curve uses 12 bins, one ring on each. No threshold line is drawn. The curve function here is a local copy of the sum in `formation_optimization/signal_models.py`.

## `tx_constellation_propagator.py`

Loads a NORAD TLE catalog and returns transmitter positions for the analytic screen. `TxConstellationPropagator.from_socrates` is the loader name. It resolves a fleet file such as `Inp_TLE_GPS.txt` by searching `../SOCRATES/orbit/42input/Demo-design`, `TLE2InputFiles`, `Demo-space`, and `Demo-tower`. `positions_eci` propagates every satellite with `tx_orbit_j2.py`. `TxConstellationSet` holds several fleets. `dyn_time_from_utc` converts a UTC instant to seconds since J2000 TT, which is the clock that propagator expects. Supported names are MUOS, ORBCOMM, GPS, GLONASS, Galileo, Beidou, NOAA, Starlink, Iridium, SWARM, METEOR, and Xona.

Transmitter motion on the screen stays on this analytic ephemeris. The Orekit refinement rebuilds the chief and deputy. It still places the transmitters with this module.

## `tx_orbit_j2.py`

Analytic Keplerian propagation with J2 secular and short-period terms, for transmitters and for reading a chief TLE. `tle_to_j2_elements` parses a NORAD pair with \(\mu = 3.986005\times 10^{14}\ \mathrm{m}^3/\mathrm{s}^2\). `propagate_orbit_j2` and `propagate_satellites_j2_series` advance those mean elements and add the short-period position. `parse_socrates_tle_file` reads the repeating name / line 1 / line 2 layout. `jd_to_dyn_time` applies a 37-second leap-second offset plus 32.184 s to reach TT. This \(\mu\) is the TLE convention. The relative-orbit model in `j2_roe_core.py` uses its own \(\mu\). A chief TLE is parsed here and then advanced with the relative-orbit rates. Transmitter catalogs stay on this propagator for the whole window. Orekit is not used for these ephemerides.

## `validation/fetch_cygnss01_positions.py`

Downloads CYG01 L1 and writes a small NPZ of UTC epoch seconds, WGS84 ECEF position, and the reported onboard velocity, subsampled at a fixed interval (default 5 minutes). The onboard validation script calls this when the NPZ is missing. The download needs NASA Earthdata Login.

## `validation/validate_orbit_cygnss01_onboard.py`

Compares two propagations with the CYG01 onboard L1 state. The analytic chief starts from mean-line Kepler elements at the epoch. The Orekit run starts from the osculating EME2000 state of the reported position and velocity. Plots show the element and position differences over the downloaded window. Run this when you change `j2_roe_core.py` or `propagator_orekit/propagate.py` and want the absolute-orbit error against CYGNSS. It does not score a formation.

## `validation/validate_relative_cyg02_cyg07.py`

Checks the analytic relative model on a real CYGNSS pair. CYG02 is the chief and CYG07 is the deputy over a proximity-event window. Onboard ECEF states become mean elements, the relative elements are formed, and the J2 relative propagation is compared with the L1 relative RTN trajectory and with the first-order Hill map. The script writes classical-element plots, position-error plots, and a Hill-frame trajectory. It is a check of the analytic dynamics, using two real spacecraft rather than an optimized design.

## `validation/validate_relative_cyg04_cyg08.py`

The same comparison as `validate_relative_cyg02_cyg07.py`, for CYG04 as chief and CYG08 as deputy, with its own output files. The module docstring names itself where it should name the CYG02 script. The method is the pair test above.
