#!/usr/bin/env python3
"""Start here. This file is the formation-design run.

Edit the block under "Inputs". Each value is read before anything else runs.
Leave a value as None and the terminal will ask for it. A filled-in value is
used as written, which is the easier way to set a run.

The block below is the CYG01 GPS search reported in the thesis: eight Halton
starts, a 50 km relative-distance cap, a resolved-pair fraction of 0.873, and
the overlap condition on. That fraction inverts to σ = 0.338. CYGNSS is one
way to name the chief. The same three stages also run from classical mean
elements or a two-line element set.

    1. Analytic screen          bayes_opt_roe.py
    2. Orekit local refinement  refine_roe_local.py
    3. Relative-orbit plot      plot_refine_diagnostics.py

Stage 3 runs only when REL_DAYS is a positive number. Set it to False to
skip the plot. Set BASELINE_DLAMBDA_KM to False to skip the along-track
baseline that the refinement can score beside the design.

Run from anywhere:

    python Optimizer/run_pipeline.py
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from types import SimpleNamespace

# ---------------------------------------------------------------------------
# Inputs. None asks in the terminal. Everything else is used as written.
# ---------------------------------------------------------------------------

# Transmitter fleets scored together. Names from signal_models.SIGNALS:
# GPS, MUOS, Starlink, Xona, Galileo, GLONASS, Beidou, ORBCOMM, Iridium,
# SWARM, NOAA, METEOR.
CONSTELLATIONS = ["GPS"]

# Chief orbit. Set exactly one of the three. The other two stay None.
# A CYGNSS number uses the stored mean orbit. 1 is CYG01, 2 is CYG02.
# The L1 files are not read.
CHIEF_SAT = 1
# Mean classical elements at EPOCH_DATE:
#   (a_km, e, i_deg, raan_deg, argp_deg, M_deg)
CHIEF_ELEMENTS = None
# A NORAD TLE, as (line1, line2) or a path to a file that contains one.
CHIEF_TLE = None

# Epoch of the chief elements and of the transmitter catalogs, YYYYMMDD.
# The thesis epoch is 20260110. The stored CYGNSS orbits are for this day.
EPOCH_DATE = "20260110"

# Chief orbits in the scoring window. "repeat" uses the repeating space track
# of the chief and the chosen fleets. A number fixes the window.
N_ORBITS = "repeat"

# Fraction of ambiguous pairs that must be resolved before a specular point
# counts. The search turns this into a minimum SigDDGI value σ. The thesis
# searches use 0.873, which is R(0.338).
R_CUT = 0.873

# Overlap condition: deputy specular point inside this multiple of the
# three-chip GPS glistening zone. "off" disables it.
OVERLAP_ALPHA = 1.0
MAX_INCIDENCE_DEG = 60.0

# One integer per independent screen start. Each start draws N_INIT feasible
# Halton designs, then takes N_ITER improvement steps on its own process.
SEEDS = [3, 5, 13, 17, 29, 47, 53, 59]
N_INIT = 20
N_ITER = 20
XI = 0.0
EXPLORE_FRAC = 0.0

# Relative-distance box, kilometres over one relative cycle.
# R_MIN_KM = 0 leaves the keep-out unset. MUOS in the thesis uses 1 and 40.
R_MAX_KM = 50.0
R_MIN_KM = 0.0

# Orekit refinement, inside a box of REFINE_LOCAL_FRAC times the screen box.
RUN_REFINE = True
REFINE_N_INIT = 8
REFINE_N_ITER = 24
REFINE_XI = 0.0
REFINE_EXPLORE_FRAC = 0.0
REFINE_LOCAL_FRAC = 0.1

# Also score a pure along-track deputy of this many kilometres. False skips it.
BASELINE_DLAMBDA_KM = False

# Days of Orekit relative motion to plot after refinement. False skips it.
REL_DAYS = False

# File-name label. "" builds one from the window and the chief.
TAG = "r90_gps"

# ---------------------------------------------------------------------------

HERE = Path(__file__).resolve().parent
FORMATION = HERE / "formation_optimization"
FIGURES = FORMATION / "figures"


def _blank(value) -> bool:
    return value is None or value == "" or value == []


def _ask(label: str, hint: str) -> str:
    typed = input(f"{label}\n  {hint}\n> ").strip()
    if typed == "":
        sys.exit(f"No value given for {label}.")
    return typed


def _need(label: str, value, hint: str) -> str:
    if not _blank(value):
        return str(value).strip()
    return _ask(label, hint)


def _need_float(label: str, value, hint: str) -> float:
    text = _need(label, value, hint)
    return float(text)


def _need_int(label: str, value, hint: str) -> int:
    text = _need(label, value, hint)
    return int(text)


def _need_constellations(value) -> list[str]:
    if not _blank(value):
        names = value if isinstance(value, (list, tuple)) else str(value).split()
        return [str(name) for name in names]
    text = _ask(
        "Constellations",
        "one or more fleet names, separated by spaces (example: GPS)",
    )
    return text.split()


def _need_seeds(value) -> list[int]:
    if not _blank(value):
        parts = value if isinstance(value, (list, tuple)) else str(value).split()
        return [int(part) for part in parts]
    text = _ask(
        "Screen seeds",
        "integers separated by spaces, one Halton start each (example: 3 5 13)",
    )
    return [int(part) for part in text.split()]


def _need_orbits(value) -> str:
    """Return 'repeat' or a numeric string."""
    if not _blank(value):
        return str(value).strip()
    return _ask(
        "Scoring window",
        "type repeat for the repeating space track, or a number of chief orbits",
    )


def _need_switch(label: str, value, hint: str):
    """False and 'off' mean the option is unused. None asks."""
    if value is False:
        return False
    if isinstance(value, str) and value.strip().lower() in {"off", "false", "no", "skip"}:
        return False
    if _blank(value):
        text = _ask(label, hint)
        if text.lower() in {"off", "false", "no", "skip"}:
            return False
        return text
    return value


def _band(r_cut: float, overlap) -> str:
    band = f"r{float(r_cut):g}"
    if overlap is not False:
        band = f"{band}_o{float(overlap):g}"
    return band


def _slug(names: list[str]) -> str:
    return "_".join(name.lower() for name in names)


def _read_tle(path: Path) -> tuple[str, str]:
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    for index, line in enumerate(lines[:-1]):
        if line.startswith("1 ") and lines[index + 1].startswith("2 "):
            return line, lines[index + 1]
    sys.exit(f"No two-line element set in {path}.")


def _classical_user(values) -> tuple[float, float, float, float, float, float]:
    if len(values) != 6:
        sys.exit(
            "Classical chief needs a_km, e, i_deg, raan_deg, argp_deg, M_deg."
        )
    return tuple(float(value) for value in values)  # type: ignore[return-value]


def _chief_from_text(text: str) -> dict:
    path = Path(text).expanduser()
    if path.is_file():
        return {"mode": "tle", "sat": None, "elements": None, "tle": _read_tle(path)}
    parts = text.replace(",", " ").split()
    if len(parts) == 1 and parts[0].lstrip("-").isdigit():
        return {"mode": "cygnss", "sat": int(parts[0]), "elements": None, "tle": None}
    if len(parts) == 6:
        return {
            "mode": "elements",
            "sat": None,
            "elements": _classical_user(parts),
            "tle": None,
        }
    sys.exit(
        "Chief must be a CYGNSS number, six classical elements "
        "(a_km e i_deg raan_deg argp_deg M_deg), or a path to a TLE file."
    )


def _resolve_chief() -> dict:
    """One chief: a CYGNSS number, classical elements, or a TLE."""
    chosen = [name for name, value in (
        ("CHIEF_SAT", CHIEF_SAT),
        ("CHIEF_ELEMENTS", CHIEF_ELEMENTS),
        ("CHIEF_TLE", CHIEF_TLE),
    ) if value is not None]
    if len(chosen) > 1:
        sys.exit(f"Set only one chief input. {', '.join(chosen)} are all filled in.")
    if not chosen:
        return _chief_from_text(_ask(
            "Chief orbit",
            "a CYGNSS number, six classical elements "
            "a_km e i_deg raan_deg argp_deg M_deg, or a path to a TLE file",
        ))
    if CHIEF_SAT is not None:
        return {"mode": "cygnss", "sat": int(CHIEF_SAT), "elements": None, "tle": None}
    if CHIEF_ELEMENTS is not None:
        values = CHIEF_ELEMENTS if isinstance(CHIEF_ELEMENTS, (list, tuple)) else str(CHIEF_ELEMENTS).replace(",", " ").split()
        return {
            "mode": "elements",
            "sat": None,
            "elements": _classical_user(values),
            "tle": None,
        }
    if isinstance(CHIEF_TLE, (str, Path)):
        lines = _read_tle(Path(CHIEF_TLE).expanduser())
    else:
        if len(CHIEF_TLE) != 2:
            sys.exit("CHIEF_TLE needs two lines, or a path to a file.")
        lines = (str(CHIEF_TLE[0]).strip(), str(CHIEF_TLE[1]).strip())
    return {"mode": "tle", "sat": None, "elements": None, "tle": lines}


def _chief_text(cfg: dict) -> str:
    chief = cfg["chief"]
    if chief["mode"] == "cygnss":
        return f"CYG{chief['sat']:02d}   L1 {cfg['epoch']}"
    if chief["mode"] == "elements":
        a_km, ecc, inc, raan, argp, mean_anom = chief["elements"]
        return (
            f"classical   a={a_km:g} km  e={ecc:g}  i={inc:g} deg  "
            f"RAAN={raan:g}  argp={argp:g}  M={mean_anom:g}"
        )
    return f"TLE, advanced to {cfg['epoch']}"


def resolve() -> dict:
    """Read the inputs block, asking only where a value was left empty."""
    names = _need_constellations(CONSTELLATIONS)
    chief = _resolve_chief()
    epoch = _need(
        "Epoch date",
        EPOCH_DATE,
        "YYYYMMDD of the chief elements and the transmitter catalogs, example 20260110",
    )
    if len(epoch) != 8 or not epoch.isdigit():
        sys.exit(f"L1 date must be YYYYMMDD, got {epoch!r}.")
    orbits = _need_orbits(N_ORBITS)
    r_cut = _need_float(
        "Resolved-pair fraction",
        R_CUT,
        "fraction of ambiguous pairs that must resolve, example 0.873",
    )
    if not 0.0 < r_cut < 1.0:
        sys.exit(f"Resolved-pair fraction must be between 0 and 1, got {r_cut}.")
    overlap = _need_switch(
        "Overlap condition",
        OVERLAP_ALPHA,
        "multiple of the three-chip zone, example 1, or off",
    )
    incidence = _need_float("Incidence limit", MAX_INCIDENCE_DEG, "degrees, example 60")
    seeds = _need_seeds(SEEDS)
    n_init = _need_int("Initial designs per start", N_INIT, "example 20")
    n_iter = _need_int("Improvement steps per start", N_ITER, "example 20")
    xi = _need_float("Expected-improvement margin", XI, "0 exploits the incumbent")
    explore = _need_float(
        "Uniform fraction of improvement steps",
        EXPLORE_FRAC,
        "0 to 1; 0 draws a uniform design only when a proposal leaves the box",
    )
    r_max = _need_float("Upper relative distance", R_MAX_KM, "kilometres, example 50")
    r_min = _need_switch(
        "Lower relative distance",
        R_MIN_KM,
        "kilometres, example 1, or 0 to leave the keep-out unset",
    )
    if r_min is not False:
        r_min = float(r_min)
        if r_min <= 0.0:
            r_min = False
    run_refine = RUN_REFINE
    if _blank(run_refine):
        run_refine = _ask("Run the Orekit refinement?", "yes or no").lower() in {"y", "yes"}
    refine_n_init = _need_int("Refinement initial designs", REFINE_N_INIT, "example 8")
    refine_n_iter = _need_int("Refinement improvement steps", REFINE_N_ITER, "example 24")
    refine_xi = _need_float("Refinement margin", REFINE_XI, "example 0")
    refine_explore = _need_float(
        "Refinement uniform fraction", REFINE_EXPLORE_FRAC, "example 0"
    )
    refine_local = _need_float(
        "Refinement box fraction",
        REFINE_LOCAL_FRAC,
        "fraction of the screen box, example 0.1",
    )
    baseline = _need_switch(
        "Along-track baseline",
        BASELINE_DLAMBDA_KM,
        "kilometres of pure along-track separation, or off",
    )
    if baseline is not False:
        baseline = float(baseline)
    rel_days = _need_switch(
        "Relative-orbit plot",
        REL_DAYS,
        "duration in days, or off",
    )
    if rel_days is not False:
        rel_days = float(rel_days)
    tag = TAG
    if tag is None:
        tag = _ask(
            "Run label",
            "short name used in the output files, or auto",
        )
    return {
        "constellations": names,
        "chief": chief,
        "epoch": epoch,
        "orbits": orbits,
        "r_cut": r_cut,
        "overlap": overlap,
        "incidence": incidence,
        "seeds": seeds,
        "n_init": n_init,
        "n_iter": n_iter,
        "xi": xi,
        "explore": explore,
        "r_max": r_max,
        "r_min": r_min,
        "run_refine": bool(run_refine),
        "refine_n_init": refine_n_init,
        "refine_n_iter": refine_n_iter,
        "refine_xi": refine_xi,
        "refine_explore": refine_explore,
        "refine_local": refine_local,
        "baseline": baseline,
        "rel_days": rel_days,
        "tag": "" if tag is None else str(tag).strip(),
    }


def _distance_args(cfg: dict) -> list[str]:
    args = ["--r-max-km", f"{cfg['r_max']:g}"]
    if cfg["r_min"] is not False:
        args += ["--r-min-km", f"{cfg['r_min']:g}"]
    return args


def _overlap_args(cfg: dict) -> list[str]:
    if cfg["overlap"] is False:
        return []
    return ["--overlap-alpha", f"{float(cfg['overlap']):g}"]


def _chief_args(cfg: dict) -> list[str]:
    chief = cfg["chief"]
    if chief["mode"] == "cygnss":
        return ["--chief-sat", str(chief["sat"])]
    if chief["mode"] == "elements":
        a_km, ecc, inc, raan, argp, mean_anom = chief["elements"]
        values = [
            a_km * 1000.0,
            ecc,
            math.radians(inc),
            math.radians(raan),
            math.radians(argp),
            math.radians(mean_anom),
        ]
        return ["--chief-elements", *[f"{value:.12g}" for value in values]]
    line1, line2 = chief["tle"]
    return ["--chief-tle", line1, line2]


def _chief_namespace(cfg: dict) -> SimpleNamespace:
    chief = cfg["chief"]
    elements = None
    if chief["mode"] == "elements":
        a_km, ecc, inc, raan, argp, mean_anom = chief["elements"]
        elements = [
            a_km * 1000.0,
            ecc,
            math.radians(inc),
            math.radians(raan),
            math.radians(argp),
            math.radians(mean_anom),
        ]
    return SimpleNamespace(
        chief_sat=chief["sat"],
        chief_elements=elements,
        chief_tle=chief["tle"],
    )


def _common(cfg: dict, n_orbits: float) -> list[str]:
    return [
        *_chief_args(cfg),
        "--constellations", *cfg["constellations"],
        "--n-orbits", f"{n_orbits:g}",
        "--r-cut", f"{cfg['r_cut']:g}",
        "--max-incidence-deg", f"{cfg['incidence']:g}",
        *_overlap_args(cfg),
        *_distance_args(cfg),
    ]


def _print_plan(cfg: dict, n_orbits: float, tag: str, sigma_min: float) -> None:
    overlap = "off" if cfg["overlap"] is False else cfg["overlap"]
    keep = "unset" if cfg["r_min"] is False else f"{cfg['r_min']:g} km"
    print("Formation design", flush=True)
    print(f"  fleets:        {', '.join(cfg['constellations'])}", flush=True)
    print(f"  chief:         {_chief_text(cfg)}", flush=True)
    print(f"  window:        {n_orbits:g} chief orbits   label {tag}", flush=True)
    print(
        f"  score:         R ≥ {cfg['r_cut']:g}   σ ≥ {sigma_min:.4f}"
        f"  overlap {overlap}  incidence {cfg['incidence']:g} deg",
        flush=True,
    )
    print(
        f"  screen:        {len(cfg['seeds'])} starts {cfg['seeds']}"
        f"   {cfg['n_init']} initial + {cfg['n_iter']} improvement"
        f"   xi {cfg['xi']:g}   uniform {cfg['explore']:g}",
        flush=True,
    )
    print(f"  distance:      {keep} to {cfg['r_max']:g} km", flush=True)
    if cfg["run_refine"]:
        print(
            f"  refine:        {cfg['refine_n_init']} initial +"
            f" {cfg['refine_n_iter']} improvement"
            f"   box {cfg['refine_local']:g} of the screen",
            flush=True,
        )
    else:
        print("  refine:        off", flush=True)
    if cfg["rel_days"] is False:
        print("  relative plot: off", flush=True)
    else:
        print(f"  relative plot: {cfg['rel_days']:g} days", flush=True)


def main() -> None:
    cfg = resolve()
    os.environ["CYGNSS_EPOCH_DATE"] = cfg["epoch"]
    os.chdir(FORMATION)
    sys.path.insert(0, str(FORMATION))
    sys.path.insert(0, str(HERE))

    from repeating_track import window_for_chief
    from cygnss_chief import load_chief
    from signal_models import sigma_for_resolvable_fraction
    import bayes_opt_roe
    import refine_roe_local
    import plot_refine_diagnostics

    if str(cfg["orbits"]).lower() == "repeat":
        chief = load_chief(_chief_namespace(cfg))
        n_orbits = float(window_for_chief(chief, cfg["constellations"]).n_chief)
    else:
        n_orbits = float(cfg["orbits"])

    tag = cfg["tag"]
    if tag in {"", "auto"}:
        if cfg["chief"]["mode"] == "cygnss":
            tag = f"nc{n_orbits:g}_cyg{cfg['chief']['sat']:02d}"
        else:
            tag = f"nc{n_orbits:g}_{cfg['chief']['mode']}"
    sigma_min = sigma_for_resolvable_fraction(cfg["r_cut"])
    band = _band(cfg["r_cut"], cfg["overlap"])
    slug = _slug(cfg["constellations"])
    screen_best = FIGURES / f"bayes_opt_roe_C{band}_{slug}_screen_{tag}_best.json"
    refine_best = FIGURES / f"refine_orekit_C{band}_{slug}_refine_{tag}_best.json"
    FIGURES.mkdir(parents=True, exist_ok=True)

    _print_plan(cfg, n_orbits, tag, sigma_min)
    t0 = time.perf_counter()

    print("Screen", flush=True)
    bayes_opt_roe.main([
        *_common(cfg, n_orbits),
        "--n-init", str(cfg["n_init"]),
        "--n-iter", str(cfg["n_iter"]),
        "--xi", f"{cfg['xi']:g}",
        "--explore-frac", f"{cfg['explore']:g}",
        "--multi-start-seeds", *[str(seed) for seed in cfg["seeds"]],
        "--tag", f"screen_{tag}",
    ])
    t1 = time.perf_counter()
    if not screen_best.is_file():
        sys.exit(f"Screen finished without writing {screen_best}.")

    refine_s = 0.0
    relative_s = 0.0
    if cfg["run_refine"]:
        print("Orekit refinement", flush=True)
        refine_args = [
            "--solutions", str(screen_best),
            *_common(cfg, n_orbits),
            "--n-init", str(cfg["refine_n_init"]),
            "--n-iter", str(cfg["refine_n_iter"]),
            "--xi", f"{cfg['refine_xi']:g}",
            "--explore-frac", f"{cfg['refine_explore']:g}",
            "--local-frac", f"{cfg['refine_local']:g}",
            "--tag", f"refine_{tag}",
        ]
        if cfg["baseline"] is not False:
            refine_args += ["--baseline-dlambda-km", f"{cfg['baseline']:g}"]
        refine_roe_local.main(refine_args)
        t2 = time.perf_counter()
        refine_s = t2 - t1
        if not refine_best.is_file():
            sys.exit(f"Refinement finished without writing {refine_best}.")

        if cfg["rel_days"] is not False and cfg["rel_days"] > 0:
            print("Relative orbit", flush=True)
            plot_refine_diagnostics.main([
                *_chief_args(cfg),
                "--best", str(refine_best),
                "--constellations", *cfg["constellations"],
                "--n-orbits", f"{n_orbits:g}",
                "--duration-days", f"{cfg['rel_days']:g}",
                "--plot-dt-s", "60",
                "--tag", f"refine_{tag}",
                "--relative-only",
            ])
            relative_s = time.perf_counter() - t2

    total = time.perf_counter() - t0
    timing = {
        "constellations": " ".join(cfg["constellations"]),
        "chief_mode": cfg["chief"]["mode"],
        "chief_sat": cfg["chief"]["sat"],
        "chief_elements_km_deg": (
            list(cfg["chief"]["elements"]) if cfg["chief"]["elements"] is not None else None
        ),
        "epoch_date": cfg["epoch"],
        "n_orbits": n_orbits,
        "r_cut": cfg["r_cut"],
        "sigma_min": sigma_min,
        "band": band,
        "screen_s": round(t1 - t0, 1),
        "refine_s": round(refine_s, 1),
        "relative_s": round(relative_s, 1),
        "total_s": round(total, 1),
    }
    timing_path = FIGURES / f"pipeline_C{band}_{slug}_{tag}_timing.json"
    timing_path.write_text(json.dumps(timing, indent=2))
    print(f"Done in {total:.0f} s. Timing written to {timing_path}.", flush=True)
    print(f"Screen design: {screen_best}", flush=True)
    if cfg["run_refine"]:
        print(f"Refined design: {refine_best}", flush=True)


if __name__ == "__main__":
    main()
