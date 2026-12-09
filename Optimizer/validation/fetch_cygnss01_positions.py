#!/usr/bin/env python3
"""
Download CYG01 L1 samples and store minimal NPZ for orbit validation.

Keeps UTC epoch seconds, WGS84 ECEF position [m], and reported onboard velocity [m/s],
subsampled to a fixed interval (default 5 min).
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import netCDF4
import numpy as np

PROX_APP = Path(__file__).resolve().parents[2] / "CYGNSS_proximity_app"
RAW_DIR = PROX_APP / "CYGNSS_data" / "raw_data"
OUT_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = OUT_DIR / "cygnss01_positions.npz"
BASE_URL = (
    "https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/"
    "CYGNSS_L1_V3.2"
)
SAMPLE_INTERVAL_S = 300.0
TIMESTAMP_TOLERANCE_S = 30.0


def _parse_ref_datetime(nc: netCDF4.Dataset, filepath: Path) -> datetime:
    if "time_coverage_start" in nc.ncattrs():
        tc = nc.time_coverage_start.replace("Z", "").split(".")[0]
        if "T" in tc:
            return datetime.strptime(tc, "%Y-%m-%dT%H:%M:%S").replace(tzinfo=timezone.utc)
        return datetime.fromisoformat(tc).replace(tzinfo=timezone.utc)

    units = getattr(nc.variables["ddm_timestamp_utc"], "units", "")
    m = re.search(r"seconds since (.+)", units)
    if m:
        dt_str = m.group(1).strip().replace("Z", "").split("+")[0]
        if "." in dt_str:
            return datetime.strptime(dt_str.split(".")[0], "%Y-%m-%d %H:%M:%S").replace(
                tzinfo=timezone.utc
            )
        return datetime.strptime(dt_str, "%Y-%m-%d %H:%M:%S").replace(tzinfo=timezone.utc)

    m = re.search(r"s(\d{8})-", filepath.name)
    if m:
        return datetime.strptime(m.group(1), "%Y%m%d").replace(tzinfo=timezone.utc)
    raise ValueError(f"Cannot determine reference time for {filepath}")


def _download_day(date_str: str) -> None:
    pattern = f"s{date_str}-000000-e{date_str}-235959"
    out = RAW_DIR / f"cyg01.ddmi.{pattern}.l1.power-brcs.a32.d33.nc"
    if out.is_file() and out.stat().st_size > 1_000_000:
        return
    if out.is_file():
        out.unlink()
    url = f"{BASE_URL}/cyg01.ddmi.{pattern}.l1.power-brcs.a32.d33.nc"
    subprocess.run(
        [
            "curl",
            "-n",
            "-b",
            f"{Path.home()}/.urs_cookies",
            "-c",
            f"{Path.home()}/.urs_cookies",
            "-L",
            "-o",
            str(out),
            url,
        ],
        check=True,
        cwd=RAW_DIR,
    )


def _extract_file(
    filepath: Path, grid_unix: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (pos_ecef_m, vel_ecef_mps, valid_mask) aligned to grid_unix."""
    n = grid_unix.size
    if filepath.stat().st_size < 1_000_000:
        print(f"Warning: skipping {filepath.name} (missing or invalid download)", file=sys.stderr)
        return (
            np.full((n, 3), np.nan),
            np.full((n, 3), np.nan),
            np.zeros(n, dtype=bool),
        )

    with netCDF4.Dataset(filepath, "r") as nc:
        ref = _parse_ref_datetime(nc, filepath)
        t_rel = np.asarray(nc.variables["ddm_timestamp_utc"][:], dtype=float)
        x = np.asarray(nc.variables["sc_pos_x"][:], dtype=float)
        y = np.asarray(nc.variables["sc_pos_y"][:], dtype=float)
        z = np.asarray(nc.variables["sc_pos_z"][:], dtype=float)
        vx = np.asarray(nc.variables["sc_vel_x"][:], dtype=float)
        vy = np.asarray(nc.variables["sc_vel_y"][:], dtype=float)
        vz = np.asarray(nc.variables["sc_vel_z"][:], dtype=float)

    t_unix = ref.timestamp() + t_rel
    order = np.argsort(t_unix)
    t_unix = t_unix[order]
    pos = np.column_stack((x[order], y[order], z[order]))
    vel = np.column_stack((vx[order], vy[order], vz[order]))

    out_pos = np.full((n, 3), np.nan, dtype=float)
    out_vel = np.full((n, 3), np.nan, dtype=float)
    valid = np.zeros(n, dtype=bool)
    idx = np.searchsorted(t_unix, grid_unix)
    for k, target in enumerate(grid_unix):
        candidates = []
        for j in (idx[k] - 1, idx[k]):
            if 0 <= j < t_unix.size:
                candidates.append((j, abs(t_unix[j] - target)))
        if not candidates:
            continue
        j, dist = min(candidates, key=lambda item: item[1])
        if dist <= TIMESTAMP_TOLERANCE_S:
            out_pos[k] = pos[j]
            out_vel[k] = vel[j]
            valid[k] = True
    return out_pos, out_vel, valid


def fetch_positions(
    start_date: datetime,
    n_days: int,
    *,
    download: bool = True,
    sample_interval_s: float = SAMPLE_INTERVAL_S,
) -> dict[str, np.ndarray]:
    if start_date.tzinfo is None:
        start_date = start_date.replace(tzinfo=timezone.utc)

    dates = [start_date + timedelta(days=d) for d in range(n_days)]
    if download:
        RAW_DIR.mkdir(parents=True, exist_ok=True)
        for dt in dates:
            ds = dt.strftime("%Y%m%d")
            print(f"Downloading CYG01 {ds} ...", flush=True)
            _download_day(ds)

    t0 = start_date.timestamp()
    t1 = (start_date + timedelta(days=n_days)).timestamp()
    grid = np.arange(t0, t1, sample_interval_s, dtype=float)

    pos_acc = np.full((grid.size, 3), np.nan, dtype=float)
    vel_acc = np.full((grid.size, 3), np.nan, dtype=float)
    for dt in dates:
        ds = dt.strftime("%Y%m%d")
        pattern = f"s{ds}-000000-e{ds}-235959"
        fp = RAW_DIR / f"cyg01.ddmi.{pattern}.l1.power-brcs.a32.d33.nc"
        if not fp.is_file():
            print(f"Warning: missing {fp.name}", file=sys.stderr)
            continue
        pos, vel, valid = _extract_file(fp, grid)
        mask = valid & np.isnan(pos_acc[:, 0])
        pos_acc[mask] = pos[mask]
        vel_acc[mask] = vel[mask]
        overlap = valid & ~np.isnan(pos_acc[:, 0])
        if np.any(overlap):
            pos_acc[overlap] = 0.5 * (pos_acc[overlap] + pos[overlap])
            vel_acc[overlap] = 0.5 * (vel_acc[overlap] + vel[overlap])

    ok = np.all(np.isfinite(pos_acc), axis=1) & np.all(np.isfinite(vel_acc), axis=1)
    if ok.sum() < 10:
        raise RuntimeError("Too few valid CYG01 position/velocity samples after extraction.")

    return {
        "time_unix": grid[ok],
        "pos_ecef_m": pos_acc[ok],
        "vel_ecef_mps": vel_acc[ok],
        "sample_interval_s": np.array(sample_interval_s),
        "satellite_id": np.array(1),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", default="2026-05-01", help="UTC start date YYYY-MM-DD")
    parser.add_argument("--days", type=int, default=15, help="Number of days to include")
    parser.add_argument("--no-download", action="store_true")
    parser.add_argument("-o", "--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()

    start = datetime.strptime(args.start, "%Y-%m-%d").replace(tzinfo=timezone.utc)
    data = fetch_positions(start, args.days, download=not args.no_download)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **data)
    span_d = (data["time_unix"][-1] - data["time_unix"][0]) / 86400.0
    print(
        f"Saved {len(data['time_unix'])} samples ({span_d:.2f} d) → {args.output}\n"
        f"  t0 UTC: {datetime.fromtimestamp(data['time_unix'][0], tz=timezone.utc).isoformat()}"
    )


if __name__ == "__main__":
    main()
