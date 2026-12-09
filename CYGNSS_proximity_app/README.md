# CYGNSS Proximity App

Find and browse CYGNSS satellite proximity events using PO.DAAC L1 data.

## Setup

Run commands from this directory:

```bash
cd CYGNSS_proximity_app
```

## Usage

```bash
# Process one day or a date range (Earthdata Login required for download)
python3 process_proximity_events.py 20260101
python3 process_proximity_events.py 20260101 20260105

# Database coverage and gaps
python3 process_proximity_events.py --status
python3 proximity_db_status.py

# Dashboard
python3 proximity_app.py
```

Data and outputs live under `CYGNSS_data/` (raw downloads, extracted positions, `proximity_events.nc`).

## Earthdata login troubleshooting

PO.DAAC uses NASA Earthdata Login. Credentials go in `~/.netrc`; sessions use `~/.urs_cookies`.

```bash
# Test login only
bash CYGNSS_data/raw_data/data_import.sh --auth-only 20260104

# If login fails with HTTP 500/502, clear stale cookies and retry
rm -f ~/.urs_cookies
```

1. Register at https://urs.earthdata.nasa.gov/
2. Under your profile, **authorize PO.DAAC** (search for "PO.DAAC" or "Physical Oceanography")
3. Passwords with spaces or `#` must be saved via the script prompt so `~/.netrc` escaping is correct
