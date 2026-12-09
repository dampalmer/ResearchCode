#!/usr/bin/env python3
"""
Process CYGNSS data to find proximity events and store in a database.

This script:
1. Downloads CYGNSS data for a given date or date range
2. Extracts position data
3. Finds proximity events
4. Appends events to a rolling database NetCDF file

Usage:
    python process_proximity_events.py YYYYMMDD [YYYYMMDD]
    python process_proximity_events.py 20250920
    python process_proximity_events.py 20250920 20250925  # Date range
    python process_proximity_events.py --status           # Database coverage / gaps
    python proximity_db_status.py                       # Same as --status

Requires a free NASA Earthdata Login (https://urs.earthdata.nasa.gov/).
You are prompted once per run when downloading; credentials are saved to ~/.netrc.
"""

import os
import sys
import re
import subprocess
import numpy as np
import netCDF4
import pandas as pd
from pathlib import Path
from datetime import datetime, timedelta
import argparse
try:
    from dateutil import parser
except ImportError:
    parser = None

# Constants (anchored to this file so paths work regardless of shell cwd)
PROJECT_ROOT = Path(__file__).resolve().parent
PROXIMITY_THRESHOLD_KM = 100.0
BASE_URL = "https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2"
SATELLITES = [1, 2, 3, 4, 5, 6, 7, 8]
RAW_DATA_DIR = PROJECT_ROOT / 'CYGNSS_data/raw_data'
POS_DATA_DIR = PROJECT_ROOT / 'CYGNSS_data/pos_data'
PROXIMITY_DB = PROJECT_ROOT / 'CYGNSS_data/proximity_events.nc'
EARTHDATA_AUTH_ENV = 'CYGNSS_EARTHDATA_AUTH_OK'
CYGNSS_EPOCH = datetime(2000, 1, 1, 0, 0, 0)
PROCESSED_DATES_ATTR = 'processed_dates'
EVENT_VAR_NAMES = (
    'satellite_1', 'satellite_2', 'start_time', 'end_time', 'min_distance_km',
)

def ensure_earthdata_authenticated(sample_date_str):
    """Prompt for NASA Earthdata Login once per run (reuses ~/.netrc when valid)."""
    if os.environ.get(EARTHDATA_AUTH_ENV) == '1':
        return True

    import_script = RAW_DATA_DIR / 'data_import.sh'
    if not import_script.exists():
        raise FileNotFoundError(f"data_import.sh not found at {import_script}")

    print(f"\n{'='*60}")
    print("NASA Earthdata Login")
    print(f"{'='*60}")
    print("A one-time login is required to download CYGNSS data from PO.DAAC.")
    print("Credentials are stored in ~/.netrc for future runs.\n")

    result = subprocess.run(
        ['bash', 'data_import.sh', '--auth-only', sample_date_str],
        cwd=RAW_DATA_DIR,
        stdin=sys.stdin,
    )
    if result.returncode != 0:
        print("Earthdata authentication was not completed. Cannot download data.")
        return False

    os.environ[EARTHDATA_AUTH_ENV] = '1'
    print("Earthdata authentication complete.\n")
    return True

def extract_satellite_id(filename):
    """Extract satellite ID from filename pattern cygXX."""
    match = re.match(r'cyg(\d+)', filename)
    if match:
        return int(match.group(1))
    else:
        raise ValueError(f"Could not extract satellite ID from filename: {filename}")

def parse_timestamp_units(units_str):
    """Parse timestamp units string to extract the reference datetime."""
    match = re.search(r'seconds since (.+)', units_str)
    if match:
        dt_str = match.group(1).strip()
        dt_str = dt_str.replace('Z', '').split('+')[0]
        
        if parser:
            try:
                return parser.parse(dt_str)
            except:
                pass
        
        for fmt in ['%Y-%m-%d %H:%M:%S.%f', '%Y-%m-%d %H:%M:%S', '%Y-%m-%dT%H:%M:%S.%f', '%Y-%m-%dT%H:%M:%S']:
            try:
                dt_str_clean = dt_str.split('.')[0] if '.' in dt_str and '.%f' not in fmt else dt_str
                return datetime.strptime(dt_str_clean, fmt.split('.')[0] if '.%f' not in fmt else fmt)
            except:
                continue
    return None

def download_data_for_date(date_str):
    """Download CYGNSS data for a specific date using the data_import.sh script.
    Returns True if any files were downloaded, False otherwise.
    Continues even if some satellites don't have data (404 errors)."""
    print(f"\n{'='*60}")
    print(f"Downloading data for {date_str}")
    print(f"{'='*60}")
    
    raw_data_dir = RAW_DATA_DIR
    import_script = raw_data_dir / 'data_import.sh'
    
    if not import_script.exists():
        raise FileNotFoundError(f"data_import.sh not found at {import_script}")
    
    result = subprocess.run(
        ['bash', 'data_import.sh', date_str],
        cwd=raw_data_dir,
        capture_output=False,
        text=True,
    )
    # Note: data_import.sh continues on 404 errors; non-zero exit may mean partial availability
    
    # Check if any files were downloaded
    pattern = f"cyg*.ddmi.s{date_str}*.nc"
    downloaded_files = list(raw_data_dir.glob(pattern))
    print(f"Downloaded {len(downloaded_files)} files for {date_str}")
    
    if len(downloaded_files) == 0:
        print(f"Warning: No data files found for {date_str}. This date may not have data available.")
        return False
    
    # Show which satellites were downloaded
    sat_ids = sorted(set([extract_satellite_id(f.name) for f in downloaded_files]))
    print(f"Satellites with data: {sat_ids}")
    
    return True

def extract_data_for_date(date_str):
    """Extract position data using extract_cygnss_data.py script.
    Returns path to extracted data file, or None if extraction failed."""
    print(f"\nExtracting data for {date_str}...")
    
    raw_data_dir = RAW_DATA_DIR
    pos_data_dir = POS_DATA_DIR
    extract_script = pos_data_dir / 'extract_cygnss_data.py'
    
    if not extract_script.exists():
        raise FileNotFoundError(f"extract_cygnss_data.py not found at {extract_script}")
    
    # Use date-specific output filename to avoid conflicts
    output_filename = f'cygnss_extracted_data_{date_str}.nc'
    
    # Run the extraction script
    # The script will place output in pos_data if input is raw_data and output is default name,
    # otherwise in parent of input_dir. We'll check both locations.
    original_dir = os.getcwd()
    try:
        result = subprocess.run(
            ['python3', str(extract_script), str(raw_data_dir), '-o', output_filename,
             '--pattern', f'cyg*.ddmi.s{date_str}-*.nc'],
            capture_output=True,
            text=True
        )
        
        if result.returncode != 0:
            print(f"Error running extraction script:")
            if result.stdout:
                print(result.stdout)
            if result.stderr:
                print(result.stderr)
            return None
        
        # Check possible output locations
        possible_paths = [
            pos_data_dir / output_filename,  # If script logic puts it in pos_data
            raw_data_dir.parent / output_filename,  # If script puts it in parent
        ]
        
        output_path = None
        for path in possible_paths:
            if path.exists():
                output_path = path
                break
        
        if output_path is None:
            print(f"Warning: Extraction script completed but output file not found")
            print(f"  Checked: {possible_paths}")
            if result.stdout:
                print(f"  Script output: {result.stdout}")
            return None
        
        print(f"  Extraction complete: {output_path}")
        return output_path
        
    finally:
        os.chdir(original_dir)

def load_and_process_data(date_str):
    """Load position data from extracted NetCDF file for a specific date.
    Data is already grid-aligned and in kilometers."""
    print(f"\nLoading extracted data for {date_str}...")
    
    # Look for date-specific extracted file (check both possible locations)
    output_filename = f'cygnss_extracted_data_{date_str}.nc'
    possible_paths = [
        POS_DATA_DIR / output_filename,
        RAW_DATA_DIR.parent / output_filename,
    ]
    
    extracted_file = None
    for path in possible_paths:
        if path.exists():
            extracted_file = path
            break
    
    if extracted_file is None:
        print(f"Error: Extracted data file not found for {date_str}")
        print(f"  Checked: {possible_paths}")
        print(f"  Make sure extraction step completed successfully")
        return None
    
    try:
        with netCDF4.Dataset(extracted_file, 'r') as nc:
            timestamps = nc.variables['ddm_timestamp_utc'][:]
            pos_x = nc.variables['sc_pos_x'][:]
            pos_y = nc.variables['sc_pos_y'][:]
            pos_z = nc.variables['sc_pos_z'][:]
            sat_ids = nc.variables['satellite_id'][:]
            
            # Data is already in kilometers and grid-aligned
            df = pd.DataFrame({
                'timestamp': timestamps[:],
                'satellite_id': sat_ids[:],
                'pos_x': pos_x[:],
                'pos_y': pos_y[:],
                'pos_z': pos_z[:]
            })
            
    except Exception as e:
        print(f"  Error reading extracted data file: {e}")
        import traceback
        traceback.print_exc()
        return None
    
    # Check for invalid values
    # NaN values are expected and intentional - they indicate missing data when no timestamp
    # exists within tolerance of a grid point. These will be skipped in distance calculations.
    # Infinite values are errors and should not exist.
    initial_count = len(df)
    nan_count = df[['pos_x', 'pos_y', 'pos_z']].isna().any(axis=1).sum()
    inf_count = (np.isinf(df['pos_x']) | np.isinf(df['pos_y']) | np.isinf(df['pos_z'])).sum()
    
    if nan_count > 0:
        print(f"  Note: Found {nan_count} rows with NaN position data (expected - indicates missing data at grid points)")
        print(f"  These entries will be skipped in proximity calculations to maintain consistent indexing")
    
    if inf_count > 0:
        print(f"  WARNING: Found {inf_count} rows with infinite values - this should not happen!")
        # Filter out infinite values (these are errors)
        df = df[~np.isinf(df['pos_x']) & ~np.isinf(df['pos_y']) & ~np.isinf(df['pos_z'])]
        print(f"  Filtered out {initial_count - len(df)} rows with infinite position data")
    
    # Keep NaN entries for consistent indexing - they will be skipped in distance calculations
    print(f"  Loaded {len(df)} data points ({initial_count - nan_count} with valid positions, {nan_count} with NaN)")
    return df

def find_proximity_events(df, threshold_km=100.0):
    """Find proximity events and group consecutive events."""
    print(f"\nFinding proximity events within {threshold_km} km...")
    
    all_instances = []
    print(f"  Checking {df['timestamp'].nunique()} unique timestamps...")
    
    for timestamp, time_data in df.groupby('timestamp', sort=True):
        
        if len(time_data) < 2:
            continue
        
        positions = time_data[['pos_x', 'pos_y', 'pos_z']].values
        sat_ids = time_data['satellite_id'].values
        
        # Check each pair only once
        for i in range(len(positions)):
            for j in range(i + 1, len(positions)):
                pos_i = positions[i]
                pos_j = positions[j]
                
                # Skip if either position has NaN (indicates missing data for that satellite at this timestamp)
                # NaN entries are inserted when no data exists within tolerance of the grid point
                if np.any(np.isnan(pos_i)) or np.any(np.isnan(pos_j)):
                    # Silently skip - this is expected when satellites don't have data at certain timestamps
                    continue
                if np.any(np.isinf(pos_i)) or np.any(np.isinf(pos_j)):
                    print(f"    WARNING: Found infinite value in position data at timestamp {timestamp}")
                    continue
                
                # Calculate distance (positions are already in km, so distance will be in km)
                diff = pos_i - pos_j
                dist_squared = np.sum(diff**2)
                
                # Handle potential floating point errors (shouldn't happen, but be safe)
                if np.isnan(dist_squared):
                    print(f"    WARNING: NaN in distance calculation at timestamp {timestamp}")
                    continue
                if dist_squared < 0:
                    # Floating point error - set to zero
                    print(f"    WARNING: Negative distance squared ({dist_squared}) at timestamp {timestamp}, setting to 0")
                    dist_squared = 0.0
                
                distance_km = np.sqrt(dist_squared)
                
                if distance_km <= threshold_km:
                    sat_1 = int(sat_ids[i])
                    sat_2 = int(sat_ids[j])
                    if sat_1 > sat_2:
                        sat_1, sat_2 = sat_2, sat_1
                    
                    all_instances.append({
                        'timestamp': timestamp,
                        'satellite_1': sat_1,
                        'satellite_2': sat_2,
                        'distance_km': distance_km
                    })
    
    if len(all_instances) == 0:
        print("  No proximity events found")
        return pd.DataFrame(columns=['satellite_1', 'satellite_2', 'start_time', 'end_time', 'min_distance_km'])
    
    # Group consecutive events
    instances_df = pd.DataFrame(all_instances)
    instances_df = instances_df.sort_values(['satellite_1', 'satellite_2', 'timestamp']).reset_index(drop=True)
    
    grouped_events = []
    
    for (sat_1, sat_2), group in instances_df.groupby(['satellite_1', 'satellite_2']):
        group = group.sort_values('timestamp').reset_index(drop=True)
        
        start_time = group.iloc[0]['timestamp']
        end_time = group.iloc[0]['timestamp']
        min_distance = group.iloc[0]['distance_km']
        
        for idx in range(1, len(group)):
            current_time = group.iloc[idx]['timestamp']
            prev_time = group.iloc[idx - 1]['timestamp']
            
            time_gap = current_time - prev_time
            # Data is sampled every 5 minutes (300 seconds), so consecutive timestamps
            # should be ~300 seconds apart. Allow some tolerance for slight variations.
            max_gap = 350.0  # 350 seconds (5 min 50 sec) to account for 5-minute intervals
            
            if time_gap <= max_gap:
                end_time = current_time
                min_distance = min(min_distance, group.iloc[idx]['distance_km'])
            else:
                # Gap is too large - start a new event
                grouped_events.append({
                    'satellite_1': sat_1,
                    'satellite_2': sat_2,
                    'start_time': start_time,
                    'end_time': end_time,
                    'min_distance_km': min_distance
                })
                start_time = current_time
                end_time = current_time
                min_distance = group.iloc[idx]['distance_km']
        
        grouped_events.append({
            'satellite_1': sat_1,
            'satellite_2': sat_2,
            'start_time': start_time,
            'end_time': end_time,
            'min_distance_km': min_distance
        })
    
    proximity_df = pd.DataFrame(grouped_events)
    proximity_df = proximity_df.sort_values('start_time').reset_index(drop=True)
    
    print(f"  Found {len(instances_df)} individual instances")
    print(f"  Grouped into {len(proximity_df)} proximity events")
    return proximity_df

def create_proximity_database(output_path, threshold_km=100.0):
    """Create a new proximity events database NetCDF file."""
    print(f"\nCreating new proximity database: {output_path}")
    
    with netCDF4.Dataset(output_path, 'w', format='NETCDF4') as nc:
        nc.createDimension('event', None)  # Unlimited dimension
        
        # Variables
        sat1_var = nc.createVariable('satellite_1', 'i4', ('event',))
        sat1_var.long_name = 'First satellite ID'
        
        sat2_var = nc.createVariable('satellite_2', 'i4', ('event',))
        sat2_var.long_name = 'Second satellite ID'
        
        start_time_var = nc.createVariable('start_time', 'f8', ('event',))
        start_time_var.units = 'seconds since 2000-01-01 00:00:00 UTC'
        start_time_var.long_name = 'Event start time'
        
        end_time_var = nc.createVariable('end_time', 'f8', ('event',))
        end_time_var.units = 'seconds since 2000-01-01 00:00:00 UTC'
        end_time_var.long_name = 'Event end time'
        
        min_dist_var = nc.createVariable('min_distance_km', 'f8', ('event',))
        min_dist_var.units = 'km'
        min_dist_var.long_name = 'Minimum distance during event'
        
        # Global attributes
        nc.title = 'CYGNSS Proximity Events Database'
        nc.description = 'Rolling database of proximity events between CYGNSS satellites'
        nc.history = f'Created on {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}'
        nc.proximity_threshold_km = threshold_km
        nc.total_events = 0
        nc.processed_dates = ''

def _parse_processed_dates_attr(value):
    if not value or not str(value).strip():
        return []
    return sorted({d.strip() for d in str(value).split(',') if d.strip()})

def load_processed_dates(db_path):
    """Return sorted YYYYMMDD strings recorded as fully processed."""
    if not db_path.exists():
        return []
    with netCDF4.Dataset(db_path, 'r') as nc:
        return _parse_processed_dates_attr(getattr(nc, PROCESSED_DATES_ATTR, ''))

def _save_processed_dates(nc, dates):
    nc.setncattr(PROCESSED_DATES_ATTR, ','.join(sorted(set(dates))))

def mark_date_processed(db_path, date_str):
    """Record a calendar day as processed (including days with zero proximity events)."""
    if not db_path.exists():
        return
    with netCDF4.Dataset(db_path, 'a') as nc:
        dates = _parse_processed_dates_attr(getattr(nc, PROCESSED_DATES_ATTR, ''))
        if date_str in dates:
            return
        dates.append(date_str)
        _save_processed_dates(nc, dates)

def unmark_date_processed(db_path, date_str):
    if not db_path.exists():
        return
    with netCDF4.Dataset(db_path, 'a') as nc:
        dates = [d for d in _parse_processed_dates_attr(getattr(nc, PROCESSED_DATES_ATTR, ''))
                 if d != date_str]
        _save_processed_dates(nc, dates)

def day_epoch_bounds(date_str):
    """UTC calendar-day bounds as seconds since CYGNSS_EPOCH."""
    day = datetime.strptime(date_str, '%Y%m%d')
    day_start = (day - CYGNSS_EPOCH).total_seconds()
    return day_start, day_start + 86400.0

def find_coverage_gaps(processed_dates):
    """Missing calendar days between the earliest and latest processed date."""
    if len(processed_dates) < 2:
        return []
    start = datetime.strptime(processed_dates[0], '%Y%m%d')
    end = datetime.strptime(processed_dates[-1], '%Y%m%d')
    covered = set(processed_dates)
    gaps = []
    current = start
    while current <= end:
        token = current.strftime('%Y%m%d')
        if token not in covered:
            gaps.append(token)
        current += timedelta(days=1)
    return gaps

def find_coverage_duplicates(processed_dates):
    counts = {}
    for d in processed_dates:
        counts[d] = counts.get(d, 0) + 1
    return sorted(d for d, n in counts.items() if n > 1)

def _rewrite_event_table(db_path, keep_mask):
    """Rewrite the event table, preserving global metadata."""
    with netCDF4.Dataset(db_path, 'r') as src:
        attrs = {name: getattr(src, name) for name in src.ncattrs()}
        tables = {name: src.variables[name][:][keep_mask] for name in EVENT_VAR_NAMES}

    n_events = len(tables[EVENT_VAR_NAMES[0]])
    tmp_path = db_path.with_suffix('.tmp.nc')
    if tmp_path.exists():
        tmp_path.unlink()

    threshold = float(attrs.get('proximity_threshold_km', PROXIMITY_THRESHOLD_KM))
    create_proximity_database(tmp_path, threshold)

    with netCDF4.Dataset(tmp_path, 'a') as nc:
        for name, value in attrs.items():
            if name == 'total_events':
                continue
            setattr(nc, name, value)
        if n_events > 0:
            for name in EVENT_VAR_NAMES:
                nc.variables[name][:n_events] = tables[name]
        nc.total_events = n_events

    tmp_path.replace(db_path)

def remove_events_for_date(db_path, date_str):
    """Remove proximity events overlapping the given UTC calendar day."""
    if not db_path.exists():
        return 0
    day_start, day_end = day_epoch_bounds(date_str)
    with netCDF4.Dataset(db_path, 'r') as nc:
        if nc.dimensions['event'].size == 0:
            return 0
        start = nc.variables['start_time'][:]
        end = nc.variables['end_time'][:]
        overlap = (start < day_end) & (end >= day_start)
        removed = int(overlap.sum())
        if removed == 0:
            return 0
        keep = ~overlap

    _rewrite_event_table(db_path, keep)
    return removed

def get_event_time_span(db_path):
    """Return (min_start, max_end) in epoch seconds, or None if empty."""
    if not db_path.exists():
        return None
    with netCDF4.Dataset(db_path, 'r') as nc:
        if nc.dimensions['event'].size == 0:
            return None
        start = nc.variables['start_time'][:]
        end = nc.variables['end_time'][:]
        return float(np.min(start)), float(np.max(end))

def format_epoch_utc(seconds):
    return (CYGNSS_EPOCH + timedelta(seconds=float(seconds))).strftime('%Y-%m-%d %H:%M:%S UTC')

def get_database_status(db_path):
    """Collect coverage, gap, and duplicate information for the database."""
    status = {
        'db_path': db_path,
        'exists': db_path.exists(),
        'total_events': 0,
        'threshold_km': PROXIMITY_THRESHOLD_KM,
        'processed_dates': [],
        'has_coverage_index': False,
        'gaps': [],
        'duplicate_days': [],
        'event_span': None,
    }
    if not db_path.exists():
        return status

    with netCDF4.Dataset(db_path, 'r') as nc:
        status['total_events'] = int(getattr(nc, 'total_events', nc.dimensions['event'].size))
        status['threshold_km'] = float(getattr(nc, 'proximity_threshold_km', PROXIMITY_THRESHOLD_KM))
        raw = getattr(nc, PROCESSED_DATES_ATTR, None)
        if raw is not None:
            status['has_coverage_index'] = True
            status['processed_dates'] = _parse_processed_dates_attr(raw)

    dupes = find_coverage_duplicates(status['processed_dates'])
    status['duplicate_days'] = dupes
    status['gaps'] = find_coverage_gaps(status['processed_dates'])
    status['event_span'] = get_event_time_span(db_path)
    return status

def print_database_status(db_path=PROXIMITY_DB):
    """Print database coverage summary. Returns shell exit code."""
    status = get_database_status(db_path)

    print(f"\n{'='*60}")
    print("CYGNSS Proximity Events Database")
    print(f"{'='*60}")
    print(f"File: {status['db_path']}")

    if not status['exists']:
        print("Status: not found (no data processed yet)")
        print(f"{'='*60}\n")
        return 1

    print(f"Proximity events: {status['total_events']}")
    print(f"Threshold: {status['threshold_km']} km")

    if status['event_span']:
        t0, t1 = status['event_span']
        print(f"Event time span: {format_epoch_utc(t0)} – {format_epoch_utc(t1)}")
    else:
        print("Event time span: (empty)")

    processed = status['processed_dates']
    if status['has_coverage_index']:
        print(f"Processed calendar days: {len(processed)}")
        if processed:
            print(f"Processed date range: {processed[0]} – {processed[-1]}")
            if status['gaps']:
                gap_str = ', '.join(status['gaps'])
                if len(status['gaps']) > 12:
                    gap_str = ', '.join(status['gaps'][:12]) + f", ... ({len(status['gaps'])} total)"
                print(f"Gaps in processed range ({len(status['gaps'])}): {gap_str}")
            else:
                print("Gaps in processed range: none")
            if status['duplicate_days']:
                print(f"Duplicate processed days ({len(status['duplicate_days'])}): "
                      f"{', '.join(status['duplicate_days'])}")
            else:
                print("Duplicate processed days: none")
        else:
            print("Processed date range: (none indexed yet)")
    else:
        print("Processed-day index: not present (legacy database)")
        print("  Re-process dates to build coverage tracking, or use --force to replace days.")

    print(f"{'='*60}\n")
    return 0

def append_to_database(proximity_df, db_path, threshold_km=100.0):
    """Append proximity events to the database file."""
    if len(proximity_df) == 0:
        print("  No events to append")
        return
    
    # Create database if it doesn't exist
    if not db_path.exists():
        create_proximity_database(db_path, threshold_km)
    
    print(f"\nAppending {len(proximity_df)} events to database...")
    
    with netCDF4.Dataset(db_path, 'a', format='NETCDF4') as nc:
        current_size = nc.dimensions['event'].size
        
        # Append data
        new_size = current_size + len(proximity_df)
        
        nc.variables['satellite_1'][current_size:new_size] = proximity_df['satellite_1'].values
        nc.variables['satellite_2'][current_size:new_size] = proximity_df['satellite_2'].values
        nc.variables['start_time'][current_size:new_size] = proximity_df['start_time'].values
        nc.variables['end_time'][current_size:new_size] = proximity_df['end_time'].values
        nc.variables['min_distance_km'][current_size:new_size] = proximity_df['min_distance_km'].values
        
        # Update total events
        nc.total_events = new_size
        nc.history = f"{nc.history}; Updated on {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}"
    
    print(f"  Database now contains {new_size} total events")

def cleanup_raw_data(date_str):
    """Delete raw data files for a specific date."""
    print(f"\nCleaning up raw data files for {date_str}...")
    
    raw_data_dir = RAW_DATA_DIR
    pattern = f"cyg*.ddmi.s{date_str}*.nc"
    files_to_delete = list(raw_data_dir.glob(pattern))
    
    if files_to_delete:
        for file in files_to_delete:
            file.unlink()
        print(f"  Deleted {len(files_to_delete)} raw data files")
    else:
        print("  No files to delete")

def process_date(date_str, threshold_km=100.0, download=True, cleanup=True, force=False,
                 db_path=PROXIMITY_DB):
    """Process a single date: download, extract, find events, append to database.

    Duplicate protection runs first (before download). main() also pre-filters dates.

    Returns:
        True if newly processed (including zero-event days),
        'skipped' if the date is already in the database,
        False if no source data was available.
    """
    if db_path.exists():
        processed = load_processed_dates(db_path)
        if date_str in processed:
            if not force:
                print(f"\nSkipping {date_str}: already in database "
                      f"(use --force to replace this day)")
                return 'skipped'
            removed = remove_events_for_date(db_path, date_str)
            unmark_date_processed(db_path, date_str)
            print(f"\nReprocessing {date_str} (--force): removed {removed} existing event(s)")

    print(f"\n{'='*60}")
    print(f"Processing date: {date_str}")
    print(f"{'='*60}")

    # Cleanup runs on every exit path (success, failure, crash, Ctrl-C) so raw
    # files never accumulate in raw_data and contaminate later extractions.
    try:
        return _run_date_pipeline(date_str, threshold_km, download, db_path)
    finally:
        if cleanup:
            cleanup_raw_data(date_str)
        extracted_name = f'cygnss_extracted_data_{date_str}.nc'
        for path in (POS_DATA_DIR / extracted_name, RAW_DATA_DIR.parent / extracted_name):
            if path.exists():
                try:
                    path.unlink()
                    print(f"  Cleaned up extracted data file: {path.name}")
                except Exception as e:
                    print(f"  Warning: Could not delete extracted file: {e}")


def _run_date_pipeline(date_str, threshold_km, download, db_path):
    """Download, extract, detect, and record one date. Cleanup is done by the caller."""
    # Step 1: Download
    if download:
        if not download_data_for_date(date_str):
            print(f"No data available for {date_str} - skipping this date")
            return False
    else:
        print(f"Skipping download (using existing data)")
    
    # Step 2: Extract data using extract_cygnss_data.py
    extracted_file = extract_data_for_date(date_str)
    if extracted_file is None:
        print(f"Extraction failed for {date_str} - skipping this date")
        return False
    
    # Step 3: Load extracted data
    df = load_and_process_data(date_str)
    if df is None or len(df) == 0:
        print(f"No data loaded for {date_str} - skipping this date")
        return False
    
    # Step 4: Find proximity events
    proximity_df = find_proximity_events(df, threshold_km)
    
    # Step 5: Append to database and record coverage for this calendar day
    if len(proximity_df) > 0:
        append_to_database(proximity_df, db_path, threshold_km)
    else:
        if not db_path.exists():
            create_proximity_database(db_path, threshold_km)
        print("No proximity events to add to database")
    mark_date_processed(db_path, date_str)
    print(f"  Recorded {date_str} in database coverage index")
    return True

def date_range(start_date_str, end_date_str):
    """Generate list of dates between start and end (inclusive)."""
    start = datetime.strptime(start_date_str, '%Y%m%d')
    end = datetime.strptime(end_date_str, '%Y%m%d')
    
    dates = []
    current = start
    while current <= end:
        dates.append(current.strftime('%Y%m%d'))
        current += timedelta(days=1)
    
    return dates

def partition_dates_by_coverage(dates, db_path, force=False):
    """Split requested dates into those needing work vs already in the database."""
    if force or not db_path.exists():
        return list(dates), []

    processed = set(load_processed_dates(db_path))
    if not processed:
        return list(dates), []

    to_process = [d for d in dates if d not in processed]
    already_done = [d for d in dates if d in processed]
    return to_process, already_done

def main():
    parser = argparse.ArgumentParser(
        description='Process CYGNSS data to find proximity events',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python process_proximity_events.py 20250920
  python process_proximity_events.py 20250920 20250925
  python process_proximity_events.py --status
  python process_proximity_events.py 20250920 --no-download --no-cleanup
  python process_proximity_events.py 20250920 --force
        """
    )
    parser.add_argument(
        'dates', nargs='*',
        help='One date (YYYYMMDD) or two dates defining an inclusive range',
    )
    parser.add_argument(
        '--status', action='store_true',
        help='Show processed date range, gaps, and duplicates in the database',
    )
    parser.add_argument(
        '--db', type=Path, default=PROXIMITY_DB,
        help=f'Path to proximity database (default: {PROXIMITY_DB})',
    )
    parser.add_argument('--no-download', action='store_true', help='Skip download step (use existing raw data)')
    parser.add_argument('--no-cleanup', action='store_true', help='Skip cleanup step (keep raw data files)')
    parser.add_argument(
        '--force', action='store_true',
        help="Reprocess dates already in the database (removes that day's events first)",
    )
    parser.add_argument('--threshold', type=float, default=PROXIMITY_THRESHOLD_KM,
                       help=f'Proximity threshold in km (default: {PROXIMITY_THRESHOLD_KM})')
    
    args = parser.parse_args()

    if args.status:
        return print_database_status(args.db)

    if not args.dates:
        parser.error('Provide one or two dates (YYYYMMDD), or use --status')

    if len(args.dates) > 2:
        parser.error('Provide at most two dates (start and optional end)')

    for token in args.dates:
        if not re.match(r'^\d{8}$', token):
            print(f"Error: Date must be in YYYYMMDD format: {token}")
            return 1

    if len(args.dates) == 2:
        dates = date_range(args.dates[0], args.dates[1])
        print(f"Processing date range: {args.dates[0]} to {args.dates[1]} ({len(dates)} days)")
    else:
        dates = [args.dates[0]]
        print(f"Processing single date: {args.dates[0]}")

    db_path = args.db

    # Get threshold
    threshold_km = args.threshold
    
    # Ensure directories exist
    RAW_DATA_DIR.mkdir(parents=True, exist_ok=True)
    POS_DATA_DIR.mkdir(parents=True, exist_ok=True)
    db_path.parent.mkdir(parents=True, exist_ok=True)

    # Drop dates already in the database before auth, download, or processing
    dates_to_process, already_in_db = partition_dates_by_coverage(
        dates, db_path, force=args.force,
    )
    if already_in_db:
        print(f"\nAlready in database ({len(already_in_db)} day(s), will not download):")
        print(f"  {', '.join(already_in_db)}")
        print("  Use --force to replace a day.\n")
    if not dates_to_process:
        print("All requested dates are already in the database. Nothing to do.")
        return 0

    print(f"Dates to process: {len(dates_to_process)}")
    if len(dates_to_process) <= 10:
        print(f"  {', '.join(dates_to_process)}")
    else:
        print(f"  {dates_to_process[0]} … {dates_to_process[-1]} ({len(dates_to_process)} days)")

    # Authenticate only when there is at least one date that still needs downloading
    if not args.no_download:
        if not ensure_earthdata_authenticated(dates_to_process[0]):
            return 1
    
    # Process each date
    success_count = 0
    skipped_dates = list(already_in_db)
    missing_dates = []
    error_dates = []
    
    for date_str in dates_to_process:
        try:
            result = process_date(
                date_str,
                threshold_km=threshold_km,
                download=not args.no_download,
                cleanup=not args.no_cleanup,
                force=args.force,
                db_path=db_path,
            )
            if result == 'skipped':
                skipped_dates.append(date_str)
            elif result:
                success_count += 1
            else:
                missing_dates.append(date_str)
        except Exception as e:
            print(f"\nError processing {date_str}: {e}")
            import traceback
            traceback.print_exc()
            error_dates.append(date_str)
            continue
    
    print(f"\n{'='*60}")
    print(f"Processing Summary")
    print(f"{'='*60}")
    print(f"Total dates requested: {len(dates)}")
    print(f"Successfully processed: {success_count}")
    if skipped_dates:
        print(f"Skipped (already in database): {len(skipped_dates)}")
        print(f"  {', '.join(skipped_dates)}")
    if missing_dates:
        print(f"Dates with no data available: {len(missing_dates)}")
        print(f"  {', '.join(missing_dates)}")
    if error_dates:
        print(f"Dates with errors: {len(error_dates)}")
        print(f"  {', '.join(error_dates)}")
    print(f"\nDatabase location: {db_path}")
    print(f"{'='*60}\n")

    completed = success_count + len(skipped_dates)
    return 0 if completed == len(dates) and not error_dates else 1

if __name__ == '__main__':
    sys.exit(main())
