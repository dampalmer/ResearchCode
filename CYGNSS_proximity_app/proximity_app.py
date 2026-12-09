#!/usr/bin/env python3
"""
CYGNSS Proximity Events Dashboard

Displays proximity events from the proximity events database.
Select rows to flag them and show PO.DAAC download links for that day.
"""

import netCDF4
import dash
from dash import dcc, html, dash_table, Input, Output, State, callback
import pandas as pd
from pathlib import Path
from datetime import datetime, timedelta

PROJECT_ROOT = Path(__file__).resolve().parent
PROXIMITY_DB = PROJECT_ROOT / 'CYGNSS_data/proximity_events.nc'
CYGNSS_EPOCH = datetime(2000, 1, 1, 0, 0, 0)
PO_DAAC_CYGNSS_L1 = (
    "https://archive.podaac.earthdata.nasa.gov/"
    "podaac-ops-cumulus-protected/CYGNSS_L1_V3.2"
)

TABLE_COLUMNS = [
    {"name": "Data Day (UTC)", "id": "Data Day (UTC)"},
    {"name": "Start Time (UTC)", "id": "Start Time (UTC)"},
    {"name": "End Time (UTC)", "id": "End Time (UTC)"},
    {"name": "Duration (min)", "id": "Duration (min)"},
    {"name": "Satellites", "id": "Satellites"},
    {"name": "Min Distance (km)", "id": "Min Distance (km)"},
    {"name": "Download", "id": "Download", "presentation": "markdown"},
]

SELECTED_ROW_STYLE = {
    'if': {'state': 'selected'},
    'backgroundColor': '#fff3cd',
    'borderLeft': '4px solid #ffc107',
}


def cygnss_l1_download_url(satellite_id, date_yyyymmdd):
    """Direct PO.DAAC file URL (Earthdata Login required in browser)."""
    pattern = f"s{date_yyyymmdd}-000000-e{date_yyyymmdd}-235959"
    return (
        f"{PO_DAAC_CYGNSS_L1}/cyg{int(satellite_id):02d}.ddmi."
        f"{pattern}.l1.power-brcs.a32.d33.nc"
    )


def download_links_markdown(satellite_1, satellite_2, date_yyyymmdd):
    s1, s2 = int(satellite_1), int(satellite_2)
    u1 = cygnss_l1_download_url(s1, date_yyyymmdd)
    u2 = cygnss_l1_download_url(s2, date_yyyymmdd)
    return f"[CYG{s1:02d}]({u1}) · [CYG{s2:02d}]({u2})"


def load_proximity_events():
    """Load proximity events from the database NetCDF file."""
    empty = pd.DataFrame(
        columns=[
            'event_id', 'satellite_1', 'satellite_2', 'start_time', 'end_time',
            'min_distance_km',
        ]
    )
    if not PROXIMITY_DB.exists():
        return empty, 100.0

    print(f"Loading proximity events from {PROXIMITY_DB}...")

    with netCDF4.Dataset(PROXIMITY_DB, 'r') as nc:
        if 'event' not in nc.dimensions or nc.dimensions['event'].size == 0:
            threshold = float(getattr(nc, 'proximity_threshold_km', 100.0))
            return empty, threshold

        sat1 = nc.variables['satellite_1'][:]
        sat2 = nc.variables['satellite_2'][:]
        start_time = nc.variables['start_time'][:]
        end_time = nc.variables['end_time'][:]
        min_distance = nc.variables['min_distance_km'][:]
        threshold = float(getattr(nc, 'proximity_threshold_km', 100.0))

    df = pd.DataFrame({
        'satellite_1': sat1,
        'satellite_2': sat2,
        'start_time': start_time,
        'end_time': end_time,
        'min_distance_km': min_distance,
    })
    df.insert(0, 'event_id', range(len(df)))
    print(f"Loaded {len(df)} proximity events (threshold: {threshold} km)")
    return df, threshold


def build_display_table(proximity_df):
    """Build DataTable rows with download links keyed to event start UTC day."""
    if len(proximity_df) == 0:
        return []

    display_df = proximity_df.copy()
    display_df['Data Day (UTC)'] = display_df['start_time'].apply(
        lambda s: (CYGNSS_EPOCH + timedelta(seconds=float(s))).strftime('%Y-%m-%d')
    )
    display_df['date_yyyymmdd'] = display_df['start_time'].apply(
        lambda s: (CYGNSS_EPOCH + timedelta(seconds=float(s))).strftime('%Y%m%d')
    )
    display_df['Satellites'] = display_df.apply(
        lambda row: f"CYG{int(row['satellite_1']):02d} – CYG{int(row['satellite_2']):02d}",
        axis=1,
    )
    display_df['Start Time (UTC)'] = display_df['start_time'].apply(
        lambda s: (CYGNSS_EPOCH + timedelta(seconds=float(s))).strftime('%Y-%m-%d %H:%M:%S')
    )
    display_df['End Time (UTC)'] = display_df['end_time'].apply(
        lambda s: (CYGNSS_EPOCH + timedelta(seconds=float(s))).strftime('%Y-%m-%d %H:%M:%S')
    )
    display_df['Duration (min)'] = ((display_df['end_time'] - display_df['start_time']) / 60.0).round(2)
    display_df['Min Distance (km)'] = display_df['min_distance_km'].round(2)
    display_df['Download'] = display_df.apply(
        lambda row: download_links_markdown(
            row['satellite_1'], row['satellite_2'], row['date_yyyymmdd'],
        ),
        axis=1,
    )

    return display_df[[
        'event_id', 'Data Day (UTC)', 'Start Time (UTC)', 'End Time (UTC)', 'Duration (min)',
        'Satellites', 'Min Distance (km)', 'Download',
        'satellite_1', 'satellite_2', 'date_yyyymmdd',
    ]].to_dict('records')


def link_list_for_rows(rows):
    """Build HTML list of per-satellite download links for selected events."""
    if not rows:
        return html.P(
            "Select rows in the table to flag them and show download links.",
            style={'color': '#666', 'margin': 0},
        )

    blocks = []
    for row in rows:
        day = row['date_yyyymmdd']
        day_label = row['Data Day (UTC)']
        sats = (int(row['satellite_1']), int(row['satellite_2']))
        blocks.append(html.Div([
            html.Strong(
                f"{row['Satellites']} — {day_label} "
                f"({row['Start Time (UTC)']} – {row['End Time (UTC)']})"
            ),
            html.Ul([
                html.Li(html.A(
                    f"CYG{sat:02d} L1 V3.2 (full day {day})",
                    href=cygnss_l1_download_url(sat, day),
                    target='_blank',
                    rel='noopener noreferrer',
                ))
                for sat in sats
            ], style={'marginTop': '4px', 'marginBottom': '12px'}),
        ]))
    return html.Div(blocks)


print("=" * 60)
print("CYGNSS Proximity Events Dashboard")
print("=" * 60)

proximity_df, threshold_km = load_proximity_events()
table_data = build_display_table(proximity_df)

app = dash.Dash(__name__)
app.title = "CYGNSS Proximity Events"

app.layout = html.Div([
    dcc.Store(id='events-store', data=table_data),

    html.H1(
        "CYGNSS Satellite Proximity Events",
        style={'textAlign': 'center', 'marginBottom': '20px'},
    ),

    html.Div([
        html.P(f"Proximity threshold: {threshold_km} km"),
        html.P(f"Total events in database: {len(proximity_df)}"),
        html.P(f"Database: {PROXIMITY_DB}"),
        html.P(
            "Click rows to select (flag) them; click again to deselect. "
            "Selected rows are highlighted and listed below with download links.",
            style={'fontSize': '13px', 'color': '#444'},
        ),
        html.P([
            "PO.DAAC links require a ",
            html.A(
                "NASA Earthdata Login",
                href="https://urs.earthdata.nasa.gov/",
                target='_blank',
                rel='noopener noreferrer',
            ),
            ". Data day is the UTC calendar day of each event's start time.",
        ], style={'fontSize': '13px', 'color': '#444'}),
        html.P([
            "Add data with ",
            html.Code("python process_proximity_events.py YYYYMMDD"),
        ], style={'fontSize': '12px', 'color': '#666'}),
    ], style={
        'padding': '20px', 'backgroundColor': '#f0f0f0',
        'borderRadius': '5px', 'marginBottom': '20px',
    }),

    html.Div([
        html.H3("Selected events", style={'marginBottom': '8px', 'marginTop': 0}),
        html.Div(id='download-links-panel'),
    ], style={
        'marginBottom': '20px', 'padding': '16px',
        'backgroundColor': '#fff8e6', 'borderRadius': '5px',
        'border': '1px solid #ffc107',
    }) if table_data else html.Div(),

    html.Div([
        dash_table.DataTable(
            id='events-table',
            data=table_data,
            columns=[
                {'name': c['name'], 'id': c['id'], **(
                    {'presentation': 'markdown'} if c.get('presentation') else {}
                )}
                for c in TABLE_COLUMNS
            ],
            hidden_columns=['event_id', 'satellite_1', 'satellite_2', 'date_yyyymmdd'],
            style_table={'overflowX': 'auto'},
            style_cell={'textAlign': 'left', 'padding': '10px', 'whiteSpace': 'normal'},
            style_header={'backgroundColor': 'rgb(230, 230, 230)', 'fontWeight': 'bold'},
            style_data_conditional=[SELECTED_ROW_STYLE],
            page_size=50,
            sort_action='native',
            filter_action='native',
            row_selectable='multi',
            selected_rows=[],
            export_format='csv',
            export_headers='display',
        ) if table_data else html.Div([
            html.P("No proximity events found in database."),
            html.P("Run process_proximity_events.py to process data and populate the database."),
        ], style={'padding': '20px', 'textAlign': 'center'}),
    ]),
])


@callback(
    Output('download-links-panel', 'children'),
    Input('events-table', 'selected_rows'),
    State('events-store', 'data'),
)
def update_selected_download_links(selected_rows, store_data):
    if not store_data:
        return html.P("No events loaded.", style={'margin': 0})
    if not selected_rows:
        return html.P(
            "No rows selected.",
            style={'color': '#666', 'margin': 0},
        )
    rows = [store_data[i] for i in selected_rows]
    return link_list_for_rows(rows)


if __name__ == '__main__':
    print(f"\nStarting server on http://127.0.0.1:8050")
    print("=" * 60 + "\n")
    app.run(debug=True, host='127.0.0.1', port=8050)
