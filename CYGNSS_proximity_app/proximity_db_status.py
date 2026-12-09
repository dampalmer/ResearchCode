#!/usr/bin/env python3
"""Show coverage, gaps, and duplicates in the CYGNSS proximity events database."""

import sys
from pathlib import Path

from process_proximity_events import PROXIMITY_DB, print_database_status


def main():
    db_path = Path(sys.argv[1]) if len(sys.argv) > 1 else PROXIMITY_DB
    return print_database_status(db_path)


if __name__ == '__main__':
    sys.exit(main())
